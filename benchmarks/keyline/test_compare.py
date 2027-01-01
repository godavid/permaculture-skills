"""Exercise the comparison CLI with small synthetic benchmark reports."""
from contextlib import redirect_stderr, redirect_stdout
from io import StringIO
from pathlib import Path
from tempfile import TemporaryDirectory
from unittest import TestCase, main

import compare


FIRST = "| hill | Long rows ★ | yes | 9 | 543 m | 80 m | 2.4% | – | – |"
SECOND = "| hill | Water first | yes | 10 | 480 m | 65 m | 0.0% | – | – |"
SINGLE = "| hill | Single keyline | 4 | 305 m | 3.2% | 22.00 m | 2 |"
REPORT = f"""== hill
| Plan | Soaked in |
|---|---:|
| No ripping | 9.1 mm |
| Terrain | Plan | Passed | Rows | Row length | Longest | Risky | Soaked in | Unevenness |
|---|---|---|---:|---:|---:|---:|---:|---:|
{FIRST}
{SECOND}

| Terrain | Chosen A points / valleys | Distance to slope change | Random sample |
|---|---:|---:|---:|
| hill | 0/1 | – | – |

| Terrain | Reference only | Rows | Row length | Risky | Closest pair | Rows with tight bends |
|---|---|---:|---:|---:|---:|---:|
| hill | East-west | 3 | 201 m | 3.1% | 2.00 m | 1 |
| hill | Contours | 0 | 0 m | – | – | – |
Files: output
"""


class CompareTest(TestCase):
    def compare(self, before, after, error=False):
        stdout, stderr = StringIO(), StringIO()
        with TemporaryDirectory() as folder, redirect_stdout(stdout), redirect_stderr(stderr):
            paths = [Path(folder) / name for name in ("before.md", "after.md")]
            for path, text in zip(paths, (before, after)):
                if text is not None:
                    path.write_text(text, encoding="utf-8")
            args = list(map(str, paths))
            if error:
                with self.assertRaises(SystemExit) as caught:
                    compare.main(args)
                self.assertNotEqual(caught.exception.code, 0)
                self.assertEqual(stdout.getvalue(), "")
                self.assertIn("after.md", stderr.getvalue())
                return stderr.getvalue()
            compare.main(args)
        return stdout.getvalue()

    def test_reordering_and_noise_are_ignored(self):
        reordered = REPORT.replace(f"{FIRST}\n{SECOND}", f"{SECOND}\n{FIRST}").replace("9.1 mm", "8.7 mm")
        output = self.compare(REPORT, reordered)
        self.assertIn("No changes at printed precision", output)
        self.assertEqual(len(output.splitlines()), 1)

    def test_changes_by_terrain_and_plan_without_the_star(self):
        both = "\n".join(line + "\n" + line.replace("hill", "ridge") if line.startswith("| hill |") else line
                         for line in REPORT.splitlines())
        after = both.replace(FIRST, "| hill | Long rows | no | 7 | 500 m | 85 m | 5.8% | – | – |")
        output = self.compare(both, after.replace(SECOND, SECOND.replace("Water first", "Water first ★")))
        for part in ("hill / plan Long rows", "Rows -2", "Row length -43 m", "Risky +3.4 percentage points",
                     "Passed yes → no", "Longest 80 m → 85 m", "Recommended yes → no",
                     "hill / plan Water first", "Recommended no → yes"):
            self.assertIn(part, output)
        self.assertNotIn("ridge", output)
        self.assertNotIn("Added", output)
        self.assertNotIn("Removed", output)

    def test_add_and_remove(self):
        output = self.compare(REPORT, REPORT.replace("Long rows", "New plan"))
        self.assertIn("Added hill / plan New plan", output)
        self.assertIn("Removed hill / plan Long rows", output)
        self.assertIn("Recommended yes", output)

    def test_single_keyline_is_optional_for_older_reports_only(self):
        updated = REPORT.replace("Files: output", SINGLE)
        self.assertIn("Added hill / reference Single keyline", self.compare(REPORT, updated))
        self.assertIn("Removed hill / reference Single keyline", self.compare(updated, REPORT))
        both = "\n".join(line + "\n" + line.replace("hill", "ridge") if line.startswith("| hill |") else line
                         for line in updated.splitlines())
        self.assertIn("No changes", self.compare(both, both))
        partial = both.replace(SINGLE.replace("hill", "ridge"), "")
        self.assertIn("missing reference Single keyline for ridge", self.compare(both, partial, error=True))
        for invalid in (SINGLE + "\n" + SINGLE, SINGLE.replace("keyline", "keyline ★"),
                        SINGLE.replace("22.00 m", "–"), SINGLE.replace("Single keyline", "Unknown")):
            with self.subTest(row=invalid):
                self.compare(updated, updated.replace(SINGLE, invalid), error=True)

    def test_rain_alone_can_change(self):
        wet = REPORT.replace("2.4% | – | –", "2.4% | +0.14% | -0.0035")
        output = self.compare(wet, wet.replace("-0.0035", "-0.0036"))
        self.assertIn("hill / plan Long rows: Unevenness -0.0035 → -0.0036", output)
        self.assertNotIn("No changes", output)

    def test_rain_keypoints_and_references_also_count(self):
        after = REPORT.replace("2.4% | – | –", "2.4% | +0.14% | -0.0035")
        after = after.replace("0/1 | – | –", "1/1 | 0.87 m | 3.00 m")
        after = after.replace("0 | 0 m | – | – | –", "1 | 50 m | 3.0% | – | 0")
        output = self.compare(REPORT, after)
        for part in ("Soaked in – → +0.14%", "Unevenness – → -0.0035", "Distance to slope change – → 0.87 m",
                     "reference Contours", "Risky – → 3.0%"):
            self.assertIn(part, output)

    def test_unrelated_table_after_the_report(self):
        rain = "\n\n| Plan | Soaked in |\n|---|---:|\n| No ripping | 9.1 mm |\n"
        self.assertIn("No changes", self.compare(REPORT, REPORT + rain))

    def test_incomplete_invalid_and_ambiguous_reports_fail(self):
        for bad in (None, "", REPORT.split("| Terrain | Reference")[0], REPORT.split("| hill | Contours")[0],
                    REPORT.replace(FIRST, FIRST[:-2]), REPORT.replace(FIRST, FIRST[1:]),
                    REPORT.replace(SECOND, "\n" + FIRST.replace(" ★", "")), REPORT.replace("Water first", "Water first ★"),
                    REPORT.replace("2.4%", "100.1%"), REPORT.replace("543 m", "nan m"),
                    REPORT.replace("2.4% | – | –", "2.4% | – | +0.1234"), REPORT.replace("Long rows ★", "no result"),
                    REPORT.replace("0/1", ""), REPORT.replace("|---|", "|--|"), REPORT + REPORT):
            with self.subTest(bad=bad):
                self.compare(REPORT, bad, error=True)


if __name__ == "__main__":
    main()
