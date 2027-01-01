"""Compare two saved reports from benchmarks/keyline/run.sh at their printed precision."""
import argparse
from decimal import Decimal
from pathlib import Path
import re


HEADERS = {
    "Terrain|Plan|Passed|Rows|Row length|Longest|Risky|Soaked in|Unevenness": "plan",
    "Terrain|Chosen A points / valleys|Distance to slope change|Random sample": "keypoints",
    "Terrain|Reference only|Rows|Row length|Risky|Closest pair|Rows with tight bends": "reference",
}
FORMATS = {
    "Passed": r"yes|no",
    "Rows": r"[0-9]+",
    "Row length": r"[0-9]+ m",
    "Longest": r"[0-9]+ m",
    "Risky": r"[0-9]{1,2}\.[0-9]%|100\.0%",
    "Soaked in": r"[+-][0-9]+\.[0-9]{2}%",
    "Unevenness": r"[+-][0-9]+\.[0-9]{4}",
    "Chosen A points / valleys": r"[0-9]+/[1-9][0-9]*",
    "Distance to slope change": r"[0-9]+\.[0-9]{2} m",
    "Random sample": r"[0-9]+\.[0-9]{2} m",
    "Closest pair": r"[0-9]+\.[0-9]{2} m",
    "Rows with tight bends": r"[0-9]+",
}


def check_values(kind, values, where):
    missing = set()
    if kind == "plan" and values["Soaked in"] == "–":
        missing = {"Soaked in", "Unevenness"}
    if kind == "keypoints" and values["Chosen A points / valleys"].startswith("0/"):
        missing = {"Distance to slope change", "Random sample"}
    if kind == "reference" and values["Rows"] in ("0", "1"):
        missing = {"Closest pair"}
        if values["Rows"] == "0":
            missing.update(("Risky", "Rows with tight bends"))
    for column, value in values.items():
        if not re.fullmatch("–" if column in missing else FORMATS[column], value):
            raise ValueError(f"{where}: invalid {column} value {value!r}")


def table_rows(path):
    """Only the benchmark tables start with Terrain. Rain logs can contain other tables."""
    seen = set()
    columns = None
    report = path.read_text(encoding="utf-8").splitlines()
    lines = iter(enumerate(report, 1))
    for number, line in lines:
        line = line.strip()
        if not line:
            continue
        where = f"{path}:{number}"
        if not line.startswith("|"):
            if columns and line.count("|") >= 2:
                raise ValueError(f"{where}: missing opening pipe in table row")
            columns = None
            continue
        if not re.match(r"\|\s*Terrain\s*\|", line):
            if not columns:
                continue
            if (number < len(report) and not report[number - 2].strip()
                    and re.fullmatch(r"\|(?:\s*:?-{3,}:?\s*\|)+", report[number].strip())):
                columns = None  # Unrelated table after a blank line, e.g. an appended rain log.
                continue
        if not line.endswith("|"):
            raise ValueError(f"{where}: truncated table row")
        cells = [cell.strip() for cell in line[1:-1].split("|")]
        if cells[0] == "Terrain":
            columns = cells
            kind = HEADERS.get("|".join(columns))
            if not kind or kind in seen:
                raise ValueError(f"{where}: unknown or duplicate table header")
            seen.add(kind)
            _, separator = next(lines, (None, ""))
            if not re.fullmatch(r"\|" + r"\s*:?-{3,}:?\s*\|" * len(columns), separator.strip()):
                raise ValueError(f"{where}: missing or invalid table separator")
            continue
        if len(cells) != len(columns) or not cells[0]:
            raise ValueError(f"{where}: incomplete or unexpected table row")
        yield where, kind, cells[0], dict(zip(columns[1:], cells[1:]))
    if len(seen) != len(HEADERS):
        raise ValueError(f"{path}: expected a complete report with plan, keypoint and reference tables")


def read_report(path):
    rows = {}
    recommended = set()
    required = {("keypoints", ""), ("reference", "East-west"), ("reference", "Contours")}
    for where, kind, terrain, values in table_rows(path):
        name = values.pop("Plan", "") or values.pop("Reference only", "")
        star = name.endswith("★")
        name = name.removesuffix("★").strip()
        if kind != "keypoints" and (not name or name == "no result" or "★" in name):
            raise ValueError(f"{where}: missing or invalid name for {terrain}")
        key = terrain, kind, name
        if key in rows:
            raise ValueError(f"{where}: duplicate {kind} for {terrain} {name}")
        check_values(kind, values, where)
        if kind == "plan":
            if star and terrain in recommended:
                raise ValueError(f"{where}: multiple recommendations for {terrain}")
            if star:
                recommended.add(terrain)
            values["Recommended"] = "yes" if star else "no"
        elif kind == "reference":
            if star or name not in ("East-west", "Contours", "Single keyline"):
                raise ValueError(f"{where}: unknown reference for {terrain}")
            required.add((kind, name))  # Older reports have only the first two references.
        rows[key] = values

    if not rows:
        raise ValueError(f"{path}: empty report")
    for terrain in sorted({t for t, _, _ in rows}):
        if not any(t == terrain and k == "plan" for t, k, _ in rows):
            raise ValueError(f"{path}: missing plans for {terrain}")
        for kind, name in sorted(required):
            if (terrain, kind, name) not in rows:
                raise ValueError(f"{path}: missing {kind} {name} for {terrain}")
    return rows


def change(field, before, after):
    if field == "Rows":
        return f"Rows {int(after) - int(before):+d}"
    if field == "Row length":
        metres = int(after.removesuffix(" m")) - int(before.removesuffix(" m"))
        return f"Row length {metres:+d} m"
    if field == "Risky" and "–" not in (before, after):
        return f"Risky {Decimal(after[:-1]) - Decimal(before[:-1]):+.1f} percentage points"
    return f"{field} {before} → {after}"


def differences(before, after):
    for key in sorted(before.keys() | after.keys()):
        terrain, kind, name = key
        label = f"{terrain} / {kind} {name}".rstrip()
        if key not in before or key not in after:
            action, values = ("Added", after[key]) if key in after else ("Removed", before[key])
            yield f"{action} {label}: " + ", ".join(f"{k} {v}" for k, v in values.items())
        elif before[key] != after[key]:
            yield f"{label}: " + ", ".join(change(k, before[key][k], v) for k, v in after[key].items()
                                          if before[key][k] != v)


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("before", type=Path)
    parser.add_argument("after", type=Path)
    args = parser.parse_args(argv)
    try:
        changes = list(differences(read_report(args.before), read_report(args.after)))
    except (OSError, ValueError) as error:
        parser.error(str(error))
    print("Changes (after minus before)" if changes else "No changes", "at printed precision "
          "(row lengths to 1 m, risky share to 0.1 percentage point).")
    for line in changes:
        print(line)


if __name__ == "__main__":
    main()
