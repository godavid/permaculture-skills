"""Says which species stands at every tree position of a finished plan, and counts the nursery order.

    bash <skill>/scripts/run.sh assign_species <folder> [--plan F] [--draft] --template FILE
    bash <skill>/scripts/run.sh assign_species <folder> [--plan F] [--draft] [--out DIR] --species FILE

The assignment is a JSON file of its own (the site file accepts no extra fields):

    {"plan": "long", "fingerprint": "<from the template>",
     "species": {"QR": {"name": "Quercus robur"}, "CA": {"name": "Corylus avellana"}},
     "default": ["CA"],
     "rows": {"1-4": ["QR", "CA", "CA"], "7": ["QR", "-"]}}

A pattern is a list of species codes. It is repeated along the row from tree 1 and starts again in
every row; "-" leaves a position empty. The keys of `rows` are row numbers (see plan_io) or ranges
of them; `default`, when given, is the pattern of every row that `rows` does not name. `--template`
writes a starting file for the plan, with its fingerprint and every row, and never overwrites.

A planting is rarely done in one season. The optional field `years` says which rows are planted in
which year: `"years": {"1-12": 2027, "13-30": 2028}`. Its keys are row numbers or ranges like those
of `rows`, a year is a four-digit integer, and with `years` every row of the plan has exactly one
year. The species file then ends with a column `year` and every year gets its own planting list.

Row numbers belong to one drawing of one plan, so a file whose fingerprint is not that of the plan
is refused: after a redraw the same number can be another row. The file is data: its text is
checked, never executed. Positions and spacing stay the plan's. The tool does not judge whether a
species suits the site.

Output in `<out>` (default `<folder>/result`), `<name>` is the plan's family, with `draft-` in
front for a failed plan:
  <name>-species.csv        row_no,row,tree,species,x,y,lon,lat: one line per tree position, in the
                            order of plan_io.Plan.trees(); `species` is the code, empty for a
                            position left empty.
  <name>-planting-list.csv  species,name,trees,rows: one line per code, sorted by code; `trees`
                            counts the planted positions, `rows` lists the numbers of the rows that
                            hold the species, separated by spaces.
With `years` in the assignment:
  <name>-species.csv        ends with the column `year` (row_no,row,tree,species,x,y,lon,lat,year):
                            the planting year of the row, four digits, also for an empty position.
  <name>-planting-list-<year>.csv  species,name,trees,rows, like the total list, for the rows of
                            one year: one file per year, with the species that the year plants.
                            The yearly lists add up to the total list, which stays as it is.
                            A yearly list of an earlier run whose year is no longer in the file is
                            removed, if it starts with the header of these lists. Without `years` no
                            yearly list is written or removed. One that stays behind is named.
A code or a name that a spreadsheet would run as a formula ("+ Crataegomespilus") has an apostrophe
in front in both files; the drawing shows it without.

Exit codes: 0 done; 1 the folder or the assignment cannot be used, or a file cannot be written (the
earlier files stay as they were), or the yearly list of an earlier run cannot be removed (the new
files are written); 2 there is no plan to use (see plan_io), for example a
failed plan without `--draft`.
"""
from __future__ import annotations

import json
from pathlib import Path
import re
import sys

import plan_io
from plan_io import PlanError

DESCRIPTION = ("Assign a species to every tree position of a finished plan and write the planting list. "
               "Positions and spacing stay the plan's. The tool does not judge whether a species suits the site.")
NOTICE = "This tool does not judge whether a species suits the site: check that before you order."
FIELDS = {"plan", "fingerprint", "species", "rows", "default", "years"}
ROW_KEY = re.compile(r"([1-9][0-9]{0,5})(?:-([1-9][0-9]{0,5}))?")
LIST_HEADER = ["species", "name", "trees", "rows"]


def _no_duplicates(pairs):
    found = {}
    for key, value in pairs:
        if key in found:
            raise ValueError(f'the key "{key}" stands twice in one object')
        found[key] = value
    return found


def _row_numbers(key):
    """The row numbers that a key of `rows` or `years` names ("7" or "1-4"), as a range."""
    match = ROW_KEY.fullmatch(key)
    if not match or int(match[2] or match[1]) < int(match[1]):
        raise PlanError(f'"{key}" is not a row number or a range of row numbers, such as "7" or "1-4".')
    return range(int(match[1]), int(match[2] or match[1]) + 1)


def _years(value, count):
    """The planting year of every row, from the field `years`. Output: {row_no: year}."""
    if not isinstance(value, dict):
        raise PlanError('"years" must be an object of row numbers or ranges and their planting years, '
                        'such as {"1-12": 2027, "13-30": 2028}.')
    years, named_by = {}, {}
    for key, year in value.items():
        numbers = _row_numbers(key)
        if isinstance(year, bool) or not isinstance(year, int) or not 1000 <= year <= 9999:
            raise PlanError(f'The year of "{key}" in "years" must be a four-digit integer, such as 2027.')
        for no in numbers:
            if no > count:
                raise PlanError(f'"{key}" in "years" names row {no}, but the plan has {count} rows (1 to {count}).')
            if no in years:
                raise PlanError(f'The file gives row {no} two years: "{named_by[no]}" and "{key}".')
            years[no], named_by[no] = year, key
    missing = [no for no in range(1, count + 1) if no not in years]
    if missing:
        raise PlanError(f"No year for row{'s' if len(missing) > 1 else ''} {', '.join(map(str, missing))}: "
                        'with "years", every row of the plan needs one year.')
    return years


def _pattern(value, where, species):
    if not (isinstance(value, list) and value and all(isinstance(code, str) for code in value)):
        raise PlanError(f'The pattern of "{where}" must be a list of species codes with at least one entry '
                        '("-" leaves a position empty).')
    for code in value:
        if code != "-" and code not in species:
            raise PlanError(f'The pattern of "{where}" holds the unknown species code "{code}". '
                            'The codes of "species" are: ' + ", ".join(sorted(species)) + ".")
    return value


def read_assignment(file, plan):
    """Check the assignment file against the plan.

    Input: file (Path of the JSON file), plan (plan_io.Plan).
    Output: ({code: name}, {row_no: pattern}, years) with a pattern for every row of the plan;
    years is {row_no: year} for every row, or None when the file has no "years".
    Raises PlanError with code 1 and the problem named; nothing is guessed.
    """
    try:
        content = json.loads(file.read_text(encoding="utf-8"), object_pairs_hook=_no_duplicates)
    except (OSError, ValueError) as error:
        raise PlanError(f"{file} cannot be read: {error}") from None
    if not isinstance(content, dict):
        raise PlanError(f"{file} must hold one JSON object; --template writes a starting file.")
    for field in content:
        if field not in FIELDS:
            raise PlanError(f'Unknown field "{field}" in {file}. The fields are: ' + ", ".join(sorted(FIELDS)) + ".")
    for field in ("plan", "fingerprint", "species", "rows"):
        if field not in content:
            raise PlanError(f'{file} lacks the field "{field}".')
    if content["plan"] not in (plan.family, plan.id):
        raise PlanError(f'The file is for the plan "{content["plan"]}", but this is the plan "{plan.family}".')
    if content["fingerprint"] != plan.fingerprint:
        raise PlanError(f'The fingerprint of the file ("{content["fingerprint"]}") is not that of this drawing '
                        f'("{plan.fingerprint}"): the plan was redrawn, so the row numbers moved. '
                        "Write a new file with --template and assign the rows again.")

    species = content["species"]
    if not (isinstance(species, dict) and species):
        raise PlanError('"species" must be an object with at least one code, '
                        'such as {"QR": {"name": "Quercus robur"}}.')
    for code, entry in species.items():
        if code == "-" or not code or code != code.strip():
            raise PlanError(f'"{code}" cannot be a species code: a code is not empty, has no space around it, '
                            'and "-" means an empty position.')
        if not (isinstance(entry, dict) and set(entry) == {"name"}
                and isinstance(entry["name"], str) and entry["name"].strip()):
            raise PlanError(f'The species "{code}" needs a name and nothing else: {{"name": "<botanical name>"}}.')
        if plan_io.CONTROL.search(code + entry["name"]):
            raise PlanError(f'The code or the name of the species "{code}" holds a control character.')

    rows = content["rows"]
    if not isinstance(rows, dict):
        raise PlanError('"rows" must be an object of row numbers or ranges and their patterns, '
                        'such as {"1-4": ["QR", "-"]}.')
    count = len(plan.rows)
    patterns, named_by = {}, {}
    for key, value in rows.items():
        numbers = _row_numbers(key)
        pattern = _pattern(value, key, species)
        for no in numbers:
            if no > count:
                raise PlanError(f'"{key}" names row {no}, but the plan has {count} rows (1 to {count}).')
            if no in patterns:
                raise PlanError(f'The file assigns row {no} twice: "{named_by[no]}" and "{key}".')
            patterns[no], named_by[no] = pattern, key
    missing = [no for no in range(1, count + 1) if no not in patterns]
    if "default" in content:
        default = _pattern(content["default"], "default", species)
        patterns.update({no: default for no in missing})
    elif missing:
        raise PlanError(f"No species for row{'s' if len(missing) > 1 else ''} {', '.join(map(str, missing))}, "
                        'and the file has no "default" pattern.')
    years = _years(content["years"], count) if "years" in content else None
    return {code: entry["name"] for code, entry in species.items()}, patterns, years


def write_template(file, plan):
    content = {"plan": plan.family, "fingerprint": plan.fingerprint, "species": {},
               "rows": {str(no): [] for no in plan.rows.row_no}}
    try:
        with open(file, "x", encoding="utf-8") as f:    # "x": an existing file is never overwritten
            f.write(json.dumps(content, indent=1) + "\n")
    except FileExistsError:
        raise PlanError(f"{file} exists already and is not overwritten. Give another name.") from None
    except OSError as error:
        raise PlanError(f"{file} cannot be written: {error}") from None
    print(f"{plan.label} (drawing {plan.fingerprint}): template with {len(plan.rows)} rows: {file}")
    print('Fill in "species" ({"QR": {"name": "Quercus robur"}}) and a pattern for every row (["QR", "-"]: '
          'repeated from tree 1, "-" leaves a position empty). Rows can be joined to ranges ("1-4"), '
          'and a "default" pattern serves the rows that are not named.')
    print('For a planting over several years, add "years" with the planting year of every row '
          '({"1-12": 2027, "13-30": 2028}): the species file then gets a year column and every year its own list.')
    print(NOTICE)


def _own_list(file):
    """Whether a file starts like a planting list of this tool. Any other file is the user's and stays."""
    with file.open(encoding="utf-8-sig", errors="replace") as text:
        return text.readline().strip() == ",".join(LIST_HEADER)


def main(argv=None):
    ap = plan_io.parser(DESCRIPTION)
    source = ap.add_mutually_exclusive_group(required=True)
    source.add_argument("--template", metavar="FILE",
                        help="write a starting assignment file for this plan; an existing file is not overwritten")
    source.add_argument("--species", metavar="FILE", help="the assignment file (JSON) to apply")
    a = ap.parse_args(argv)
    try:
        plan = plan_io.load(a.folder, a.plan, a.draft)
        if plan.use == "subsoiling":
            raise PlanError("This is a subsoiling plan: it has no trees, so there is nothing to assign.")
        if a.template is not None:
            write_template(Path(a.template), plan)
            return 0
        names, patterns, years = read_assignment(Path(a.species), plan)
        trees = plan.trees()
    except PlanError as error:
        return plan_io.fail(error)

    # One tally {code: [trees, row numbers]} for the total list and, with years, one per year.
    total, empty, lines = {code: [0, []] for code in names}, 0, []
    per_year = {year: {} for year in sorted(set(years.values()))} if years else {}
    for t in trees.itertuples():
        pattern = patterns[t.row_no]
        code = pattern[(t.tree - 1) % len(pattern)]
        if code == "-":
            code, empty = "", empty + 1
        else:
            for tally in (total, per_year[years[t.row_no]]) if years else (total,):
                entry = tally.setdefault(code, [0, []])
                entry[0] += 1
                if t.row_no not in entry[1]:
                    entry[1].append(t.row_no)
        line = (t.row_no, t.row, t.tree, code, f"{t.x:.2f}", f"{t.y:.2f}", f"{t.lon:.7f}", f"{t.lat:.7f}")
        lines.append(line + (years[t.row_no],) if years else line)

    def listing(tally):
        return [(code, names[code], tally[code][0], " ".join(map(str, tally[code][1]))) for code in sorted(tally)]

    planting = listing(total)
    out = plan.out_folder(a.out)
    targets = (out / f"{plan.name}-species.csv", out / f"{plan.name}-planting-list.csv")
    yearly = {year: out / f"{plan.name}-planting-list-{year}.csv" for year in per_year}
    header = ["row_no", "row", "tree", "species", "x", "y", "lon", "lat", *(["year"] if years else [])]
    removed, left, unlisted = [], [], ""
    try:
        plan_io.write_files(out, {
            targets[0].name: plan_io.csv_text([header, *lines]),
            targets[1].name: plan_io.csv_text([LIST_HEADER, *planting]),
            **{yearly[year].name: plan_io.csv_text([LIST_HEADER, *listing(tally)])
               for year, tally in per_year.items()}})
        # A list of a year that an earlier run had and this one has not: with years it goes, without it is named.
        earlier = re.compile(re.escape(plan.name) + r"-planting-list-([0-9]{4})\.csv")
        try:
            for file in sorted(out.iterdir()):
                match = earlier.fullmatch(file.name)
                if not match or int(match[1]) in per_year or not file.is_file():
                    continue
                if years and _own_list(file):
                    file.unlink()
                    removed.append(file.name)
                else:
                    left.append(file.name)
        except OSError as error:
            if not years:    # nothing was to be removed: the run is complete, only the hint is missing
                unlisted = f"{out} cannot be searched for planting lists of earlier runs: {error}."
            else:
                raise PlanError("The files of this run are written, but a planting list of an earlier run cannot "
                                f"be removed from {out}: {error}. Delete it by hand: its year is no longer in the "
                                "assignment.") from None
    except PlanError as error:
        return plan_io.fail(error)

    print(f"{plan.label} (drawing {plan.fingerprint})")
    if plan.draft:
        print("DRAFT: the plan failed its checks. This list is a draft: do not order from it.")
    print(f"{'species':<10} {'name':<32} {'trees':>6}  rows")
    for code, name, trees, rows in planting:
        print(f"{code:<10} {name:<32} {trees:>6}  {rows or '-'}")
    print(f"Total: {len(lines) - empty} trees on {len(lines)} positions; {empty} positions stay empty.")
    for year, tally in per_year.items():
        rows = sum(1 for of_row in years.values() if of_row == year)
        print(f"Planting year {year}: {sum(entry[0] for entry in tally.values())} trees "
              f"in {rows} row{'s' if rows > 1 else ''}: {yearly[year]}")
    for name in removed:
        print(f"Removed the planting list of a year that is no longer in the file: {name}")
    for name in left:
        print(f"Not part of this run, do not order from it: {name}")
    if unlisted:
        print(f"Warning: {unlisted} A list with a year in its name is not part of this run: do not order from it.")
    unused = [code for code in sorted(names) if not total[code][0]]
    if unused:
        print("No tree of: " + ", ".join(unused) + ". Check the patterns if that is not intended.")
    print(NOTICE)
    print(f"Species of every tree: {targets[0]}")
    print(f"Planting list: {targets[1]}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
