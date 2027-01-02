"""What draw_planting and export_guidance share: the species files, the rows of one planting year, and
the cross marks at the tree places. A module, not a tool:

    import cross_marks
    found = cross_marks.read_species(folder, plan.name, plan.trees(), year)    # None: no species file
    numbers = cross_marks.rows_of_year(found[2], trees, year, file)          # the row numbers of the year
    marks = cross_marks.marks(plan, length_m, trees)                         # one line across the row per tree

Planting years. With years, assign_species ends `<name>-species.csv` with a column `year`
(`row_no,row,tree,species,x,y,lon,lat,year`): four digits, one year per row. Each year also gets
`<name>-planting-list-<year>.csv` (`species,name,trees,rows`). A file without the column has no years.

Cross marks. At every tree place of `Plan.trees()` a straight line of the given length lies at right angles
to the row, centred on the tree place. The direction of the row at a tree is the chord of the row from
DIRECTION_M before the tree to DIRECTION_M after it (own choice: on a straight piece it is the piece itself,
at a vertex the mean of the two pieces). A mark that touches another row of the plan or leaves the land is
still made, and says so in its `flags`: nothing is moved or shortened.
"""
from __future__ import annotations

import csv
import math
import re

import numpy as np
import shapely

import plan_io
from plan_io import PlanError

TOLERANCE_M = 0.1    # inference: a species position this close to the plan's is the same tree (file rounding)
DIRECTION_M = 0.05   # own choice: the row's direction at a tree is measured this far to both sides
MAX_MARK_M = 100.0   # own convention: a longer cross mark is a slip, not a mark
YEAR = re.compile(r"[0-9]{4}")


def year_of(text):
    """The `--year` of a tool as its four digits. Raises PlanError with code 1."""
    if not YEAR.fullmatch(text):
        raise PlanError(f'--year needs a year of four digits, for example 2027; got "{text}".')
    return text


def length_of(text, option="--cross-marks", most=MAX_MARK_M):
    """A length option in metres as a number above 0 and up to `most`. Raises PlanError with code 1."""
    try:
        length = float(text)
    except ValueError:
        length = math.nan
    if not (math.isfinite(length) and 0 < length <= most):
        raise PlanError(f"{option} needs a length in metres above 0"
                        + (f" and up to {most:g}" if math.isfinite(most) else "") + f'; got "{text}".')
    return length


def read_species(folder, name, trees, year=None):
    """The species and the planting years of the plan's trees, from the files of the species tool.

    Input: folder with `<name>-species.csv` and `<name>-planting-list.csv`, trees (Plan.trees()), year (four
    digits: the names of `<name>-planting-list-<year>.csv` are read too; None: only the whole list).
    Output: None when there is no species file; else (codes, names, years): the code of every tree in the
    order of `trees` ("" = left empty), {code: name}, and the year of every tree in that order, or None
    when the file has no `year` column. Raises PlanError for unreadable files, for a year that is not
    four digits or differs inside one row, and for positions that are not the plan's.
    """
    file = folder / f"{name}-species.csv"
    listings = [folder / f"{name}-planting-list.csv"] + ([folder / f"{name}-planting-list-{year}.csv"] if year else [])
    if not file.is_file():
        return None
    try:
        with open(file, newline="", encoding="utf-8") as f:
            reader = csv.DictReader(f)
            dated = "year" in (reader.fieldnames or ())
            found = {(int(r["row_no"]), int(r["tree"])): (plan_io.plain(r["species"].strip()), float(r["x"]),
                                                         float(r["y"]), r["year"].strip() if dated else None)
                     for r in reader}
        names = {}
        for listing in listings:
            if listing.is_file():
                with open(listing, newline="", encoding="utf-8") as f:
                    names.update({plan_io.plain(r["species"].strip()): plan_io.plain(r["name"].strip())
                                  for r in csv.DictReader(f)})
        if dated:
            of_row = {}
            for (no, _), (_, _, _, value) in found.items():
                if not YEAR.fullmatch(value) or of_row.setdefault(no, value) != value:
                    raise ValueError(f"the year of row {no} is not one year of four digits")
    except (OSError, ValueError, KeyError, TypeError, AttributeError, csv.Error) as error:
        raise PlanError(f"The species files in {folder} cannot be read ({error!r}). {file.name} needs the columns "
                        "row_no,row,tree,species,x,y,lon,lat (and year, four digits, when the rows have planting years) and "
                        "the planting list species,name,trees,rows.") from None
    keys = list(zip(trees.row_no.tolist(), trees.tree.tolist(), trees.x.tolist(), trees.y.tolist()))
    if len(found) != len(keys) or any(
            (no, tree) not in found or not math.dist(found[no, tree][1:3], (x, y)) <= TOLERANCE_M    # also a NaN
            for no, tree, x, y in keys):
        raise PlanError(f"The species in {file} belong to another drawing of this plan: their tree positions are "
                        "not the plan's. Assign the species again, then run this again.")
    return ([found[no, tree][0] for no, tree, _, _ in keys], names,
            [found[no, tree][3] for no, tree, _, _ in keys] if dated else None)


def rows_of_year(years, trees, year, file):
    """The numbers of the rows that are planted in `year`.

    Input: years (the third output of `read_species`), trees (the same Plan.trees()), year (four digits),
    file (the species file, for the message). Output: set of row numbers, never empty. Raises PlanError
    with code 1 that names the years that exist."""
    if years is None:
        raise PlanError(f"{file} has no column year, so no planting year exists here and --year {year} has no "
                        "rows. Assign the species with years first, or leave --year out.")
    found = {no for no, value in zip(trees.row_no.tolist(), years) if value == year}
    if not found:
        raise PlanError(f"No row of the year {year} in {file}. The years there are: "
                        + ", ".join(sorted(set(years))) + ".")
    return found


def marks(plan, length_m, trees):
    """The cross marks of the tree places.

    Input: plan (plan_io.Plan), length_m (length of a mark, above 0), trees (Plan.trees() or some of its
    lines). Output: one dict per tree, in the order of `trees`: row_no, row (id), tree, xy ((2, 2) array:
    the two ends in the plan's projection, the tree place in the middle) and flags (list of texts, empty
    for a mark that touches no other row and stays on the land). Raises PlanError with code 1 for a row
    without length: it has no direction.
    """
    if not len(trees):
        return []
    rows = plan.rows
    index = {int(no): i for i, no in enumerate(rows.row_no)}
    lines = rows.geometry.values[[index[int(no)] for no in trees.row_no]]
    lengths = shapely.length(lines)
    at = np.minimum((trees.tree.to_numpy() - 1) * plan.tree_spacing_m, lengths)
    chord = (shapely.get_coordinates(shapely.line_interpolate_point(lines, np.minimum(at + DIRECTION_M, lengths)))
             - shapely.get_coordinates(shapely.line_interpolate_point(lines, np.maximum(at - DIRECTION_M, 0.0))))
    size = np.hypot(chord[:, 0], chord[:, 1])
    if not (size > 0).all():
        row = int(trees.row_no.to_numpy()[np.argmin(size > 0)])
        raise PlanError(f"Row {row} has no length, so it has no direction for a cross mark.")
    across = np.column_stack([-chord[:, 1], chord[:, 0]]) / size[:, None] * (length_m / 2.0)
    centre = np.column_stack([trees.x.to_numpy(dtype=float), trees.y.to_numpy(dtype=float)])
    ends = np.stack([centre - across, centre + across], axis=1)
    drawn = shapely.linestrings(ends)
    flags = [[] for _ in drawn]
    numbers = rows.row_no.to_numpy()
    own = trees.row_no.to_numpy()
    touched = shapely.STRtree(rows.geometry.values).query(drawn, predicate="intersects")
    for i, j in sorted(zip(*touched.tolist())):
        if numbers[j] != own[i]:
            flags[i].append(f"touches row {int(numbers[j])}")
    for i in np.flatnonzero(~shapely.covers(plan.boundary, drawn)):
        flags[i].append("leaves the land")
    return [{"row_no": int(t.row_no), "row": t.row, "tree": int(t.tree), "xy": ends[i], "flags": flags[i]}
            for i, t in enumerate(trees.itertuples())]
