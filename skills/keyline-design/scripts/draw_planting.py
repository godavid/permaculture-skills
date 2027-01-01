"""Draws a finished plan for printing at a true, fixed scale: the sheet the planting crew works from.

    bash <skill>/scripts/run.sh draw_planting <folder> [--plan <family or id>] [--draft] [--out <dir>]
        [--scale N] [--paper A4|A3|A2|A1|A0] [--portrait] [--species <dir>]
        [--year Y] [--cross-marks M] [--strip-width W]

writes `<out>/<name>-planting.html`: one inline SVG per sheet, sized in millimetres, so that 1 m on
the ground is exactly 1000/N mm on paper when the page is printed at 100 % ("actual size", not "fit
to page"). Every sheet carries a scale bar with its printed length: measure it with a ruler first.

Without `--scale` the largest standard scale (1:100, 200, 250, 500, 1000, …) that fits one sheet is
used. A given `--scale` is never changed: a plan that does not fit is split into numbered sheets
that overlap by 10 mm, with a key of sheets on each.

Every sheet shows the boundary, the rows with their plan_io row number at both ends, a ring at the
start of each row (tree 1), the tree positions, the do-not-rip stretches, a north arrow (grid north
of the plan's projection), the scale, a title block and the legend.

Plough passes. When the plan has plough passes between the rows, every sheet shows them too, in both
kinds of drawing: a thin broken line with `P` and its number at both ends (P12 is PASS012 of
export_guidance), so that no do-not-rip stretch is drawn without the line it lies on. The sheets are
laid out around the rows and the passes together.

A subsoiling plan has no trees: its rows are ripped lines. The drawing of such a plan is titled
"Ripping plan", has no tree marks and no species legend, and species files are not read.

Species. When `<species dir>/<name>-species.csv` (`row_no,row,tree,species,x,y,lon,lat`; an empty
`species` leaves the position empty) is there, each species code gets its own black-and-white symbol
and the legend gives its name (from `<name>-planting-list.csv`, `species,name,trees,rows`) and its
count. The default folder is `<folder>/result`. Positions that differ from the plan's tree positions
belong to another drawing of the plan: the tool stops. Without the file the trees are plain dots;
a folder given with `--species` that does not hold the file is an error.

One planting year. `--year Y` writes `<out>/<name>-planting-<Y>.html` with only the rows that the species
file gives to the year Y (its column `year`, see cross_marks), their trees and their counts. The rows keep
the numbers of the whole plan. The plough passes, the do-not-rip stretches, the scale and the sheets stay
those of the whole plan, and a species keeps the symbol that it has in the drawing of the whole plan; the
legend lists only the species of the year. A species file without the column, or without a row of that year,
is an error that names the years that exist.

Cross marks. `--cross-marks M` draws at every tree place a tick across the row: the line of M metres that
export_guidance writes (see cross_marks), at its true length, but never shorter than 1.5 mm on paper, and
cut at the map field of each sheet. A position that the species file leaves empty gets no tick. A mark that touches another row or leaves the land is drawn like the
others and printed.

Areas. `--strip-width W` adds the area table of `area_table.area_table(plan, W)` to every sheet and prints
it: tree strips of W metres, alleys, headlands, land that no row reaches, their sum (the workable
area) and what is excluded, in m² and ha, with the notice of that module: the table is no proof of
eligibility for any grant. The table covers the whole plan, and with `--year` its heading says so. The
module is read only with this option.

Exit codes: 0 done; 1 bad input (unreadable folder or species files, a `--species` folder without the
species file, stale species, a wrong
`--scale` or `--paper`, a legend that does not fit the paper: the message lists the papers that hold it;
a `--year` without such rows, a wrong `--cross-marks` or `--strip-width`, an area table that cannot be made)
or an output that cannot be written; 2 no plan to use (see plan_io), for example a failed plan without
`--draft`.
"""
from __future__ import annotations

from html import escape
import importlib
import math
from pathlib import Path
import sys
import textwrap

import numpy as np
import shapely

import common
import cross_marks
import plan_io
from plan_io import PlanError

PAPER = {"A4": (210, 297), "A3": (297, 420), "A2": (420, 594), "A1": (594, 841), "A0": (841, 1189)}   # ISO 216, mm
MARGIN = 10.0        # mm of white around the sheet; inference: most office printers print inside it
PANEL = 66.0         # mm, width of the column with the title block and the legend
PAD = 3.0            # mm, inside the column
OVERLAP_MM = 10.0    # neighbouring sheets share this much
BAR_MM = 50.0        # the scale bar is at most this long
KEY_MM = (15.0, 40.0)   # the key of sheets is at most 40 mm high and shrinks down to 15 mm beside a long legend
MAX_SHEETS = 1000    # more is a slip in --scale, not a drawing (own convention)
TICK_MM = 1.5        # a cross mark is drawn at least this long
AREA_PARTS = ("tree_strips", "alleys", "headlands", "unreached")   # the parts of area_table, in its order

# Symbols that differ in shape or filling, never in colour alone: (f filled | o open, path from the centre).
_CIRCLE, _SQUARE = "m-1 0a1 1 0 1 0 2 0a1 1 0 1 0-2 0z", "m-.9-.9h1.8v1.8h-1.8z"
_UP, _DOWN, _DIAMOND = "m0-1.1l1.1 1.9h-2.2z", "m0 1.1l1.1-1.9h-2.2z", "m0-1.25l1.1 1.25l-1.1 1.25l-1.1-1.25z"
_CROSS, _PLUS = "m-.9-.9l1.8 1.8m-1.8 0l1.8-1.8", "m-1.1 0h2.2m-1.1-1.1v2.2"
SYMBOLS = [("f", _CIRCLE), ("o", _SQUARE), ("f", _UP), ("o", _DIAMOND), ("o", _CROSS), ("f", _SQUARE),
           ("o", _CIRCLE), ("f", _DIAMOND), ("o", _UP), ("o", _PLUS), ("f", _DOWN), ("o", _DOWN)]
DOT = "m-.5 0a.5 .5 0 1 0 1 0a.5 .5 0 1 0-1 0z"

CSS = """html,body{margin:0}svg{display:block}svg+svg{break-before:page;page-break-before:always}
text{font:2.6px sans-serif;fill:#000}.t{font-size:3.4px;font-weight:bold}.b{font-weight:bold}
.frame{fill:none;stroke:#000;stroke-width:.35}
.boundary{fill:none;stroke:#000;stroke-width:.6;stroke-dasharray:4 1.2 .8 1.2}
.row{fill:none;stroke:#000;stroke-width:.3}
.pass{fill:none;stroke:#000;stroke-width:.2;stroke-dasharray:1.6 1}
.norip{fill:none;stroke:#999;stroke-width:1.8}
.start{fill:none;stroke:#000;stroke-width:.35}
.tree{stroke:#000;stroke-width:.25}.f{fill:#000}.o{fill:#fff}
.code{font-size:2.2px;text-anchor:middle;dominant-baseline:central;paint-order:stroke;stroke:#fff;stroke-width:.8;fill:#000}
.no{font-size:2.8px;font-weight:bold;text-anchor:middle;dominant-baseline:central;paint-order:stroke;stroke:#fff;stroke-width:.8}
.pn{font-size:2.2px;text-anchor:middle;dominant-baseline:central;paint-order:stroke;stroke:#fff;stroke-width:.8}
.draft{font-weight:bold;fill:#ccc;text-anchor:middle;dominant-baseline:central}
.north,.bar{fill:#000}
.key{fill:none;stroke:#000;stroke-width:.2}.here{fill:#bbb}.k{font-size:2px;text-anchor:middle;dominant-baseline:central}
.keymap .boundary{stroke-width:.3;stroke-dasharray:none}"""
# Only in a drawing with cross marks: a white edge keeps the tick visible on a filled tree symbol.
MARK_CSS = """
.halo{fill:none;stroke:#fff;stroke-width:.9}.mark{fill:none;stroke:#000;stroke-width:.3}"""


def standard_scales():
    """100, 200, 250, 500, 1000, 2000, 2500, 5000, 10000, … without end."""
    decade = 100
    while True:
        yield from (decade, 2 * decade, 5 * decade // 2, 5 * decade)
        decade *= 10


def windows(bounds, width_m, height_m, overlap_m):
    """The pieces of ground that the sheets show.

    Input: bounds (west, south, east, north) of what has to be shown, the ground size of the map
    field of one sheet, and the overlap of neighbouring sheets (m). Output: a list of
    (west, south, east, north), all of the same size, centred on the bounds; from the north-west
    corner eastwards, then the next line to the south.
    """
    def starts(low, high, size):
        count = 1 if high - low <= size else math.ceil((high - low - overlap_m) / (size - overlap_m))
        step = size - overlap_m
        first = (low + high) / 2 - (count * step + overlap_m) / 2
        return [first + i * step for i in range(count)]

    west, south, east, north = bounds
    return [(e, n, e + width_m, n + height_m)
            for n in reversed(starts(south, north, height_m)) for e in starts(west, east, width_m)]


def bar_length(scale):
    """The longest of 1, 2, 5 × 10^n metres that prints at most BAR_MM long."""
    limit = BAR_MM * scale / 1000.0
    power = 10.0 ** math.floor(math.log10(limit))
    return max(f * power for f in (1, 2, 5) if f * power <= limit)


def symbol(x, y, index, code=""):
    """One tree mark at (x, y) mm. index None: a plain dot; past the last symbol: the code as text."""
    if index is None:
        return f'<path class="tree plain f" d="M{x:.3f} {y:.3f}{DOT}"/>'
    if index < len(SYMBOLS):
        fill, shape = SYMBOLS[index]
        return f'<path class="tree s{index} {fill}" d="M{x:.3f} {y:.3f}{shape}"/>'
    return f'<text class="tree s{index} code" x="{x:.3f}" y="{y:.3f}">{escape(code)}</text>'


def line_parts(geometry):
    return [g for g in shapely.get_parts(geometry) if g.geom_type in ("LineString", "LinearRing") and not g.is_empty]


def path_data(points):
    return "M" + "L".join(f"{x:.3f} {y:.3f}" for x, y in points)


def plough_passes(plan):
    """The plough passes of the plan as [(number, line)]: numbered from 1 in the natural order of the
    pass ids, the number of export_guidance's PASS lines. Empty when the plan has none."""
    passes = plan.passes
    order = sorted(range(len(passes)), key=lambda i: common.natural_key(passes.id.iloc[i]))
    return [(number, passes.geometry.iloc[i]) for number, i in enumerate(order, 1)]


def draw_sheet(plan, marks, legend, size, paper, scale, number, all_windows, *, rows=None, note=None, ticks=(),
               tick_words="", table=()):
    """One sheet as an SVG text, or None when the title block and the legend do not fit beside the map.

    Input: plan (plan_io.Plan), marks ([(x, y, symbol index or None, code)] in the plan's
    projection), legend ([(symbol index or None, code, text)] of the trees, or the notes as
    (False, "", text)), size (sheet width, height in mm), paper (text for the title block),
    scale (the N of 1:N), number (of this sheet, from 1), all_windows (see `windows`).
    rows (set of row numbers: only these rows are drawn; None: all), note (a bold line for the title
    block, or None), ticks ([(x, y, east, north)]: the cross marks as the tree place and half of the mark
    in metres) with tick_words for the legend, table ([(css class, text)]: lines under the legend).
    The sheet draws every line that the plan rips, rows and plough passes: the do-not-rip stretches
    lie on those lines, so none is shown without its line. Only with `rows` a stretch can stand alone:
    every stretch stays, also on a row of another year.
    """
    width, height = size
    west, south, east, north = all_windows[number - 1]
    mm = 1000.0 / scale
    map_w, map_h = width - 2 * MARGIN - PANEL, height - 2 * MARGIN

    def to_sheet(coordinates):
        c = np.asarray(coordinates, dtype=float).reshape(-1, 2)
        return np.column_stack([MARGIN + (c[:, 0] - west) * mm, MARGIN + (north - c[:, 1]) * mm])

    def drawn(css, geometry):
        d = "".join(path_data(to_sheet(shapely.get_coordinates(g))) for g in line_parts(geometry))
        return f'<path class="{css}" d="{d}"/>' if d else ""

    view = shapely.box(west, south, east, north)
    ripping = plan.use == "subsoiling"      # no trees: the rows are the lines that the plough rips
    kind = "Ripping plan" if ripping else "Planting drawing"
    out = [f'<svg xmlns="http://www.w3.org/2000/svg" width="{width}mm" height="{height}mm" '
           f'viewBox="0 0 {width} {height}" role="img" aria-label="{kind}, sheet {number} of '
           f'{len(all_windows)}, north is up">']
    if plan.draft:
        cx, cy = MARGIN + map_w / 2, MARGIN + map_h / 2
        # An inline style: the stylesheet's rule for `text` beats a font-size attribute.
        out.append(f'<text class="draft" x="{cx:.1f}" y="{cy:.1f}" style="font-size:{min(map_w, map_h) / 4:.1f}px" '
                   f'transform="rotate(-30 {cx:.1f} {cy:.1f})">DRAFT</text>')
    out.append(drawn("boundary", shapely.intersection(plan.boundary.boundary, view)))
    out.extend(drawn("norip", shapely.intersection(g, view)) for g in plan.do_not_rip.geometry.values)

    def numbered(css, label_css, label, geometry):
        """One line of the plan, with its label just inside both ends of every piece on this sheet."""
        pieces = [to_sheet(shapely.get_coordinates(g)) for g in line_parts(shapely.intersection(geometry, view))]
        if pieces:
            out.append(f'<path class="{css}" d="{"".join(path_data(c) for c in pieces)}"/>')
        for c in pieces:
            for end, towards in ((c[0], c[1]), (c[-1], c[-2])):
                u = towards - end
                u = u / (math.hypot(*u) or 1.0)
                up = np.array([u[1], -u[0]]) if u[0] >= 0 else np.array([-u[1], u[0]])
                x, y = end + 2.2 * u + 1.8 * up
                numbers.append(f'<text class="{label_css}" x="{x:.3f}" y="{y:.3f}">{label}</text>')

    numbers = []
    passes = plough_passes(plan)
    for no, geometry in passes:      # under the rows: the light lines first
        numbered("pass", "pn", f"P{no}", geometry)
    for r in plan.rows.itertuples():
        if rows is not None and r.row_no not in rows:
            continue
        numbered("row", "no", r.row_no, r.geometry)
        start = shapely.get_point(r.geometry, 0)
        if view.covers(start):
            (x, y), = to_sheet([(start.x, start.y)])
            out.append(f'<circle class="start" cx="{x:.3f}" cy="{y:.3f}" r="1.8"/>')
    for e, n, index, code in marks:
        if west <= e <= east and south <= n <= north:
            (x, y), = to_sheet([(e, n)])
            out.append(symbol(x, y, index, code))
    d = ""
    if ticks:
        lines = []
        for e, n, de, dn in ticks:
            f = max(1.0, TICK_MM / (2.0 * math.hypot(de, dn) * mm))      # never shorter than TICK_MM on paper
            lines.append([(e - f * de, n - f * dn), (e + f * de, n + f * dn)])
        cut = shapely.intersection(shapely.linestrings(lines), view)      # like the rows: inside the map field
        d = "".join(path_data(to_sheet(shapely.get_coordinates(g))) for g in line_parts(cut))
    if d:
        out.append(f'<path class="halo" d="{d}"/><path class="mark" d="{d}"/>')
    out.extend(numbers)
    out.append(f'<rect class="frame" x="{MARGIN}" y="{MARGIN}" width="{map_w}" height="{map_h}"/>'
               f'<rect class="frame" x="{MARGIN + map_w}" y="{MARGIN}" width="{PANEL}" height="{map_h}"/>')

    # The column: title block, north arrow, scale, legend, key of sheets.
    px = MARGIN + map_w + PAD
    y = MARGIN + PAD

    def say(words, css="", x=px, chars=40, step=3.8):
        nonlocal y
        attribute = f' class="{css}"' if css else ""
        for part in textwrap.wrap(words, chars) or [""]:
            y += step
            out.append(f'<text{attribute} x="{x:.1f}" y="{y:.1f}">{escape(part)}</text>')

    def entry(sample, words):
        out.append(sample(px + 3.0, y + 2.9))
        say(words, x=px + 9.0, chars=34)

    def stroke(css):
        return lambda x, y: f'<line class="{css}" x1="{x - 3:.1f}" y1="{y:.1f}" x2="{x + 3:.1f}" y2="{y:.1f}"/>'

    say(plan.label, "t", chars=28, step=4.6)
    say(kind, "b")
    if plan.draft:
        say("DRAFT: the plan failed its checks. Not for marking out.", "b")
    if note:
        say(note, "b")
    say(f"Plan {plan.id}, drawing {plan.fingerprint}")
    say(f"Scale 1:{scale:g}", "t", step=5.2)
    say(f"Sheet {number} of {len(all_windows)}", "b")
    say(f"Paper {paper}. Coordinates: {plan.crs}.")

    y += 4.0
    out.append(f'<path class="north" d="M{px + 4:.1f} {y:.1f}l-3 10l3-2.5l3 2.5z"/>'
               f'<text class="b" x="{px + 9:.1f}" y="{y + 4:.1f}">N</text>'
               f'<text x="{px + 9:.1f}" y="{y + 8:.1f}">grid north is up</text>')
    y += 14.0
    ground = bar_length(scale)
    bar = ground * mm
    out.append(f'<rect class="bar" x="{px:.1f}" y="{y:.1f}" width="{bar:.3f}" height="1.2"/>'
               f'<path class="frame" d="M{px:.1f} {y - 1.5:.1f}v4.2M{px + bar:.3f} {y - 1.5:.1f}v4.2"/>')
    y += 3.2
    say(f"{ground:g} m = {bar:g} mm on paper", "b")
    say("Print at 100 % (actual size), not fit to page. Measure this bar with a ruler before you use the sheet.")

    y += 3.0
    say("Legend", "b")
    entry(stroke("boundary"), "Boundary of the land")
    entry(stroke("row"), "Ripped line, with its number at both ends" if ripping
          else "Tree row, with its row number at both ends")
    entry(lambda x, y: f'<circle class="start" cx="{x:.1f}" cy="{y:.1f}" r="1.8"/>',
          "Start of line" if ripping else "Start of row (tree 1)")
    if passes:
        entry(stroke("pass"), f"Plough pass between the {'lines' if ripping else 'rows'}: P and its number at "
                              "both ends")
    entry(stroke("norip"), "Do not rip: lift the plough here" if ripping else "Do not rip")
    for index, code, words in legend:
        if index is False:
            say(words, x=px + 9.0, chars=34)
        else:
            entry(lambda x, y: symbol(x, y, index, code), words)
    if tick_words:
        entry(lambda x, y: f'<line class="mark" x1="{x:.1f}" y1="{y - 1.5:.1f}" x2="{x:.1f}" y2="{y + 1.5:.1f}"/>',
              tick_words)
    if table:
        y += 3.0
        for css, words in table:
            say(words, css)

    several = len(all_windows) > 1
    if several:
        y += 3.0
        say("Key of sheets", "b")
        y += 2.0
    room = MARGIN + map_h - PAD - y
    if room < (KEY_MM[0] if several else 0.0):
        return None
    if several:
        w0, s0 = min(w[0] for w in all_windows), min(w[1] for w in all_windows)
        e1, n1 = max(w[2] for w in all_windows), max(w[3] for w in all_windows)
        f = min((PANEL - 2 * PAD) / (e1 - w0), min(room, KEY_MM[1]) / (n1 - s0))
        out.append('<g class="keymap">')
        for i, (a, b, c, d) in enumerate(all_windows, 1):
            out.append(f'<rect class="key{" here" if i == number else ""}" x="{px + (a - w0) * f:.2f}" '
                       f'y="{y + (n1 - d) * f:.2f}" width="{(c - a) * f:.2f}" height="{(d - b) * f:.2f}"/>'
                       f'<text class="k" x="{px + ((a + c) / 2 - w0) * f:.2f}" '
                       f'y="{y + (n1 - (b + d) / 2) * f:.2f}">{i}</text>')
        outline = "".join(path_data(np.column_stack([px + (c[:, 0] - w0) * f, y + (n1 - c[:, 1]) * f]))
                          for c in (shapely.get_coordinates(g) for g in line_parts(plan.boundary.boundary)))
        out.append(f'<path class="boundary" d="{outline}"/></g>')
    out.append("</svg>")
    return "".join(out)


def area_lines(plan, strip_m, year=None):
    """The area table as [(css class, text)], from the module `area_table` of this skill.

    Input: plan (plan_io.Plan), strip_m (width of a tree strip in metres), year (the --year of the drawing,
    or None): the areas are always those of the whole plan, and in the drawing of one year the heading says
    so. The module is read here and not before: a drawing without the table does not need it. Raises
    PlanError, also the module's own."""
    try:
        areas = importlib.import_module("area_table")
    except ImportError as error:
        raise PlanError(f"--strip-width needs area_table.py beside this script; it cannot be read ({error}).") from None
    found = areas.area_table(plan, strip_m)

    def area(m2):
        return f"{m2:.0f} m² ({m2 / 10000.0:.2f} ha)"

    return ([("b", f"Areas{' of the whole plan' if year else ''}, with tree strips {strip_m:g} m wide")]
            + [("", f"{areas.LABELS[part]}: {area(found['parts'][part])}") for part in AREA_PARTS]
            + [("b", f"Workable area: {area(found['workable_m2'])}")]
            + [("", f"Excluded – {plan_io.CONTROL.sub('?', reason)}: {area(m2)}") for reason, m2 in found["excluded"]]
            + [("", areas.NOTICE)])


def main(argv=None):
    ap = plan_io.parser("Draw a finished plan for printing at a true scale, with numbered rows and a legend.")
    ap.add_argument("--scale", metavar="N", help="the N of the scale 1:N (default: the largest standard scale "
                                                 "that fits one sheet); never changed, more sheets instead")
    ap.add_argument("--paper", default="A3", metavar="|".join(PAPER), help="paper size (default: A3)")
    ap.add_argument("--portrait", action="store_true", help="upright paper (default: landscape)")
    ap.add_argument("--species", metavar="DIR", help="folder of <name>-species.csv and <name>-planting-list.csv "
                                                     "(default: <folder>/result)")
    ap.add_argument("--year", metavar="Y", help="draw only the rows that the species file gives to this planting "
                                                "year, with the row numbers of the whole plan")
    ap.add_argument("--cross-marks", metavar="M", help="draw a tick of M metres across the row at every tree place")
    ap.add_argument("--strip-width", metavar="W", help="show the area table for tree strips of W metres "
                                                       "(no proof of eligibility for any grant)")
    a = ap.parse_args(argv)
    try:
        if a.paper.upper() not in PAPER:
            raise PlanError(f'No paper "{a.paper}". Use one of: {", ".join(PAPER)}.')
        given = None        # the N of --scale
        if a.scale is not None:
            try:
                given = float(a.scale)
            except ValueError:
                given = math.nan
            if not (math.isfinite(given) and given > 0):
                raise PlanError(f'--scale needs a number above 0, for example 500 for 1:500; got "{a.scale}".')

        year = None if a.year is None else cross_marks.year_of(a.year)
        mark_m = None if a.cross_marks is None else cross_marks.length_of(a.cross_marks)
        strip_m = None if a.strip_width is None else cross_marks.length_of(a.strip_width, "--strip-width", math.inf)

        plan = plan_io.load(a.folder, a.plan, a.draft)
        trees = plan.trees()
        if not len(trees) and (year or mark_m):
            raise PlanError("This plan has no trees, so it has no tree places for --cross-marks and no planting "
                            "years for --year.")
        species_folder = Path(a.species) if a.species else plan.folder / "result"
        species = (None if plan.use == "subsoiling"     # no trees; files of an earlier tree plan may still lie there
                   else cross_marks.read_species(species_folder, plan.name, trees, year))
        if species is None and a.species and plan.use != "subsoiling":
            raise PlanError(f"--species {a.species} is no folder with {plan.name}-species.csv, the species file of "
                            "this plan. Give the folder that assign_species wrote, or leave --species out to "
                            "draw plain dots.")
        numbers = None      # the row numbers of --year
        all_codes = species[0] if species else []      # before --year: a species keeps its symbol in every year
        if year:
            file = species_folder / f"{plan.name}-species.csv"
            if species is None:
                raise PlanError(f"--year needs {file}, the species file of this plan with its column year. "
                                "Assign the species with years first.")
            numbers = cross_marks.rows_of_year(species[2], trees, year, file)
            kept = trees.row_no.isin(sorted(numbers)).to_numpy()
            species = ([code for code, keep in zip(species[0], kept) if keep], species[1])
            trees = trees[kept]
        # A position that the species file leaves empty gets no tick: nobody digs there.
        planted = np.array([bool(code) for code in species[0]] if species else [True] * len(trees), dtype=bool)
        crosses = cross_marks.marks(plan, mark_m, trees[planted]) if mark_m else []
        table = area_lines(plan, strip_m, year) if strip_m else []
        xy = list(zip(trees.x.tolist(), trees.y.tolist()))
        if species is None:
            marks = [(x, y, None, "") for x, y in xy]
            legend = [(None, "", f"Tree position: {len(marks)}"),
                      (False, "", "Species are not assigned: every tree is a plain dot.")] if marks else []
        else:
            codes, names = species[:2]
            index = {code: i for i, code in enumerate(sorted(set(all_codes) - {""}))}
            marks = [(x, y, index[code], code) for (x, y), code in zip(xy, codes) if code]
            legend = [(i, code, f"{code} – {names[code]}: {codes.count(code)}" if names.get(code)
                       else f"{code}: {codes.count(code)}") for code, i in index.items() if code in codes]
            empty = codes.count("")
            if empty:
                legend.append((False, "", f"{empty} position{'' if empty == 1 else 's'} left empty (not drawn)"))

        # The sheets are laid out around everything that is drawn: the land, the rows and the plough passes.
        pass_count = len(plan.passes)
        corners = np.array([plan.boundary.bounds, plan.rows.total_bounds]
                           + ([plan.passes.total_bounds] if pass_count else []), dtype=float)
        bounds = (*np.nanmin(corners[:, :2], axis=0), *np.nanmax(corners[:, 2:], axis=0))

        def arrange(name, portrait):
            """(sheet size, paper as text, N of the scale, windows) of the drawing on one paper."""
            short, long = PAPER[name]
            size = (short, long) if portrait else (long, short)
            map_w, map_h = size[0] - 2 * MARGIN - PANEL, size[1] - 2 * MARGIN
            n = given
            if n is None:
                n = float(next(s for s in standard_scales()
                               if bounds[2] - bounds[0] <= map_w * s / 1000.0
                               and bounds[3] - bounds[1] <= map_h * s / 1000.0))
            sheet_count = (max(1.0, (bounds[2] - bounds[0]) * 1000.0 / n / map_w)
                           * max(1.0, (bounds[3] - bounds[1]) * 1000.0 / n / map_h))
            if sheet_count > MAX_SHEETS:
                raise PlanError(f"The scale 1:{n:g} needs more than {MAX_SHEETS} sheets. --scale is the N of 1:N, "
                                "for example 500 for 1:500.")
            found = windows(bounds, map_w * n / 1000.0, map_h * n / 1000.0, OVERLAP_MM * n / 1000.0)
            return size, f"{name} {'portrait' if portrait else 'landscape'}", n, found

        def fits(name, portrait):
            try:
                size, paper, n, found = arrange(name, portrait)
            except PlanError:       # this paper would need too many sheets
                return False
            return draw_sheet(plan, marks, legend, size, paper, n, 1, found, **more) is not None

        listed = sorted(numbers or ())
        more = {} if not (year or crosses or table) else {
            "rows": numbers, "table": table,
            "note": year and f"Planting year {year}: {len(listed)} of the {len(plan.rows)} rows of the plan",
            "ticks": [(*(m["xy"][0] + m["xy"][1]) / 2.0, *(m["xy"][1] - m["xy"][0]) / 2.0) for m in crosses],
            "tick_words": crosses and f"Cross mark at every {'tree' if species else 'tree place'}: {mark_m:g} m across the row"}
        size, paper, scale, all_windows = arrange(a.paper.upper(), a.portrait)
        if crosses and mark_m * 1000.0 / scale < TICK_MM:
            more["tick_words"] += f", drawn {TICK_MM:g} mm long (longer than to scale)"
        sheets = [draw_sheet(plan, marks, legend, size, paper, scale, i, all_windows, **more)
                  for i in range(1, len(all_windows) + 1)]
        if None in sheets:
            holds = [f"--paper {name}{' --portrait' if up else ''}"
                     for name in PAPER for up in (False, True) if fits(name, up)]
            raise PlanError(f"The legend does not fit beside the map on {paper}. "
                            + (f"It fits with: {', '.join(holds)}." if holds
                               else "No paper size holds it: assign fewer species"
                               + (", or leave --strip-width out." if table else ".")))
        kind = "ripping plan" if plan.use == "subsoiling" else "planting drawing"
        title = escape(f"{plan.label} – {kind} 1:{scale:g}" + (f", planting year {year}" if year else ""))
        target = plan.out_folder(a.out) / f"{plan.name}-planting{f'-{year}' if year else ''}.html"
        plan_io.write_files(target.parent, {
            target.name: f'<!doctype html>\n<html lang="en"><head><meta charset="utf-8"><title>{title}</title>\n'
                         f"<style>@page{{size:{size[0]}mm {size[1]}mm;margin:0}}\n{CSS}"
                         f"{MARK_CSS if crosses else ''}</style></head>\n<body>\n"
                         + "\n".join(sheets) + "\n</body></html>\n"})
    except PlanError as error:
        return plan_io.fail(error)
    print(f"{plan.label}: scale 1:{scale:g} on {paper}, {len(sheets)} sheet{'' if len(sheets) == 1 else 's'}.")
    if year:
        print(f"Planting year {year}: only rows {', '.join(map(str, listed))} of the plan's {len(plan.rows)} rows, "
              "with the row numbers of the whole plan.")
    if pass_count:
        print(f"{pass_count} plough pass{'' if pass_count == 1 else 'es'} between the rows: broken lines, "
              f"P1{f' to P{pass_count}' if pass_count > 1 else ''} (the PASS numbers of export_guidance).")
    if species is None and len(trees):
        print("Species are not assigned: the trees are plain dots.")
    if crosses:
        flagged = [m for m in crosses if m["flags"]]
        print(f"{len(crosses)} cross marks of {mark_m:g} m, one at every {'tree' if species else 'tree place'}"
              + (f"; {len(flagged)} of them touch another row or leave the land:" if flagged else "."))
        for m in flagged:
            print(f"  Row {m['row_no']}, tree {m['tree']}: {', '.join(m['flags'])}")
    for _, words in table:
        print(words)
    print(f"Print at 100 % (actual size, not fit to page) and measure the scale bar with a ruler. Drawing: {target}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
