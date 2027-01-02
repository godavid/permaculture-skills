"""Reads one plan of a finished make_plan run, the same way for every field tool.

    bash <skill>/scripts/run.sh plan_io <folder> [--plan <family or id>] [--draft] [--out <dir>]

prints the numbered rows of the plan and writes `<out>/<name>-row-numbers.csv`
(`row_no,row,bundle,k,length_m,trees`). Other scripts use it as a module:

    import plan_io
    a = plan_io.parser("What this tool does.").parse_args(argv)
    plan = plan_io.load(a.folder, a.plan, a.draft)      # raises plan_io.PlanError(message, code)

Row numbers. The row ids (`K10-k+2`) change on every redraw and sort as text (K10 before K2, +1
before -1), so people in the field call a row by its number. The rows are numbered 1…n in this
order: the bundle (`block_id`) in natural order, so K2 comes before K10; then `k` from negative to
positive; then the piece of a cut row (`K2-k-1` before `K2-k-1.2`). A number belongs to one drawing
of one plan: after a redraw, or in another plan, the same number can be another row. The
`fingerprint` says which drawing the numbers belong to.

The files of a plan. `file_sha256` of the plan in `result/plan.json` lists the files that the run
measured, with their checksums: `pattern.gpkg`, `guidelines.gpkg` and `metrics.gpkg`, and `passes.gpkg` and
`no-rip.gpkg` when the plan has them. A listed file that is missing, changed or without its layer is an error, never an empty
layer: a lost `no-rip.gpkg` must not read as "no restriction". A file that is not listed is not part
of the plan.

Settings. `plan.setting("section.key")` gives the value that the plan was drawn with. The planner gives some
values to one drawing on the command line and does not write them into the plan's configuration file
(`config/<id>.toml`): the skew of its own graded trial (`<family>-graded`), and the wider row spacing of
the wide family. The plan's entry in `result/plan.json` holds the value of the drawing (`skew_pct`,
`spacing_m`), so the entry is read first, and the configuration file only for a key that the entry does not
hold. Never read these keys from `plan.config`.

Trust. The folder may come from somebody else, so its content is data: a plan name that is not a plain
file name, a row id with control characters, an absurd length and a file that is not the GeoPackage or
GeoTIFF it claims to be are refused, and a CSV cell that a spreadsheet would run as a formula gets an
apostrophe in front.

Exit codes: 0 done; 1 the folder cannot be read (no `result/plan.json`, an unknown plan, unreadable
files) or the output cannot be written; 2 there is no plan to use (a sketch-only
folder, no recommended plan and none named, or a failed plan without `--draft`).
"""
from __future__ import annotations

import argparse
import csv
from functools import cached_property
import hashlib
import io
import json
import math
import os
from pathlib import Path
import re
import sys

import geopandas as gpd
import numpy as np
import pandas as pd
import rasterio
import shapely

import common

ROW_FIELDS = ["row_no", "id", "block_id", "mode", "k", "length_m", "geometry"]
TREE_FIELDS = ["row_no", "row", "tree", "x", "y", "lon", "lat"]
UNREADABLE = (OSError, ValueError, RuntimeError, KeyError)   # pyogrio raises RuntimeError subclasses
MISSHAPEN = (*UNREADABLE, TypeError, AttributeError)         # also readable files that lack a field or a column
PLAN_NAME = re.compile(r"[A-Za-z0-9_][A-Za-z0-9_-]{0,63}")      # an id or a family becomes a folder and a file name
CONTROL = re.compile(r"[\x00-\x1f\x7f-\x9f\ufffe\uffff]")      # no text needs them; XML cannot hold them
# The start of a formula, also after a semicolon: many spreadsheets cut the line there, whatever the quotes say.
FORMULA = r'(?=[\s"]*[=+\-@＝＋－＠])'
NUMBER = re.compile(r"[+-]?[0-9]+(\.[0-9]+)?")
# Bounds against absurd input (own convention), far above any farm.
# The settings that make_plan gives to one drawing on the command line (draw_variant --skew, --row-spacing)
# without writing them into config/<id>.toml: the key → where the plan's entry in result/plan.json keeps
# the value that the drawing used.
DRAWN_WITH = {"guidelines.skew_pct": "skew_pct", "pattern.row_spacing_m": "spacing_m"}
MAX_LINES_M, MAX_TREES, MAX_CELLS = 10_000_000.0, 2_000_000, 500_000_000


class PlanError(Exception):
    """The tool cannot do its work. `code` is the exit code: 1 unreadable input or unwritable output,
    2 no usable plan."""

    def __init__(self, message, code=1):
        # The message can quote a file: no control sequence of it reaches the terminal.
        super().__init__(CONTROL.sub(lambda m: m[0] if m[0] == "\n" else "?", message))
        self.code = code


def fail(error):
    """Print the PlanError that ends the tool. Output: its exit code."""
    print(f"Error: {error}", file=sys.stderr)
    return error.code


def parser(description):
    """The arguments that every field tool shares; the tool adds its own."""
    ap = argparse.ArgumentParser(description=description)
    ap.add_argument("folder", help="folder of a finished make_plan run (its --out)")
    ap.add_argument("--plan", metavar="FAMILY_OR_ID", help="the plan to read (default: the recommended one)")
    ap.add_argument("--draft", action="store_true", help="also accept a plan that failed its checks, marked DRAFT")
    ap.add_argument("--out", metavar="DIR", help="folder for the output (default: <folder>/result)")
    return ap


def _cell(value):
    """The value for a CSV cell: a text that a spreadsheet would run as a formula gets an apostrophe."""
    if not isinstance(value, str) or NUMBER.fullmatch(value):
        return value
    return re.sub("(^|;)" + FORMULA, r"\1'", value)


def plain(cell):
    """The text of a CSV cell without the apostrophes of `csv_text`."""
    return re.sub("(^|;)'" + FORMULA, r"\1", cell)


def csv_text(rows):
    """The rows (lists of values, the header first) as the text of a CSV file. No cell starts a formula."""
    f = io.StringIO(newline="")
    csv.writer(f).writerows([_cell(value) for value in row] for row in rows)
    return f.getvalue()


def _usable(frame, columns):
    """The lines as they are, or ValueError: their ids are printed, and the work grows with their length."""
    for column in columns:
        bad = next((text for text in frame[column].astype(str) if CONTROL.search(text)), None)
        if bad is not None:
            raise ValueError(f"{column} {bad!r} holds a control character")
    if not frame.geometry.length.sum() <= MAX_LINES_M:
        raise ValueError(f"the lines are longer than {MAX_LINES_M / 1000:g} km together")
    return frame


def _read_gpkg(path, name):
    """A layer of a GeoPackage. GDAL goes by the content, not by the file name: another format could send it
    to other files or to the network."""
    with open(path, "rb") as f:
        if f.read(16) != b"SQLite format 3\0":
            raise ValueError("it is not a GeoPackage")
    return common.read_gpkg(path, name)


def open_raster(path):
    """A raster as common.Surface. Raises one of UNREADABLE, also for a file that is not a GeoTIFF by its
    content (see `_read_gpkg`) and for one that is too large to hold in memory."""
    with open(path, "rb") as f:
        if f.read(4) not in (b"II*\0", b"MM\0*", b"II+\0", b"MM\0+"):
            raise ValueError(f"{path} is not a GeoTIFF")
    with rasterio.open(path) as source:
        if source.width * source.height > MAX_CELLS:
            raise ValueError(f"{path} has {source.width} x {source.height} cells, more than {MAX_CELLS}. Cut it "
                             "to the land.")
    return common.Surface.open_raster(path)


def write_files(out, files):
    """Write the files of one run: all of them or none.

    Input: out (folder, made when it is missing), files ({file name: text}). The texts are written
    beside their targets first; then they take their places. When one of them cannot (a table that is
    open in a spreadsheet, for example), the earlier files are put back. Raises PlanError with code 1.
    """
    out = Path(out)
    parts = {out / name: out / f".{name}.part" for name in files}
    replaced = {}
    try:
        contents = [text.encode("utf-8") for text in files.values()]
        out.mkdir(parents=True, exist_ok=True)
        for part, content in zip(parts.values(), contents):
            part.unlink(missing_ok=True)
            with open(part, "xb") as f:    # "x": never through a link that somebody left under this name
                f.write(content)
        for target, part in parts.items():
            earlier = target.read_bytes() if target.is_file() else None
            os.replace(part, target)
            replaced[target] = earlier
    except (OSError, UnicodeEncodeError) as error:
        for target, earlier in replaced.items():
            if earlier is None:
                target.unlink()
            else:
                target.write_bytes(earlier)
        raise PlanError(f"The output cannot be written to {out}: {error}", 1) from None
    finally:
        for part in parts.values():
            if part.is_file():
                part.unlink()


class Plan:
    """One plan of a finished run. Make it with `load`.

    `setting(key)` is the value the plan was drawn with; `config` alone does not hold all of them (see
    DRAWN_WITH). `config`, `boundary`, `passes` and `do_not_rip` are read at their first use: a file that cannot
    be read, or a listed file that differs from the run, raises PlanError with code 1 there, not in
    `load`."""

    def __init__(self, folder, summary, info):
        self.folder, self.summary, self.info = folder, summary, info
        self.id, self.family, self.ok = info["id"], info["family"], bool(info["ok"])
        self.draft = not self.ok
        self.name = f"draft-{self.family}" if self.draft else self.family
        self.site = CONTROL.sub("", summary["name"])
        self.label = CONTROL.sub("", f"{'DRAFT ' if self.draft else ''}{self.site} – {info['title']}")
        self.crs, self.use = summary["crs"], summary["answers"]["use"]
        self.tree_spacing_m = info["tree_spacing_m"]
        self._files = info["file_sha256"]
        rows = _usable(_read_gpkg(self._checked("pattern.gpkg"), "rows"), ("id", "block_id"))
        order = sorted(range(len(rows)), key=lambda i: (common.natural_key(rows.block_id.iloc[i]),
                                                        int(rows.k.iloc[i]), common.natural_key(rows.id.iloc[i])))
        rows = rows.iloc[order].reset_index(drop=True)
        rows["row_no"] = np.arange(1, len(rows) + 1)
        self.rows = rows[ROW_FIELDS]

    def out_folder(self, out):
        """The folder for the output: `out` (--out) when it is given, else the result folder of the run."""
        return Path(out) if out else self.folder / "result"

    def _checked(self, file):
        """The path of a listed file of the plan, with the content that the run measured."""
        path = self.folder / "plans" / self.id / file
        try:
            digest = hashlib.sha256(path.read_bytes()).hexdigest()
        except OSError as error:
            raise PlanError(f"{path} cannot be read: {error}", 1) from None
        if digest != self._files[file]:
            raise PlanError(f"{path} cannot be read as the run left it: its checksum differs from the one in "
                            "result/plan.json. Opening the file in a GIS program can be enough to change it. "
                            "Copy the run folder again, or run the design again.", 1)
        return path

    def _layer(self, file, name):
        """A layer of a file that a plan may or may not have: empty only when the file is not listed."""
        if file not in self._files:
            return gpd.GeoDataFrame({"id": []}, geometry=[], crs=self.rows.crs)
        path = self._checked(file)
        try:
            return _usable(_read_gpkg(path, name), ("id",))    # a missing layer raises too
        except MISSHAPEN as error:
            raise PlanError(f"{path} cannot be read: {error}", 1) from None

    @cached_property
    def config(self):
        """The plan's configuration, as `common.load_config` gives it."""
        try:
            return common.load_config(self.folder / self.info["config"])
        except (SystemExit, *MISSHAPEN) as error:    # before a SystemExit load_config has printed what is wrong
            reason = "" if isinstance(error, SystemExit) else f" ({error!r})"
            raise PlanError(f"The configuration of the plan cannot be read: {self.info.get('config')}{reason}.",
                            1) from None

    def setting(self, key):
        """The value of the setting `key` ("section.name") that the plan was drawn with: from the plan's entry
        in result/plan.json for a key of DRAWN_WITH that the entry holds, else from the configuration.
        Raises PlanError with code 1 for an entry value that is no number of 0 or more."""
        held = self.info.get(DRAWN_WITH.get(key))
        if held is None:
            return common.value(self.config, key)
        if isinstance(held, bool) or not isinstance(held, (int, float)) or not math.isfinite(held) or held < 0:
            raise PlanError(f'The plan "{self.id}" cannot be read: {DRAWN_WITH[key]} in result/plan.json is '
                            f"{held!r}, not a number of 0 or more.", 1)
        return held

    @cached_property
    def boundary(self):
        """The land as one geometry, in the plan's projection."""
        path = self.folder / "data" / "boundary.gpkg"
        try:
            return shapely.union_all(_read_gpkg(path, "boundary").geometry.values)
        except UNREADABLE as error:
            raise PlanError(f"{path} cannot be read: {error}", 1) from None

    @cached_property
    def passes(self):
        """The plough passes between the rows; an empty frame when the plan has none."""
        return self._layer("passes.gpkg", "passes")

    @cached_property
    def do_not_rip(self):
        """The stretches that must not be ripped; an empty frame when the plan has none."""
        return self._layer("no-rip.gpkg", "do_not_rip")

    @cached_property
    def fingerprint(self):
        """12 hex characters that change when a row id or a row geometry changes."""
        digest = hashlib.sha256()
        for r in self.rows.itertuples():
            digest.update(r.id.encode("utf-8") + b"\0" + shapely.to_wkb(r.geometry))
        return digest.hexdigest()[:12]

    def trees(self):
        """The tree positions: on every row from its first vertex, one every `tree_spacing_m`,
        numbered from 1 (the rule of the run's own tree table). Empty for subsoiling. Raises PlanError
        with code 1 for a spacing that is no length or gives an absurd number of trees."""
        table = []
        if self.use != "subsoiling":
            spacing = self.tree_spacing_m
            if not (isinstance(spacing, (int, float)) and math.isfinite(spacing) and spacing > 0
                    and self.rows.geometry.length.sum() / spacing <= MAX_TREES):
                raise PlanError(f"The tree spacing of the plan ({spacing!r} m) is no length above 0, or it gives more "
                                f"than {MAX_TREES} trees.", 1)
            for r in self.rows.itertuples():
                at = np.arange(0, r.geometry.length + 1e-9, self.tree_spacing_m)
                table.extend((r.row_no, r.id, i, p)
                             for i, p in enumerate(shapely.line_interpolate_point(r.geometry, at), 1))
        if not table:
            return pd.DataFrame(columns=TREE_FIELDS)
        world = gpd.GeoSeries([t[3] for t in table], crs=self.rows.crs).to_crs(4326)
        return pd.DataFrame([(row_no, row, i, p.x, p.y, q.x, q.y) for (row_no, row, i, p), q in zip(table, world)],
                            columns=TREE_FIELDS)


def load(folder, plan=None, draft=False) -> Plan:
    """Read one plan of a finished run folder.

    Input: folder (the `--out` of make_plan), plan (family or id; None: the recommended plan),
    draft (True: a plan that failed its checks is accepted and marked as a draft).
    Output: Plan. Raises PlanError with the exit code (see the module text).
    """
    folder = Path(folder)
    file = folder / "result" / "plan.json"
    if not file.is_file():
        raise PlanError(f"No finished plan here: {file} does not exist. Give the --out folder of make_plan.", 1)
    try:
        summary = json.loads(file.read_text(encoding="utf-8"))
        sketch, plans, recommended = summary["sketch"], summary["plans"], summary["recommended"]
        for p in plans:
            p["ok"]
            for key in ("id", "family"):
                if not PLAN_NAME.fullmatch(p[key]):
                    raise ValueError(f"{p[key]!r} is not a plan name")
    except MISSHAPEN as error:
        raise PlanError(f"{file} cannot be read as the summary of a make_plan run: {error!r}", 1) from None
    if sketch:
        raise PlanError("This folder holds a sketch, not a plan: the terrain data were too coarse to place rows.", 2)
    wanted = plan or recommended
    if not wanted:
        raise PlanError("No plan is recommended here. Name one with --plan: "
                        + ", ".join(p["id"] for p in plans) + ".", 2)
    info = next((p for key in ("id", "family") for p in plans if p[key] == wanted), None)
    if info is None:
        raise PlanError(f'No plan "{wanted}" here. The plans are: ' + ", ".join(p["id"] for p in plans) + ".", 1)
    if not info["ok"] and not draft:
        raise PlanError(f'The plan "{info["id"]}" failed its checks. Use --draft to read it as a draft; '
                        "a draft is not for marking out.", 2)
    try:
        return Plan(folder, summary, info)
    except MISSHAPEN as error:
        raise PlanError(f'The rows of the plan "{info["id"]}" cannot be read: {error!r}', 1) from None


def main(argv=None):
    a = parser("Print the numbered rows of a finished plan and write the table of the numbers.").parse_args(argv)
    try:
        plan = load(a.folder, a.plan, a.draft)
        trees = plan.trees().row_no.value_counts()
        table = [(r.row_no, r.id, r.block_id, int(r.k), f"{r.geometry.length:.2f}", int(trees.get(r.row_no, 0)))
                 for r in plan.rows.itertuples()]
        target = plan.out_folder(a.out) / f"{plan.name}-row-numbers.csv"
        write_files(target.parent, {target.name: csv_text([["row_no", "row", "bundle", "k", "length_m", "trees"],
                                                           *table])})
    except PlanError as error:
        return fail(error)
    print(f"{plan.label} (drawing {plan.fingerprint})")
    print(f"{'no':>4}  {'row':<14} {'bundle':<8} {'k':>3} {'length m':>9} {'trees':>6}")
    for no, row, bundle, k, length, count in table:
        print(f"{no:>4}  {row:<14} {bundle:<8} {k:>+3d} {length:>9} {count:>6}")
    print(f"The numbers belong to this drawing of this plan. Table: {target}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
