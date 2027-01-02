# Guidance export for a tractor

`export_guidance` writes the tree rows and the plough passes of a finished plan as guidance lines: ISOXML task
data for an auto-steer display, and a WGS84 Shapefile for farm office software.

**Not tested on a real display.** No tractor display and no closed office software has loaded these files. They
follow the published ISOXML schema and what open-source readers and writers do. The ISO 11783-10 text itself is
paid and was not read. Try two rows first, and check one line on the ground before you plant or rip.

```bash
bash <skill>/scripts/run.sh export_guidance <folder> [--plan <family or id>] [--draft] [--out <dir>] \
    [--isoxml-version 4|3] [--cut-rows] [--year Y] [--species <dir>] [--cross-marks M]
```

`<folder>` is the `--out` folder of `make_plan`. Exit codes: 0 written, 1 the input cannot be read or the
output cannot be written, 2 refused.

Each statement below carries a label: **[schema]**, **[code]**, **[vendor]** and **[third party]** were read in
the named source; **[checked]** was run offline during the design; **[choice]** is our decision or inference, and
no source demands it; **not verified** means that no source could be opened for it.

## What is written

Into `<out>/<name>-guidance/` (`<out>` is `<folder>/result` unless given; `<name>` is the plan family, with
`draft-` in front for a draft):

| File | Content |
|---|---|
| `rows/TASKDATA/TASKDATA.XML` | The tree rows (in a subsoiling plan: the ripped rows) as ISOXML task data |
| `passes/TASKDATA/TASKDATA.XML` | The plough passes, when the plan has any |
| `shapefile/rows.*`, `passes.*` | The same lines: single 2D lines in EPSG:4326, fields `Name`, `id` (0 straight, 1 curve), `source` (id in the plan) |
| `shapefile/boundary.*` | The outline of the land |
| `shapefile/do_not_rip.*` | The do-not-rip stretches of the plan, when it has any |
| `shapefile/marks.*` | Only with `--cross-marks M`: a line of M metres across the row at every tree place, fields `Name` (`ROW003T012` is tree 12 of row 3), `row_no`, `tree` |
| `README.txt` | What the operator has to know, with the rows that touch a do-not-rip stretch |
| `guidance.json` | Line counts, the largest point count, the file sizes, the datum transformation, dropped lines, the row or pass id behind each line name, `"tested_on_display": false` |

A second run replaces the whole folder of the same name, so no line of an earlier drawing stays in it; when the
new export cannot be written, the earlier folder stays as it was. The new export is built in
`.<name>-guidance.part` and then takes the place of the old one; a run that is stopped during that step can leave the
earlier export in `.<name>-guidance.old`, which is removed only after a newer one is in place. A draft
goes to `draft-<name>-guidance`: when `<name>-guidance` of an earlier, passed drawing is still there, the export
prints a warning and leaves that folder as it is.

Names [choice]: `ROW001` from the row number of `plan_io`; `PASS001`… in the natural order of the pass ids. A
letter at the end (`PASS012A`, `PASS012B`) marks the pieces of a cut line. Names are unique, at most 32
characters, and start with three letters: Deere renames a second line of the same name on import
[vendor, [Deere import help](https://displaysimulator.deere.com/onscreen_help/4640/current/en/file_manager/file_manager_import_data.htm)],
and Trimble Ag Software wants at least three leading letters in the name of a landmark line
[vendor distributor, [Shapefile import manual](https://annex.nikon-trimble.co.jp/agri/tas/pdf/manual/99_Other/00_Shapefile_import.pdf)].
The numbers belong to one drawing of one plan; `guidance.json` holds the drawing's fingerprint.

One planting year. `--year 2027` exports only the rows that `<name>-species.csv` gives to that year (`years` in the
[species file](site-file.md#species-are-a-file-of-their-own)), into `<name>-guidance-2027/`. The rows keep the names of
the whole plan. The plough passes all stay.

Cross marks. `--cross-marks 2` writes short lines at the tree places for a crew that marks or digs. They are in
`shapefile/marks.*` only: how displays treat hundreds of short ISOXML lines is not known, so they are left out there.
A position that
the species file leaves empty gets no mark. Without a species file every tree place gets one: assign the species first
if some places stay empty. Nobody has tried the marks on a real display yet. A mark that touches another row or leaves the land is written like
the others and listed in `README.txt` and `guidance.json`.

## Safety rules

- **Failed plan.** A plan that failed its checks is refused (exit 2, nothing written). With `--draft` it is
  written into a `draft-…` folder, every line name starts with `DRAFT`, and the README says DRAFT.
- **Plough passes stop at do-not-rip stretches.** Everything within 0.5 m of a `do_not_rip` line is cut out of
  every pass; each remaining piece is its own line. A piece shorter than 1 m is left out, printed and recorded
  (`short_pieces`): it only clutters the line list of the display. A pass of which nothing is left is dropped,
  printed and recorded; the numbers of the other passes do not move. [choice: the 0.5 m and the 1 m]
- **Rows stay whole, but not silently.** Rows are planting lines, passes are rip lines [choice of this plan
  design]. The length of each row that lies in a stretch or within 0.55 m of one is printed and recorded
  (`flagged_rows`; 0.55 m is the 0.5 m above plus a small margin of the cut), and the stretches are exported, so that nobody rips along such a row without seeing it. `--cut-rows` cuts the rows like the passes.
- **Rows of a subsoiling plan are always cut.** There the rows themselves are ripped, so they stop at do-not-rip
  stretches like the passes, with or without `--cut-rows`.
- **Rows and passes are two task data sets**, so the operator does not pick from one mixed list [choice].

## How to load it

1. Copy the `TASKDATA` folder of one set, unzipped, to the top level of a USB stick. Folder and file name are in
   upper case ([code, isoxml-js](https://github.com/dev4Agriculture/isoxml-js)). The place on the stick is
   documented for FendtONE by a third party
   ([load on FendtONE](https://dev-site-7wd.pages.dev/kb/export-path-plans/load-export-fendtone/)); for other
   displays it is not verified.
2. Select every line by its name and drive on the line itself (track 0). Never follow a copy that the display
   made.
3. Before planting, drive to one surveyed point of the boundary and compare.
4. If the display does not read ISOXML 4, export again with `--isoxml-version 3`.

Before buying or renting a display, ask the dealer: "Does it import ISOXML 4 guidance curves from USB?" and "Can
it follow one imported curve without creating parallel tracks?"

## ISOXML version 4 (default)

Sources: the schema files `ISO11783_TaskFile_V4-3.xsd` and `ISO11783_Common_V4-3.xsd` from the
[ISOBUS download list](https://www.isobus.net/isobus/file/supportingDocuments); the export and import code of
[AgOpenGPS](https://github.com/AgOpenGPS-Official/AgOpenGPS) (folder `SourceCode/GPS/Protocols/ISOBUS/`); the
[ADAPT ISOv4Plugin](https://github.com/ADAPT/ISOv4Plugin); the
[AgGateway ADAPT guidance page](https://aggateway.atlassian.net/wiki/spaces/ADM/pages/59703902), a 2020
discussion draft.

**One guidance group (`GGP`) with exactly one pattern (`GPN`) per drawn line** [choice, built on the facts
below]:

- The coordinates of every line are in the file; nothing is rebuilt by offsetting a master curve. An offset copy
  is not the same shape: "Passes are not identical copies of the original pass"
  [vendor, [Deere AB curve help](https://displaysimulator.deere.com/onscreen_help/S7combine/current/en/autotrac_guidance/guidance_select_guidance_method_ab_curve_track.htm)].
- AgOpenGPS writes one group with one pattern per track, and reads only the first pattern of a group [code].
  Several rows in one group would lose all rows but the first there.
- ADAPT reads only the first line string of a pattern [code], so a cut line becomes several patterns.

What the file holds:

| Item | Value | Basis |
|---|---|---|
| Root | `VersionMajor="4"`, `VersionMinor="3"`, `DataTransferOrigin="1"` (office software), our tool name and version | [schema]; minor 3 because we validate against 4.3 [choice]; AgOpenGPS writes 2 [code] |
| `CTR`, `FRM`, `PFD` | One customer, one farm, one field, named after the site; the field refers to both | Optional in the schema; written anyway [choice] |
| `PFD@D` | Area of the land in m², measured in the plan's projection | [schema] gives no unit; m² is what the QGIS plugin named below writes |
| `PLN A="1"` with `LSG A="1"` (outer ring), `LSG A="2"` (hole), `PNT A="2"` | The boundary; one `PLN` per separate part; the first point is repeated at the end | [schema]; the repeated point is a [choice], the ring rule of the standard is not verified |
| `GPN@C` | `3` curve; `1` (A-B line) for a line of exactly two points | [schema]; AgOpenGPS discards a curve of two points [code] |
| `GPN@E="4"` | No propagation: the display should make no parallel copies | [schema]; absent means copies on both sides [third party, AgGateway] |
| `GPN@F="4"` | No extension: the display should not lengthen the line | [schema]; absent means extension at both ends [third party, AgGateway] |
| `GPN@I="16"` | The line was made on a desktop | [schema]; AgOpenGPS writes the same [code] |
| `GPN@M` | `EPSG:<code>` of the plan | [schema] allows a text; the expected form is not verified |
| `LSG A="5"` | Guidance pattern line | [schema]; the open importers look for exactly this [code] |
| `PNT@A` | `6` first point (A), `7` last point (B), `9` between | [schema], same use in AgOpenGPS and ADAPT [code] |
| `PNT@C`, `PNT@D` | `C` is the latitude, `D` the longitude, WGS84, 9 decimals | [schema]: at most 9 decimals; a tenth fails validation [checked] |

Ids are the tag plus a number (`GGP12`); a name never goes into an id [schema: ids are at most 14 characters].

Geometry [choice]: vertices that move a line by less than 0.02 m are left out; a line of two vertices stays a
straight A-B line; on a curve, vertices are added on the drawn line so that no two are more than 3 m apart. No
source gives a limit for the point spacing, the number of points, the number of lines or the file size; the
schema sets none. The export prints and records the line count, the largest point count and the file size, so
that a failed import can be diagnosed.

## ISOXML version 3 (`--isoxml-version 3`)

Source: `ISO11783_TaskFile_V3-3.xsd` from the same download list. Version 3.3 has no `GGP` and no `GPN`
[schema]. Each line is an `LSG A="5"` with its name in `B`, directly under the field, and every point is
`PNT A="2"`; the boundary `PLN` has no id [schema]. AgOpenGPS writes the same form [code].

Lost in version 3: the pattern type, "no propagation", "no extension", the A and B points and the source
projection. The display alone decides whether it copies or lengthens a line. ADAPT imports such lines as plain
shapes, not as guidance [code].

Which displays want which version is not known from a vendor. Fendt's own converter lists ISOXML 2.0 to 4.3 as
accepted [vendor, [Fendt field data converter](https://fendt.com/uk/smart-farming/field-data-converter)].

## Shapefile

The layout is our [choice]: WGS84 (EPSG:4326, longitude first), one record per line, no multi-part lines, no
mixed geometry types, with `.shp`, `.shx`, `.dbf`, `.prj` and `.cpg` (UTF-8). Field names are at most 10
characters, the limit of the format. No source says that any display reads the `id` or `source` field.

| Vendor | Finding |
|---|---|
| AGCO / Fendt | The FendtONE offboard converter accepts Shapefiles in WGS84; its download covers boundaries, A-B lines and curves. Upload of curves is not stated. [vendor, [Fendt field data converter](https://fendt.com/uk/smart-farming/field-data-converter)] |
| Trimble Ag Software | WGS84, no mixed geometry, unique names that are not empty; the user picks the name column. **An A-B line must be a straight line of exactly two points; other lines are rejected as guidance**, but can be imported as landmark lines. [vendor distributor, [Shapefile import manual](https://annex.nikon-trimble.co.jp/agri/tas/pdf/manual/99_Other/00_Shapefile_import.pdf)] |
| CNH, AFS Pro 700 | Imports a "Multiswath line" from a folder named `Shapefile` on the stick; field names are not given. [vendor, [guide](https://ghx-support.zendesk.com/hc/article_attachments/35764038050835)] |
| John Deere | The display help documents Shapefiles for prescriptions only. Treat the Shapefile as not supported for Deere guidance. [vendor, [Deere import help](https://displaysimulator.deere.com/onscreen_help/4640/current/en/file_manager/file_manager_import_data.htm)] |
| Topcon, Raven | Not verified. |

So the Shapefile is an exchange file for office software, not a file for the display. For curves, ISOXML 4 is
the main route. Zip the files of one set, at the top level of the zip, when the software asks for a zip.

**Vendor formats.** This skill writes no vendor format (for example the Trimble `AgGPS` folder). The QGIS plugin
[LK Technik Path Planner](https://github.com/lktechnikmold/lk_technik_path_planner) (GPL-3.0-or-later) writes
several, and it imports `TASKDATA.XML`: load our file or Shapefile in QGIS and export from there. It can also
serve as a manual check: the imported track layer must show the same number of lines, names and shapes. Several
format facts above were cross-read in that plugin; none of its code is used here.

## Checking a file without a display

- The tests of this skill check what the schema and the open parsers miss: every reference points to an existing
  id, names are unique, one pattern per group, the line count, the position of every vertex after transforming
  back, and that latitude and longitude are not swapped. A schema validator accepted a field that referred to a
  customer that did not exist [checked].
- Schema: download the three XSD files named above into one folder and run

  ```bash
  xmllint --nonet --noout --schema ISO11783_TaskFile_V4-3.xsd rows/TASKDATA/TASKDATA.XML
  ```

  (`ISO11783_TaskFile_V3-3.xsd` for version 3.) The test suite runs this when the environment variable
  `KEYLINE_ISOXML_XSD` names that folder with an absolute path, after checking the files against the SHA-256
  values written in `tests/test_export_guidance.py`; otherwise the test is skipped. The XSD files carry no
  licence statement, so they are not part of this skill.
- An independent parser: the npm package [`isoxml`](https://github.com/dev4Agriculture/isoxml-js) (Apache-2.0)
  read a file of this form without warnings [checked, version 1.11.1]. It does not replace the schema check: it
  accepted a coordinate with 10 decimals.

## Open risks

1. **A display may ignore "no propagation" and "no extension".** It may offer side copies at the implement
   width, or lengthen the rows; the operator could then follow a copy instead of the row. No vendor source
   settles this. Known case: the AgOpenGPS importer ignores both, lengthens each curve by 100 m at both ends and
   reworks the points [code].
2. **Long lists.** Dozens or hundreds of single lines may be slow, cut short or refused. No limit is published.
3. **Datum offset.** All lines move together if the plan, the transformation and the correction signal of the
   tractor use different reference frames. `EPSG:4326` in a file does not reveal this [inference from general
   geodesy, not from a source above]. The export converts positions with the same call as the planner's tree table,
   KML and GPX (pyproj, no area given: PROJ picks the operation for each position), so one point of the plan has the
   same latitude and longitude in all of them [choice]. It prints the operation used on this land and records it in
   `guidance.json`, with its stated accuracy; when a more accurate one needs a grid file that is not installed, it
   says so. Compare one surveyed point on the ground.
4. **Resampling.** A display may smooth or thin a curve.
5. **Version 3** carries no "do not copy" mark at all.
6. **Curves as a Shapefile** are rejected as guidance lines by Trimble Ag Software; Deere, Topcon and Raven are
   unconfirmed.
7. The meaning of absent attributes comes from a discussion draft of a compatible data model, not from the
   standard.

Not verified: the behaviour of any real display; the largest number of points, lines or bytes; the ring closure
rule; the text form of `GPN@M`; line Shapefile import on Topcon and Raven; the field names that CNH and Fendt
expect; import into any closed office software.
