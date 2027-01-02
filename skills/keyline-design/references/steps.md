# Running the keyline steps by hand

`make_plan` runs the whole route. Use this file to run the steps yourself, inspect every candidate and fix
every choice. Rule IDs (`T-17`, `H-24`, `experiment 6`) are explained in [rules.md](rules.md).

## How to run

Run from the project folder. All relative paths in the configuration start there.

```bash
bash <skill>/scripts/run.sh <script> --config keyline.toml [options]
```

The step scripts, `draw_variant` and `project_status` also take `--quiet`.

| Exit code | Meaning |
|---|---|
| 0 | Done |
| 1 | Bad input. Fix what the message names |
| 2 | Done, but a measurable condition failed |
| 3 | A decision or a missing value is needed. The output says which key to write |

Vector output goes to `project.output_dir` (below: `K/`), rasters to `project.raster_dir` (`R/`), one JSON
report per step to `K/report/`, and the step status to `K/keyline-status.json`.

## Project configuration

1. Copy `<skill>/config/keyline-defaults.toml` whole to `keyline.toml`. Every script compares the two: a missing
   or unknown section or key is code 1. There is no inheritance.
2. Fill in `[project]`. These are plain values. Required: `title`, `crs` (projected, in metres), `dem`
   (bare-earth GeoTIFF), `boundary` (`"file.gpkg|layer"`), `raster_dir`, `decision_log_dir`.
   Optional: `output_dir` (default `gis/keyline`), `excluded_layers` (`["roads.gpkg|roads"]`, or `[]`).
3. Set the three `nan` values: `pattern.row_spacing_m`, `equipment.max_width_m`,
   `equipment.min_turning_radius_m`. Get them from the owner or the machine; do not guess. The turning radius is
   the tightest curve the tractor with its implement can follow while working, not the headland turn.

`tree_belt.tree_height_m` and `bundle.wedge_min_spacing_m` may stay `nan`.

Every other parameter is `{ value, basis, rule }`. To change one, change the value, set the basis and add the
decision file. Keep the rule ID.

```toml
[pattern]
row_spacing_m = { value = 12.0, basis = "Project decision", rule = "H-26, F-34, F-35", decision = "docs/decisions/row-spacing.md" }
```

Percentages are in percent (`1.0` = 1%), lengths in metres.

### `[decisions]`

The table is the last one in the file. Each key is `{ value = …, decision = "<decision log file>" }`. Scripts
read only `value` and do not check that the file exists. IDs come from the output layers of the earlier step.

```toml
[decisions]
dem_accepted = { value = true, decision = "docs/decisions/dem.md" }                      # 01
valley_threshold_m2 = { value = 3000.0, decision = "docs/decisions/threshold.md" }       # 02
secondary_valley_exclusion = { value = ["V3"], decision = "docs/decisions/strips.md" }   # 02
keypoints = { value = ["V1-A1", "V2-B"], decision = "docs/decisions/keypoints.md" }      # 03
without_keypoint = { value = ["V7"], decision = "docs/decisions/keypoints.md" }          # 03
keypoint_in_excluded_area = { value = ["V5-A1"], decision = "docs/decisions/road.md" }   # 03
guide_points = { value = ["GP1"], decision = "docs/decisions/guide.md" }                 # 03
keyline_length = { value = "shared", decision = "docs/decisions/length.md" }             # 04
guideline_directions = { value = { KV1-C = "down", GL1 = "up", BR2 = "both" }, decision = "docs/decisions/dir.md" }  # 04
deviations_accepted = { value = [{ row_id = "K1-k+3", reason = "checked on site" }], decision = "docs/decisions/rows.md" }  # 07
```

| Key | Shape of `value` |
|---|---|
| `dem_accepted` | `true`; anything but `false` counts as accepted |
| `valley_threshold_m2` | positive number, normally one of `landform.valley_threshold_candidates_m2` |
| `secondary_valley_exclusion` | list of higher-order valley IDs whose strip is excluded; `[]` = none |
| `keypoints` | list of candidate IDs, at most one per valley |
| `without_keypoint` | list of valley IDs with no keypoint of their own |
| `keypoint_in_excluded_area` | list of candidates that stay keypoints inside an excluded area; default `[]` |
| `guide_points` | list of guide point IDs (`GP<n>`, or `RE<n>` for a runoff entry lower down) |
| `keyline_length` | `"valley_shape"` or `"shared"`, or a table naming every keyline: `{ KV1 = "shared", KV5 = "valley_shape" }` |
| `guideline_directions` | table: line ID → `"down"`, `"up"` or `"both"` |
| `deviations_accepted` | list of `{ row_id, reason }`; non-empty reason, each row once |

A keyline is named after its valley: keypoint `V5-A1` gives `KV5` (`valley_shape`) and `KV5-C` (`shared`). Use
the ID of the chosen variant. A guideline from `GP2` is `GL2`; the contour below ridge `G7` is `BR7`. Comments in
the defaults file also list `block_layer`, `block_mode`, `water_from_map` and `pond_sites`; leave them out, no
step uses them.

## The steps

### 01 `prepare_terrain`: working terrain

Options: `--reference <tif>` (independent DEM, to measure tilt), `--boundary-source <file[|layer]>` (boundary in
another CRS; it is reprojected and written to `project.boundary`).

- Writes `R/work-dem.tif` (smoothed), `R/slope.tif`, `R/coverage.tif`, `K/report/01-prepare.json`.
- Code 3: a missing value, no `dem_accepted`, or too much tilt against the reference before acceptance.
  Code 2: coverage below `dem.min_coverage_share`.
- Mistakes: a surface model or RGB export instead of a terrain model; a pre-smoothed DEM; a DEM in another CRS
  (only the boundary is reprojected); keeping `--boundary-source` after the boundary layer has been written.

### 02 `analyse_landform`: valleys, ridges, excluded ground

- Writes `K/landform.gpkg` (`valley_lines`, `valley_main_lines`, `valley_confluences`, `ridge_lines`,
  `catchments`, `slope_classes`, `excluded_areas`, `workable_area`), `R/flow-accumulation.tif`,
  `R/valley-distance.tif`.
- First stop (code 3): no `valley_threshold_m2`. Compare the printed table and the `valley_lines_k<threshold>`
  layers in `K/landform-variants.gpkg`. Too small shows ruts as valleys; too large loses side valleys.
- Second stop (code 3): higher-order valleys and no `secondary_valley_exclusion`. Ask whether each holds water,
  is boggy or can be crossed by machine, and check the reported flattening: it may be a keypoint.
- Mistake: excluding a main valley only because of its stream order, which depends on the threshold.

### 03 `find_keypoints`: candidates

- Writes `K/keypoint.gpkg` (`keypoint_candidates`, `guide_point_candidates`, `valley_profiles`).
- Code 3 until every valley with an A or B candidate is in `keypoints` or `without_keypoint` (or guide points
  are set), and there is at least one keypoint or guide point. An unknown `keypoints` ID also gives 3 here.
- A (`V1-A1`) is a flattening on the profile, B (`V1-B`) comes from contour spacing, C (`V1-C`) is the steepest
  point and is **not** a keypoint. Read the flags `at_mouth`, `confluence`, `on_workable_area`,
  `in_excluded_strip`. `significant` = 1 means r is low enough and the drop in gradient (`drop_pct`) is at least
  the noise floor of the profile (`noise_floor_pct`). Walk the candidates on site.
- `A_window_limit` distinguishes too few or missing heights from a profile too short for two full
  gradient windows. The profile includes the uphill extension. Both windows must fit at a sampled
  point. The report says when the spacing misses every such point. Even an exact fit at a sample
  does not establish a local minimum. The automatic plan separately requires a 150 m valley line.
- Each A point in `03-keypoints.json` gives `contributing_area_m2` from its step 02 drainage cell,
  including the cell itself. The automatic plan reports the selected point in m² and ha. The area
  can extend beyond the property. Survey edges and gaps can cut it short. A null value means
  there is no unambiguous routed cell to report, for example on the uphill extension, at a cell
  boundary, at the mouth or next to missing data. No area is interpolated.
- For a usable A candidate, `A_windows` in the valley report gives the first usable station `s_m`
  at 0.8 and 1.2 times the gradient window. Both checks repeat the noise and spacing tests.
  The mouth exclusion is the larger of the configured distance and the trial window. A null
  station means none passed. A null list means there is a gap inside the measured profile. The check
  is omitted without a workable area or for a valley with an exception for a named A point in
  excluded land. An exception in another valley does not affect the check.
- A gradual flattening can put the smallest slope ratio downhill of the largest change in slope.
  For each significant, usable A, `A_local_drops` compares samples within half a gradient window.
  Each sample must pass the original ratio and noise tests, lie below C, clear the mouth by both
  the configured distance and one window, and be on workable land. Fit a straight line to the
  heights on each side (at least three samples per fit). Report the largest positive decrease
  from a downhill slope, breaking ties by proximity to A and then by the uphill station.
  The same gaps and exceptions as for `A_windows` disable this check. The map shows the result
  under the selected valley profile. Use it to check the ground. It never selects or moves A.

### 04 `draw_guidelines`: keylines and guidelines

- Writes `K/guidelines.gpkg` (`start_lines`, `shared_intersections`). Each line carries its suggested direction,
  predicted collect points, estimated block depth and smallest radius.
- Code 3 first without `keypoints` or `guide_points`, then without `keyline_length` or `guideline_directions`
  (lines are written so you can choose). Code 2: a chosen line strays from its contour, or a chosen point gave
  no line.
- Mistakes: naming the variant that `keyline_length` did not choose, or two keypoints in one valley (code 1).
- Optional field check before the rows: `stake_out --guidelines` stakes these lines only.

The bundle pattern does not read the start lines, but steps 07 and 09 need this file.

### 05–06 `draw_bundles`: the rows

A bundle is one guideline (the first ones through your keypoints and guide points) with parallel offsets at
`pattern.row_spacing_m`. Stretches that fail gradient or valley crossing are cut out.

- Needs `keypoints` or `guide_points`, and `block.target = "ridge"`.
- Writes `K/pattern.gpkg` (`rows`, `headlands`, `remainder_patches`, `wedges`, `trimmed_segments`,
  `guideline_lines`), `K/blocks.gpkg` (`blocks`), `K/report/05-bundles.json`.
- Code 2: a row still fails after trimming. Code 3: a value or the step 03 choice is missing.
- Switches in `[bundle]`, off by default except `straightness_m` (100):
  - `straightness_m`: how straight the rows are. Guideline waves of this length are halved, waves of half this length and
    shorter nearly vanish, much longer ones stay, and the rows remain parallel. A value above 10 000
    gives straight rows. Straighter rows are easier to drive but leave the contour, so they usually fall more
    steeply; compare the measured plans. `0` turns it off and the guide rows follow the contour; `make_plan` does that for
    `"layout": "water"`. A configuration file from before this key needs `straightness_m = { value = 0.0 }`, and its plan
    must be drawn again before step 09.
  - `wedge_min_spacing_m`: infill rows in the wedges; between machine width and row spacing minus tolerance.
  - `separate_tree_row_and_rip`: water rules cut only the subsoiled strip; adds layers `rips`, `no_rip`,
    `row_ends`.
  - `no_headland_beside_foreign_row`: no headland where a row ends beside another bundle.
  - `foreign_spacing_in_bundle_build`: needs a numeric `wedge_min_spacing_m`.
  - `water_rule_flag_only`: water rules only flag; needs `separate_tree_row_and_rip`.
- Mistake: forcing rows into every wedge. A wedge is dense planting or grass, and the reason is recorded.

### 07 `measure_rows`: independent measurement

It remeasures every selected row from the DEM and the geometry: gradient, water direction, valley and ridge
crossings, curve radius, self-intersection, excluded ground and row spacing.

- Writes `K/metrics.gpkg` (`row_metrics_items`, `row_segments`, `collect_points`, `block_summary`; with the
  switches also `rip_metrics_items`, `water_flags`), `K/report/07-measure.json` (with the passing share at
  other gradient limits).
- Code 2: a failing row not in `deviations_accepted`. Code 3: row spacing or turning radius missing.
- Mistakes: accepting a row without a site check; changing a threshold only to make the plan pass.

### 08 Water, roads and tree belts

Optional. No script does this step; go on to 09.

### 09 `stake_out`: field sheet

Run `project_status` first: this script does not check that step 07 passed.

Options: `--guidelines` (start lines only, step 04), `--field <csv>`.

- Writes `K/stakeout.gpkg` (`stake_points`, `baselines`, `field_deviations`), `K/stakeout-stake_points.csv`
  (`line_id,seq_no,x,y,z_plan_m`) and `K/report/09-stakeout.json`. It stakes the decided start lines and the
  `k = 0` row of each bundle or block.
- For bundles check `row_clearance` in the report before using a string between stakes. The check joins only
  rows with their own stakes. All other selected rows keep their planned curves. If a pair is already
  too close on the drawing, recheck it at step 07. Otherwise inspect the affected spans with
  `check_stake_spans` and follow the checked curves. A successful
  stake-out checks the points. It does not approve a straight path between them.
- Field check: copy the issued CSV first. Return the measured stakes as `line_id,seq_no,z_measured,x,y`, with
  `x,y` as issued. The median offset from the DEM is removed; larger deviations than
  `stakeout.dem_deviation_flag_m` are flagged.
- With `bundle.straightness_m` above 0 the `k = 0` rows are not contours: set them out by coordinates, not with a
  level. Their `z_plan_m` is the ground height. The keylines and guidelines of step 04 stay contours.
- Code 2: stake spacing, coverage, elevation or field deviation fails. Code 1: unknown stake, or
  `--guidelines` after a full stakeout. Once you have measured, pass the sheet on every later run.
- Mistakes: comparing field and DEM heights without the common offset; reading `direction_deg` as a compass
  bearing (it is counter-clockwise from east; the bearing is `(90 − direction_deg) mod 180`).

Level the keylines on site, and watch the collect points after the first rains.

## `draw_variant`: try another layout

It measures or redraws the bundle plan in a new folder and does not touch the project's plan. Steps 01–04 must
be done (code 0) and current; `--metrics-only` also needs 05.

```bash
bash <skill>/scripts/run.sh draw_variant --config keyline.toml --target trials/a --tree-spacing 4 --pass-spacing 5
```

| Option | Effect |
|---|---|
| `--target`, `--tree-spacing` | Required: new folder; tree spacing for counting tree sites |
| `--metrics-only` | Remeasure the existing rows; no row geometry change |
| `--row-spacing`, `--skew` | Trial row spacing; fall given to the start line, % (redoes step 04) |
| `--smoothing`, `--curve-base`, `--curve-margin` | Guideline smoothing and curve limit |
| `--straightness` | Halve guideline waves of this length (m) and smooth away shorter ones; `0` off, above 10 000 straight rows |
| `--local` | Trim the machine edge and smooth tight curves in place |
| `--rim-offset-shift`, `--new-turn-area` | With `--local`; the second also needs `no_headland_beside_foreign_row` |
| `--trim-end-bends` | With `--new-turn-area` and continuous curve checks. Cut one end bend only where the short piece cannot form a row and the remaining row and full approach fit. |
| `--pass-spacing` | Plough passes between rows of a bundle; below row spacing; needed by the pass options below |
| `--pass-row-setback` | With `--pass-spacing`, keep this many metres clear from each row centre to the machine edge. Include half the machine width too when setting `--gap`. |
| `--pass-curve-cut`, `--pass-smoothing`, `--pass-end-stub` | Cut tight pass curves, smooth them, or trim an end kink (m) |
| `--denser upper\|lower`, `--denser-pass-spacing` | Closer passes where the upslope path is shorter or longer |
| `--gap` | Extra contour passes in gaps; at least the pass spacing |
| `--direction-weight`, `--direction-band` | Favour rows that fall from valley towards ridge; band width (default 10 m) |
| `--point-pattern` | Point-sampled drawing; the final curve test stays continuous |

It writes `pattern.gpkg`, the metrics, `summary.json` (read `geometry_ok`), and with passes `passes.gpkg` and
`route-distance.tif`. Code 2 means the geometry is not met. Do not stake out from a trial folder. Compare one
change at a time.

## Checking tools

**`project_status`** lists each step as done, stale, stopped or failed, the open decisions and where to continue.
Code 0 only if all required steps (01–07, 09) are done, current and verified; otherwise 2.

**`check_paths`** asks whether a smooth path for the turning radius runs close to each line of `draw_variant`
folders. It writes `<target>/<folder>.json`. It ignores turns and links between lines. The exit code does not
report unverified lines: read the printed counts.

```bash
bash <skill>/scripts/run.sh check_paths --config keyline.toml --tolerance 0.3 --target checks trials/a
```

**`check_stake_spans`** measures how far straight lines between stakes leave the planned line. Run it after
`stake_out`; add `--guidelines` if only step 04 is staked. `--target` is a new JSON file.
`--minimum-spacing` searches for stake counts; with it, `--candidates peak|midway|breadth` widens the places
tried, `--together <seconds>` searches lines jointly, and `--movement <m>` (with `--together`) allows for stake
position error.

After a complete stake-out the rows layer must still match the one recorded at step 09, including the
selection flags. For bundle rows, read `row_clearance` on each trial. It joins the numbered stakes
of each row with its own stake list and keeps all other selected rows on the drawing. A guideline does not
stand in for a row. Each pair uses its step 07 minimum from the supplied configuration, including the rule for wedge
infill. A conflict gives the row IDs, minimum allowed gap, planned and straight-line gaps, and the first
stake number of each affected span on that trial. An empty list of spans on one side means that row stayed
on the drawing. `unavailable` means the check could not run. The gaps use the nominal stake positions,
even with `--movement`. Check the gaps again after moving stakes on site. Passing the minimum gap does
not prove that a machine can make the turns. No trial changes the issued stakes.

After step 09, use `--row-allowance <m>` to test a horizontal placement error of at most that many metres
per stake. A positive value needs at least two selected rows, including a bundle row, and at least one row
with its own stakes. Zero (the default) leaves the report unchanged. With a positive value, read
`row_allowance_m` in the report and `row_allowance` alongside the nominal `row_clearance` on each measured
trial. Each allowance conflict gives the step 07 `minimum_m` and the required `limit_m`. Add the allowance
once per row with its own stakes in the pair (zero, one or two times). Both gaps are still measured at
the nominal positions. A shortfall counts only if it exceeds 0.000001 m, as in step 07.

Each point on a straight span moves by a weighted average of its two end displacements, so it moves at most
the allowance. The gap can shrink by at most the sum for the two rows. This assumes all other rows stay on
the drawing, even where a guideline coincides. It measures no field errors on those rows. The bound covers
row gaps alone and gives no guarantee for turns, crossings or repeated positions. `--movement` still applies
only to the joint search.

If straight spans break a minimum gap, look for a `row_gaps` trial. It keeps the issued positions, adds a
vertex of greatest deviation on each affected span and checks the gaps again. It then tries removing each
extra point in reverse station order per row. It leaves at least 0.5 m or the requested `--minimum-spacing`,
whichever is larger, on either side of each new point. `added_chainages_m` gives distances along the drawing
from the first stake of each affected row. With `--row-allowance`, the search uses the raised gaps both
to add and to remove points. It offers no trial if the original drawing already falls short for a conflicting
pair or if these splits cannot clear every gap. Other splits may still work. Read the deviations, crossings
and repeated positions separately.

```bash
bash <skill>/scripts/run.sh check_stake_spans --config keyline.toml --tolerance 0.3 --target spans.json
bash <skill>/scripts/run.sh check_stake_spans --config keyline.toml --tolerance 0.3 --row-allowance 0.1 --target gaps.json
```

**`check_ridge_flow`** (experimental) measures where lines fall from their own valley towards a verified ridge.
`--target` is a new folder; `--strip-zone` (default 10 m, at least four cells) is the strip width. It writes
`terrain.json`, `zones.gpkg` and one JSON per pattern folder. Without folders it maps zones only.

```bash
bash <skill>/scripts/run.sh check_ridge_flow --config keyline.toml --target ridge-check trials/a
```

`check_curves` (three-point radius at every position) and `check_crossings` (stake pairing at line crossings)
have no command line; `draw_variant` and `check_stake_spans` use them.
`check_paths` and `check_ridge_flow` can report a bad argument or input as code 2, not 1.

## Field outputs

These tools read one plan of a finished `make_plan` run and write what the field needs. None of them draws,
moves or judges a row, and none changes a verdict of the plan. Run them by hand, after `make_plan`:

```bash
bash <skill>/scripts/run.sh <script> <folder> [--plan <family or id>] [--draft] [--out <dir>] [options]
```

`<folder>` is the `--out` folder of `make_plan`, not a `--config` file. `--plan` names another plan than the
recommended one. The files go to `<folder>/result` unless `--out` is given. `<name>` in a file name is the
plan's family (`water`, `long`, …), with `draft-` in front for a plan that failed its checks.

Of the files in `plans/<id>/`, the tools read only those that `result/plan.json` lists, each against its checksum.
A listed file that is lost or was changed after the run stops the tool that reads it, with code 1 and the file
named. Saving the file again from a GIS changes it, and opening it in a GIS can be enough: open a copy. Then copy the run folder again, or run the design again.

- **A failed plan is a DRAFT.** The tools that write something to plant, order or drive by refuse it (code 2)
  unless `--draft` is given; then the name of every output file, or of the guidance folder, starts with `draft-`
  (the species template keeps the name you give it) and the printed text says DRAFT. The guidance files, the
  drawing and the reports also say it inside, the CSV files do not: say it when you pass one on. A draft is not
  for marking out.
- **Row numbers belong to one drawing of one plan.** After a redraw, or in another plan, the same number can be
  another row. Run the tools again after every redraw, and never carry a number from one plan to another.
- **Do-not-rip stretches stay in force** in every output. No tool removes or shortens one. Guidance lines for
  plough passes and for the ripped rows of a subsoiling plan are cut there; tree rows are exported whole unless
  `--cut-rows`, and nobody may rip along a row inside a stretch.
- Exit codes here differ from the table at the top: 0 done; 1 the input cannot be read or used, or the output
  cannot be written; 2 there is no plan to use. A misspelt option also ends with code 2, and so does an option
  value of the wrong kind in `measure_level` (`--tolerance abc`, `--step abc`), `area_table --strip-width`,
  `check_alley_width` (`--width`, `--setback`) and `export_guidance --isoxml-version`. The other number options end with code 1 for a wrong value, for example
  `draw_planting --scale abc` and `terrain_accuracy --vertical-accuracy abc`.

### `plan_io`: the row numbers

Row ids such as `K10-k+2` change on every redraw and sort badly as text, so every field tool calls a row by its
number: 1…n, by bundle in natural order (`K2` before `K10`), then `k` from negative to positive, then the pieces
of a cut row. The tool prints the table with the fingerprint of the drawing (12 characters that change when a row
changes) and writes `<name>-row-numbers.csv` (`row_no,row,bundle,k,length_m,trees`).

```bash
bash <skill>/scripts/run.sh plan_io keyline-plan
```

Exit codes: 0 done. 1: no `result/plan.json`, an unknown plan, unreadable or changed files, or a table that cannot
be written. 2: a sketch-only folder, no recommended plan and none named with `--plan`, or a failed plan without
`--draft`.

### `check_alley_width` — room between protected rows

Give the clear width needed (`--width`, positive) and how far to keep from **each** row centre
(`--setback`, zero or more), both in metres. Include any working margin in the figures. For example,
a 4 m implement and a 1.5 m setback on either side need at least 7 m between the centres.

```bash
bash <skill>/scripts/run.sh check_alley_width keyline-plan --width 4 --setback 1.5
```

`<name>-alley-width.json` identifies the drawing, its closest pair and every pair short of the required
centre distance by more than one micrometre. It measures the complete curves in the horizontal plane,
including row ends. Each pair gives one place of closest approach, with the row numbers, ids, distance
from the start of each row (`at_m`) and whether that place is an end. Ties can have other locations.
Free width stops at zero. If setbacks overlap, `missing_m` includes the overlap.

This measures a gap between two lines. There may be other rows or obstacles between them, and the
closest pair of points need not face each other. Check the actual route, turns and field positions separately.

Exit codes: 0 measured, including shortfalls. 1 for unusable dimensions, input or output. 2 for no usable plan,
fewer than two rows or a missing or nonnumeric option.

### `export_guidance`: lines for a tractor display

It writes every row and every plough pass as its own named guidance line (`ROW001` from the row number, `PASS001`…)
into the folder `<name>-guidance/`: `rows/TASKDATA/TASKDATA.XML` and, when the plan has passes,
`passes/TASKDATA/TASKDATA.XML` (ISOXML task data), `shapefile/` (rows, passes, boundary and do-not-rip stretches in
WGS84), `README.txt` and `guidance.json`. **The files were not tested on a real display**, nor in any closed office
software: tell the user so, and to try two rows and check one line on the ground first. Plough passes, and the rows
of a subsoiling plan (they are ripped lines), are always cut 0.5 m clear of every do-not-rip stretch. The tree rows
of a planting plan are exported whole: the length of each row in a stretch or within 0.55 m of one is
printed and recorded, nobody may rip along a row there, and `--cut-rows` cuts the rows too. A new export replaces the folder only when it is
complete, so after a failed run the earlier export is still there, and it may be of an earlier drawing.
`--isoxml-version 3` writes bare lines for a display that does not read version 4. Vendor formats are not written
here; a third-party QGIS plugin under the GPL does that. Its link, the sources and the open risks are in
[guidance-export.md](guidance-export.md).

`--year 2027` exports only the rows of that planting year, into `<name>-guidance-2027/`. The rows keep the numbers and
names of the whole plan, and all plough passes stay. It reads the `year` column of `<name>-species.csv` in the result
folder, or in the folder given with `--species`. `--cross-marks 2` adds `shapefile/marks.*`: a line of 2 m across the
row at every tree place. A position that the species file leaves empty gets no mark; without a species file every
place gets one, and the output says so. The marks are left out of the ISOXML files, and a mark that touches another
row or leaves the land is listed.

```bash
bash <skill>/scripts/run.sh export_guidance keyline-plan --isoxml-version 4
```

Exit codes: 0 written. 1: the input cannot be read, or the export cannot be written. 2: refused (no plan to use,
a failed plan without `--draft`, or no row to export). Also 1: `--year` without a species file or without a row of that
year; a wrong `--cross-marks`, or one for rows whose positions are all left empty; a `--species` folder without the
file; and, with `--year` or `--cross-marks`, species of another drawing. For a failed plan the folder is
`draft-<family>-guidance` and every line name starts with `DRAFT`.

### `assign_species`: species of every tree and the nursery list

The species assignment is a JSON file of its own ([site-file.md](site-file.md#species-are-a-file-of-their-own)).
`--template FILE` writes a starting file with the fingerprint and every row number, and never overwrites a file.
`--species FILE` applies a filled file and writes `<name>-species.csv` (`row_no,row,tree,species,x,y,lon,lat`, one
line per tree position) and `<name>-planting-list.csv` (`species,name,trees,rows`, one line per species code), both or
neither. A code or name that a spreadsheet would run as a formula (one that starts with `=`, `+`, `-` or `@`) has an
apostrophe in front there. Give exactly one of the two options. A pattern repeats along the row from tree 1 and starts
again in every row. Positions and spacing stay the plan's. The tool counts; it does not judge whether a species suits
the site, and neither do you without a source for that site.

If the file has `years`, every row needs one planting year. `<name>-species.csv` then ends with a column `year`, and
every year gets its own list, `<name>-planting-list-2027.csv` for example, with the columns of the total list. The
yearly lists add up to the total list. A yearly list of an earlier run is removed when its year is no longer in the
file. Without `years` the files are the same as before, and no yearly list is written or removed. The output names a
yearly list that stays behind and is not part of the run: nobody should order from it.

```bash
bash <skill>/scripts/run.sh assign_species keyline-plan --template species.json
bash <skill>/scripts/run.sh assign_species keyline-plan --species species.json
```

Exit codes: 0 done. 1: the folder or the assignment cannot be used, and nothing is written: an unknown field or
species code, a row without a pattern or, with `years`, without a year, an existing template file, a subsoiling plan, or a fingerprint of another
drawing (write a new template and assign again). Also 1: a file cannot be written; earlier files stay as they
were. Also 1, with the new files already written: an old yearly list cannot be removed; delete it by hand. 2: no plan to use, for example a failed plan without `--draft`; with it the printed text says that nobody
should order from the list.

### `draw_planting`: a drawing at a true scale

It writes `<name>-planting.html`: one sheet per page with the boundary, the rows with their row number at both
ends, a ring at tree 1 of each row, the tree positions, the do-not-rip stretches, a north arrow, a scale bar and
a legend. When the plan has plough passes, every sheet also shows them as thin broken lines with `P` and the pass
number at both ends (P12 is `PASS012` of `export_guidance`). Printed at 100 % ("actual size", not "fit to page"), 1 m on the ground is 1000/N mm on paper; the user
measures the scale bar with a ruler first. Without `--scale` the largest standard scale that fits one sheet is
used. A given `--scale N` is kept, and a plan that does not fit is split into numbered, overlapping sheets.
`--paper` is `A4` to `A0` (default `A3`, landscape; `--portrait` turns it). When `<name>-species.csv` is in the
result folder, or in the folder given with `--species`, every species gets its own black-and-white mark;
`<name>-planting-list.csv` adds the names to the legend. Without the species file in the result folder the trees
are plain dots, so run `assign_species` first; a `--species` folder without the file is an error. A subsoiling plan comes out as a "Ripping plan": its rows are labelled as ripped
lines, the do-not-rip stretches say to lift the plough, and there are no trees and no species legend (species
files are not read).

`--year 2027` draws only the rows of that planting year into `<name>-planting-2027.html`; the scale, the sheets and the
symbols stay those of the whole plan. `--cross-marks 2` draws a tick of 2 m across the row at every tree place that is not left empty, never
shorter than 1.5 mm on paper. `--strip-width 4` puts the table of `area_table` on every sheet, for the whole plan also
with `--year`. A subsoiling plan has no tree strips, so the option is refused there.

```bash
bash <skill>/scripts/run.sh draw_planting keyline-plan --scale 500 --paper A3
```

Exit codes: 0 done. 1: an unreadable folder or species file, a `--species` folder without the species file, species positions of
another drawing, a wrong
`--scale` or `--paper`, a scale that needs more than 1000 sheets, a legend that does not fit beside the map (the
message names the papers and orientations that hold it, or says that none does), a `--year` without rows, a wrong
`--cross-marks` or `--strip-width`, or a drawing that cannot be written. 2: no plan to use, for example a failed plan without `--draft`; with it the sheets are marked DRAFT.

### `area_table`: how the plan divides the land

It splits the workable land into tree strips, alleys, headlands and land that no row reaches, prints the table and
writes `<name>-area-table.csv` (`part,area_m2,area_ha`). `--strip-width` is the full width, in metres, of the ground
that one tree row takes out of mowing, grazing or cropping, both sides of the row together. The plan does not hold it,
so it is required: ask the user. A `row_setback_m` counts to one side only: if all of it is out of use, the strip is
twice as wide. Every piece of ground counts once: headlands first, then tree strips, then alleys (the rest within half a row
spacing beside a row). Ground beyond the end of a row that is no headland counts as not reached. The four parts add up to the workable land. Excluded land is listed apart, by its reason. The areas
are flat map areas. **The table is not proof of eligibility for any grant**: a scheme has its own definitions.

```bash
bash <skill>/scripts/run.sh area_table keyline-plan --strip-width 4
```

Exit codes: 0 done. 1: the folder, a layer or the strip width cannot be used, no workable land is left, a subsoiling
plan (it has no tree strips), or the table cannot be written. 2: no plan to use, for example a failed plan without `--draft`, or no strip width.

### `terrain_accuracy`: what the terrain model can resolve

It takes the vertical accuracy of the terrain model as a standard error (RMSE) in metres, with its source, and
writes `<name>-accuracy.json` and `<name>-accuracy.md`. Both options are required and there is no default: get the
figure from the survey report, the provider's data sheet or the user's own check points, never from the cell size.
The report gives how far sideways a level line can lie (accuracy ÷ slope; undefined on ground flatter than 0.5 %),
the gradient noise over the measuring window (√2 × accuracy ÷ window), and which gradient thresholds of the plan lie
within twice that noise. It judges the limits that the design really cuts by as well: the p90 and maximum gradient
limits minus `bundle.design_margin_pct`. `--relative-accuracy` is optional and means one thing: the RMSE of the
height difference between two cells one window apart. It takes the place of √2 × accuracy, without √2 of its own, in
the gradient noise only. These formulas and the two conventions have no published source here: they are inference
(M-E13 in [rules.md](rules.md)). The report is informational. It passes or fails nothing.

```bash
bash <skill>/scripts/run.sh terrain_accuracy keyline-plan --vertical-accuracy 0.10 --basis "survey report, 12 check points"
```

Exit codes: 0 the report is written. 1: a missing or bad accuracy figure, no `--basis`, an unreadable folder or
file, or a report that cannot be written. 2: the folder holds no plan to read. A plan that failed its checks is
always read, as a DRAFT; `--draft` is not needed.

### `measure_level`: how far the drawn rows leave their level

The drawn guide row is a smoothed and extended contour. The tool samples the final rows on `raster/work-dem.tif`
every `--step` metres (default 2) and at the end of each row, and writes `<name>-level.csv` (one line per row:
`row_no,row,kind,length_m,planned_level_m,max_dev_m,p90_dev_m,mean_abs_dev_m,within_tol_share,worst_at_m`) and
`<name>-level.json`. A `guide` row (`k` = 0) is compared with its planned level and with the tolerance
`guidelines.contour_tol_m`, or `--tolerance`. An `offset` row is not level by design: its departure from its own
median height is context only, so its `within_tol_share` is empty. `--dem` measures another raster instead: heights
in metres, in the plan's projection, on any grid. With `bundle.straightness_m` above 0 no contour is intended, and
the report says so. Where the plan has a skew, a guide row is compared on the skewed surface. The skew is the one
the plan was drawn with, `skew_pct` of the plan in `result/plan.json`: the planner does not write the skew of its
own `<family>-graded` plan into that plan's configuration file. The 0.05 m default tolerance is an inference (M-E12 in [rules.md](rules.md)). The report is
informational: a row beyond the tolerance changes no verdict. A height in the model is not a level in the field, so
levels are still checked on site.

```bash
bash <skill>/scripts/run.sh measure_level keyline-plan --tolerance 0.05
```

Exit codes: 0 done, also when rows exceed the tolerance. 1: an unreadable folder, plan or raster, a raster in
another or no projection or not in metres, a guide row without a level, no valley distance for a skewed plan, a
`--step` that is not above 0 or a `--tolerance` below 0, or an output that cannot be written. 2: no plan to use;
also a `--tolerance` or `--step` that is not a number. A plan that failed its checks is read and marked DRAFT;
`--draft` changes nothing.

## Known limits

- There is no block layout, pond, channel, road or tree-belt tool; only the bundle pattern with
  `block.target = "ridge"` draws rows.
- A gradient computed from a DEM is not a level in the field. Soil, furrow depth and rainfall are not modelled.
- Never hand-edit a line and treat it as checked: rerun the measurement.
