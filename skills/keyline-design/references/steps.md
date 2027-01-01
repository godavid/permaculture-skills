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
- Switches in `[bundle]`, all off by default:
  - `straightness_m`: how straight the rows are. Guideline waves of this length are halved, waves of half this length and
    shorter nearly vanish, much longer ones stay, and the rows remain parallel. A value above 10 000
    gives straight rows. Straighter rows are easier to drive but leave the contour, so they usually fall more
    steeply; try 50 first and compare the measured plans. A configuration file from before this key needs `straightness_m = { value = 0.0 }`, and its plan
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
| `--pass-spacing` | Plough passes between rows of a bundle; below row spacing; needed by the pass options below |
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

```bash
bash <skill>/scripts/run.sh check_stake_spans --config keyline.toml --tolerance 0.3 --target spans.json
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

## Known limits

- There is no block layout, pond, channel, road or tree-belt tool; only the bundle pattern with
  `block.target = "ridge"` draws rows.
- A gradient computed from a DEM is not a level in the field. Soil, furrow depth and rainfall are not modelled.
- Never hand-edit a line and treat it as checked: rerun the measurement.
