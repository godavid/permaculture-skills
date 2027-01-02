# The site file

`make_plan` reads one JSON file. Paths are relative to that file.

```json
{
  "name": "North field",
  "boundary": "north-field.kml",
  "use": "silvopasture",
  "machine": { "width_m": 3.0, "turning_radius_m": 6.0 },
  "avoid": [
    { "name": "farm road", "file": "road.geojson", "margin_m": 4 },
    { "name": "pond", "file": "pond.geojson" }
  ],
  "row_spacing_m": 22,
  "tree_spacing_m": 5
}
```

| Field | Meaning | If left out |
|---|---|---|
| `boundary` | Outline of the land: GeoJSON, KML or GeoPackage | required |
| `name` | Title of the plan | "My land" |
| `terrain` | Your own bare-earth terrain model (GeoTIFF, heights in metres, cells of 1 m or finer) | the script looks for open data |
| `use` | `silvopasture`, `orchard`, `alley` or `subsoiling` | `silvopasture` |
| `machine` | Widest machine between the rows, or `"none"` | assumed from the use, and stated on the plan |
| `avoid` | Files with ground to keep clear. `margin_m` is kept on every side; lines and points need it | nothing is kept clear |
| `row_spacing_m` | Target distance between row centres, at least the machine width plus 0.5 m | a whole number of passes plus room at the edges |
| `row_setback_m` | Space to leave between the machine and each row centre on either side (0 to 100 m) | 0 |
| `tree_spacing_m` | Distance between trees in a row | from the use |
| `rip_between_rows_m` | Also plan plough passes between the rows, this far apart | no passes between rows |
| `wind_from` | Direction the wind comes from, in degrees clockwise from true north (0 or 360 north, 90 east) | no wind comparison |
| `layout` | `parallel`: rows at one fixed spacing along smoothed guidelines. `water`: rows follow the contour and are cut where a rip would lead water the wrong way, so their spacing is uneven | `parallel` |
| `expert` | Fixed professional choices, see below | chosen by rule |

For example, a 4 m machine and `"row_setback_m": 3.5` need at least 11 m between row centres.
Use the distance on **one** side. Include room for fences, crowns and any extra margin you need.
When you leave out `row_spacing_m`, the planner adds at least twice the setback to the width of
the passes. A larger spacing already required by a plan still applies. This checks room between
the drawn rows. Check access, obstacles and turns separately. Straight lines between stakes can
cut across a bend, so check the stake sheet too. With a setback, the map shows the narrowest
space between the protected strips (`layout.free_width_m` in `plan.json`). It is unknown when
there is no pair within twice the target spacing. On inter-row plough passes, the machine edge
also stays at least the requested distance from every row centre.

If you give a wind direction, the comparison shows how much of each checked drawing runs across
the wind. Each straight segment of a row counts by its mapped length if its axis is within 30°
of perpendicular to the wind. The axis uses the mean of the two forward bearings on WGS84.
The calculation excludes passes between rows. It does not estimate shelter or change the choice of plan.

### Choose the layout

**`parallel`** draws two plans: **Parallel rows** at the target spacing and **Wider alleys** with one more machine pass.
Every row in a group is a copy of one guideline. Groups also keep the target distance from each other, less
the spacing tolerance, so where two groups meet an alley can be wider, but
narrower only within that tolerance. Guideline waves of 100 m are
halved and shorter ones smoothed more (`bundle.straightness_m`), so the rows leave the contour in places. Nothing is cut
for the water: the map marks the stretches that are too steep or lead water towards a valley, and the plough stays lifted
there. Parallel rows is recommended when it passes the row checks, whatever its risky share, and the recommendation states
that share. For `subsoiling` the rows are the rip lines, so only a plan with at most 25% risky length is recommended.

**`water`** keeps the guidelines on the contour and compares up to five plans, as described under
[Check why one drawing survived](#check-why-one-drawing-survived). Choose it when ripping along the rows matters more
than alleys of one width. To compare the two layouts, run the same site file twice into different folders.

## Check the terrain before relying on a row

### Compare a second elevation grid

If there is a local survey to compare with the terrain, add `--reference FILE` to the command, for example:

```bash
bash <skill>/scripts/run.sh make_plan site.json --out checked-plan --reference second-grid.tif
```

Use a standalone GeoTIFF with one floating-point band, elevations in metres and the same projected
CRS as the imported `data/dem.tif`. The path is relative to the current working directory. The run
keeps a copy in `data/reference.tif` so the same input is available at stake-out. Include that file
when moving the run and check the right to share it before passing the run on.

Step 01 compares unsmoothed elevations on a 10 m grid. The centre of a cell must be inside the boundary
and both grids must cover the cell fully. At least ten such cells are needed, with enough spread to fit
a plane and a quadratic to the differences at the cell centres. The plan page and `terrain.reference`
in `result/plan.json` describe the differences, terrain minus reference. A constant height offset
affects the mean, a uniform tilt affects the fitted plane and a bowl or dome can show up in the
curved part of the quadratic fit even with no overall tilt. Look at the coverage and the excluded
cells too.

Above `dem.reference_max_tilt_pct` the concept plan carries a warning. This comparison does not
adjust the heights or approve the survey. Two grids based on the same data can agree and both be
wrong. Check levels in the field before staking, especially at the edges.

### Inspect the source cells

A small cell size in a file does not establish survey accuracy. The preparation report in
`base/report/01-prepare.json` includes two experimental checks. Neither changes elevations or rules out a site.

- `source_spikes` looks for isolated peaks and pits before averaging. A cell must lie beyond all eight neighbours
  by more than 0.5 m and more than twice their range. The whole window must be valid and inside the land.
  The planner checks the imported `data/dem.tif`. Reprojection during import may already have reduced a spike.
  Check the largest step against the source survey. A real bank or hole can also cause it.
- `working_grid_repeats` checks for blocks of identical heights before smoothing. It needs at least 100 adjacent
  pairs in each direction. In both directions at least 80% must match and at least three lines must show three
  changes and three distinct heights. Rounding can also cause repeats. Interpolation can hide them.

A null spike result or null `possible_upsampling` means too few data to check. Look at `raster/coverage.tif` for
gaps near rows. Elevations can be missing well before the edge of the grid. Even a cell with a height may lack
the surrounding measurements needed for a reliable slope.

The map also uses two checks from `base/report/02-landform.json`:

- `warning_slope_workable_m2` measures ground steeper than `landform.warning_slope_pct` (default 17.6%)
  outside the excluded areas. This field check does not change the exclusion threshold or measure the
  slope along a row. Look at the slope classes in `base/landform.gpkg` and check the ground on site.
- `catchments.possible_inflow_segments` lists the `valley_id` values in the `catchments` layer. The
  model treats cells next to missing data or the edge of the grid as outlets. It flags a catchment
  if a higher outlet cell neighbours a lower cell whose next flow step stays inside, using the
  smoothed heights. All assigned cells count, including small parts missing from the largest polygon
  shown for a segment. This neither measures outside runoff nor rules it out elsewhere.

## Species are a file of their own

The site file has no field for species: `make_plan` refuses a field it does not know. Which species stands where is a
separate JSON file, applied to a finished plan by `assign_species` ([steps.md](steps.md#field-outputs)):

```json
{
  "plan": "long",
  "fingerprint": "0123456789ab",
  "species": { "T1": { "name": "First tree species" }, "S1": { "name": "First shrub species" } },
  "default": ["S1"],
  "rows": { "1-4": ["T1", "S1", "S1"], "7": ["T1", "-"] },
  "years": { "1-12": 2027, "13-30": 2028 }
}
```

| Field | Meaning |
|---|---|
| `plan` | Family or id of the plan the file is for |
| `fingerprint` | The drawing the row numbers belong to. `assign_species --template` writes it. After a redraw it no longer matches and the file is refused: the same number can be another row |
| `species` | Your own codes, each with a `name` and nothing else |
| `rows` | Row number or range of row numbers → pattern: a list of codes, repeated along the row from tree 1; `"-"` leaves a position empty |
| `default` | Optional pattern of every row that `rows` does not name. Without it every row must be named |
| `years` | Optional. Row number or range of row numbers → the year in which those rows are planted, four digits. With it every row needs exactly one year. `draw_planting` and `export_guidance` then take `--year` |

The names above are placeholders. The file records the user's choice. Nothing in this skill says that a species
suits a site, a soil or a climate.

## `expert`

```json
"expert": {
  "valley_threshold_m2": 3000,
  "keypoints": ["V1-A1", "V5-A2"],
  "keyline_length": "shared",
  "guideline_directions": { "KV5-C": "up" },
  "settings": { "bundle.smoothing_sigma_m": 8, "metrics.p90_max_pct": 1.5 }
}
```

| Field | Values | Rule used when it is left out |
|---|---|---|
| `valley_threshold_m2` | one of `landform.valley_threshold_candidates_m2` | the middle candidate |
| `keypoints` | candidate ids, at most one per valley | per valley of 150 m or more, the first place below the valley head that clearly flattens, on workable ground and not at the valley mouth |
| `keyline_length` | How far the keyline on the map and in the stake-out runs: `valley_shape` (ends with its own valley) or `shared` (runs on across neighbours; its lines are then called `KV1-C`). It does not move the rows | `valley_shape` |
| `guideline_directions` | `up`, `down` or `both` for each line; recorded with the keyline, it does not move the rows | the direction the script predicts |
| `settings` | any key of `config/keyline-defaults.toml` as `section.key` | the default |

Run once without `expert`, look at the candidates in `base/keypoint.gpkg` and the line ids in `base/guidelines.gpkg`, then
fix what you want to change and run into a new folder. To move rows, change the keypoints, the valley threshold or the
`bundle.*` settings. How straight the rows run is set by `bundle.straightness_m`: waves of this many metres
are halved, much shorter ones nearly vanish, and a value above 10 000 gives straight rows. The default is 100 for the
`parallel` layout and 0, rows on the contour, for `water`. Straighter rows fall more steeply, so compare the risky length. Row spacing and machine size belong to the fields above, not to `settings`.

### Check an automatic keypoint

The planner also tries measuring the slope over 20% less and 20% more distance on each side of the
point. With the usual 50 m window these checks use 40 and 60 m. The reasons on the map say where the
first usable break would be, measured along the same valley. A different break can come first. Walk
the reach between them before staking. A point outside the original measurement window, a missing
alternative or a gap inside the measured profile gives a warning. These checks leave the choice in
place. They do not vary the valley network or test a keypoint chosen by the expert.

### Read the gaps in a finished plan

`row_spacing_m` is the target inside a group of parallel rows. At the edge of a group, rows from different contours can
come closer. The `parallel` layout allows no less than the target minus the spacing tolerance there. In the `water`
layout the automatic minimum is the larger of half the target and machine width plus 0.5 m, capped at
the target minus the spacing tolerance. The machine and both setbacks must fit even at row ends.
If they need more than the target minus tolerance, that drawing cannot be used. The planner still
tries the wider spacing. A fixed `bundle.wedge_min_spacing_m` must also leave enough room.
Unlike that fixed setting, `row_setback_m` leaves the Minimum gap trial available.

To require at least 24.5 m between
groups of a `water` layout at a 25 m target with a 0.5 m tolerance, set `expert.settings` to `{"bundle.wedge_min_spacing_m": 24.5}`.
Check the result again. Fewer rows may fit.

If Water first passes the row checks but its closest pair is below the target minus tolerance,
the planner also tries **Minimum gap**. This keeps the same target, water rules, guide grade and
smoothing style. It applies the minimum between groups too. To give the next contour a chance, it
limits offsets to one spacing either side of a guide and brings the long-row threshold down to at
most twice the minimum row length. Shorter existing limits and explicit expert settings still apply.
Setting `bundle.wedge_min_spacing_m` yourself skips this extra trial.

The map includes this alternative only if it passes the row checks, has two or more rows, stays at
or below 25% risky length and keeps the minimum between **every** pair of finished rows, tips included.
Gaps can still be wider. A minimum distance between row centrelines does not account for tree growth.
See `attempts` for any extra trial left out and the reason.

The comparison and each plan's `layout` in `result/plan.json` measure all retained rows together. A sample counts
as within target if at least one side faces another row and every measured side is within tolerance. A narrow side
takes precedence over a wide one. Gaps above the target that cross over 0.5 m of excluded ground are ignored.
Shares use all row length, including
places with no measured side. The separate minimum distance includes row tips and excluded ground. It is empty if
there is no pair within twice the target.

`used_points` lists the chosen keypoints or guide points whose groups kept at least one row. `from_guides_m` sums
the rows of those groups, including offsets. A line on the map through a point is a guide. A group can lose every
row during fitting, in which case the point is in `unused_points`.

### Check why one drawing survived

The `parallel` layout tries two styles each for Parallel rows and Wider alleys, and uses the rules in the next paragraph.
The rest of this section is about the `water` layout.

The planner tries two styles each for Parallel rows, Water first and Wider alleys. If both styles of a
layout fail the row checks it tries a smoother pair. Minimum gap uses the selected Water first
style once. Among passing drawings it keeps those at or below 25% risky length if any qualify. Within
95% to 100% of the longest remaining length it prefers the smaller risky share, then the longer
drawing. If every drawing fails, the one with the fewest reported problems is a draft.

For a Water first drawing with some risk or a failed check, the planner can also try one shallow
grade. This experiment lowers the guide contours by 0.2 m for every 100 m farther from the valley.
It leaves the terrain and slope limits unchanged and measures the actual rows again. A trial with
more risky length as a share of the total cannot replace a passing Water first drawing. Set
`"guidelines.skew_pct": 0` under `expert.settings` to keep the guides level. Any explicit grade,
including zero, takes precedence. A grade above the site's limits is never tried automatically.

**Without local fitting** is a comparison with the same grade. The planner tries it when the
locally fitted drawing won the graded Water first layout and both styles passed on level guides
at the same smoothing, at or below 25% risk and within 5% of each other in total length.
The extra drawing must pass the row checks and the risk limit. It must improve total length
or risky share without worsening the other, losing planting sites or reducing the share at target
spacing. The tree count does not apply to subsoiling. The minimum distance between rows must reach
the smaller of the previous closest spacing and the target minus tolerance.

If a previously used point loses all its rows, the title and `lost_points` name it. This rules
out an automatic recommendation. Check these points before choosing this drawing manually.
Otherwise it can represent Water first in the recommendation.
Both the original Water first and Minimum gap drawings remain available when they passed.
Use `--plan unfitted` to read the extra drawing when present.

If no usual drawing qualifies and the graded trial meets the water limit but fails the row checks,
the planner may try the same grade with narrower groups and local repairs. It limits parallel
offsets to two row spacings on either side of a guide (`-narrow`), then one (`-single`). These trials
need a positive headland, headland rechecking and a larger, unfixed offset limit. Each trial must
pass both checks. The second cannot replace a passing first trial with a higher risky share.

Only on these retries, if local fitting cannot smooth a single end bend, the planner can shorten the row and reserve
the full approach to a new headland. It does so only if the outer fragment is too short for a
row and enough length remains. It rechecks the curve on the row, the approach and both together.
On all locally fitted plans the planner can move a new row end farther in along the row to
leave the full approach clear. It releases the space of rejected pieces and retries neighbours.
If the remaining pieces block one another, the planner first drops a piece that also
failed the gradient check on its own. It breaks ties by dropping the last in design order.

Moving a row end changes which stretches the gradient check measures. Where a row must also
serve as a rip, the planner checks the remaining row against the p90 and maximum gradient limits
before reserving the approach. It tries moving the last new end farther in, keeping the minimum
row length. If both ends are new and this fails on gradient, it tries them in reverse order as well.
If none of the clear approaches it tries leaves an acceptable gradient, it drops
the piece and records `gradient_p90` or `gradient_max`. These are local choices in design order.
The planner does not try every combination of end positions. The full set of checks still runs
on the resulting drawing.

`approach_trim_m` measures cuts for headland space. For a surviving piece, `gradient_trim_m`
counts any further cut from the first clear position to the first one that also passes the
gradient check. The reason records the limit missed at that first clear position. If the planner
rejects a whole piece for its gradient, the total includes its full length, counting it only once.
After export, each new approach must still
fit the saved headlands over its full length and width, including after subtracting nearby
row strips. The check uses the narrower headland width for infill rows. Look for `inward_m`
and `turn_area_ok` under `local.new_ends` in the trial's `summary.json`. This checks space
on the drawing. Check the actual turning manoeuvre with the implement on site.

Look at `attempts` in `result/plan.json` for each grade, length, risky share and row check. `kept`
means the drawing appears on the map. Only `recommended` identifies the planner's first choice.
Ripping risk combines steep stretches and stretches leading towards a valley, counting overlap once.

### Find places to check after rain

Open a valley profile on the map page to see the selected keypoint against the measured heights.
Distances start at the top of that profile. The vertical scale is stretched. The note below the
chart flags missing heights at either end. Check the change of slope on site, especially where
valleys meet.

Purple rings on a passing drawing mark dips in a tree row or a ripped line. The terrain must rise on both
sides by at least 0.3% on average over half the slope window. At the default 15 m each way, this
is only 4.5 cm. On a flat bottom the marker prefers the centre. If that fails it checks other
positions along the bottom for a sufficient rise both ways. Height errors alone can cause a
signal. Short rows, the ends of rows and gaps in the terrain can leave dips undetected.
A low point says nothing about how water leaves across the row.

Orange dots on the map mark places where water may slow and gather. They are another measure than the purple
rings. Measured over the whole slope window (30 m by default), the row stops falling and starts rising at the
dot, each by more than `metrics.deadband_percent`. A change that small can be survey noise. The measure leaves out
half a window at each row end and rows shorter than the window. The map leaves out dots within 15 m of a dot
already shown, and within 15 m of a main valley line, where water gathers anyway. A dot does not show that water
will stand.

Open the list under the map for distances along each row, measured from its first vertex. The
`row_lows` layer of the plan GeoPackage holds the same points in the project CRS when any are
found. `left_rise_m` is the rise towards the start and `right_rise_m` towards the end. These field
checks leave the red stretches and every machine limit unchanged.

### Compare runs after an update

The bottom of the map shows the first twelve characters of two SHA-256 hashes. The first identifies
the installed planner scripts at the start of the run. The second identifies the defaults file that
the planner read. See `planner` in `result/plan.json` for the full hashes and Python, GDAL and package
versions. To reproduce a run, also keep your inputs, answers, settings and decisions.
