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
| `row_spacing_m` | Distance between rows, at least the machine width plus 0.5 m | a whole number of machine passes |
| `tree_spacing_m` | Distance between trees in a row | from the use |
| `rip_between_rows_m` | Also plan plough passes between the rows, this far apart | no passes between rows |
| `expert` | Fixed professional choices, see below | chosen by rule |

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
`bundle.*` settings. If the rows wave too much for the machine, set `bundle.straightness_m`: waves of this many metres
are halved, much shorter ones nearly vanish, and a value above 10 000 gives straight rows. They then fall more
steeply, so compare the risky length. Row spacing and machine size belong to the fields above, not to `settings`.
