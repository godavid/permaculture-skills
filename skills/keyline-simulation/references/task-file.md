# The task file

A task is one UTF-8 JSON file. It names the terrain, the soil states, the rains, the plans to compare and the limits a plan must pass. All numbers in the example are invented. Replace them with your own data and record where each value comes from.

```sh
uv run --script scripts/simulate.py task.json --target runs/search-01 --maps
```

The simulator needs [uv](https://docs.astral.sh/uv/) and a C++17 compiler available as `c++`, on Linux or macOS. See [model.md](model.md) for what is computed and how a plan is kept.

## Rules for the whole file

- Paths are relative to the directory you run the command from, not to the task file.
- An unknown field, a missing required field or a repeated key stops the run.
- Names (of states, rains and plans) match `[a-z][a-z0-9-]{0,63}`: a lowercase letter first, then lowercase letters, digits and hyphens.
- A vector layer is written `file.gpkg|layer`. The file must be a standalone GeoPackage that is saved and closed: no `-wal` or `-journal` file beside it. Every layer uses the CRS of the DEM.
- A raster is a standalone, real-valued GeoTIFF. VRT files, symbolic links and hard links are refused. A `.msk` or `.aux.xml` sidecar (lowercase ending) stays with its raster; a sidecar may not change scale, offset, unit, grid, CRS or nodata.

## Top level

| Field | Required | Meaning |
|---|---|---|
| `version` | yes | The integer `1`. |
| `terrain` | yes | DEM, boundary and the geometry of the computation. |
| `states` | yes | At least one named soil and surface state. |
| `rains` | yes | Named rain events. |
| `plans` | yes | List of plans. The first one is the base that the others are compared with. |
| `limits` | yes | Thresholds a plan must pass. |
| `pause_s` | no | Smallest dry gap between a search rain and a verification rain, in seconds, 0 or more. Default 21600. |

Every state runs with every rain. One such pair is a case, named `state.rain`.

## `terrain`

| Field | Required | Unit, range and meaning |
|---|---|---|
| `dem` | yes | Ground elevation in metres. Single-band GeoTIFF, north up, square cells, projected CRS with metre units, no rotation, scale or offset. Elevation must be present inside the boundary and in the ring of cells around it. |
| `boundary` | yes | Polygon layer of the studied area. All its polygons are merged. A cell belongs to the area if its center is inside. The raster must reach at least one whole computation cell beyond the boundary on every side. |
| `window_m` | yes | Side of the squares used to measure how evenly water infiltrates, in metres. At least one computation cell. The squares are anchored at the origin of the CRS. Fix it before you see results. |
| `exclude` | no | List of polygon layers (roads, buildings, protected patches). They stay in the water balance, but no line, subsoiling or earthwork may touch them. Default: none. |
| `merging` | no | Positive integer. Blocks of `merging` × `merging` DEM cells are averaged into one computation cell. Default 1. |
| `offset` | no | `[column, row]` shift of those blocks in DEM cells, each from 0 to `merging` - 1. Default `[0, 0]`. |
| `outer` | no | List of `[easting, northing, area_m2]`: the points where water from outside enters, and the catchment area behind each, in m². Areas must not overlap each other. |
| `fitting_m` | no | Largest distance in metres over which an `outer` point is moved to the center of the nearest rim cell. 0 or more, default 0. Points that land in the same cell add up. |
| `strip_spacing_m` | no | Length of the water stores along a subsoiled line, in metres, at least 0.001. Default: the DEM cell size. Not used with `"flow": "diffusive"`. |
| `half_spacing` | no | `true` shifts the inner store boundaries by half a spacing. Use it to test sensitivity. Default `false`. |

## `states.<name>`

| Field | Required | Unit, range and meaning |
|---|---|---|
| `k_mm_h` | yes | Effective hydraulic conductivity, mm/h. A number of 0 or more, or a raster path (below). |
| `suction_mm` | yes | Wetting-front suction head times the initial volumetric water deficit, mm. A number of 0 or more, or a raster path. |
| `outer_fraction` | yes | Share of the rain on the outer catchments that runs on, 0 to 1. Above 0 needs `terrain.outer`. |
| `dt_s` | yes | Longest time step, s. Above 0. |
| `after_rain_s` | yes | Dry time simulated after the last rain block, s. 0 or more. Zero-rain blocks already in the rain series come on top. |
| `microrelief_mm` | yes | Depth of water held by small surface hollows before it moves, mm. 0 or more. |
| `manning` | yes | Manning roughness of the surface, s/m^(1/3). Above 0. |
| `width_m` | yes | Width of the subsoiled strip, m. Above 0. Also needed for plans without subsoiling. |
| `cross_section_m2` | yes | Open cross-section of the slot that water can fill, m². 0 or more; 0 means no storage in the slot. |
| `multiplier` | yes | Factor on the conductivity inside the strip. 0 or more; 1 leaves it unchanged. |
| `conducts` | yes | `true` or `false`: whether water moves along the strip from store to store. |
| `strip_n` | no | Manning roughness of the slot. Above 0, default 0.035. |
| `side_m_s` | no | Exchange velocity between surface and slot, m/s. Above 0, default 0.2 × √0.005 ≈ 0.01414. An assumed coefficient. |
| `max_infiltration_mm` | no | Upper limit of cumulative infiltration per event, mm. 0 or more, or `null` for no limit (default). |
| `k_factor` | no | Factor on `k_mm_h` over the whole area. 0 or more, default 1. |
| `flow` | no | `"momentum"` (default) or `"diffusive"`, the simpler cross-check. All states of one task use the same one. |
| `rim` | no | `"slope"` or `"dry"`, see [model.md](model.md). Default: `"slope"` with momentum, `"dry"` with diffusive, which allows no other. |

A soil raster has one band, the same CRS, size and cell positions as the DEM (before merging), scale 1 and offset 0, and a value of 0 or more in every cell of the area. Its unit tag may be empty. If it is set, use `mm/h`, `mm/hr`, `mmh-1`, `mmh⁻¹` or `mm/hour` for conductivity, and `mm`, `millimeter` or `millimetre` for suction.

## `rains.<name>`

| Field | Required | Unit, range and meaning |
|---|---|---|
| `rain` | yes | List of `[duration_s, depth_mm]` blocks in time order. Duration at least 0.000001 s; depth 0 or more, the total of that block. At least one block has rain. Do not write 0 for missing data. |
| `role` | yes | `"search"`: used to compare and choose plans. `"verification"`: held back to check the chosen plan. |
| `starts` | yes | Start time, ISO 8601 with a time zone. |
| `source` | no | Free text: where the record comes from. |
| `total_mm` | no | Total depth. If given, it must equal the sum of the blocks. |

A search needs at least one search rain, a verification run at least one verification rain. Two events may not overlap in time or have the same intensity profile (trimming dry ends or splitting uniform blocks does not make a new one). A search rain and a verification rain are at least `pause_s` apart. Do not split one storm between the two roles.

## `plans[]`

| Field | Required | Meaning |
|---|---|---|
| `id` | yes | Unique plan name. |
| `subsoiling` | yes | `"none"`, `"tree_row"` (under the tree rows), `"row_spacing"` (the passes between rows) or `"everything"` (both). |
| `rows` | for `tree_row`, `everything` | Line layer of the tree rows: simple, open `LineString` features with a unique `id`. |
| `tree_spacing_m` | with `rows`, and only then | Distance between trees, m, at least 0.001. Tree sites start at the beginning of each line. They only sample the infiltration map; trees use no water in the model. |
| `passes` | for `row_spacing`, `everything` | Line layer of the passes between rows, same requirements as `rows`. |
| `skip` | no, only with subsoiling | Polygon layer. Subsoiling is left out of the parts of the lines inside it. |
| `rip_budget_m` | no, only with subsoiling | Total metres to rip on this plan, at least 0.001. Leave out to use all eligible stretches. |
| `fewest_rip_pieces` | no, requires `rip_budget_m` | Boolean. Use the fewest eligible pieces that can cover the length. Default false. |
| `metrics` | no, needs `rows` | `summary.json` written by the design tool `draw_variant.py`. Without it the geometry is unchecked and the plan is never kept. |
| `delta_m` | no | Earthwork: GeoTIFF of signed elevation change in metres on the DEM grid. Fill positive, cut negative, 0 elsewhere (never empty). |
| `earthwork_metrics` | no, needs `delta_m` | JSON report of the earthwork survey. Without it a plan with earthwork is never kept. |

Lines lie inside the boundary and cross no excluded area. With subsoiling, the full strip width lies inside the area, and two strips share no ground.

**Lines with interrupted subsoiling.** If the rows layer has a `rip_length_m` field, only the pieces in the layer `rips` of the same file are subsoiled. That layer has `row_id` and `length_m`. A file with a `rips` or `no_rip` layer but without `rip_length_m` is refused.

**Comparing the same length.** Give each treated plan the same `rip_budget_m`. The simulator first
applies the `rips` layer and `skip` mask. By default it shares the length between all remaining pieces of rows
and passes in proportion to their lengths. A piece keeps its middle, with equal cuts at both ends.
The full original lines must still clear the boundary and exclusions. The strip width is checked
where ripping actually remains, after fitting.
The original drawing and tree positions stay the same. The original geometry report cannot
certify the shortened treatment. A plan with `rip_budget_m` cannot be the baseline (first plan),
supply `metrics` or be kept as the chosen plan. The run stops if there is too little eligible
length or if fitting a strip changes the total by more than 1 mm
or 0.001%, whichever is smaller. The short pieces model a comparison, not new machine passes.

**Using fewer pieces.** Set `"fewest_rip_pieces": true` for each treated plan, or add
`--fewest-rip-pieces` to `compare_plans` with `--rip-budget-m`. After breaks and skips the
model pools the eligible pieces of rows and passes. It takes the longest first until they cover
the budget. Equal lengths keep input order. It keeps the same fraction from the middle of each
selected piece. For example, with 8, 4 and 3 m available and a 9 m budget, it uses 6 and 3 m
from the first two pieces. The plan in `outcome.json` reports `eligible_piece_count` before
selection and `nominal_piece_count` after it.

No smaller number of eligible pieces has enough length. The choice uses only the centreline
lengths, before strip fitting. It does not optimise water, guarantee a minimum working length or
count machine turns. A width or fitting failure stops the comparison, without trying other
combinations. Check whether the longest pieces cluster on one side of the site.

**Using `metrics`.** The report binds the plan to the files it was measured on, so keep them unchanged:

- `rows` is the layer `rows` of the measured pattern file, and `passes` the layer `passes` of its `passes.gpkg`. If the report has passes, give `passes` even when the plan does not subsoil them.
- `terrain.dem` is the working DEM of the design run, and the boundary and exclusions are the same shapes.
- `tree_spacing_m` equals the one in the report.
- If the report lists `landform.gpkg`, that file sits beside the pattern file.
- All plans with `metrics` share the design configuration, turning radius and machine width.

**Using earthwork.** Every changed cell lies fully inside the boundary and the water grid and outside the excluded areas. If cut and fill would cancel inside one merged cell, use a finer grid. List the same plan without `delta_m` and `earthwork_metrics` (all other fields equal, another `id`) before the earthwork plan: without that pair it is not kept. `terrain.dem` stays the original ground.

This repository has no tool that writes `earthwork_metrics`. The simulator reads `delta_sha256`, `source_sha256`, `source`, `cut_volume_m3` and `fill_volume_m3`. When the plan also has verified `metrics`, it reads `workable_inspection`, `adjustment.machine_width_value`, `places`, `places_count`, `piece`, `reasons` and `min_side_offset_m` too. `plan.py` is the exact definition.

## `limits`

All four are required numbers of 0 or more.

| Field | Meaning |
|---|---|
| `min_mm` | The infiltration averaged over the area, then over all cases, must rise by more than this, mm. |
| `min_cv` | The relative scatter, averaged over all cases, must fall by more than this (a plain difference, not a percentage). |
| `worsening_pct` | Largest allowed rise of each runoff and concentration measure in each case, percent. |
| `earth_m3` | Largest cut plus fill volume, m³. |

## Complete example

```json
{
  "version": 1,
  "terrain": {
    "dem": "data/dem.tif",
    "boundary": "data/area.gpkg|boundary",
    "exclude": ["data/area.gpkg|keep_out"],
    "merging": 2,
    "offset": [0, 0],
    "window_m": 10,
    "outer": [[500120.0, 5200310.0, 1500]],
    "fitting_m": 3,
    "strip_spacing_m": 2,
    "half_spacing": false
  },
  "states": {
    "dry-soil": {
      "k_mm_h": 4,
      "suction_mm": 12,
      "outer_fraction": 0.3,
      "dt_s": 5,
      "after_rain_s": 7200,
      "microrelief_mm": 2,
      "manning": 0.24,
      "width_m": 0.4,
      "cross_section_m2": 0.01,
      "multiplier": 2,
      "conducts": true,
      "strip_n": 0.12,
      "side_m_s": 0.014,
      "max_infiltration_mm": null,
      "k_factor": 1,
      "flow": "momentum",
      "rim": "slope"
    },
    "wet-soil": {
      "k_mm_h": "data/conductivity.tif",
      "suction_mm": "data/suction.tif",
      "outer_fraction": 0.6,
      "dt_s": 5,
      "after_rain_s": 7200,
      "microrelief_mm": 2,
      "manning": 0.24,
      "width_m": 0.4,
      "cross_section_m2": 0.01,
      "multiplier": 2,
      "conducts": true
    }
  },
  "rains": {
    "storm-a": {
      "role": "search",
      "starts": "2020-05-01T12:00:00Z",
      "source": "invented example",
      "total_mm": 9,
      "rain": [[600, 7], [450, 2]]
    },
    "storm-b": {
      "role": "verification",
      "starts": "2021-06-16T08:00:00+02:00",
      "source": "invented example",
      "rain": [[600, 13], [600, 9]]
    }
  },
  "pause_s": 21600,
  "plans": [
    {"id": "base", "subsoiling": "none"},
    {
      "id": "rows-only",
      "subsoiling": "tree_row",
      "rows": "gis/keyline/pattern.gpkg|rows",
      "tree_spacing_m": 4,
      "metrics": "gis/variants/a/summary.json",
      "passes": "gis/variants/a/passes.gpkg|passes",
      "skip": "data/area.gpkg|no_subsoiling"
    },
    {
      "id": "rows-and-passes",
      "subsoiling": "everything",
      "rows": "gis/keyline/pattern.gpkg|rows",
      "tree_spacing_m": 4,
      "metrics": "gis/variants/a/summary.json",
      "passes": "gis/variants/a/passes.gpkg|passes"
    },
    {
      "id": "with-hollow",
      "subsoiling": "everything",
      "rows": "gis/keyline/pattern.gpkg|rows",
      "tree_spacing_m": 4,
      "metrics": "gis/variants/a/summary.json",
      "passes": "gis/variants/a/passes.gpkg|passes",
      "delta_m": "gis/earthwork/delta.tif",
      "earthwork_metrics": "gis/earthwork/summary.json"
    }
  ],
  "limits": {
    "min_mm": 0.0001,
    "min_cv": 0.000001,
    "worsening_pct": 1,
    "earth_m3": 120
  }
}
```

## Commands and results

| Option | Meaning |
|---|---|
| `--target DIR` | Required. A new folder for the results. |
| `--maps` | Also write 14 GeoTIFF maps per plan and case, and `change-*.tif` with `change.json` against the base. Not allowed with `--continuation`. |
| `--continuation runs/search-01/outcome.json` | Add plans at the end of the list and keep the earlier measurements. Everything else, the program and the input files must be unchanged. |
| `--verification runs/search-02/outcome.json` | Run the base, the kept plan and its required earthwork pair on the verification rains. This locks the search. |
| `--diagnostics PLAN_ID` | With `--verification`, when no plan was kept: check one plan with good geometry and no earthwork. It cannot be accepted. |

The target folder holds `task.json` (a copy of the task) and `outcome.json`: all measurements per plan and case, the differences and reasons for rejection (`log`), the kept plan (`chosen`) and, after verification, `confirmed`. Verification also writes `finalization.json` into the search folder; after that the search cannot be continued.

If a folder named `event_log` exists in a parent of the target, a search refuses rains that are recorded there as verification rains (`*.rain.json` records). There may be only one such folder. This repository has no tool that writes the records.
