# The rain matrix: a table of cases

One soil and one storm cannot show how much those assumptions move the result. `rain_matrix` runs every plan under a
small matrix of assumptions and writes one table of cases. It is a comparison on a model, not a forecast. **The table
names no winner**; [the reason](#why-the-table-names-no-winner) is below.

```bash
bash <skill>/scripts/run.sh rain_matrix keyline-plan --soil loam --rain 40 60 --minutes 60 --out rain-matrix
```

`keyline-plan` is the output folder of `make_plan`. The results go to a new folder: `cases.md`, `cases.json`,
`task.json` and the simulator's `outcome.json`.

## The matrix

| Assumption | Values |
|---|---|
| Soil | The class given with `--soil`, the next coarser class and the next finer class by conductivity (Rawls, Brakensiek and Miller 1983, Table 2, as in `compare_plans`). A class at the end of the scale has one neighbour. Two classes with the same conductivity are not neighbours of each other. |
| Moisture at the start | Moist and wet. |
| Storm | Every depth after `--rain`, each `--minutes` long, with the design profile of `compare_plans`. Each storm starts on its own day. |
| Ripping | The slot with infiltration twice as fast in the strip, and the slot alone (state names ending in `-slot`). |

A case is one soil state under one storm, named `soil-moisture[-slot].storm`, for example `loam-wet-slot.storm-40`.
Three soils give 12 cases per storm. All plans share one grid and one task.

## What is written

`cases.md` and `cases.json` hold the water gained over untreated land: infiltration of the plan minus infiltration of
the first plan, in m³ over the whole area, in the same case.

- One row per case (soil, moisture, storm, ripping assumption) and one column per plan. A negative gain is
  also marked in words: in that case the plan took in less water than untreated land.
- Per plan, the smallest and the largest gain, each with its case.
- The run setup, and the valley segments that may bring water in from outside.
- In `cases.json`, per case, the water that the model let in from outside (`influx_m3`).

## Options

- `--rip-budget-m N` gives every treated plan the same N metres of ripping. The length that the model can rip on each
  plan is printed first, rounded down to 0.1 m, so a printed length is always a length that the plan can give. A plan
  with less than N metres is left out and named, with its length.
- `--geometry-only` ignores the "do not rip" stretches of every plan. Use it for a second run that compares the
  drawings alone: a plan that is mostly "do not rip" would otherwise pull the shared length down to almost nothing.
  `cases.md` marks such a run as a model comparison, not a ripping plan. Do not rip by it.
- `--outcome runs/first/outcome.json --out cases` tables a finished `simulate` run of any task, with soil rasters too.
  The first plan of that run is the reference. Nothing is simulated, so the options above are refused with it. Every
  case stays in the table. A design folder may be given too, to read its landform report; it must exist.

  What ripping does in a case is read from the `task.json` beside the outcome: a strip has a slot when
  `cross_section_m2` is above 0, and faster or slower infiltration when `multiplier` is not 1. States with neither are
  labelled "both effects off". Without that file, only state names ending in `-slot` or `-none` (as in `compare_plans`)
  are labelled. A state whose name does not end in `moist` or `wet` stands whole in the soil column.

  If the folder holds the `cases.json` of a matrix run, the facts of that run are carried over: the plan titles and
  their "(draft)" mark, the possible inflow segments, the changed-grid note, the `--geometry-only` mark, the fixed
  length and the plans left out. A `cases.json` of another run than the outcome is refused. A design folder does not
  erase the inflow segments carried over: without a landform report they are kept, and a folder whose report lists
  other segments is refused.

  Without a `cases.json`, the table does not say that the plans of the run had a fixed length (`rip_budget_m`), used the
  fewest pieces (`fewest_rip_pieces`) or were drafts. Say so yourself when you show such a `compare_plans` run this way.

## Outside water

A matrix run lets no water in from the land above. `cases.md` names the valley segments that
`base/report/02-landform.json` of the design run lists as possible inflow (`catchments.possible_inflow_segments`), or
says that the file is missing. The gains can differ where that water arrives. For a known catchment, write your own task
with `terrain.outer` ([task-file.md](task-file.md)), run it with `simulate` and table it with `--outcome`. `cases.md`
then names the cases in which the model let water in, and says so if it let none in during the others.

## Why the table names no winner

A rule was tried that named one plan of a pair when it gained more water than the other in every case. Gains that
differed by under 5 % of the larger one, or by under 0.001 m³, counted as equal. Its limits and the tests below were
fixed before the code was written. Two tests failed, so the rule was dropped. No other rule, score or ranking takes its
place.

### A plan with half the rows

On the benchmark terrain `one_valley` (2 m cells, loam with its neighbours, 40 mm in 60 minutes, 12 cases), the
recommended plan was compared with the same plan with every second row removed. The full plan had to gain more in every
case. It gained more in 7 cases and the halved plan in 5. The gain of the full plan minus the gain of the halved one ran
from -1.98 to +6.68 m³.

The reason shows in the cases: with the slot alone, without faster infiltration, ripping can lose water against
untreated land, and half the ripping then loses less. So more ripping does not mean more water in every case.

On the two invented lands of the next test (a tilted plane and a tilted valley, 1 m cells, loam and sandy loam, 40, 60
and 100 mm), the full plan gained more than the halved one in every case. The outcome depends on the terrain.

### A plan moved by half a cell

A plan was compared with its own copy moved sideways by 0.5 m, less than one model cell. It must never come out as the
winner. The move was half a cell on the tilted plane and the invented valley (1 m cells), and the plan did come out as
the winner in 10 of 12 blocks of land, soil and storm. On `one_valley` (2 m cells) the move was a quarter of a cell,
and it did not.

| Land | Soil | 40 mm | 60 mm | 100 mm |
|---|---|---:|---:|---:|
| Tilted plane | loam | 11 (1 equal) | 12 | 12 |
| Tilted plane | sandy-loam | 8 (2 equal, 2 less) | 12 | 12 |
| Tilted valley | loam | 12 | 12 | 12 |
| Tilted valley | sandy-loam | 12 | 12 | 12 |

Each figure is the number of cases, out of 12, in which the plan gained more water than its moved copy. Both directions
of the move gave the same figures. The blocks were run with four straight rows. The two moved copies both
lie across a cell edge, while the original strips lie inside one row of cells.

So the position of a row inside a cell alone can put one plan above another in every case. The test rows were straight
and parallel to the grid, which is the worst case; a curved row crosses the cell edges at many places. No run has
measured how much that helps.

## What it cannot tell

- The table does not list new flow along ripped strips, as `rain.md` of `compare_plans` does. Before a field decision
  run `compare_plans` with the chosen soil and storm and read that list.
- The matrix varies soil class, moisture, storm depth and the infiltration effect of ripping. It keeps the storm
  profile, the strip width, the roughness and the grid. The gains can change with any of them.
- Soil values are class averages; a field differs from them by a factor of several.
- Everything in [model.md](model.md) under "What it cannot tell" applies.
