# What the simulator computes

The simulator follows one rain event over a grid of square cells: how much water infiltrates, how much leaves the area, and how much stays on the surface and in the subsoiled strips. It compares plans under identical conditions. It is a comparison tool, not a calibrated forecast.

The task format is in [task-file.md](task-file.md).

## The computation

Units are metres and seconds. A block of rain with depth `P` puts `P × (cell area + run-on area)` of water on each cell. Rain is uniform over the grid. Water from outer catchments arrives in the same cell and at the same time as the rain, with no delay.

**Start of an event.** The surface and the strips are empty and nothing has infiltrated yet. Initial soil moisture enters only through `suction_mm`. A dry pause inside a rain series does not reset the soil.

**Infiltration (Green-Ampt).** The wetting front is sharp. Under ponded water the capacity is `K × (1 + a/F)`, where `K` is the conductivity, `a` the suction parameter and `F` the water infiltrated so far. Before ponding, the supply sets the rate. The strip and the rest of a cell keep their own `F`. The strip uses `K × multiplier`.

**Surface flow (`momentum`).** Water moves across the four shared cell edges, never diagonally. Each edge keeps its unit discharge (m²/s) and applies a local-inertia approximation with implicit Manning friction, after [de Almeida et al. (2012)](https://doi.org/10.1029/2011WR011570), without the spatial acceleration term. Only water above the microrelief storage moves. The time step is the smallest of `dt_s`, the time left in the block and a wave-speed limit of `0.5 × cell / √(2 g h)`. An internal edge takes from one cell exactly what it gives to the other.

**Surface flow (`diffusive`).** The diffusive-wave Manning approximation, with its own simpler strips. Use it as a cross-check. Long time steps can cause artificial backing up.

**Rim.** Water that crosses the boundary is gone. With `"rim": "slope"`, where the original ground falls outward, that fall drives the outflow as if the slope continued. With `"rim": "dry"`, and on any flat or inward rim, the outside water depth is zero. Earthwork plans keep the original ground for this test, so that all plans share one rim.

**Subsoiled strips.** A strip is a chain of stores along the line. Each holds `length × cross_section_m2`. Surface water enters according to the water levels and `side_m_s`. The lower half of the slot only stores and infiltrates; the upper half also passes water to the next store (`conducts`), by a Manning formula over the sill between them. Only the ground actually covered by the strip width gets the treatment. The exchange between surface and slot is this model's own assumption; no measured coefficient stands behind the default.

**Checks.** Every run verifies that water in equals outflow plus infiltration plus storage, per step for the whole area and at the end per cell, within a relative tolerance of 1e-8. A run that does not close stops with an error.

## What is measured

| Measure | Meaning |
|---|---|
| `mean_mm`, `infiltration_m3` | Infiltration over the whole area. |
| `cv` | Relative scatter: area-weighted standard deviation of the mean infiltration of the `window_m` squares, divided by the area mean. Lower is more even. |
| `lower_quarter_mm`, `lower_tenth_mm`, `du` | Mean of the driest 25% and 10% of the area by squares, and the quarter divided by the mean. |
| `outflow_m3`, `peak_l_s` | Water leaving the area, and its largest 300 s moving average. |
| `loaded_m3`, `loaded_l_s_m`, `max_l_s_m`, `loaded_throughflow_m3`, `max_edge_peak_l_s_m` | Where water concentrates on the surface. `loaded_` is the mean of the most loaded 0.1% of cells. |
| `max_strip_peak_l_s`, `max_strip_throughflow_m3` | Largest flow carried along a strip. |
| `tree_mean_mm`, `tree_lower_tenth_mm` | Infiltration at the tree sites. Information only. |

The **Modelled rip pieces** table in `rain.md` lists each plan once. The model counts the separate pieces
of rows and passes left after rip breaks, skips and any length limit. It measures their centrelines
before fitting strips to the grid. Each piece counts once in the median, regardless of its length.
The plan records `nominal_subsoiling_m` (total), `nominal_piece_count`, `nominal_shortest_piece_m`
and `nominal_median_piece_m`. With no pieces the last two values are `null` and appear as dashes.
Equal totals can cover different numbers of pieces. Their ends alone cannot tell you where or how
often a machine turns, how many passes it makes or how long the work takes.

In `rain.md`, **Treated area** uses the cells inside the modelled land as the denominator. The momentum
model fits each strip after breaks, skips and any length limit. It rejects overlapping strips. Dividing
the area of the strip in each cell by its width gives a length. At the rim the model redistributes the
share in cells whose centres lie outside the grid mask among interior cells of the same store. Multiplying
the summed length (`subsoiling_m`) by the case's width recovers the treated area. The engine can trim
floating-point excess in full cells. The slot alone counts as treatment. With both effects off there is none.

**Change vs no ripping** is the change in `outflow_m3` divided by untreated outflow for the same soil,
storm and assumptions. The report uses unrounded volumes and omits the percentage when the untreated
volume rounds to zero whole cubic metres. Any outside catchment area (`outer_m2`) is separate from the
grid area. The model adds only the fraction of its rain specified by `outer_fraction`.

With `--maps` the maps show infiltration, final surface and strip water, maximum surface depth, time under at least 5 mm of water, outflow, throughflow, net flux, edge and surface peak discharge, strip throughflow and peak, and the net surface and strip exchange between cells. Gross throughflow counts the same water again in every cell it passes.

## When a variant is kept

The rule is: **total infiltration rises and relative scatter falls, no limit gets worse, and a reserved rain that was not used in the search confirms it.** There is no weighted score.

In detail, a candidate must pass all of these, both against the base (the first plan) and against the plan kept so far:

1. The mean infiltration, averaged over all cases with equal weight, rises by more than `min_mm`. Depth and volume may not move in opposite directions in any case.
2. The relative scatter, averaged the same way, falls by more than `min_cv`. A case with no infiltration has no scatter and blocks the candidate.
3. In no case does the lower quarter receive less.
4. In no case does peak discharge, outflow or any concentration measure rise by more than `worsening_pct`. Where the reference has no strip flow, any new strip flow above 0.000001 blocks the candidate and is reported for a check on site.
5. The geometry is verified by a `metrics` report, and cut plus fill stays within `earth_m3`.
6. With earthwork, it also passes against the same plan without earthwork.

Plans are tried in list order, so the order matters. The search does not find a proven optimum.

To continue or verify a saved search, use the same program version and environment that produced it.
The simulator checks the program files against the saved hashes, even for changes to reported measurements.

**Confirmation.** After the search, run `--verification`. The base and the kept plan run on the verification rains, which the search did not use, and the same conditions apply. If `confirmed` is false, the plan is not accepted and no second candidate is taken from those rains. Do not tune a new variant on a verification rain you have already seen. The program locks the search folder, but it cannot stop you from reusing a rain elsewhere.

## What it cannot tell

- Water available to roots, tree survival or growth: there is no evaporation, root uptake, drainage or recovery of soil moisture. A seasonal water balance needs another model.
- Flow below the surface, layered soils, perched water.
- Erosion, sediment, stability of earthworks, the sizing of culverts, banks or other structures, flood protection.
- Backwater from outside the area, or what the outflow does on neighboring land.
- The real outflow. Without measured runoff the numbers are not calibrated, and both rim options may miss the true value.
- Fast, shallow flow precisely: the local-inertia approximation is weaker at high Froude numbers (`froude_above_half`, `froude_above_one` report the volume share), and drying fronts and stepped terrain need care.
- Anything finer than the DEM. Small elevation errors move water paths, and a finer grid does not add survey accuracy.

A better area average can still hide local damage. Look at the difference maps along valleys, crossings and the outlet.

## Before you trust a difference

Repeat the base and the candidate with half the time step, another `merging` or cell size, a shifted `offset`, half-spaced stores, wetter and drier soil, a heavy storm, `cross_section_m2 = 0` and `conducts = false`. If the advantage changes sign, or is as small as these changes, treat it as unknown. Field evidence means separate events, measured outflow and soil moisture across the area.
