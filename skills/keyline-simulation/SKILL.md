---
name: keyline-simulation
description: Lets a rain storm fall on finished keyline plans on a computer model and compares how much water soaks in, how evenly, and how much runs off. Use it only when the user asks for a rain test, a runoff comparison, "which plan holds more water", or the effect of ripped lines, plough passes or small earthworks on infiltration. Needs a plan from keyline-design, or your own terrain and row files.
license: MIT
---

# Keyline simulation

Compares plans under the same rain, soil and terrain. It does not forecast the water on a real field.

Run it only when the user asks. Talk to the user in their own language and in plain words.

## Compare the plans of a keyline-design run

Ask two things; offer the default.

1. **What soil is it?** Sand, loam, clay or in between. If they do not know, let them wet a handful and roll it: it
   falls apart = `sandy-loam`, rolls to a short ribbon = `loam`, rolls to a long smooth ribbon = `clay-loam`.
2. **Which storm?** Depth in millimetres and length in minutes. The default is 40 mm in 60 minutes. A heavy storm that
   they remember, from a local rain gauge or weather service, is better.

```bash
bash <skill>/scripts/run.sh compare_plans keyline-plan --soil loam --rain 40 --minutes 60 --out rain
```

`keyline-plan` is the output folder of `make_plan`. It needs [`uv`](https://docs.astral.sh/uv/) and a C++17 compiler
available as `c++`, on Linux or macOS. A few hectares take minutes, a large farm longer. `rain.md` holds the result.

If grouping the elevation cells would leave gaps at the drainage rim, the comparison can try a different
alignment, then one finer grid. It does this only for groups of 2, 3 or 4 cells per side and only after the
ungrouped grid passes the coverage check. An alternative grid must also fit the tree positions and
ripped strips of every plan and have at most 60,000 cells inside the field. All plans share one grid,
selected before the storm runs.
Mention any change recorded in `rain.md`. A small difference can depend on the grid.

Keep the whole design folder together. The comparison checks the rows, passes and no-rip areas
against the measured files listed in `result/plan.json`. Each drawing's `summary.json` ties the
rows and passes to the work DEM, boundary, excluded ground and tree spacing. The comparison
checks spacing to the four decimal places in the measurement and places trees at the original
spacing. A fixed-length trial checks the same inputs before shortening the strips.
This check does not certify a new driving route or change which drawing the planner recommends.

If an older run did not record the measurement file and it is missing, the comparison warns
that it cannot check the site against the drawing. The layer count alone cannot tell whether
an exclusion moved. Older runs without checksums still need
the no-rip layer if they report risky length, including older separate lengths for steep and
valley-bound stretches. If the original planner did not make this layer, draw the plans again.
Otherwise restore the measured files before comparing rain.

Compare the gain over untreated land with the gain per kilometre actually ripped. A longer treatment can gain more
water in total but less per kilometre. To check what depends on the assumed infiltration rate, add `--sensitivity`.
This runs three times as many cases. It repeats both soil states with the slot alone (no faster infiltration), then
with both effects off. The last run should match untreated land. If the ranking changes with the slot alone,
check infiltration in the field before using it to choose a layout.

Use `--sensitivity` when comparing layouts to make a field decision. If only the main cases ran,
say that the assumed effect of ripping is untested.

A ditch or a bank changes the ground itself. Judge it only by its own run: model that earthwork
separately and compare it with a contour layout on the same soil under the same storm. A ripping
result cannot tell you how much water the earthwork holds, or where it overflows in a larger storm.

To test whether a plan gains more water just by ripping more ground, compare the same total length
on each treated plan. For example, add `--rip-budget-m 500` and choose a new output folder.
Choose a length that fits every plan after breaks and skips. Within each plan the model keeps the
same fraction from the middle of every eligible stretch. Tree positions stay fixed. Short fragments
are for comparison only and cannot be selected for verification. The same length can still take
different amounts of work in the field.

If many pieces become too short to use, compare that run with a second one using the same length,
soil and storm. Add `--fewest-rip-pieces` alongside `--rip-budget-m`. This version takes the
longest available pieces first and trims only those selected. Check the shortest piece, the spread
of infiltration and the flow off the site. Fewer pieces may concentrate the work in one place.
Before interpreting differences between the two allocations, check that both runs used the same
grid size and alignment: each call fits its grid independently, and a shift or cell-size change
that works with some strips can fail with others. Each `rain.md` records a grid fallback if one
was needed.
Neither comparison gives a driving or ripping route.

When the soil or the storm is uncertain, run every plan over the chosen soil and its two neighbours, moist and wet,
with and without faster infiltration:

```bash
bash <skill>/scripts/run.sh rain_matrix keyline-plan --soil loam --rain 40 60 --minutes 60 --out rain-matrix
```

It writes one table of cases and, per plan, the smallest and the largest gain. It names no winner, and neither should
you: a plan can lead in every case only because its rows lie differently on the model's cells. Read
[references/rain-matrix.md](references/rain-matrix.md) before you explain the table.

Report any change of sign and any difference with both effects off. When `rain.md` lists new flow
along a ripped strip, identify the plan and soil state and ask where that water goes. A smaller peak
at the field outlet does not settle whether the receiving ground can take the flow.

Tell the user:

- how much more soaks in than without ripping, in mm and as a share, and whether the plans really differ;
- what was assumed: average soil values, the ripped strip, no water from the land above, no water use by trees;
- that a difference of a few percent between plans is not a reason to choose one.

If the plans come out nearly equal, say so. Then choose by row length, work and turning, not by rain.

## Your own trial

For several soils, measured storms, run-on from above, plough passes, skipped stretches or earthworks, write a task file:
[references/task-file.md](references/task-file.md). What the model computes, and what it cannot tell:
[references/model.md](references/model.md).

```bash
bash <skill>/scripts/run.sh simulate task.json --target runs/first --maps
```

1. Always include the untreated land as the first plan.
2. Set the limits and put at least one storm aside (`"role": "verification"`) before you see any result.
3. Look for a better plan with the search storms only. Change one thing at a time and write down why.
4. Repeat the final pair with a smaller time step and another cell size. If the order changes, there is no winner.
5. Open the storms that you put aside once, at the end. If the gain does not hold there, it is not confirmed.

## Hard rules

1. Report losses as plainly as gains.
2. Never call a modelled gain a proven one. Only measurements on the land can do that.
3. Never use the model to size a dam, culvert, spillway or bank, or to judge flood or erosion safety.
