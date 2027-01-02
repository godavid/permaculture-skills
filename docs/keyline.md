# Design of the keyline skills

Two agent skills that turn a property boundary and a terrain model into a measured keyline plan.
Anyone should be able to use them without keyline training, and a designer should be able to
override every step.

## Decisions (owner, 2026-12-31)

1. Two separate skills: `keyline-design` draws and measures the plan. `keyline-simulation` runs
   rainfall over finished plans, and only when the user asks for it.
2. The user answers one round of plain questions. Then the skill delivers two or three measured
   plans with a recommendation. No professional decision blocks the run. The skill makes it, writes
   the reason on the plan, and an expert can override it.
3. If the user has no terrain model, the skill looks for an open national survey. Where only coarse
   data (about 30 m) exists, it delivers a sketch with valleys, ridges and keypoint candidates.
   It never draws rows on coarse data.
4. Improvements are made by people, by hand, and arrive as pull requests. This holds for the design
   skill and for the simulator, and for maintainers and outside contributors alike. There is no
   self-modifying loop.
5. Only the owner merges outside pull requests, after tests and measurement.
6. MIT licence. Everything is in English: text, code identifiers, file names, output. The skill
   answers the user in the user's own language.
7. Released as experimental. No claim that it beats a hand-drawn plan until that is measured.

## What the user is asked

| Question | Default if the user does not know |
|---|---|
| Where is the land? (boundary file, coordinates or a drawn outline) | none, required |
| What is it for? (silvopasture, orchard, alley cropping, subsoiling only) | silvopasture |
| What is the widest machine, and how tight can it turn? | derived from the use, stated on the plan |
| What must be avoided? (roads, buildings, pipes, wet or protected ground) | what the map shows, for the user to confirm |
| Row and tree spacing? | a multiple of the machine width, with the reason |

## How a run works

1. Get the terrain model and check resolution, coverage and noise.
2. Find valleys, ridges, catchments and slope classes.
3. Rank keypoint candidates and choose with a stated rule: the first significant flattening below
   the valley head that lies on workable ground and is not the valley mouth.
4. Draw the keylines, then bundles of parallel rows, turning strips and leftover wedges.
5. Redraw with the machine rules: full working width beside every row, every curve drivable.
6. Measure every row: slope, direction of flow, spacing, clearance, radius. Reject what fails.
7. Measure the whole length of every row again, ends included, for slope and water direction, and
   mark the risky stretches. Parallel rows, the default since 2027-01-02, are recommended with their risky share
   stated: the plough stays lifted there. In the water layout and for subsoiling, a plan with more than a quarter of
   risky length is never recommended.
8. Rank the plans and write the result: a map page, GeoPackage, KML, GPX and a stake-out table.
9. On request, from the finished plan: numbered rows, guidance lines for a tractor (ISOXML and Shapefile, not
   tested on a real display), the species of every tree with a nursery list, a drawing to print at a true
   scale, and two informational reports: how far the rows leave their level, and what the stated accuracy of
   the terrain model can resolve. None of them changes a row or a verdict.

The plan is a proposal. Levels are checked on site before anything is dug or planted.

## Repository

```
skills/keyline-design/       SKILL.md, scripts, config, references, tests
skills/keyline-simulation/   SKILL.md, scripts, references, tests
benchmarks/keyline/          shared test sites and the measurement that pull requests report
docs/                        this file
```

The skills run on their own. The simulation reads the files that the design skill writes.

## Before the repository goes public

- The English port gives the same geometry and the same water balance as the original.
- One full run succeeds on a site that the authors do not own, from open data.
- No personal data, private paths or private site data in any commit.
- The owner approves the change of visibility separately.
