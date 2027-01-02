# Benchmark

`bash benchmarks/keyline/run.sh` draws plans for made-up terrains, checks them and lets the same storm fall on them. It prints three
tables. Run it on `main` and on your branch, and compare.

```bash
bash benchmarks/keyline/run.sh              # drawing and rain
bash benchmarks/keyline/run.sh --no-rain    # drawing only
```

## Compare a branch with main

Save standard output to a separate file for each run. Progress messages stay on standard error. Check that
both runs finished successfully before comparing the files.

```bash
# From the repository root on main
reports=$(mktemp -d)
bash benchmarks/keyline/run.sh > "$reports/main.md"

# From the repository root on your branch, in the same shell
bash benchmarks/keyline/run.sh > "$reports/branch.md"
python3 benchmarks/keyline/compare.py "$reports/main.md" "$reports/branch.md"
```

The comparison needs both full reports in the current three-table format. It accepts older reports with just
**East-west** and **Contours** in the last table. If **Single keyline** appears for one terrain, the report
must include it for every terrain. Reports with fewer tables or different columns need a fresh run.
Use `--no-rain` on both runs to compare drawings only. If just one run includes rain, the comparison shows
the missing values as `–` and skips the subtraction for those measures.

Plans match by terrain and name. The comparison tracks the recommendation star separately.
The comparison lists added and removed plans and changes in all three tables. Row counts, total row lengths and
risky shares show the second value minus the first. The tables round lengths to whole metres and risky shares to
0.1 percentage point. A change from 2.4% to 5.8% is +3.4 percentage points. Smaller changes can disappear in
rounding. Differences alone do not cause an error. A missing table, incomplete row or duplicate plan does.

## Read the tables

| Column | Better |
|---|---|
| Passed | yes |
| Row length, longest row | longer |
| Risky: share of row length that is too steep or leads water towards a valley | lower |
| Soaked in: extra infiltration against the same land without ripping | higher |
| Unevenness: change against no ripping | lower |

The second table checks keypoint placement once per terrain. Each formula flattens along an east-west line.
The distance is the mean absolute north-south distance from the selected profile points (A) to that line.
The counts show missing selections. An empty selection has no distance.

**Random sample** gives the mean distance for a uniformly chosen sample along the same valley profile, averaged
over the same valleys. It uses every in-field sample below the steepest point (C), outside the valley mouth,
with a full gradient window on each side. This is an exact average over samples, so repeated runs agree.
The comparison tests one known change of slope. Other features in the bent valley may also affect the gradient.

The last table measures three reference patterns on each synthetic square. **East-west** and **Contours**
start at the centre and use the same points at the requested spacing along a north-south line. One draws
east-west rows. The other traces the ground contour through each point. For a contour that leaves and
re-enters the square, only the piece at the point counts.

**Single keyline** uses the keyline variant the planner selected for the first A point in
`decisions.keypoints.value`. A change in point selection or order can change this reference too.
The benchmark keeps this line and draws parallels on both sides at whole multiples of the row spacing.
Each offset starts from the original line, without extending, smoothing or fitting it again. The benchmark
stops if the selected keyline is missing, ambiguous or unusable.

All three patterns leave half a machine width at the boundary, trim a headland at each end and drop short
pieces. Each remaining piece of the single keyline and its offsets counts as a row. The benchmark uses
the planner's own slope and water direction checks on the working terrain.

Compare risky length with the closest distance between any two retained rows, including tips, and with the
count of rows below the machine's turning radius. Contours can come too close between the starting points.
These are geometric comparisons only. The references have no repairs, full field checks, recommendation or
rain result.

Each terrain is drawn twice: in the default `parallel` layout and, with "water layout" in its name, in the `water` layout.

The terrains are formulas (`terrains.py`), so everyone gets the same ones and no land is exposed. They are simple. A gain here
is a reason to look at real terrain, not a proof. Real test sites with open data are welcome as a script that downloads them.
