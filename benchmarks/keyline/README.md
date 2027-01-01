# Benchmark

`bash benchmarks/keyline/run.sh` draws plans for made-up terrains, checks them and lets the same storm fall on them. It prints three
tables. Run it on `main` and on your branch, and compare.

```bash
bash benchmarks/keyline/run.sh              # drawing and rain
bash benchmarks/keyline/run.sh --no-rain    # drawing only
```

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

The last table measures two reference patterns on each synthetic square. Both start at the centre and use
the same points at the requested spacing along a north-south line. One draws east-west rows. The other traces
the ground contour through each point. For a contour that leaves and re-enters the square, only the piece at
the point counts. Both leave half a machine width at the boundary, trim a headland at each end and drop short
pieces. They use the planner's own slope and water direction checks on the working terrain.

Compare risky length with the closest distance between any two retained rows, including tips, and with the
count of rows below the machine's turning radius. Contours can come too close between the starting points.
These are geometric comparisons only. The references have no repairs, full field checks, recommendation or
rain result.

The terrains are formulas (`terrains.py`), so everyone gets the same ones and no land is exposed. They are simple. A gain here
is a reason to look at real terrain, not a proof. Real test sites with open data are welcome as a script that downloads them.
