# Benchmark

`bash benchmarks/keyline/run.sh` draws plans for made-up terrains, checks them and lets the same storm fall on them. It prints one
table. Run it on `main` and on your branch, and compare.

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

The terrains are formulas (`terrains.py`), so everyone gets the same ones and no land is exposed. They are simple. A gain here
is a reason to look at real terrain, not a proof. Real test sites with open data are welcome as a script that downloads them.
