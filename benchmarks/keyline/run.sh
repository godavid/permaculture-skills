#!/usr/bin/env bash
# Draws and measures plans on made-up terrains: bash benchmarks/keyline/run.sh [--no-rain] [output folder]
set -euo pipefail

HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
RAIN=1
PACKAGES="numpy==2.5.5,rasterio==1.5.2,shapely==2.2.0,geopandas==1.2.0,pyogrio==0.13.0,scipy==1.18.1,pillow==13.0.0,scikit-image==0.26.0,pyproj==3.8.0,pandas==3.1.2"
if [[ "${1:-}" == "--no-rain" ]]; then RAIN=0; shift; fi
OUT="${1:-$(mktemp -d)/benchmark}"
[[ -e "$OUT" ]] && { echo "Error: $OUT exists. Choose a new folder." >&2; exit 1; }

uv run --quiet --no-project --python 3.12 python -B "$HERE/test_reference.py"
uv run --quiet --no-project --python 3.12 python -B "$HERE/test_compare.py"
uv run --quiet --no-project --python 3.12 --with "$PACKAGES" python -B "$HERE/test_controls.py"
uv run --quiet --no-project --python 3.12 \
  --with "$PACKAGES" \
  python -B "$HERE/terrains.py" "$OUT"
for site in "$OUT"/*/; do
  echo "== $(basename "$site")" >&2
  # Code 2 means "drawn, but not passed": that belongs in the table.
  bash "$HERE/../../skills/keyline-design/scripts/run.sh" make_plan "$site/site.json" --out "$site/plan" >&2 || [[ $? -eq 2 ]]
  if [[ $RAIN -eq 1 ]]; then
    bash "$HERE/../../skills/keyline-simulation/scripts/run.sh" compare_plans "$site/plan" --soil loam --out "$site/rain" >&2
  fi
done
uv run --quiet --no-project --python 3.12 python -B "$HERE/table.py" "$OUT"
uv run --quiet --no-project --python 3.12 --with "$PACKAGES" python -B "$HERE/controls.py" "$OUT"
echo "Files: $OUT" >&2
