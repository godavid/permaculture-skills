#!/usr/bin/env bash
# Runner of the simulation scripts:
#   bash <skill>/scripts/run.sh compare_plans keyline-plan --soil loam --out rain
#   bash <skill>/scripts/run.sh simulate task.json --target runs/first
#   bash <skill>/scripts/run.sh --test [pytest arguments]
# Every script carries its own pinned package versions; nothing is installed system-wide.
set -euo pipefail

SCRIPTS="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
export PYTHONDONTWRITEBYTECODE=1

if [[ $# -eq 0 ]]; then
  echo "Usage: bash run.sh <script> [arguments] | bash run.sh --test [pytest arguments]" >&2
  exit 1
fi
if [[ "$1" == "--test" ]]; then
  shift
  exec uv run --quiet --no-project --python 3.12 \
    --with "numpy==2.5.5,scipy==1.18.1,rasterio==1.5.2,pyogrio==0.13.0,shapely==2.2.0,geopandas==1.2.0,pandas==3.1.2,pyproj==3.8.0,affine==3.0.1,pytest==9.2.0" \
    python -m pytest -p no:cacheprovider -q "$SCRIPTS/../tests" "$@"
fi
name="${1%.py}"
shift
if [[ ! -f "$SCRIPTS/$name.py" ]]; then
  echo "Error: no such script: $name. Use compare_plans, rain_matrix or simulate." >&2
  exit 1
fi
exec uv run --quiet --script "$SCRIPTS/$name.py" "$@"
