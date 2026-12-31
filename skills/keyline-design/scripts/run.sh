#!/usr/bin/env bash
# Runner of the keyline scripts. Run it from the project root:
#   bash <skill>/scripts/run.sh <script name without .py> --config <project file> [arguments]
#   bash <skill>/scripts/run.sh --test [test file …] [pytest arguments]
# Every run goes through `uv run` with pinned package versions; nothing is installed system-wide.
# The tests passed with these versions. When you update them, change the whole list at once
# and run all tests.
set -euo pipefail

SCRIPTS="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
TESTS="$SCRIPTS/../tests"
PYTHON_VERSION="3.12"
PACKAGES="numpy==2.5.5,scipy==1.18.1,shapely==2.2.0,rasterio==1.5.2,pyogrio==0.13.0,\
geopandas==1.2.0,scikit-image==0.26.0,pandas==3.1.2,pyproj==3.8.0,affine==3.0.1,\
attrs==26.1.0,certifi==2026.11.20,click==8.5.1,imageio==2.38.2,lazy-loader==0.6,\
networkx==3.7,packaging==26.4,pillow==13.0.0,pyparsing==3.3.3,python-dateutil==4.0.0,\
tifffile==2026.11.26,tzdata==2026.6"
TEST_PACKAGES="pytest==9.2.0,iniconfig==2.3.1,pluggy==1.7.0,pygments==2.21.0"

# Keep __pycache__ and .pytest_cache out of the skill folder.
export PYTHONDONTWRITEBYTECODE=1

run() {
  exec uv run --quiet --no-project --python "$PYTHON_VERSION" --with "$PACKAGES" "$@"
}

if [[ $# -eq 0 ]]; then
  echo "Usage: bash run.sh <script> [arguments] | bash run.sh --test [test file …]" >&2
  exit 1
fi

if [[ "$1" == "--test" ]]; then
  shift
  targets=()
  extra=()
  for a in "$@"; do
    if [[ "$a" == -* ]]; then
      extra+=("$a")
    elif [[ -e "$a" ]]; then
      targets+=("$a")
    elif [[ -e "$TESTS/$a" ]]; then
      targets+=("$TESTS/$a")
    else
      extra+=("$a")
    fi
  done
  [[ ${#targets[@]} -eq 0 ]] && targets=("$TESTS")
  run --with "$TEST_PACKAGES" python -m pytest -p no:cacheprovider -q \
    "${targets[@]}" ${extra[@]+"${extra[@]}"}
fi

name="${1%.py}"
shift
if [[ ! -f "$SCRIPTS/$name.py" ]]; then
  echo "Error: no such script: $SCRIPTS/$name.py. Check the name and try again." >&2
  exit 1
fi
run python "$SCRIPTS/$name.py" "$@"
