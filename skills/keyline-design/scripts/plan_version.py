"""Identify the installed planner and its runtime without a Git checkout."""
from hashlib import sha256
from importlib.metadata import version
from pathlib import Path
import platform

import rasterio


def planner_version() -> dict:
    """Hash run.sh and all non-hidden .py files directly in scripts/, including this module.

    In filename order, each record is the UTF-8 filename, a NUL and the 32-byte SHA-256
    of the file bytes. Installation paths, metadata, subfolders and site data stay out.
    """
    scripts = sha256()
    for path in sorted(Path(__file__).resolve().parent.iterdir(), key=lambda p: p.name):
        if path.name == "run.sh" or (path.suffix == ".py" and not path.name.startswith(".")):
            if path.is_file():
                scripts.update(path.name.encode() + b"\0" + sha256(path.read_bytes()).digest())
    return dict(scripts_sha256=scripts.hexdigest(), python=platform.python_version(),
                gdal=rasterio.__gdal_version__, packages={name: version(name) for name in (
                    "numpy", "scipy", "scikit-image", "rasterio", "shapely", "pyproj",
                    "geopandas", "pyogrio", "affine", "pandas", "pillow")})
