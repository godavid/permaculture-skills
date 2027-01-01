"""Planner provenance travels with the installed scripts."""
from importlib.metadata import version
import json
import os
from pathlib import Path
import platform
import re
import runpy
from shutil import copyfile

import rasterio

import plan_version


def test_runtime_and_digest_only():
    info = plan_version.planner_version()
    assert re.fullmatch("[0-9a-f]{64}", info["scripts_sha256"])
    packages = ("numpy", "scipy", "scikit-image", "rasterio", "shapely", "pyproj",
                "geopandas", "pyogrio", "affine", "pandas", "pillow")
    assert json.loads(json.dumps(info)) == {
        "scripts_sha256": info["scripts_sha256"],
        "python": platform.python_version(),
        "gdal": rasterio.__gdal_version__,
        "packages": {name: version(name) for name in packages},
    }


def test_standalone_copy(tmp_path, monkeypatch):
    source = Path(plan_version.__file__).parent
    scripts = tmp_path / "copy" / "scripts"
    scripts.mkdir(parents=True)
    for path in sorted([*source.glob("*.py"), source / "run.sh"], reverse=True):
        target = copyfile(path, scripts / path.name)
        os.utime(target, (1, 1))
    monkeypatch.chdir(tmp_path)
    copied = runpy.run_path(str(scripts / "plan_version.py"))["planner_version"]
    original = plan_version.planner_version()
    assert copied() == original

    for name in ("__pycache__/common.pyc", ".scratch.py", "result/map.html", "plan.json", "grid.tif"):
        path = scripts / name
        path.parent.mkdir(exist_ok=True)
        path.write_bytes(b"unrelated")
    assert copied() == original

    for name in ("common.py", "make_plan.py", "plan_report.py", "run.sh"):
        path = scripts / name
        path.write_bytes(path.read_bytes() + b"\n# edit\n")
        assert copied()["scripts_sha256"] != original["scripts_sha256"]
        copyfile(source / name, path)
    assert copied() == original
    # Keep the sort order so only the filename changes in the digest.
    (scripts / "common.py").rename(scripts / "common_v2.py")
    assert copied()["scripts_sha256"] != original["scripts_sha256"]
