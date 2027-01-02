"""Three made-up terrains with a boundary and a site file each, for both layouts."""
import itertools
import json
from pathlib import Path
import sys

import geopandas as gpd
import numpy as np
import rasterio
from rasterio.transform import from_origin
import shapely

from reference import BREAKS, E0, N0, PAD, SIDE


def one_valley(x, y, change):
    """A valley that falls south and flattens halfway: the textbook keypoint."""
    fall = np.where(y > change, (y - change) * 0.05, (y - change) * 0.018)
    return 200 + fall + 0.03 * np.abs(x - 130) + 0.0001 * (x - 130) ** 2


def two_valleys(x, y, change):
    """Two unequal valleys with a ridge between them."""
    fall = np.where(y > change, (y - change) * 0.055, (y - change) * 0.022)
    return 200 + fall + 3.0 * np.sin((x - 15) / 260 * 4 * np.pi) + 0.006 * x


def bent_valley(x, y, change):
    """A valley that turns on its way down, with uneven ground."""
    axis = 130 + 45 * np.sin(y / 260 * np.pi)
    fall = np.where(y > change, (y - change) * 0.045, (y - change) * 0.02)
    return 200 + fall + 0.0006 * (x - axis) ** 2 + 0.12 * np.sin(x / 23) * np.cos(y / 31)


def main(folder):
    row, col = np.mgrid[0:SIDE + 2 * PAD, 0:SIDE + 2 * PAD].astype(float)
    x, y = col + 0.5 - PAD, SIDE + PAD - row - 0.5
    for shape, layout in itertools.product((one_valley, two_valleys, bent_valley), ("parallel", "water")):
        suffix = "" if layout == "parallel" else "_water_layout"
        out = Path(folder) / (shape.__name__ + suffix)
        out.mkdir(parents=True)
        z = shape(x, y, BREAKS[shape.__name__][0]).astype("float32")
        with rasterio.open(out / "dem.tif", "w", driver="GTiff", width=z.shape[1], height=z.shape[0], count=1,
                           dtype="float32", crs="EPSG:32633", nodata=-9999,
                           transform=from_origin(E0 - PAD, N0 + SIDE + PAD, 1, 1)) as dst:
            dst.write(z, 1)
        land = shapely.box(E0, N0, E0 + SIDE, N0 + SIDE)
        gpd.GeoDataFrame({"id": ["1"]}, geometry=[land], crs="EPSG:32633").to_crs(4326).to_file(
            out / "land.geojson", driver="GeoJSON")
        (out / "site.json").write_text(json.dumps({
            "name": out.name.replace("_", " "), "layout": layout, "boundary": "land.geojson", "terrain": "dem.tif",
            "use": "silvopasture", "machine": {"width_m": 3, "turning_radius_m": 6}, "row_spacing_m": 22,
            "tree_spacing_m": 5}), encoding="utf-8")


if __name__ == "__main__":
    main(sys.argv[1])
