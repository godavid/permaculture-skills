"""Write a synthetic test surface to GeoTIFF, and its boundary to GPKG.

The surfaces:
  a – valley with a keypoint (--d0: 4 gentle, 10 strong; --pup: 3),
  b – plane slope (--s: 0.09),
  c – uneven slope (--ds: 0.02 gentle, 0.05 strong).
CRS EPSG:23700, E = 650 000 + x, N = 250 000 + y. The boundary is a rectangle 1 m inside
the raster (`boundary` layer, `id` = "H1").

Run from the project root:
  bash <skill>/scripts/run.sh synthetic_terrain --surface a --d0 10 --output data/a.tif \
      --boundary data/boundary.gpkg
"""
import argparse

import numpy as np

import common as k


def main(argv=None):
    ap = argparse.ArgumentParser(description="Synthetic test surface to GeoTIFF")
    ap.add_argument("--surface", required=True, choices=("a", "b", "c"), help="name of the surface")
    ap.add_argument("--d0", type=float, default=None, help="a: valley depth at the keypoint (m)")
    ap.add_argument("--pup", type=float, default=None, help="a: exponent of the valley head")
    ap.add_argument("--s", type=float, default=None, help="b: slope gradient (ratio)")
    ap.add_argument("--ds", type=float, default=None, help="c: change of gradient at x = ±240")
    ap.add_argument("--cell", type=float, default=1.0, help="cell size (m), default 1.0")
    ap.add_argument("--output", required=True, help="output GeoTIFF")
    ap.add_argument("--boundary", default=None, help="boundary GPKG (optional)")
    ap.add_argument("--quiet", action="store_true", help="final summary only")
    a = ap.parse_args(argv)

    parameters = {"a": {"d0": a.d0, "pup": a.pup}, "b": {"s": a.s}, "c": {"ds": a.ds}}
    p = {code_k: v for code_k, v in parameters[a.surface].items() if v is not None}
    for title in ("d0", "pup", "s", "ds"):
        if getattr(a, title) is not None and title not in parameters[a.surface]:
            k.exit_with(k.CODE_BAD_INPUT,
                    f"Error: the --{title} option does not apply to surface {a.surface}. Remove it.")
    if a.cell <= 0:
        k.exit_with(k.CODE_BAD_INPUT, "Error: the cell size must be positive.")

    f = k.synthetic_surface(a.surface, cell=a.cell, **p)
    f.write_grid(a.output)
    if a.boundary:
        k.write_gpkg(a.boundary, "boundary", [{"id": "H1"}], [k.synthetic_boundary()], k.LEVEL_CRS)
    ny, nx = f.z.shape
    print(f"Synthetic surface: {a.surface} {p or ''}, {nx} × {ny} cells, "
          f"{k.number(a.cell, 2)} m; z = {k.number(float(np.nanmin(f.z)), 3)}…"
          f"{k.number(float(np.nanmax(f.z)), 3)} m → {a.output}"
          + (f"; boundary → {a.boundary}" if a.boundary else ""))
    return k.CODE_DONE


if __name__ == "__main__":
    raise SystemExit(main())
