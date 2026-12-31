"""Build paired trials with different subsoiling in the upper and lower row spacings."""
import math

import geopandas as gpd
import numpy as np
import shapely

import analyse_landform
import common as k


def path_length(flow_net, is_inside, cell):
    """Longest upslope path inside the area, broken where it leaves or re-enters."""
    down = flow_net["down"]
    place = is_inside.ravel()
    length = np.zeros(down.size)
    w = is_inside.shape[1]
    for front in flow_net["levels"]:
        u = front[place[front] & (down[front] >= 0)]
        u = u[place[down[u]]]
        v = down[u]
        separation = cell * np.hypot(v//w-u//w, v%w-u%w)
        np.maximum.at(length, v, length[u]+separation)
    outcome = length.reshape(is_inside.shape)
    outcome[~is_inside] = np.nan
    return outcome


def groups(dem, usable, length, pairs, lines, separation):
    """Area and median path length. At equal distance the sorted row-pair ID decides."""
    place = k.rasterize_it(usable, dem) & np.isfinite(length)
    i, j = np.nonzero(place)
    x, y = dem.transform @ (j+.5, i+.5)
    pairs = sorted(pairs)
    geom = [g for p in pairs for g in lines[p]]
    seq_no = np.repeat(np.arange(len(pairs)), [len(lines[p]) for p in pairs])
    index = shapely.STRtree(geom)
    label = np.full(len(i), len(pairs))
    for a in range(0, len(i), 8192):
        point_item = shapely.points(x[a:a+8192], y[a:a+8192])
        (m, n), d = index.query_nearest(point_item, max_distance=separation, return_distance=True)
        # The spatial index may return hits based on the bounding box.
        reason = d <= separation
        np.minimum.at(label, a+m[reason], seq_no[n[reason]])
    paths = length[i, j]
    metrics = []
    for n, (first, other) in enumerate(pairs):
        value = paths[label == n]
        if len(value):
            metrics.append(dict(row_a=first, row_b=other, cells=len(value),
                              path_m=float(np.median(value)), area_m2=len(value)*dem.cell**2))
    if len(metrics) < 2 or len({x["path_m"] for x in metrics}) == 1:
        raise ValueError("Splitting in half needs two measurable row spacings with different upslope path lengths.")
    metrics.sort(key=lambda x: (x["path_m"], x["row_a"], x["row_b"]))
    total_sum = np.cumsum([x["cells"] for x in metrics])
    # Row spacings with the same median are not split apart.
    places = [n for n in range(1, len(metrics)) if metrics[n-1]["path_m"] < metrics[n]["path_m"]]
    boundary = min(places, key=lambda n: abs(2*total_sum[n-1]-total_sum[-1]))
    for n, x in enumerate(metrics):
        x["part_no"] = "upper" if n < boundary else "lower"
    return metrics, (len(i)-total_sum[-1])*dem.cell**2


def pick(base, dense, metrics, part_no, tolerance):
    """Select whole row spacings. The original IDs stay traceable."""
    if part_no not in ("upper", "lower"):
        raise ValueError("The denser spacing must go to 'upper' or 'lower'.")
    denser = {(r["row_a"], r["row_b"]) for r in metrics if r["part_no"] == part_no}
    rows = []
    for title, df in (("base", base), ("dense", dense)):
        for r in df.to_dict("records"):
            if ((r["row_a"], r["row_b"]) in denser) == (title == "dense"):
                rows.append(dict(r, origin=title, original_id=r["id"], id=f"m{len(rows)+1:04d}"))
    if not rows:
        raise ValueError("No trial pass is left.")
    new = gpd.GeoDataFrame(rows, geometry="geometry", crs=base.crs)
    # Every pass is measured with its own spacing, so for a pair the larger one decides.
    pass_spacing = new.pass_spacing_m.to_numpy()
    separation = k.minimal_dists(new.geometry.array, max(pass_spacing)+1)
    tight = separation < pass_spacing - tolerance - 1e-6
    if tight.any():
        raise ValueError(f"A merged pass comes too close to its neighbour: {new.id[tight].iloc[0]}.")
    return new


def bisect(dem, cfg, boundary, free_area, base, dense, part_no):
    """On the step 02 network, without measured rain and without simulation results."""
    sigma = k.value(cfg, "landform.smoothing_sigma_m")
    z = analyse_landform.normalized_gauss(dem.z, sigma/dem.cell)
    flow_net = analyse_landform.drainage_net(z, dem.cell)
    is_inside = k.rasterize_it(boundary, dem) & flow_net["valid"]
    length = path_length(flow_net, is_inside, dem.cell)
    lines = {}
    pairs = []
    for df in (base, dense):
        pairs.append(set())
        for r in df.itertuples():
            par = r.row_a, r.row_b
            pairs[-1].add(par)
            lines.setdefault(par, []).append(r.geometry)
    shared = pairs[0] & pairs[1]
    if len(shared) < 2:
        raise ValueError("The two pass spacings have fewer than two row spacings in common.")
    strip_zone = k.value(cfg, "pattern.row_spacing_m")/2
    metrics, left_out = groups(dem, free_area, length, shared, lines, strip_zone)
    tolerance = k.value(cfg, "metrics.row_spacing_tol_m")
    upper = pick(base, dense, metrics, "upper", tolerance)
    lower = pick(base, dense, metrics, "lower", tolerance)
    h = [math.fsum(df.length) for df in (upper, lower)]
    cell_area = {r: math.fsum(x["area_m2"] for x in metrics if x["part_no"] == r)
           for r in ("upper", "lower")}
    info = dict(denser=part_no, denser_pass_spacing_m=float(dense.pass_spacing_m.iloc[0]), strip_m=strip_zone,
                upper_denser_length_m=h[0], lower_denser_length_m=h[1],
                difference_pct=200*abs(h[0]-h[1])/sum(h), area_m2=cell_area,
                unlabeled_m2=float(left_out), row_spacings=metrics)
    return (upper if part_no == "upper" else lower), info
