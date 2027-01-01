"""Step 02: landform units.

From the working DEM this makes the valley lines, main valley lines, ridge lines, catchments
(primary land units), slope classes, excluded areas and the workable area.

Input: `R/work-dem.tif` (working DEM), `R/slope.tif` (slope %, step 01), `project.boundary`,
`project.excluded_layers`; keys: `landform.*`; decisions: `decisions.valley_threshold_m2`,
`decisions.secondary_valley_exclusion` (the higher-order valleys whose strip is excluded);
`keypoint.gradient_window_m`, `keypoint.a_significant_r_max`, `keypoint.mouth_dist_m` (only to
flag a flattening inside a strip).
Output: `K/landform.gpkg` (`valley_lines`, `valley_main_lines`, `valley_confluences`,
`ridge_lines`, `catchments`, `slope_classes`, `excluded_areas`, `workable_area`; only
`slope_classes` before the threshold decision), before the decision `K/landform-variants.gpkg`
(`valley_lines_k<threshold>`; a run after the decision deletes only its own, unchanged file),
`R/flow-accumulation.tif` (catchment area, m²), `R/valley-distance.tif` (distance to the nearest
valley line cell, m; NaN if there is no valley), `K/report/02-landform.json`, the `02-landform`
entry of the status file.
Exit code: 1 = bad input or a decision in the wrong form; 3 = `decisions.valley_threshold_m2`
is missing (the layers of the candidate thresholds are written), or there is a higher-order
valley and `decisions.secondary_valley_exclusion` is missing (all outputs are written, with no
strip excluded); 2 = the network or the coverage check fails; otherwise 0. Stops and unmet
conditions are listed in one place at the end of the output, with the key to write and an
example.

Run from the project root:
  bash <skill>/scripts/run.sh analyse_landform --config <config file>

Algorithm:
  1. Normalised Gaussian smoothing on the valid cells, standard deviation
     `landform.smoothing_sigma_m`.
  2. Drainage net (`drainage_net`), with no per-cell Python loop:
     a) depression filling by morphological reconstruction
        (`skimage.morphology.reconstruction`, erosion; the seeds are the grid edge and the
        cells next to nodata). This gives the Priority-Flood result (Barnes 2014), without
        epsilon;
     b) flat patches (inner cells with no lower neighbour): every cell of the patch drains
        towards the nearest draining cell at the same level (geodesic distance inside the
        patch, `skimage.graph.MCP_Geometric`; used instead of the small gradient of
        Barnes 2014);
     c) a D∞ (Tarboton 1997) facet for every sloping inner cell; edge cells (grid edge, next
        to nodata) are outlets;
     d) D8-LTD (Orlandini et al. 2003, λ = 1): every cell takes the one of the two vertices of
        its D∞ facet that keeps the lateral deviation carried from upstream smaller. The line
        then runs on the valley axis and not parallel to it (plain D8 fails this in a uniform
        valley);
     e) catchment area on the D8-LTD tree: Kahn topological walk on the D∞ graph, vectorised
        front by front (`np.add.at`); the order of the fronts is fixed.
  3. Valley cell: area ≥ threshold. Segments run from every source cell (no valley inflow) and
     confluence (≥ 2 valley inflows) down to the next confluence or outlet.
     Short and parallel side branches are dropped (`short_side_branches`,
     `landform.min_side_branch_m`): the source segments are taken in order of growing
     catchment; one is dropped if all its points are within `min_side_branch_m` of the rest of
     the network and it is not the last inflow of its confluence. Its cells leave the valley
     cells and the segments are built again, as long as there is a branch to drop.
  4. Strahler order on the segment graph; `primary` = order ≤ `landform.primary_strahler_order`.
     Main valley lines (`main_lines`): from every source segment downwards, as long as it is
     the inflow with the larger catchment at the confluence. So the trunk is one line from the
     valley head to the outlet and the side branches are separate main lines. ID: the `V` ID of
     the lowest member that crosses the boundary.
  5. Ridge lines the same way on the inverted (−z) terrain with `landform.ridge_threshold_m2`,
     with the side branches dropped.
  6. Catchments: the catchment of the own lowest cell of every primary segment (the cell before
     the confluence); every cell belongs to the nearest such cell downstream.
  7. Slope classes from `slope.tif` by `landform.slope_class_bounds_pct`.
  8. Exclusion: slope > `landform.exclusion_slope_pct` (without 8-connected patches
     < `landform.exclusion_min_patch_m2`) ∪ a buffer of `landform.secondary_valley_strip_m`/2
     around the valleys in `decisions.secondary_valley_exclusion` ∪ external layers ∪ an inner
     border of `landform.border_m`. The reasons are disjoint, in this order of priority:
     border, outer_layer, slope, secondary_valley (so the areas can be added).
  9. Workable area = boundary − excluded; coverage check: workable + excluded = boundary
     (±0.1%).
  10. `valley-distance.tif`: Euclidean distance transform from the cells of the written valley
     lines.
  IDs: lines by falling catchment area, ties by the E then N coordinate of the lower end
  (V1…, G1…); catchments in the order of their valleys.

Design notes:
  - Depression filling is morphological reconstruction plus geodesic resolution of flats, not
    a heap-based Priority-Flood with epsilon. It runs in seconds on 1–2 million cells and gives
    the same filled surface.
  - Flow direction is D8-LTD, not the steepest neighbour: every cell has one downstream
    neighbour, but the direction follows the D∞ slope direction. Plain D8 puts parallel lines
    several metres off the valley axis.
  - Slope classes and the slope exclusion use `slope.tif`. The extra smoothing here serves only
    the valley and ridge network (wheel ruts, T-9).
  - Valley and ridge lines are built on the whole working DEM (boundary + buffer); only the
    segments that cross the boundary are written, uncut, because a valley can arrive from
    outside (T-7). The Strahler order counts the whole network.
  - Short and parallel first-order branches are dropped before the Strahler order. On a DEM
    averaged from a finer source the valley axis can fall between two cell centres, and the
    flow splits into parallel branches 1–3 m off the axis; noise makes this worse, and the main
    valley would look higher-order.
  - The strip of a secondary valley is not excluded automatically, because the Strahler order
    depends on the threshold (H-31). The measured numbers of the higher-order valleys
    (catchment, length, gradient, strip area) are printed and reported, and only the strips
    named in `decisions.secondary_valley_exclusion` are excluded.
  - For every segment of a higher-order valley the output says whether the strip holds a
    flattening (a possible keypoint): a local minimum of the step 03 ratio r(s) (below / above,
    `keypoint.gradient_window_m`) on the long profile of the main line, with
    r ≤ `keypoint.a_significant_r_max` (`strip_flattening`). This is a preliminary measure: the
    profile runs on the valley line that starts at the threshold, not up to the valley head as
    in step 03, and there is no C filter. If it is in an excluded strip, a warning at the end
    says so: the exclusion applies to the rows, and the candidate stays in step 03, marked
    `in_excluded_strip`.
  - Before the decision a comparison table of the threshold variants is printed and reported
    (`threshold_table`): per threshold the number of segments and main lines, the shortest
    branch and the total primary length. Decide from this and the layers of
    `landform-variants.gpkg`.
  - The variants go to a separate file, which the run after the decision deletes, so
    `landform.gpkg` does not depend on the order of the runs.
  - The schemas of `valley_main_lines` and `valley_confluences` are defined here
    (`MAIN_LINE_SCHEMA`, `CONFLUENCE_SCHEMA`).
  - The ridge check is an informative number in the report (`ridge_fit`: the share of the
    common boundary of neighbouring primary catchments within 2 cells of a ridge line). It
    does not fail the step: the ridge threshold leaves the upper end of the divide without a
    ridge line.
  - If a catchment falls into several parts that touch only at corners, the largest part is
    written (the layer holds Polygons).
"""
import hashlib
import math
import sys
import time
import warnings

import numpy as np
import shapely
from scipy import ndimage
from shapely.geometry import LineString, MultiPolygon, Polygon

import common as k

STEP = "02-landform"
CONFIG_KEYS = ["landform.*"]
DECISION = "valley_threshold_m2"
DECISION_SECONDARY = "secondary_valley_exclusion"
DECISION_KEYS = [DECISION, DECISION_SECONDARY]
OVERLAP_COVERAGE_TOL = 0.001          # condition of the workable area: ±0.1%
RIDGE_DIST_CELLS = 2.0         # ridge check: ≤ 2 cells
EXCLUSION_REASONS = ("slope", "secondary_valley", "outer_layer", "border")   # order of the IDs
PRECEDENCE = ("border", "outer_layer", "slope", "secondary_valley")      # order used to make the reasons disjoint

# Fixed order of the D8 neighbours (row, column offset); the first one wins a tie.
NEIGHBOR = ((-1, -1), (-1, 0), (-1, 1), (0, -1), (0, 1), (1, -1), (1, 0), (1, 1))
ROW_OFFSETS = np.array([a for a, _ in NEIGHBOR], dtype=np.int64)
COL_OFFSETS = np.array([b for _, b in NEIGHBOR], dtype=np.int64)
LTD_LAMBDA = 1.0               # memory of D8-LTD (Orlandini et al. 2003)


# =========================================================================================
# Smoothing and drainage net
# =========================================================================================

def normalized_gauss(z, sigma_cells):
    """Normalised Gaussian smoothing on the valid cells only: G(z·m) / G(m); NaN stays NaN."""
    if sigma_cells <= 0:
        return z.copy()
    m = np.isfinite(z)
    zs = ndimage.gaussian_filter(np.where(m, z, 0.0), sigma_cells)
    w = ndimage.gaussian_filter(m.astype(np.float64), sigma_cells)
    output = zs / np.maximum(w, 1e-12)
    output[~m] = np.nan
    return output


def _shifted(pad, a, b, H, W):
    """The (a, b) neighbour of every grid cell, from the array padded by 1 cell."""
    return pad[1 + a:1 + a + H, 1 + b:1 + b + W]


def drainage_net(z, cell):
    """Drainage net (D8-LTD tree) after filling depressions and resolving flat patches.

    Input: z (2D float array, NaN = no data), cell (m). Output: dict:
      down (int64, H·W: flat index of the downstream neighbour in the tree, −1 = outlet or
      invalid),
      acc (2D, catchment area of the tree in m², NaN on invalid cells),
      levels (topological fronts: upstream cells first; valid for the tree too),
      breadth (2D bool: valid cell on the grid edge or next to nodata = outlet),
      valid (2D bool).
    """
    from skimage.graph import MCP_Geometric
    from skimage.morphology import reconstruction

    H, W = z.shape
    n = H * W
    valid = np.isfinite(z)
    pad_e = np.pad(valid, 1, constant_values=False)
    all_neighbors = np.ones((H, W), dtype=bool)
    for a, b in NEIGHBOR:
        all_neighbors &= _shifted(pad_e, a, b, H, W)
    breadth = valid & ~all_neighbors
    inner = valid & ~breadth
    idx = np.arange(n, dtype=np.int64).reshape(H, W)
    pad_i = np.pad(idx, 1, constant_values=-1)

    # (a) Depression filling: reconstruction by erosion; the seeds are the edge cells, nodata
    # cells are low sinks (their value is both seed and mask).
    low = float(np.nanmin(z)) - 1.0
    mask_arr = np.where(valid, z, low)
    core = np.where(inner, float(np.nanmax(z)), mask_arr)
    with warnings.catch_warnings():   # an internal NumPy 2.5 warning of skimage 0.26
        warnings.simplefilter("ignore", DeprecationWarning)
        f = reconstruction(core, mask_arr, method="erosion")
    f[~valid] = np.nan
    pad = np.pad(f, 1, constant_values=np.nan)

    # Is there a strictly lower valid neighbour?
    has_lower = np.zeros((H, W), dtype=bool)
    with np.errstate(invalid="ignore"):
        for a, b in NEIGHBOR:
            has_lower |= _shifted(pad, a, b, H, W) < f

    # (b) Flat patches: inner cells with no lower neighbour. Two adjacent flat cells have the
    # same level, so a patch has one level and has a draining neighbour at that level (or an
    # edge cell). The cells of the patch drain towards the nearest such neighbour.
    flat = inner & ~has_lower
    flat_down = np.full((H, W), -1, dtype=np.int64)
    if flat.any():
        pad_flat = np.pad(flat, 1, constant_values=True)
        source = np.full((H, W), -1, dtype=np.int64)
        for code_k, (a, b) in enumerate(NEIGHBOR):
            reason = (flat & (source < 0) & ~_shifted(pad_flat, a, b, H, W)
                  & (_shifted(pad, a, b, H, W) == f))
            source[reason] = code_k
        the_rest = flat & (source < 0)
        direction = source.copy()
        starters = np.argwhere(source >= 0)
        if the_rest.any() and len(starters):
            mcp = MCP_Geometric(np.where(flat, 1.0, np.inf), fully_connected=True)
            _, back = mcp.find_costs([tuple(p) for p in starters.tolist()])
            off = np.asarray(mcp.offsets)
            # Predecessor cell: position − offsets[back]; so the flow direction is −offset.
            code_grid = np.full(9, -1, dtype=np.int64)
            for code_k, (a, b) in enumerate(NEIGHBOR):
                code_grid[(a + 1) * 3 + (b + 1)] = code_k
            t = back[the_rest]
            good = t >= 0
            dir_codes = np.full(t.shape, -1, dtype=np.int64)
            dir_codes[good] = code_grid[(-off[t[good], 0] + 1) * 3 + (-off[t[good], 1] + 1)]
            direction[the_rest] = dir_codes      # unreachable patch (cannot happen): inner sink
        r, c = np.nonzero(direction >= 0)
        code_k = direction[r, c]
        flat_down[r, c] = (r + ROW_OFFSETS[code_k]) * W + (c + COL_OFFSETS[code_k])

    # (c) D∞ (Tarboton 1997): the steepest triangular facet between the cell and two neighbours
    # (e1 side neighbour, e2 diagonal); α is the angle of the slope direction from e1 towards
    # e2. Flat cells take the direction from (b), edge cells are outlets. Turn e1 → e2: +1 = left.
    sheets = (((0, 1), (-1, 1), 1), ((-1, 0), (-1, 1), -1), ((-1, 0), (-1, -1), 1),
             ((0, -1), (-1, -1), -1), ((0, -1), (1, -1), 1), ((1, 0), (1, -1), -1),
             ((1, 0), (1, 1), 1), ((0, 1), (1, 1), -1))
    best_one = np.zeros((H, W))
    e1 = np.full((H, W), -1, dtype=np.int64)
    e2 = np.full((H, W), -1, dtype=np.int64)
    alpha_coef = np.zeros((H, W))
    side = np.zeros((H, W))
    quarter = np.pi / 4.0
    with np.errstate(invalid="ignore"):
        for (a1, b1), (a2, b2), turn_side in sheets:
            z1 = _shifted(pad, a1, b1, H, W)
            z2 = _shifted(pad, a2, b2, H, W)
            s1 = (f - z1) / cell
            s2 = (z1 - z2) / cell
            r = np.arctan2(s2, s1)
            s = np.where(r < 0, s1, np.where(r > quarter, (f - z2) / (cell * math.sqrt(2.0)),
                                             np.hypot(s1, s2)))
            right_side = inner & (s > best_one)
            best_one[right_side] = s[right_side]
            e1[right_side] = _shifted(pad_i, a1, b1, H, W)[right_side]
            e2[right_side] = _shifted(pad_i, a2, b2, H, W)[right_side]
            alpha_coef[right_side] = np.clip(r, 0.0, quarter)[right_side]
            side[right_side] = turn_side
    e1 = np.where(flat, flat_down, e1).ravel()
    e2 = np.where(flat, -1, e2).ravel()
    alpha_coef = np.where(flat, 0.0, alpha_coef).ravel()
    side = side.ravel()
    w2 = alpha_coef / quarter                                  # share of the D∞ water that goes to e2
    has1 = (e1 >= 0) & (w2 < 1.0)
    has2 = (e2 >= 0) & (w2 > 0.0)
    dev1 = cell * np.sin(alpha_coef)                       # lateral deviation when stepping to e1
    dev2 = cell * math.sqrt(2.0) * np.sin(quarter - alpha_coef)   # … when stepping to e2

    # (d)–(e) D8-LTD (Orlandini et al. 2003, λ = 1): every cell takes the one of the two facet
    # vertices where the signed lateral deviation carried from upstream plus that of this step
    # is smaller. So the line follows the true slope line and runs on the valley axis, not
    # parallel to it (the error of plain D8 in a uniform valley). The choice moves along the
    # topological fronts of the D∞ graph (Kahn) in a fixed order (rising cell index).
    # The same walk accumulates the catchment area of the tree (np.add.at).
    indegree = (np.bincount(e1[has1], minlength=n) + np.bincount(e2[has2], minlength=n))
    acc = np.where(valid.ravel(), cell * cell, 0.0)
    down = np.full(n, -1, dtype=np.int64)
    deviation_in = np.zeros(n)
    best_in = np.full(n, -1.0)
    front = np.flatnonzero(valid.ravel() & (indegree == 0))
    levels = []
    while front.size:
        levels.append(front)
        sz = LTD_LAMBDA * deviation_in[front]
        c1 = sz - side[front] * dev1[front]
        c2 = sz + side[front] * dev2[front]
        pick2 = has2[front] & (~has1[front] | (np.abs(c2) < np.abs(c1)))
        target = np.where(pick2, e2[front], e1[front])
        down[front] = target
        m = target >= 0
        u, v = front[m], target[m]
        np.add.at(acc, v, acc[u])
        # The receiver inherits the deviation of the inflow with the largest area (ties: the
        # larger index); it is compared with the inflows of earlier fronts too.
        if u.size:
            out_offset = np.where(pick2, c2, c1)[m]
            order_no = np.lexsort((u, acc[u], v))
            u, v, out_offset = u[order_no], v[order_no], out_offset[order_no]
            last = np.r_[v[1:] != v[:-1], True]
            u, v, out_offset = u[last], v[last], out_offset[last]
            right_side = acc[u] > best_in[v]
            best_in[v[right_side]] = acc[u[right_side]]
            deviation_in[v[right_side]] = out_offset[right_side]
        # Kahn: lower the degrees of the D∞ edges.
        c_1 = e1[front][has1[front]]
        c_2 = e2[front][has2[front]]
        np.subtract.at(indegree, c_1, 1)
        np.subtract.at(indegree, c_2, 1)
        new = np.unique(np.concatenate([c_1, c_2]))
        front = new[indegree[new] == 0]
    acc2 = acc.reshape(H, W)
    acc2[~valid] = np.nan
    return {"down": down, "acc": acc2, "levels": levels, "breadth": breadth, "valid": valid}


# =========================================================================================
# Line network (valley, ridge)
# =========================================================================================

def _cell_xy(cells, W, tr):
    cells = np.asarray(cells, dtype=np.int64)
    r, c = np.divmod(cells, W)
    return tr.c + (c + 0.5) * tr.a, tr.f + (r + 0.5) * tr.e


def _segmentize(valley, down, acc, tr, W):
    """Segments of the valley cells (flat `valley` mask): from every source cell (no valley
    inflow) and confluence (≥ 2 valley inflows) down to the next confluence or outlet.
    One-cell segments are left out."""
    from_where = np.flatnonzero(valley & (down >= 0))
    n_upstream = np.bincount(down[from_where], minlength=down.size)   # number of valley inflows
    starting = valley & (n_upstream != 1)                          # source (0) or confluence (≥ 2)
    segments = []
    for s in np.flatnonzero(starting).tolist():
        path_of = [s]
        c = int(down[s])
        while c >= 0:
            path_of.append(c)
            if starting[c]:
                break
            c = int(down[c])
        if len(path_of) < 2:
            continue
        confluence = bool(starting[path_of[-1]])
        own = path_of[-2] if confluence else path_of[-1]
        x, y = _cell_xy(path_of, W, tr)
        segments.append({"cells": np.array(path_of, dtype=np.int64), "own_end": own,
                          "catchment_m2": float(acc[own]), "in_confluence": confluence,
                          "source": bool(n_upstream[s] == 0),
                          "geom": LineString(np.column_stack([x, y]))})
    return segments


def short_side_branches(segments, min_m):
    """Indices of the first-order branches that never get farther than `min_m` from the rest.

    Candidates: every segment that starts at a source. They are taken in order of growing
    catchment (ties: by start cell); a candidate is dropped if all its vertices are within
    `min_m` of the other segments still present and (for a branch ending in a confluence) it is
    not the last remaining inflow there. So parallel branches caused by noise (1–3 m off the
    axis) and short stubs go, and the branch that makes the valley head (the one of the
    parallel branches that reaches farthest) stays.
    """
    from shapely.strtree import STRtree
    inflow = {}
    for s in segments:
        if s["in_confluence"]:
            end = int(s["cells"][-1])
            inflow[end] = inflow.get(end, 0) + 1
    candidates = sorted((i for i, s in enumerate(segments) if s["source"]),
                      key=lambda i: (segments[i]["catchment_m2"], int(segments[i]["cells"][0])))
    if not candidates:
        return []
    geoms_list = [s["geom"] for s in segments]
    tree_index = STRtree(geoms_list)
    edge = np.ones(len(segments), dtype=bool)
    remove_it = []
    for i in candidates:
        s = segments[i]
        end = int(s["cells"][-1])
        if s["in_confluence"] and inflow[end] <= 1:
            continue
        neighbor = [int(j) for j in tree_index.query(geoms_list[i], predicate="dwithin", distance=min_m)
                    if j != i and edge[j]]
        if not neighbor:
            continue
        the_rest = shapely.union_all([geoms_list[j] for j in sorted(neighbor)])
        points = shapely.points(shapely.get_coordinates(geoms_list[i]))
        if float(shapely.distance(points, the_rest).max()) < min_m:
            edge[i] = False
            remove_it.append(i)
            if s["in_confluence"]:
                inflow[end] -= 1
    return remove_it


def network(flow_net, threshold, tr, primary_order, min_side_branch_m=0.0, stat=None):
    """Segments of the cells above the threshold, with Strahler order.

    Input: flow_net (`drainage_net`), threshold (m²), tr (affine), primary_order (int),
    min_side_branch_m (m; limit for short and parallel side branches dropped before the
    ordering, see `short_side_branches`; 0 = drop none), stat (dict or None: receives the
    number of dropped branches, `omitted_side_branch_count`).
    Output: list[dict]: cells (flat indices, top to bottom), own_end (last own cell of the
    segment: the cell before the confluence), catchment_m2, strahler, primary,
    in_confluence (bool), source (bool), geom (LineString). One-cell segments are left out.
    """
    down = flow_net["down"]
    acc = flow_net["acc"].ravel()
    W = flow_net["acc"].shape[1]
    with np.errstate(invalid="ignore"):
        valley = np.nan_to_num(acc, nan=-1.0) >= threshold
    omitted = 0
    while True:
        segments = _segmentize(valley, down, acc, tr, W)
        if min_side_branch_m <= 0:
            break
        remove_it = short_side_branches(segments, min_side_branch_m)
        if not remove_it:
            break
        for i in remove_it:
            s = segments[i]
            # The confluence cell belongs to the receiving segment and stays.
            valley[s["cells"][:-1] if s["in_confluence"] else s["cells"]] = False
        omitted += len(remove_it)
    if stat is not None:
        stat["omitted_side_branch_count"] = omitted
    # Strahler order: segments by growing area of the start cell (upstream first).
    ends = {}
    for i, s in enumerate(segments):
        if s["in_confluence"]:
            ends.setdefault(int(s["cells"][-1]), []).append(i)
    for i in sorted(range(len(segments)),
                    key=lambda j: (acc[segments[j]["cells"][0]], int(segments[j]["cells"][0]))):
        half = [segments[j]["strahler"] for j in ends.get(int(segments[i]["cells"][0]), [])]
        if not half:
            order_no = 1
        else:
            mx = max(half)
            order_no = mx + 1 if half.count(mx) >= 2 else mx
        segments[i]["strahler"] = order_no
        segments[i]["primary"] = order_no <= primary_order
    return segments


def choose(segments, boundary, tr, W, z, prefix_text):
    """Segments that cross the boundary, with an ID and the contract fields.

    Order: falling catchment area, then the E, N coordinate of the lower (own) end.
    Output: list[dict] (the items of `segments` + id, z_above_m, z_below_m, length_m)."""
    output = [s for s in segments if s["geom"].intersects(boundary)]

    def key_of(s):
        x, y = _cell_xy([s["own_end"]], W, tr)
        return (-round(s["catchment_m2"], 6), float(x[0]), float(y[0]))

    output.sort(key=key_of)
    zf = z.ravel()
    for i, s in enumerate(output):
        zz = zf[s["cells"]]
        s["id"] = f"{prefix_text}{i + 1}"
        s["z_above_m"] = float(np.nanmax(zz)) if np.isfinite(zz).any() else float("nan")
        s["z_below_m"] = float(np.nanmin(zz)) if np.isfinite(zz).any() else float("nan")
        s["length_m"] = s["geom"].length
    return output


def valley_records(valleys):
    return [{"id": s["id"], "strahler": s["strahler"], "primary": s["primary"],
             "catchment_m2": s["catchment_m2"], "z_above_m": s["z_above_m"],
             "z_below_m": s["z_below_m"], "length_m": s["length_m"]} for s in valleys]


# --- Main valley lines -------------------------------------------------------------------------

# Schemas of the `valley_main_lines` and `valley_confluences` layers. They are not in the schema
# table of common.py, so writing and reading pass these.
MAIN_LINE_SCHEMA = ("LineString", {"id": "str", "segments": "str", "strahler_max": "int",
                               "catchment_m2": "float", "length_m": "float",
                               "z_above_m": "float", "z_below_m": "float", "lower_end": "str",
                               "receiver_id": "str", "inflows": "str"})
CONFLUENCE_SCHEMA = ("Point", {"id": "str", "main_line_id": "str", "inflow_ids": "str",
                              "z_m": "float"})
END_TOL_M = 0.01     # two segment ends closer than this are the same point (GPKG rounds to mm)


def _point_key(xy):
    return (round(float(xy[0]) / END_TOL_M), round(float(xy[1]) / END_TOL_M))


def main_lines(segments):
    """Main valley lines from the valley segments (T-4, T-6, T-19).

    A main line runs from the valley head to the outlet (or to the receiving valley); at a
    confluence it continues upwards on the branch with the larger catchment, so a valley trunk
    is one continuous line and the side branches are separate main lines. Every segment is in
    exactly one main line; the Strahler order does not count (it depends on the threshold, H-31).

    Input: segments – list[dict]: id (str, or None if the segment gets no ID), geom
    (LineString, directed downwards), catchment_m2 (at the lower end; NaN = 0), strahler (int
    or None). Segments are linked by their end points: the lower end of a segment is the upper
    end of the next one downstream.
    Output: list[dict] by falling catchment: id (of the lowest member that has one; a main line
    without an ID is not listed), members (segment indices, top to bottom), geom (LineString,
    downwards), strahler_max, catchment_m2, lower_end ("confluence" | "outlet"), receiver_id
    (the main line it joins, or ""), confluences (list[(x, y, [inflow main line IDs])]: where
    side branches reach this line, top to bottom, including the confluence at its own lower
    end, there with the ID of the receiver).
    """
    n = len(segments)
    upper_key = [_point_key(s["geom"].coords[0]) for s in segments]
    lower_key = [_point_key(s["geom"].coords[-1]) for s in segments]
    starting = {}
    for i in sorted(range(n), key=lambda j: (k.natural_key(segments[j].get("id")), j)):
        starting.setdefault(upper_key[i], i)
    downward = [starting.get(lower_key[i]) for i in range(n)]
    downward = [None if j == i else j for i, j in enumerate(downward)]
    upward = {}
    for i, j in enumerate(downward):
        if j is not None:
            upward.setdefault(j, []).append(i)

    def weight(i):
        v = segments[i].get("catchment_m2")
        v = float(v) if v is not None and math.isfinite(float(v)) else 0.0
        return (-v, -segments[i]["geom"].length, k.natural_key(segments[i].get("id")), i)

    main_upstream = {j: min(lst, key=weight) for j, lst in upward.items()}
    chains = []
    for i in range(n):
        if i in upward:
            continue                     # not a source segment: continuation of an upper main line
        members = [i]
        while downward[members[-1]] is not None and main_upstream.get(downward[members[-1]]) == members[-1]:
            members.append(downward[members[-1]])
        chains.append(members)
    member_chain = {t: li for li, members in enumerate(chains) for t in members}
    names_list = []
    for members in chains:
        names_list.append(next((segments[t]["id"] for t in reversed(members)
                           if segments[t].get("id")), None))
    output = []
    for li, members in enumerate(chains):
        if names_list[li] is None:
            continue
        xy_coords = list(segments[members[0]]["geom"].coords)
        for t in members[1:]:
            xy_coords += list(segments[t]["geom"].coords)[1:]
        confluences_list = []
        for t in members[1:]:
            side_names = sorted({names_list[member_chain[b]] or "-" for b in upward.get(t, ()) if b != main_upstream[t]},
                          key=k.natural_key)
            x, y = segments[t]["geom"].coords[0][:2]
            confluences_list.append((x, y, side_names))
        lower = downward[members[-1]]
        receiver = "" if lower is None else (names_list[member_chain[lower]] or "-")
        if lower is not None:
            x, y = segments[members[-1]]["geom"].coords[-1][:2]
            confluences_list.append((x, y, [receiver]))
        orders = [segments[t].get("strahler") for t in members if segments[t].get("strahler")]
        v = segments[members[-1]].get("catchment_m2")
        output.append({"id": names_list[li], "members": members, "geom": LineString(xy_coords),
                   "strahler_max": max(orders) if orders else None,
                   "catchment_m2": float(v) if v is not None else math.nan,
                   "lower_end": "outlet" if lower is None else "confluence",
                   "receiver_id": receiver, "confluences": confluences_list})
    output.sort(key=lambda o: (-(o["catchment_m2"] if math.isfinite(o["catchment_m2"]) else 0.0),
                           k.natural_key(o["id"])))
    return output


def main_line_records(main_lns, segments, z):
    """Records and geometries of the `valley_main_lines` and `valley_confluences` layers."""
    zf = z.ravel()
    recs, geo, confluence_recs, confluence_geoms = [], [], [], []
    for o in main_lns:
        cells = np.concatenate([segments[t]["cells"] for t in o["members"]])
        zz = zf[cells]
        reason = np.isfinite(zz)
        # Inflows from outside the boundary (without an ID) are not listed.
        inflows = [b for _, _, ids in o["confluences"][:len(o["members"]) - 1] for b in ids
                    if b != "-"]
        recs.append({"id": o["id"],
                    "segments": ",".join(segments[t]["id"] for t in o["members"]
                                          if segments[t].get("id")),
                    "strahler_max": o["strahler_max"], "catchment_m2": o["catchment_m2"],
                    "length_m": o["geom"].length,
                    "z_above_m": float(zz[reason].max()) if reason.any() else math.nan,
                    "z_below_m": float(zz[reason].min()) if reason.any() else math.nan,
                    "lower_end": o["lower_end"], "receiver_id": o["receiver_id"],
                    "inflows": ",".join(inflows)})
        geo.append(o["geom"])
        for x, y, ids in o["confluences"][:len(o["members"]) - 1]:
            confluence_recs.append({"main_line_id": o["id"], "inflow_ids": ",".join(ids), "x": x, "y": y})
    confluence_recs.sort(key=lambda r: (k.natural_key(r["main_line_id"]), -r["y"], r["x"]))
    for i, r in enumerate(confluence_recs, start=1):
        x, y = r.pop("x"), r.pop("y")
        r["id"] = f"O{i}"
        confluence_geoms.append(shapely.Point(x, y))
    return recs, geo, confluence_recs, confluence_geoms


def read_main_lines(cfg, landform_path, valley_df=None):
    """Main valley lines for steps 03 and 04.

    From the `valley_main_lines` layer of `landform.gpkg` if it exists (step 02 writes it);
    otherwise (hand-written input) from the `valley_lines` segments with `main_lines`.
    Output: list[dict]: id, geom (LineString, downwards), segments (list[str]), strahler_max,
    catchment_m2, lower_end, receiver_id, confluences (list[(x, y, [id])], as in the output of
    `main_lines`).
    """
    layers = k.gpkg_layers(landform_path)
    if "valley_main_lines" in layers:
        df = k.read_gpkg(landform_path, "valley_main_lines")
        k.check_crs(cfg, df.crs, f"{landform_path}|valley_main_lines")
        confluence_df = (k.read_gpkg(landform_path, "valley_confluences")
               if "valley_confluences" in layers else None)
        output = []
        for r in df.itertuples():
            if r.geometry is None or r.geometry.is_empty:
                continue
            confluences_list = []
            if confluence_df is not None:
                own = [o for o in confluence_df.itertuples() if str(o.main_line_id) == str(r.id)]
                confluences_list = [(o.geometry.x, o.geometry.y,
                           [] if k.has_no_value(o.inflow_ids) else
                           [b for b in str(o.inflow_ids).split(",") if b])
                          for o in own]
                confluences_list.sort(key=lambda t: r.geometry.project(shapely.Point(t[0], t[1])))
            receiver = "" if k.has_no_value(r.receiver_id) else str(r.receiver_id)
            if str(r.lower_end) == "confluence":
                x, y = r.geometry.coords[-1][:2]
                confluences_list.append((x, y, [receiver]))
            output.append({"id": str(r.id), "geom": r.geometry,
                       "segments": ([] if k.has_no_value(r.segments) else
                                     [s for s in str(r.segments).split(",") if s]),
                       "strahler_max": None if k.has_no_value(r.strahler_max) else int(r.strahler_max),
                       "catchment_m2": float(r.catchment_m2), "lower_end": str(r.lower_end),
                       "receiver_id": receiver, "confluences": confluences_list})
        output.sort(key=lambda o: (-(o["catchment_m2"] if math.isfinite(o["catchment_m2"]) else 0.0),
                               k.natural_key(o["id"])))
        return output
    if valley_df is None:
        valley_df = k.read_gpkg(landform_path, "valley_lines")
    segs = []
    for r in sorted(valley_df.itertuples(), key=lambda t: k.natural_key(str(t.id))):
        if r.geometry is None or r.geometry.is_empty:
            continue
        segs.append({"id": str(r.id), "geom": r.geometry,
                     "catchment_m2": getattr(r, "catchment_m2", math.nan),
                     "strahler": None if k.has_no_value(getattr(r, "strahler", None))
                     else int(r.strahler)})
    output = main_lines(segs)
    for o in output:
        o["segments"] = [segs[t]["id"] for t in o["members"]]
    return output


def network_stats(valleys):
    """For the decision: valleys per order, total length, shortest valley."""
    orders = {}
    for s in valleys:
        orders[str(s["strahler"])] = orders.get(str(s["strahler"]), 0) + 1
    first = [s for s in valleys if s["primary"]]
    length = [s["length_m"] for s in valleys]
    return {"valley_count": len(valleys), "count_per_order": dict(sorted(orders.items())),
            "primary_count": len(first),
            "primary_total_length_m": float(sum(s["length_m"] for s in first)),
            "total_length_m": float(sum(length)),
            "shortest_m": float(min(length)) if length else float("nan"),
            "shortest_primary_m":
                float(min(s["length_m"] for s in first)) if first else float("nan")}


def check_network(valleys, flow_net):
    """Network condition: every segment ends in a confluence or at the grid edge (outlet).
    Output: IDs of the faulty segments."""
    breadth = flow_net["breadth"].ravel()
    return [s["id"] for s in valleys
            if not s["in_confluence"] and not breadth[int(s["cells"][-1])]]


def strip_flattening(f, main_line, segment, strip_m, L, r_max, boundary=None, end_dist_m=0.0,
                    step=1.0):
    """Flattenings (possible keypoints) in the strip of one segment of a higher-order valley:
    local minima with r < 1 of the step 03 ratio r(s) on the long profile of the main line
    (gradient of the length L below divided by that above, full windows only), with
    r ≤ `r_max`. One flattening gives one candidate (within L the one with the smaller r). It
    is in the strip of the segment if it is at most `strip_m`/2 from the segment line.
    A flattening within `end_dist_m` of the valley end (last crossing of the boundary, or lower
    end of the main line) does not count: there the valley runs out onto the flat (the
    `at_mouth` flag of step 03).
    Preliminary measure (step 03 works on the profile extended to the valley head, with C).
    Output: [{r, z_m, x, y}] by rising r; empty if there is no strip or no flattening."""
    if strip_m <= 0:
        return []
    m = k.sampling_step(f, main_line, step)
    reason = np.isfinite(m["z"])
    if reason.sum() < 3:
        return []
    s, z, x, y = m["s"][reason], m["z"][reason], m["x"][reason], m["y"][reason]
    above = (np.interp(s - L, s, z) - z) / L
    below_down = (z - np.interp(s + L, s, z)) / L
    complete = (s - L >= s[0] - 1e-9) & (s + L <= s[-1] + 1e-9) & (above > 0)
    r = np.where(complete, below_down / np.where(above > 0, above, 1.0), np.nan)
    minima = [(float(r[i]), float(s[i]), i) for i in range(1, len(r) - 1)
                 if np.isfinite(r[i - 1:i + 2]).all() and r[i] < 1.0 and r[i] < r[i - 1]
                 and r[i] <= r[i + 1]]
    output = []
    for rr, ss, i in sorted(minima):
        if all(abs(ss - s2) >= L for _, s2, _ in output):
            output.append((rr, ss, i))
    s_end = float(s[-1])
    if boundary is not None:
        is_inside = shapely.contains_xy(boundary, x, y)
        if is_inside.any():
            s_end = float(s[np.nonzero(is_inside)[0][-1]])
    points = shapely.points(x, y)
    return [{"r": rr, "z_m": float(z[i]), "x": float(x[i]), "y": float(y[i])}
            for rr, ss, i in output
            if rr <= r_max and ss < s_end - end_dist_m
            and shapely.distance(points[i], segment) <= strip_m / 2.0 + 1e-9]


# =========================================================================================
# Polygons
# =========================================================================================

def _polygons(g):
    """Polygon parts of the geometry as a MultiPolygon (without lines, points and parts of
    zero area)."""
    if g is None or g.is_empty:
        return MultiPolygon()
    parts_list = [p for p in shapely.get_parts(g) if isinstance(p, Polygon) and p.area > 0]
    return MultiPolygon(parts_list)


def mask_polygon(mask_arr, tr):
    """Bool mask → union of the True cells (shapely geometry, on the cell edges)."""
    from rasterio import features
    if not mask_arr.any():
        return MultiPolygon()
    # The connected patches of features.shapes are disjoint (they touch at corners at most), so
    # they go into a MultiPolygon without a union (union_all is slow on a large grid).
    parts_list = [shapely.geometry.shape(g) for g, v in
              features.shapes(mask_arr.astype(np.uint8), mask=mask_arr, transform=tr,
                              connectivity=4) if v]
    return MultiPolygon(parts_list)


def rim_inlets(flow_net, heights, labels):
    """Labels with a possible inward path at the grid rim or a hole in the terrain.

    The router makes every valid cell beside missing data an outlet. A higher rim cell
    beside a lower interior cell can therefore hide an inflow. Count it only when the
    next modelled step also stays inside. This is a field check, not a flow estimate.
    """
    rim = flow_net["breadth"]
    high = ndimage.maximum_filter(np.where(rim, heights, -np.inf), size=3, mode="constant", cval=-np.inf)
    cells = np.flatnonzero((labels >= 0) & ~rim & (high > heights))
    receiver = flow_net["down"][cells]
    inside = (receiver >= 0) & ~rim.ravel()[receiver]
    return np.unique(labels.ravel()[cells[inside]])


def catchments(flow_net, valleys, tr, heights):
    """Catchment of the own lowest cell of every primary valley segment.

    Every cell belongs to the nearest primary segment end downstream (label spread backwards
    over the fronts). Return the polygons in valley order and the segment ids with possible
    rim inflow. The latter use every assigned cell, even in a disconnected polygon part.
    """
    from rasterio import features
    down = flow_net["down"]
    H, W = flow_net["acc"].shape
    first = [s for s in valleys if s["primary"]]
    if not first:
        return [], []
    label = np.full(H * W, -1, dtype=np.int32)
    for i, s in enumerate(first):
        label[s["own_end"]] = i
    for front in reversed(flow_net["levels"]):
        m = (label[front] < 0) & (down[front] >= 0)
        sel = front[m]
        label[sel] = label[down[sel]]
    c2 = label.reshape(H, W)
    at_rim = [first[i]["id"] for i in rim_inlets(flow_net, heights, c2)]
    parts_list = {}
    for g, v in features.shapes(c2, mask=c2 >= 0, transform=tr, connectivity=4):
        parts_list.setdefault(int(v), []).append(shapely.geometry.shape(g))
    output = []
    for i, s in enumerate(first):
        if i not in parts_list:
            continue
        piece = sorted(parts_list[i], key=lambda p: (-p.area, p.bounds))
        output.append((s["id"], piece[0]))
    return output, at_rim


def slope_classes(slope, boundaries, valid, tangent, tr, boundary):
    """Slope classes: [0; h1), [h1; h2), …, [hn; ∞). Output: list[dict] (class_id, lower,
    upper, geom), cut to the boundary, for every class (empty geometry too)."""
    h = [float(x) for x in boundaries]
    lower = [0.0] + h
    upper = h + [float("inf")]
    with np.errstate(invalid="ignore"):
        class_id = np.digitize(slope, h)
    output = []
    for i, (lo, hi) in enumerate(zip(lower, upper)):
        m = valid & tangent & (class_id == i)
        g = _polygons(mask_polygon(m, tr).intersection(boundary))
        title = (f"{_short(lo)}–{_short(hi)}%" if math.isfinite(hi) else f"above {_short(lo)}%")
        output.append({"class_id": title, "lower": lo, "upper": hi, "geom": g})
    return output


def _short(v):
    return f"{v:g}".replace(",", ".")


def slope_exclusion(slope, threshold, min_patch_m2, valid, tangent, tr, cell, boundary):
    """8-connected patches steeper than the threshold with an area of at least `min_patch_m2`."""
    with np.errstate(invalid="ignore"):
        m = valid & tangent & (slope > threshold)
    if not m.any():
        return MultiPolygon()
    label, n_items = ndimage.label(m, structure=np.ones((3, 3), dtype=bool))
    size_val = np.bincount(label.ravel(), minlength=n_items + 1) * cell * cell
    large = size_val >= min_patch_m2
    large[0] = False
    return _polygons(mask_polygon(large[label], tr).intersection(boundary))


def ridge_fit(catchment_geoms, ridges, boundary, cell):
    """Share of the common boundary of neighbouring primary catchments that is within 2 cells
    of a ridge line (informative). None if there is no common boundary."""
    if len(catchment_geoms) < 2:
        return None
    union_geom = shapely.union_all(catchment_geoms)
    boundaries = shapely.union_all([g.boundary for g in catchment_geoms])
    shared = boundaries.difference(union_geom.boundary.buffer(0.25 * cell)).intersection(boundary)
    if shared.length <= 0:
        return None
    if not ridges:
        return 0.0
    near = shared.intersection(shapely.union_all(ridges).buffer(RIDGE_DIST_CELLS * cell))
    return near.length / shared.length


# =========================================================================================
# Main process
# =========================================================================================

def _config_numbers(cfg):
    """Check the `landform.*` values; exit code 1 for a bad value."""
    v = {key_of: k.value(cfg, f"landform.{key_of}") for key_of in cfg["landform"]}

    def error(title, value):
        k.exit_with(k.CODE_BAD_INPUT, f"Error: the value of landform.{title} is not valid: {value}")

    for title in ("smoothing_sigma_m", "ridge_threshold_m2", "exclusion_slope_pct",
                "exclusion_min_patch_m2", "secondary_valley_strip_m", "border_m",
                "warning_slope_pct", "min_side_branch_m"):
        x = v[title]
        if isinstance(x, bool) or not isinstance(x, (int, float)) or not math.isfinite(x) or x < 0:
            error(title, x)
    if not isinstance(v["primary_strahler_order"], int) or v["primary_strahler_order"] < 1:
        error("primary_strahler_order", v["primary_strahler_order"])
    for title in ("valley_threshold_candidates_m2", "slope_class_bounds_pct"):
        x = v[title]
        if (not isinstance(x, list) or not x
                or not all(isinstance(e, (int, float)) and math.isfinite(e) and e > 0 for e in x)):
            error(title, x)
    candidates = v["valley_threshold_candidates_m2"]
    if len({k.valley_threshold_layer(t) for t in candidates}) != len(candidates):
        k.exit_with(k.CODE_BAD_INPUT, "Error: several values of landform.valley_threshold_candidates_m2 "
                f"would give the same layer name: {candidates}")
    if sorted(v["slope_class_bounds_pct"]) != list(v["slope_class_bounds_pct"]):
        error("slope_class_bounds_pct", v["slope_class_bounds_pct"])
    return v


def _variant_hash(path_of):
    """The whole file has to match: an added note or a separate survey layer counts too."""
    if (path_of.is_symlink() or not path_of.is_file() or
            any(path_of.with_name(path_of.name + end).exists() for end in ("-wal", "-journal"))):
        return None
    with path_of.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def _read_in(cfg, path_of):
    if not path_of.work_dem.is_file():
        k.exit_with(k.CODE_BAD_INPUT, f"Error: the working DEM does not exist: {path_of.work_dem} "
                                     "(run step 01 first: prepare_terrain).")
    if not path_of.slope_raster.is_file():
        k.exit_with(k.CODE_BAD_INPUT, f"Error: the slope raster does not exist: {path_of.slope_raster} "
                                     "(run step 01 first: prepare_terrain).")
    dem = k.Surface.open_raster(path_of.work_dem)
    k.check_crs(cfg, dem.crs, str(path_of.work_dem))
    slope = k.Surface.open_raster(path_of.slope_raster)
    k.check_crs(cfg, slope.crs, str(path_of.slope_raster))
    if slope.z.shape != dem.z.shape or not slope.transform.almost_equals(dem.transform):
        k.exit_with(k.CODE_BAD_INPUT, f"Error: the grid of {path_of.slope_raster} differs from the grid "
                                     f"of {path_of.work_dem}; run step 01 again.")
    if not np.isfinite(dem.z).any():
        k.exit_with(k.CODE_BAD_INPUT, f"Error: {path_of.work_dem} has no valid cell.")
    return dem, slope


def main(argv=None):
    start_time = time.perf_counter()
    ap = k.base_cli("Step 02: valley and ridge lines, catchments, slope classes, "
                           "excluded and workable area")
    a = ap.parse_args(argv)
    _row_buffer()
    cfg = k.load_config(a.config)
    path_of = k.file_paths(cfg, sources=(a.config,))
    variant_path = path_of.landform.with_name("landform-variants.gpkg")
    p = _config_numbers(cfg)
    threshold = k.decision(cfg, DECISION)
    if threshold is not None and (isinstance(threshold, bool) or not isinstance(threshold, (int, float))
                               or not math.isfinite(threshold) or threshold <= 0):
        k.exit_with(k.CODE_BAD_INPUT, f"Error: the value of decisions.{DECISION} is not valid: {threshold}")

    # A file of the same name from another project, or a variant file that was extended with a
    # field note, must not become our own temporary file that may be deleted.
    previous = k.read_status(cfg).get("steps", {}).get(STEP, {})
    expected = previous.get("summary", {}).get("variant_sha256")
    new = not variant_path.exists() and not variant_path.is_symlink()
    own = bool(expected and _variant_hash(variant_path) == expected)
    if not new and not own and threshold is None:
        targets = {k.valley_threshold_layer(t) for t in p["valley_threshold_candidates_m2"]}
        if (not _variant_hash(variant_path) or
                any(r.casefold() in targets for r in k.gpkg_layers(variant_path))):
            k.exit_with(k.CODE_BAD_INPUT, f"Error: unverified or changed valley variant file "
                    f"({variant_path}). Save it elsewhere or set another output folder.")
    dem, slope_f = _read_in(cfg, path_of)
    boundary = k.read_boundary(cfg)
    outer = k.read_excluded_layers(cfg)
    cell, tr = dem.cell, dem.transform
    H, W = dem.z.shape
    tangent = k.rasterize_it(boundary, dem, all_touched=True)
    if not tangent.any():
        k.exit_with(k.CODE_BAD_INPUT, "Error: project.boundary: the boundary does not intersect the working DEM.")
    slope = slope_f.z
    valid_slope = np.isfinite(slope)

    # (1)–(2) Smoothing, valley net.
    zs = normalized_gauss(dem.z, float(p["smoothing_sigma_m"]) / cell)
    flow_net = drainage_net(zs, cell)
    dem.write_grid(path_of.flow_raster, flow_net["acc"])
    order_no = int(p["primary_strahler_order"])
    side_branch = float(p["min_side_branch_m"])

    # (7) Slope classes (independent of the threshold, made before the decision too).
    class_list = slope_classes(slope, p["slope_class_bounds_pct"], valid_slope, tangent,
                               tr, boundary)
    k.write_gpkg(path_of.landform, "slope_classes",
              [{"id": f"L{i + 1}", "class_id": o["class_id"], "lower_pct": o["lower"],
                "upper_pct": o["upper"], "area_m2": o["geom"].area}
               for i, o in enumerate(class_list) if o["geom"].area > 0],
              [o["geom"] for o in class_list if o["geom"].area > 0], dem.crs)
    boundary_m2 = boundary.area
    class_mark = [{"class_id": o["class_id"], "lower_pct": o["lower"],
                    "upper_pct": o["upper"] if math.isfinite(o["upper"]) else None,
                    "area_m2": o["geom"].area, "ratio": o["geom"].area / boundary_m2}
                   for o in class_list]
    with np.errstate(invalid="ignore"):
        warn_mask = valid_slope & tangent & (slope > float(p["warning_slope_pct"]))
    warn_area = _polygons(mask_polygon(warn_mask, tr).intersection(boundary))

    report = {"step": STEP, "grid_row_col": [H, W], "cell_m": cell,
                "boundary_m2": boundary_m2, "slope_classes": class_mark,
                "warning_slope_area_m2": warn_area.area,
                "config": k.config_digest(cfg, CONFIG_KEYS), "decision_valley_threshold_m2": threshold}
    input_files = [str(path_of.work_dem), str(path_of.slope_raster), str(k.value(cfg, "project.boundary"))] + \
        [str(t) for t in k.value(cfg, "project.excluded_layers") or []]
    output_files = [str(path_of.landform), str(path_of.flow_raster)]

    # Decision gate: candidate thresholds.
    if threshold is None:
        candidates = {}
        for t in p["valley_threshold_candidates_m2"]:
            layer_name = k.valley_threshold_layer(t)
            hst = {}
            segs_k = network(flow_net, float(t), tr, order_no, side_branch, hst)
            v = choose(segs_k, boundary, tr, W, dem.z, "V")
            # Separate file: after the decision `landform.gpkg` keeps only the final layers.
            k.write_gpkg(variant_path, layer_name, valley_records(v), [s["geom"] for s in v], dem.crs,
                      schema=k.SCHEMA["landform"]["valley_lines"])
            main_line_k = main_lines([{"id": s.get("id"), "geom": s["geom"],
                               "catchment_m2": s["catchment_m2"], "strahler": s["strahler"]}
                              for s in segs_k])
            candidates[layer_name] = {"threshold_m2": float(t), "main_line_count": len(main_line_k),
                               **network_stats(v), **hst}
        todo = ("The valley threshold (decisions.valley_threshold_m2) is missing (H-31). Options: "
                  + "; ".join(f"{j['threshold_m2']:g} m² ({r}: {j['primary_count']} primary "
                              f"valleys, total length {k.number(j['primary_total_length_m'], 0)} m, "
                              f"shortest {k.number(j['shortest_primary_m'], 0)} m)"
                              for r, j in candidates.items()) + ".")
        code = k.CODE_DECISION_NEEDED
        table_data = threshold_table(candidates)
        report.update({"code": code, "candidates": candidates, "threshold_table": table_data,
                         "todos": [todo], "failed": [],
                         "output_files": output_files + [str(variant_path)]})
        report_path = k.write_report(cfg, STEP, report)
        k.update_status(cfg, STEP, code, input_files, CONFIG_KEYS, DECISION_KEYS,
                          output_files + [str(variant_path), str(report_path)],
                          {"candidates": {r: j["primary_count"] for r, j in candidates.items()},
                           "variant_sha256": _variant_hash(variant_path) if new or own else None},
                          DECISION)
        if not a.quiet:
            _print_classes(class_mark)
            for r, j in candidates.items():
                print(f"{r}: threshold {j['threshold_m2']:g} m², {j['valley_count']} valleys (per order "
                      f"{j['count_per_order']}), {j['main_line_count']} main lines, total length {k.number(j['total_length_m'], 0)} m, "
                      f"shortest {k.number(j['shortest_m'], 0)} m")
            print(f"Layers of the variants: {variant_path}")
            print(f"Report: {report_path}; run time {k.number(time.perf_counter() - start_time, 1)} s")
        candidate = p["valley_threshold_candidates_m2"]
        _closing(code, [todo + " Decide from the table above and from the layers of "
                    f"{variant_path.name} viewed in QGIS. Write it into the [decisions] table of "
                    "the project configuration (form; the project "
                    "owner chooses the value):\n"
                    f"  valley_threshold_m2 = {{ value = {float(candidate[len(candidate) // 2])!r}, "
                    f"decision = \"{_log(cfg, 'valley_threshold')}\" }}"], [],
              table_rows=threshold_table_rows(table_data))
        return code

    # (3)–(4) Valleys with the chosen threshold, (5) ridges.
    valley_stats, ridge_stats = {}, {}
    segs = network(flow_net, float(threshold), tr, order_no, side_branch, valley_stats)
    valleys = choose(segs, boundary, tr, W, dem.z, "V")
    main_lns = main_lines([{"id": s.get("id"), "geom": s["geom"], "catchment_m2": s["catchment_m2"],
                     "strahler": s["strahler"]} for s in segs])
    main_line_recs, main_line_geoms, turn_recs, turn_geoms = main_line_records(main_lns, segs, dem.z)
    k.write_gpkg(path_of.landform, "valley_main_lines", main_line_recs, main_line_geoms, dem.crs, schema=MAIN_LINE_SCHEMA)
    k.write_gpkg(path_of.landform, "valley_confluences", turn_recs, turn_geoms, dem.crs,
              schema=CONFLUENCE_SCHEMA)
    by_main_line = {sid: r["id"] for r in main_line_recs for sid in r["segments"].split(",") if sid}
    flow_net_g = drainage_net(-zs, cell)
    ridges = choose(network(flow_net_g, float(p["ridge_threshold_m2"]), tr, 1, side_branch, ridge_stats),
                         boundary, tr, W, dem.z, "G")
    k.write_gpkg(path_of.landform, "valley_lines", valley_records(valleys),
              [s["geom"] for s in valleys], dem.crs)
    k.write_gpkg(path_of.landform, "ridge_lines",
              [{"id": s["id"], "length_m": s["length_m"], "z_above_m": s["z_above_m"],
                "z_below_m": s["z_below_m"]} for s in ridges],
              [s["geom"] for s in ridges], dem.crs)

    # (6) Catchments.
    catchments_list, at_rim = catchments(flow_net, valleys, tr, zs)
    k.write_gpkg(path_of.landform, "catchments",
              [{"id": f"W{i + 1}", "valley_id": vid, "area_m2": g.area,
                "inside_boundary_m2": g.intersection(boundary).area} for i, (vid, g) in enumerate(catchments_list)],
              [g for _, g in catchments_list], dem.crs)

    # (8) Exclusion with disjoint reasons; (9) workable area. The strip of a higher-order valley
    # is excluded only on the owner's decision (decisions.secondary_valley_exclusion); without
    # it none is, and the step stops with code 3 if there is such a valley.
    strip_zone = float(p["secondary_valley_strip_m"])
    secondary_all = [s for s in valleys if not s["primary"]]
    flat_L, flat_r, flat_end = _flattening_values(cfg)
    main_line_geom_map = {r["id"]: g for r, g in zip(main_line_recs, main_line_geoms)}
    secondary_data = [{"id": s["id"], "strahler": s["strahler"], "main_line_id": by_main_line.get(s["id"], "-"),
                   "catchment_m2": s["catchment_m2"], "length_m": s["length_m"],
                   "z_above_m": s["z_above_m"], "z_below_m": s["z_below_m"],
                   "gradient_pct": (100.0 * (s["z_above_m"] - s["z_below_m"]) / s["length_m"]
                                     if s["length_m"] > 0 else math.nan),
                   "strip_m2": (s["geom"].buffer(strip_zone / 2.0).intersection(boundary).area
                              if strip_zone > 0 else 0.0)} for s in secondary_all]
    for m, s in zip(secondary_data, secondary_all):
        main_line_geom = main_line_geom_map.get(m["main_line_id"])
        flattens = (strip_flattening(dem, main_line_geom, s["geom"], strip_zone, flat_L, flat_r, boundary, flat_end)
               if main_line_geom is not None else [])
        m.update({"flattening_in_strip": bool(flattens),
                  "flattening_r_min": flattens[0]["r"] if flattens else None,
                  "flattening_z_m": flattens[0]["z_m"] if flattens else None,
                  "flattenings": flattens})
    secondary_decision = k.decision(cfg, DECISION_SECONDARY)
    secondary_ids = {s["id"] for s in secondary_all}
    if secondary_decision is not None:
        if not isinstance(secondary_decision, list) or not all(isinstance(x, str) for x in secondary_decision):
            k.exit_with(k.CODE_BAD_INPUT,
                    f"Error: decisions.{DECISION_SECONDARY} has to be the list of the IDs of the "
                    f"valleys whose strip is excluded, for example [\"V3\"], or [] (none); now: "
                    f"{secondary_decision!r}.")
        unknown = sorted(set(secondary_decision) - secondary_ids, key=k.natural_key)
        if unknown:
            k.exit_with(k.CODE_BAD_INPUT,
                    f"Error: decisions.{DECISION_SECONDARY} names something that is not a higher-order "
                    f"valley: {', '.join(unknown)}; possible: "
                    f"{', '.join(sorted(secondary_ids, key=k.natural_key)) or '-'}.")
    excluded_secondary = set(secondary_decision or [])
    second_set = [s["geom"] for s in secondary_all if s["id"] in excluded_secondary]
    border = float(p["border_m"])
    raw = {
        "slope": slope_exclusion(slope, float(p["exclusion_slope_pct"]),
                               float(p["exclusion_min_patch_m2"]), valid_slope, tangent, tr, cell,
                               boundary),
        "secondary_valley": (shapely.union_all(second_set).buffer(strip_zone / 2.0).intersection(boundary)
                             if second_set and strip_zone > 0 else MultiPolygon()),
        "outer_layer": outer.intersection(boundary) if outer is not None else MultiPolygon(),
        "border": boundary.difference(boundary.buffer(-border)) if border > 0 else MultiPolygon(),
    }
    excluded, so_far = {}, MultiPolygon()
    for reason in PRECEDENCE:
        excluded[reason] = _polygons(raw[reason].difference(so_far)) if not so_far.is_empty \
            else _polygons(raw[reason])
        so_far = shapely.union_all([so_far, excluded[reason]])
    recs, geo = [], []
    for reason in EXCLUSION_REASONS:
        if excluded[reason].area > 0:
            recs.append({"id": f"Z{len(recs) + 1}", "reason": reason, "area_m2": excluded[reason].area})
            geo.append(excluded[reason])
    k.write_gpkg(path_of.landform, "excluded_areas", recs, geo, dem.crs)
    workable = _polygons(boundary.difference(so_far))
    k.write_gpkg(path_of.landform, "workable_area", [{"id": "M1", "area_m2": workable.area}]
              if workable.area > 0 else [], [workable] if workable.area > 0 else [], dem.crs)
    excluded_m2 = {reason: excluded[reason].area for reason in EXCLUSION_REASONS}
    covering_deviation = (workable.area + sum(excluded_m2.values()) - boundary_m2) / boundary_m2

    # (10) Valley distance from the cells of the written valley lines.
    valley_mask = np.zeros(H * W, dtype=bool)
    for s in valleys:
        valley_mask[s["cells"]] = True
    if valley_mask.any():
        valley_dist = ndimage.distance_transform_edt(~valley_mask.reshape(H, W), sampling=cell)
        valley_dist[~np.isfinite(dem.z)] = np.nan
    else:
        valley_dist = np.full((H, W), np.nan)
    dem.write_grid(path_of.valley_distance_raster, valley_dist)
    output_files.append(str(path_of.valley_distance_raster))

    # Measurable conditions.
    network_errors = check_network(valleys, flow_net)
    ridge_ratio = ridge_fit([g for _, g in catchments_list], [s["geom"] for s in ridges],
                                      boundary, cell)
    failed = []
    if network_errors:
        failed.append(f"Network: {len(network_errors)} valley lines end neither in a confluence nor "
                      f"at the grid edge: {', '.join(network_errors[:10])}.")
    if abs(covering_deviation) > OVERLAP_COVERAGE_TOL:
        failed.append(f"Workable area: workable + excluded − boundary = {k.percent(100 * covering_deviation, 3)} "
                      f"of the boundary area (tolerance ±{k.percent(100 * OVERLAP_COVERAGE_TOL, 1)}).")
    todos = []
    flat_strips = [m for m in secondary_data if m["flattening_in_strip"]]
    if secondary_all and secondary_decision is None:
        example = ", ".join(f'"{m["id"]}"' for m in secondary_data[:1])
        flat_text = (
            "There is a flattening in the strip (possible keypoint): "
            + "; ".join(f"{m['id']} (r = {k.number(m['flattening_r_min'], 2)}, z = "
                        f"{k.number(m['flattening_z_m'], 2)} m)" for m in flat_strips)
            + ". If you exclude it, the candidate stays in step 03, marked `in_excluded_strip`, but "
            "no rows go into the strip. " if flat_strips else
            "No strip of a segment holds a significant flattening (no possible keypoint). ")
        todos.append(
            f"The exclusion of the strips of the higher-order valleys (decisions.{DECISION_SECONDARY}) "
            f"is not decided; no strip is excluded now. The measured numbers of each valley are above "
            f"(\"Higher-order valleys\"). "
            + flat_text +
            "Write it into the [decisions] table (form; the project owner chooses the list, [] = "
            "none):\n"
            f"  {DECISION_SECONDARY} = {{ value = [{example}], decision = "
            f"\"{_log(cfg, 'secondary-valley')}\" }}")
    warning = [
        f"there is a flattening in the strip of excluded {m['id']} (r = {k.number(m['flattening_r_min'], 2)}, "
        f"z = {k.number(m['flattening_z_m'], 2)} m, x = {k.number(m['flattenings'][0]['x'], 0)}, "
        f"y = {k.number(m['flattenings'][0]['y'], 0)}): possible keypoint"
        for m in flat_strips if m["id"] in excluded_secondary]
    if warning:
        warning.append(
            "a candidate in an excluded strip stays in step 03, marked `in_excluded_strip` = 1 (the "
            "strip exclusion applies to the rows, the keypoint is on the valley axis); if this is "
            "the keypoint of the valley, check before the decision whether the strip of this "
            "segment should be excluded")
    code = (k.CODE_DECISION_NEEDED if todos else
           k.CODE_CONDITION_FAILED if failed else k.CODE_DONE)
    stat = network_stats(valleys)
    report.update({
        "code": code, "threshold_m2": float(threshold), "valleys": {**stat, **valley_stats},
        "ridges": {"n_items": len(ridges), **ridge_stats,
                     "total_length_m": float(sum(s["length_m"] for s in ridges))},
        "catchments": {"n_items": len(catchments_list), "possible_inflow_segments": at_rim,
                       "area_m2": float(sum(g.area for _, g in catchments_list)),
                       "inside_boundary_m2": float(sum(g.intersection(boundary).area for _, g in catchments_list))},
        "excluded_m2": excluded_m2, "excluded_total_m2": float(sum(excluded_m2.values())),
        "workable_area_m2": workable.area, "warning_slope_workable_m2": warn_area.intersection(workable).area,
        "covering_deviation": covering_deviation,
        "ridge_fit": ridge_ratio,
        "conditions": {"network": not network_errors,
                       "covering": abs(covering_deviation) <= OVERLAP_COVERAGE_TOL},
        "main_lines": [{code_k: r[code_k] for code_k in ("id", "segments", "strahler_max", "catchment_m2",
                                             "length_m", "lower_end", "receiver_id", "inflows")}
                      for r in main_line_recs],
        "secondary_valleys": secondary_data,
        "decision_secondary_valley_exclusion": secondary_decision,
        "warning": warning,
        "failed": failed, "todos": todos, "output_files": output_files,
    })
    report_path = k.write_report(cfg, STEP, report)
    summary = {"valley_count": stat["valley_count"], "primary_count": stat["primary_count"],
                 "ridge_count": len(ridges), "catchment_count": len(catchments_list),
                 "excluded_m2": round(sum(excluded_m2.values()), 4),
                 "workable_area_m2": round(workable.area, 4), "main_line_count": len(main_line_recs),
                 "secondary_count": len(secondary_all), "secondary_excluded": sorted(excluded_secondary)}
    k.update_status(cfg, STEP, code, input_files, CONFIG_KEYS, DECISION_KEYS,
                      output_files + [str(report_path)], summary,
                      DECISION_SECONDARY if todos else None)

    if own and _variant_hash(variant_path) == expected:
        variant_path.unlink()
    elif variant_path.exists():
        print(f"The foreign or changed variant file was kept: {variant_path}", file=sys.stderr)

    if not a.quiet:
        print(f"Working DEM: {path_of.work_dem} ({H} × {W} cells, {k.number(cell, 2)} m); extra "
              f"smoothing σ = {k.number(p['smoothing_sigma_m'], 1)} m")
        print(f"Valleys (threshold {float(threshold):g} m²): {stat['valley_count']} segments, per order "
              f"{stat['count_per_order']}, total length {k.number(stat['total_length_m'], 0)} m; "
              f"primary {stat['primary_count']}")
        print(f"Main valley lines (from valley head to outlet, up the larger branch at each "
              f"confluence): {len(main_line_recs)}")
        for r in main_line_recs:
            print(f"  {r['id']}: {r['segments'].replace(',', ' → ')}; highest order "
                  f"{r['strahler_max']}, catchment {k.number(r['catchment_m2'], 0)} m², length "
                  f"{k.number(r['length_m'], 0)} m, "
                  + (f"joins valley {r['receiver_id']}" if r["lower_end"] == "confluence"
                     else "outlet")
                  + (f"; inflows: {r['inflows']}" if r["inflows"] else ""))
        if secondary_data:
            print(f"Higher-order valleys (Strahler order > {order_no}; the strip is "
                  f"{k.number(strip_zone, 1)} m wide, landform.secondary_valley_strip_m):")
            for m in secondary_data:
                print(f"  {m['id']} (main line {m['main_line_id']}, order {m['strahler']}): catchment "
                      f"{k.number(m['catchment_m2'], 0)} m², length {k.number(m['length_m'], 0)} m, "
                      f"gradient {k.percent(m['gradient_pct'])} ({k.number(m['z_above_m'], 2)} → "
                      f"{k.number(m['z_below_m'], 2)} m), strip inside the boundary "
                      f"{k.number(m['strip_m2'], 0)} m²; excluded: "
                      + ("yes" if m["id"] in excluded_secondary else "no")
                      + "; flattening in the strip: "
                      + (f"yes (r = {k.number(m['flattening_r_min'], 2)}, z = "
                         f"{k.number(m['flattening_z_m'], 2)} m, possible keypoint)"
                         if m["flattening_in_strip"] else "no"))
        print(f"Ridges (threshold {float(p['ridge_threshold_m2']):g} m²): {len(ridges)} segments, "
              f"total length {k.number(report['ridges']['total_length_m'], 0)} m")
        print(f"Catchments: {len(catchments_list)}; inside the boundary "
              f"{k.number(report['catchments']['inside_boundary_m2'], 0)} m²")
        _print_classes(class_mark)
        print("Excluded area by reason: " + ", ".join(
            f"{reason} {k.number(m2, 0)} m²" for reason, m2 in excluded_m2.items()))
        print(f"Workable area: {k.number(workable.area, 0)} m² of {k.number(boundary_m2, 0)} m² "
              f"(difference {k.percent(100 * covering_deviation, 3)})")
        if ridge_ratio is not None:
            print(f"{k.percent(100 * ridge_ratio, 1)} of the common catchment boundary is within 2 "
                  "cells of a ridge line (informative).")
        print(f"Report: {report_path}; run time {k.number(time.perf_counter() - start_time, 1)} s")
    _closing(code, todos, failed, warning)
    return code


def _row_buffer():
    """Line-buffered output: the error message (stderr) ends up at the end, not in the middle."""
    try:
        sys.stdout.reconfigure(line_buffering=True)
    except (AttributeError, ValueError):
        pass


def _log(cfg, topic):
    """Example decision log path to write in: <decision_log_dir>/YYYY-MM-DD-<topic>.md."""
    return f"{k.value(cfg, 'project.decision_log_dir')}/YYYY-MM-DD-{topic}.md"


def _flattening_values(cfg):
    """Keys of the flattening flag in a strip, from the `keypoint.*` values of step 03:
    (gradient_window_m, a_significant_r_max, mouth_dist_m); exit code 1 for a bad value."""
    output = []
    for title in ("gradient_window_m", "a_significant_r_max", "mouth_dist_m"):
        v = k.value(cfg, f"keypoint.{title}")
        if isinstance(v, bool) or not isinstance(v, (int, float)) or not math.isfinite(v) \
                or v < 0 or (v == 0 and title != "mouth_dist_m"):
            k.exit_with(k.CODE_BAD_INPUT, f"Error: the value of keypoint.{title} is not valid: {v}")
        output.append(float(v))
    return tuple(output)


def threshold_table(candidates):
    """Comparison table of the valley threshold variants for the report: per threshold the number
    of segments and main lines, the shortest branch, the total lengths."""
    return [{"threshold_m2": j["threshold_m2"], "layer_name": r, "segment_count": j["valley_count"],
             "primary_count": j["primary_count"], "main_line_count": j["main_line_count"],
             "shortest_m": j["shortest_m"],
             "shortest_primary_m": j["shortest_primary_m"],
             "primary_total_length_m": j["primary_total_length_m"],
             "total_length_m": j["total_length_m"]} for r, j in candidates.items()]


def threshold_table_rows(table_data):
    """Printed rows of the threshold table (for the end of the output)."""
    rows = ["Valley threshold variants (the layers are in landform-variants.gpkg):",
             f"  {'thresh. (m²)':>12} {'segment':>8} {'prim.':>8} {'main':>8} "
             f"{'shortest branch (m)':>19} {'primary total len. (m)':>22}"]
    for r in table_data:
        rows.append(f"  {r['threshold_m2']:>12g} {r['segment_count']:>8} {r['primary_count']:>8} "
                     f"{r['main_line_count']:>8} "
                     f"{k.number(r['shortest_primary_m'], 0) + ' / ' + k.number(r['shortest_m'], 0):>19} "
                     f"{k.number(r['primary_total_length_m'], 0):>22}")
    rows.append("  (shortest branch: among primary segments / among all segments)")
    return rows


def _closing(code, todos, failed, warnings_list=(), table_rows=()):
    """End of the output: every stop, warning and unmet condition in one place, with the code."""
    sys.stdout.flush()
    if todos or failed or warnings_list or table_rows:
        print("=" * 72)
    for row_line in table_rows:
        print(row_line)
    for row_line in failed:
        print(f"Not met: {row_line}")
    for row_line in warnings_list:
        print(f"Warning: {row_line}")
    for row_line in todos:
        print(f"Decision needed: {row_line}")
    print({k.CODE_DONE: "Step 02 done (0).",
           k.CODE_CONDITION_FAILED: "Step 02: a measurable condition was not met (2).",
           k.CODE_DECISION_NEEDED: "Step 02 stopped (decision needed) (3)."}[code])


def _print_classes(class_list):
    print("Slope classes inside the boundary: " + ", ".join(
        f"{o['class_id']} {k.percent(100 * o['ratio'], 1)}" for o in class_list))


if __name__ == "__main__":
    raise SystemExit(main(sys.argv[1:]))
