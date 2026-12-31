"""The whole area is scored. No tree changes the scored area."""
import math
from fractions import Fraction

import numpy as np


def lowest_part(x, weight, fraction):
    """Exact area fraction, trimming the weight of the sub-square on the limit."""
    i = np.argsort(x)
    w = weight[i]
    target = float(w.sum()) * fraction
    return float(np.dot(x[i], np.clip(target - (np.cumsum(w) - w), 0, w)) / target)


def permille(x):
    """Mean of the most loaded 0.1%, with a fraction of the last cell."""
    n_items = x.size / 1000
    n = math.ceil(n_items)
    upper = np.partition(x, -n)[-n:]
    return float((upper[1:].sum() + (n_items-n+1)*upper[0]) / n_items)


def decimal_group(i, j, axes, window_m):
    """Squares counted from the origin of the projected grid. On a shared edge the larger index wins."""
    side = Fraction(str(window_m))
    if side < max(abs(h) for _, h in axes):
        raise ValueError("The evaluation window must be at least one cell.")

    def pass_spacing(index, axis_line):
        x, h = axis_line
        # One row of divisions per axis is enough. Shifting by whole squares does not affect the order either.
        a, b = int(index.min()), int(index.max())
        x = (x+a*h) % side
        c = np.fromiter(((x+k*h)//side for k in range(b-a+1)), dtype=np.int64)
        return c[index-a]

    # Sort by column, then northing. The multiplier is larger than any possible
    # y difference and no larger than the number of grid rows.
    x, y = pass_spacing(j, axes[0]), pass_spacing(i, axes[1])
    key_of = x*(int(np.ptp(y))+1) + y
    _, ids_taken, n_items = np.unique(key_of, return_counts=True, return_inverse=True)
    return ids_taken.reshape(-1), n_items


def windows(t, window_m):
    from terrain import water_axes

    i, j = np.nonzero(t.is_inside)
    if not getattr(t, "old_grid", False):
        return decimal_group(i, j, water_axes(t), window_m)
    if window_m < t.cell:
        raise ValueError("The evaluation window must be at least one cell.")
    x, y = t.transform_fn @ (j + .5, i + .5)
    c = np.column_stack((np.floor(x / window_m), np.floor(y / window_m)))
    _, ids_taken, n_items = np.unique(c, axis=0, return_counts=True, return_inverse=True)
    return ids_taken.reshape(-1), n_items


def distribution(water, group):
    index, n_items = group
    # bincount sums 64-bit floats.
    water = np.asarray(water, dtype=float)
    # Change units only at extreme magnitudes, for the variance. The mean is at
    # least 1/N of the peak, the sum of squares at most N·peak².
    boundary = np.finfo(float)
    scale_max = float(water.max())
    if (0. < scale_max < 2*water.size*math.sqrt(boundary.tiny)/boundary.eps
            or scale_max > math.sqrt(float(boundary.max)/water.size)):
        water = water / scale_max
    else:
        scale_max = 1.
    x = np.bincount(index, weights=water) / n_items
    avg = float(water.mean())
    quarter = lowest_part(x, n_items, .25)
    return {"mean_mm": avg*scale_max, "lower_quarter_mm": quarter*scale_max, "lower_tenth_mm": lowest_part(x, n_items, .1)*scale_max,
            "du": quarter / avg if avg else None,
            "cv": float(np.sqrt(np.average((x - avg)**2, weights=n_items))) / avg if avg else None,
            "cell_cv": float(water.std()) / avg if avg else None}


def metric_kind(t, r, group, trees, rain_mm, outer_m2):
    is_inside = t.is_inside
    infil = r["infiltration_mm"]
    at = r["net_flux_m3"][is_inside]
    cs = r["surface_peak_l_s_m"][is_inside]
    elapsed = r["water_time_s"][is_inside]
    a = t.cell**2 / 1000
    rainfall = float(rain_mm * a * at.size)
    incoming = float(rain_mm * outer_m2.sum() / 1000)
    output = float(r["outflow_m3"].sum())
    soil, surface, strip_zone = [float(r[k][is_inside].sum(dtype=float) * a)
                           for k in ["infiltration_mm", "surface_mm", "strip_mm"]]
    remainder = rainfall + incoming - output - soil - surface - strip_zone
    if not abs(remainder) <= 1e-8 * max(1, rainfall + incoming):
        raise ArithmeticError(f"The final balance is off by {remainder} m³.")
    place = infil[trees] if trees is not None else np.empty(0)
    return dict(rain_m3=rainfall, influx_m3=incoming, outflow_m3=output, infiltration_m3=soil,
                per_block_m3=r["per_block_m3"],
                rain_end_s=r["rain_end_s"], one_percent_s=r["one_percent_s"],
                one_permille_s=r["one_permille_s"], last_five_min_l_s=r["last_five_min_l_s"],
                retained_ratio=(surface+strip_zone)/(rainfall+incoming) if rainfall+incoming else None,
                retained_mm=(surface+strip_zone)/(a*at.size),
                local_balance_error_m3=r["local_balance_error_m3"],
                surface_redistribution_m3=float(np.maximum(0., r["surface_net_m3"]).sum()),
                strip_redistribution_m3=float(np.maximum(0., r["strip_net_m3"]).sum()),
                surface_m3=surface, strip_m3=strip_zone, peak_l_s=r["peak_l_s"], peak_end_s=r["peak_end_s"],
                loaded_m3=permille(at), max_net_flux_m3=float(at.max()),
                max_throughflow_m3=float(r["throughflow_m3"][is_inside].max()),
                max_edge_peak_l_s_m=float(r["edge_peak_l_s_m"][is_inside].max()),
                max_strip_throughflow_m3=float(r["strip_throughflow_m3"][is_inside].max()),
                max_strip_peak_l_s=float(r["strip_peak_l_s"][is_inside].max()),
                loaded_throughflow_m3=permille(r["throughflow_m3"][is_inside]),
                loaded_l_s_m=permille(cs),
                max_l_s_m=float(cs.max()), max_water_time_s=float(elapsed.max()),
                half_hour_water_m2=float((elapsed >= 1800).sum()*t.cell**2),
                limited_ratio=r["limited_ratio"],
                depth_peak_s=r["depth_peak_s"], at_peak_surface_m3=r["at_peak_surface_m3"],
                at_peak_above_half_m_m2=r["at_peak_above_half_m_m2"],
                max_above_half_m_m2=r["max_above_half_m_m2"],
                surface_limited_ratio=r["surface_limited_ratio"],
                strip_limited_ratio=r["strip_limited_ratio"],
                froude_above_half=r["froude_above_half"], froude_above_one=r["froude_above_one"],
                discarded_ratio=r["discarded_ratio"],
                strip_iteration_count=r["strip_iteration_count"],
                strip_iteration_max=r["strip_iteration_max"],
                strip_halving_count=r["strip_halving_count"],
                strip_halving_max=r["strip_halving_max"],
                strip_remainder_max_m3=r["strip_remainder_max_m3"],
                dt_min_s=r["dt_min_s"],
                dt_max_s=r["dt_max_s"],
                dt_time_mean_s=r["dt_time_mean_s"], dt_per_minute_s=r["dt_per_minute_s"],
                strip_entry_m3=r["strip_entry_m3"],
                strip_exit_m3=r["strip_exit_m3"],
                infiltration_from_strip_m3=r["infiltration_from_strip_m3"],
                limited_volume_ratio=r["limited_volume_ratio"],
                max_surface_mm=float(r["max_surface_mm"][is_inside].max()),
                strip_cross_section=r["strip_cross_section"],
                strip_transfer_m3=r["strip_transfer_m3"], max_error_m3=r["balance_error_m3"],
                step_count=r["step_count"], tree_mean_mm=float(place.mean()) if place.size else None,
                tree_lower_tenth_mm=lowest_part(place, np.ones(place.size), .1) if place.size else None,
                **distribution(infil[is_inside], group))


def matches(a, b):
    """Raw water amounts and depths are compared with a rounding tolerance."""
    return math.isclose(a, b, rel_tol=1e-12, abs_tol=1e-12)


def balance_cell_count(area_m2, cell_m):
    """The area consists of whole water cells with equal sides."""
    for title, x in (("area_m2", area_m2), ("cell_m", cell_m)):
        if type(x) not in (int, float) or not math.isfinite(x) or x <= 0:
            raise ValueError(f"The water balance needs a positive {title}.")
    n_items = area_m2/cell_m/cell_m
    if not math.isfinite(n_items) or round(n_items) < 1 or not matches(n_items, round(n_items)):
        raise ValueError("The water balance area differs from the area of whole cells.")
    return round(n_items)


def check_balance(plans, area_m2, *, cell_m, rain_mm, influx_m3, window_cells, grid=None):
    """Water grid, volumes and the distribution over the same area must agree."""
    n_items = balance_cell_count(area_m2, cell_m)
    if grid is not None and (not matches(cell_m, grid.cell)
                            or not matches(area_m2, grid.cell**2 * grid.is_inside.sum())):
        raise ValueError("The cell size or area of the water balance differs from the original water grid.")
    weight = np.asarray(window_cells)
    if (weight.ndim != 1 or weight.dtype.kind not in "ui" or not weight.size
            or weight.min() <= 0 or weight.max() > n_items or weight.sum() != n_items):
        raise ValueError("The measuring windows of the water balance do not cover the cells.")
    small, large = int(weight.min()), int(weight.max())
    for plan in plans:
        if rain_mm is not None and plan["cases"].keys() != rain_mm.keys():
            raise ValueError("The cases of the water balance differ from the task.")
        for case_item, x in plan["cases"].items():
            place = f"{plan['id']} / {case_item}"
            mm = rain_mm[case_item] if rain_mm is not None else None
            check_balance_row(x, place, area_m2, mm, influx_m3[case_item], n_items, small, large)


def check_balance_row(x, place, area_m2, rain_mm, influx_m3, n_items, minimal, largest_one):
    """Shared check. The grid can be absent; then the cell count is unknown."""
    def valid(x):
        return type(x) in (int, float) and math.isfinite(x) and x >= 0

    # Within one square bincount adds the cells' water in order.
    tolerance = min(1e-8, max(1e-12, n_items*math.ulp(1.))) if n_items is not None else 1e-8

    def larger(a, b):
        return a > b and not math.isclose(a, b, abs_tol=tolerance, rel_tol=tolerance)

    one_mm = area_m2/1000
    field_names = ("rain_m3", "influx_m3", "outflow_m3", "infiltration_m3", "surface_m3", "strip_m3",
             "mean_mm", "retained_mm", "lower_tenth_mm", "lower_quarter_mm")
    if not all(valid(x.get(k)) for k in field_names):
        raise ValueError(f"{place}: incomplete or invalid water balance.")
    if rain_mm is not None and not matches(rain_mm*one_mm, x["rain_m3"]):
        raise ValueError(f"{place}: the rainfall of the water balance differs from rain times area.")
    if bool(influx_m3) != bool(x["influx_m3"]) or not matches(influx_m3, x["influx_m3"]):
        raise ValueError(f"{place}: the external run-on of the water balance differs from the task.")
    incoming = x["rain_m3"] + x["influx_m3"]
    stored = x["surface_m3"] + x["strip_m3"]
    ratio = x.get("retained_ratio")
    if not matches(x["mean_mm"]*one_mm, x["infiltration_m3"]):
        raise ValueError(f"{place}: the infiltration of the water balance differs from the area mean.")
    if (not matches(x["retained_mm"]*one_mm, stored)
            or (incoming and (not valid(ratio) or not matches(ratio, stored/incoming)))
            or (not incoming and ratio is not None)):
        raise ValueError(f"{place}: the final storage of the water balance differs from the given depth or ratio.")
    if not math.isfinite(incoming) or not abs(incoming-x["outflow_m3"]-x["infiltration_m3"]-stored) <= 1e-8*max(1., incoming):
        raise ValueError(f"{place}: the closing sum of the water balance differs from the total input.")
    tenth, quarter, avg = x["lower_tenth_mm"], x["lower_quarter_mm"], x["mean_mm"]
    du, cv, cell_cv = (x.get(k, -1) for k in ("du", "cv", "cell_cv"))
    if not avg:
        if tenth or quarter:
            raise ValueError(f"{place}: with zero infiltration both lower means of the water balance are zero.")
        if (du, cv, cell_cv) != (None, None, None):
            raise ValueError(f"{place}: with zero infiltration the relative metrics of the water balance are undefined.")
        return
    # If the smallest square covers at least 10%, the lower-tenth mean holds up to the
    # end of the first square. From 25% up the same is true of the quarter.
    p = max(.1, min(.25, minimal/n_items)) if n_items is not None else .1
    tenth, quarter = tenth/avg, quarter/avg
    # The mean of the part from p to 25% is at most the mean of the other 75%.
    if (larger(tenth, quarter) or larger(quarter, 1.)
            or larger((1-p)*quarter, 1-4*p+3*p*tenth)):
        raise ValueError(f"{place}: the lower tenth, quarter and mean of the water balance are out of the expected order.")
    # To the variance between the quarter and the rest, add the difference between
    # the first p part of the lower quarter and the remainder after it.
    multiplier = math.sqrt(p/(1-4*p)) if p < .25 else 0.
    if (not all(map(valid, (du, cv, cell_cv))) or not matches(du, quarter)
            or larger(du, 1.) or larger(cv, cell_cv)
            or larger(math.hypot((1-du)/math.sqrt(3), (du-tenth)*multiplier), cv)):
        raise ValueError(f"{place}: the ratio or relative scatter of the water balance is outside the possible values.")
    if n_items is None:
        return
    # The minimum is at most the mean of the tenth and covers at least the smallest
    # square. For the smallest scatter the rest is uniform.
    window_max_cv = math.sqrt(n_items/minimal-1)
    # For a given lower quarter, putting the surplus in the smallest square gives the
    # largest scatter. The sum of squares of the cells within a square is at most
    # the square of their summed water.
    if (larger(cell_cv, math.sqrt(n_items-1)) or larger(1-tenth, cv*window_max_cv)
            or larger(cv, window_max_cv) or (window_max_cv and larger(cv/window_max_cv, 1-du))
            or larger(cell_cv, math.hypot(math.sqrt(largest_one)*cv, math.sqrt(largest_one-1)))):
        raise ValueError(f"{place}: this water balance distribution is impossible with these measuring windows.")


def par(base, new, limits):
    """Same terrain and grid, paired case by case. A positive value is an improvement of the two main metrics."""
    reasons = []
    if base["shared"] != new["shared"] or not base["cases"] or base["cases"].keys() != new["cases"].keys():
        raise ValueError("Different conditions or inputs, or missing cases.")
    if new["geometry_ok"] is not True:
        reasons.append("unchecked or faulty geometry")
    if new["incoming_m3"] + new["out_m3"] > limits["earth_m3"] + 1e-8:
        reasons.append("too much earthwork")
    water = water_pair(base["cases"], new["cases"], limits, detailed=True)
    reasons.extend(water["reasons"])
    return dict(base=base["id"], candidate=new["id"], improved=not reasons, reasons=reasons,
                load=water["load"], average_improvement_mm=water["average_improvement_mm"],
                average_cv_improvement=water["average_cv_improvement"], pairs=water["pairs"])


def new_strips(log):
    """Each new load is identified separately for every actual comparison."""
    seen = set()
    for step in log:
        for key_of in ("vs_base", "vs_previous", "vs_earthwork"):
            par = step[key_of]
            if par is None or "base" not in par:
                continue
            for ident, metrics in par["load"].items():
                mark = par["base"], par["candidate"], ident
                if metrics["new_strip"] and mark not in seen:
                    seen.add(mark)
                    yield mark


def strip_flag(log):
    n_items = sum(1 for _ in new_strips(log))
    if n_items:
        print(f"Among rejected candidates, new strip loads appeared in {n_items} separate plan pairs and rains. "
              "Check the load fields in the log and the receiving ground on site. "
              "The computation cannot tell whether the load does harm.")


def water_pair(base, new, limits, *, detailed=False):
    """Water balances of identical rains only. This does not yet qualify the plan."""
    if not base or base.keys() != new.keys():
        raise ValueError("Missing or different water balances.")
    reasons, deltas, load = [], {}, {}
    ratio = 1 + limits["worsening_pct"] / 100
    flow = ("peak_l_s", "outflow_m3", "loaded_m3", "loaded_l_s_m", "max_l_s_m",
               "loaded_throughflow_m3", "max_edge_peak_l_s_m")
    strip_zone = ("max_strip_peak_l_s", "max_strip_throughflow_m3")
    for ident, a in base.items():
        b = new[ident]
        for key_of in ("rain_m3", "influx_m3", "rain_end_s"):
            if (key_of not in a or key_of not in b or not math.isfinite(a[key_of]) or a[key_of] < 0
                    or not matches(a[key_of], b[key_of])):
                raise ValueError(f"{ident}: different or missing water load ({key_of}).")
        delta = {k: b[k] - a[k] for k in ("mean_mm", "infiltration_m3", "lower_quarter_mm",
                                          *flow, *strip_zone, "lower_tenth_mm", "max_surface_mm", "half_hour_water_m2")}
        mm, m3 = delta["mean_mm"], delta["infiltration_m3"]
        if ((mm < 0 < m3 or m3 < 0 < mm) and not matches(a["mean_mm"], b["mean_mm"])
                and not matches(a["infiltration_m3"], b["infiltration_m3"])):
            reasons.append(f"{ident}: infiltration depth and volume changed in opposite directions")
        if a["cv"] is None or b["cv"] is None:
            reasons.append(f"{ident}: no relative scatter with zero infiltration")
            delta["cv_improvement"] = None
        else:
            delta["cv_improvement"] = a["cv"] - b["cv"]
        if delta["lower_quarter_mm"] < -1e-9:
            reasons.append(f"{ident}: the lower quarter receives less")
        # The margin is in the same unit as the metric itself.
        margin, new_strip = {}, {}
        for k in flow + strip_zone:
            if any(not math.isfinite(x) or x < 0 for x in (a[k], b[k])):
                raise ValueError(f"{ident}: invalid runoff metric ({k}).")
            if k in strip_zone and a[k] == 0:
                margin[k] = None
                if b[k] > 1e-6:
                    new_strip[k] = b[k]
                    reasons.append(f"{ident}: {k} new strip load, awaiting a field check")
                continue
            margin[k] = (a[k] * ratio + 1e-6) - b[k]
            if margin[k] < 0:
                reasons.append(f"{ident}: {k} above tolerance")
        if detailed:
            load[ident] = dict(margin=margin, new_strip=new_strip)
        deltas[ident] = delta
    mm = float(np.mean([d["mean_mm"] for d in deltas.values()]))
    cvk = [d["cv_improvement"] for d in deltas.values()]
    cv = float(np.mean(cvk)) if None not in cvk else None
    if mm <= limits["min_mm"]:
        reasons.append("area infiltration fell" if mm < 0 else "area infiltration did not rise enough")
    if cv is None or cv <= limits["min_cv"]:
        reasons.append("the relative scatter cannot be computed" if cv is None else
                    "the relative scatter rose" if cv < 0 else "the relative scatter did not fall enough")
    metrics = dict(water_improved=not reasons, reasons=reasons, average_improvement_mm=mm,
                 average_cv_improvement=cv, pairs=deltas)
    if detailed:
        metrics["load"] = load
    return metrics


def sequence(plans, limits):
    """Fixed order; no weighted score and no tolerance that grows from variant to variant."""
    base = best_one = plans[0]
    log = []
    for i, new in enumerate(plans[1:], 1):
        vs_base = par(base, new, limits)
        vs_previous = vs_base if best_one is base else par(best_one, new, limits)
        accepted = vs_base["improved"] and vs_previous["improved"]
        vs_earthwork = None
        if new.get("earthwork"):
            # Earthwork is measured against the otherwise identical row and subsoiling plan.
            same = next((p for p in plans[:i] if not p["earthwork"]
                           and p["pair_ident"] == new["pair_ident"]), None)
            if same is None:
                vs_earthwork = dict(improved=False, reasons=["the identical pair without earthwork is missing"])
            else:
                vs_earthwork = par(same, new, limits)
            accepted = accepted and vs_earthwork["improved"]
        log.append(dict(accepted=accepted, vs_base=vs_base, vs_previous=vs_previous, vs_earthwork=vs_earthwork))
        if accepted:
            best_one = new
    return best_one["id"], log
