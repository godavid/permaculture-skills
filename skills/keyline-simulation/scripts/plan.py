"""Checks on adopted plans and on the shared trial conditions."""
import hashlib
import json
import math
from datetime import datetime, timedelta
from pathlib import Path
import re
from statistics import median

import numpy as np
import pyogrio
from shapely.ops import substring
import rasterio
import shapely

from terrain import chain, strip_profile, strip_axis, layer_name, number, merge_up, vector_source


def unique_vals(pairs):
    d = {}
    for k, v in pairs:
        if k in d:
            raise ValueError(f"Duplicate JSON key: {k}")
        d[k] = v
    return d


def read_file(file_path):
    return json.loads(Path(file_path).read_text(encoding="utf-8"), object_pairs_hook=unique_vals)


def keys_list(info, mandatory, possible=()):
    if not isinstance(info, dict):
        raise ValueError("The settings must be a JSON object.")
    missing = set(mandatory) - info.keys()
    surplus = info.keys() - set(mandatory) - set(possible)
    if missing or surplus:
        raise ValueError(f"Missing field: {sorted(missing)}, unknown field: {sorted(surplus)}.")


def sha(file_path):
    with Path(file_path).open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def ids_taken(info):
    b = json.dumps(info, ensure_ascii=False, allow_nan=False, sort_keys=True, separators=(",", ":"))
    return hashlib.sha256(b.encode()).hexdigest()


def sources(files_list):
    output = {}
    for title in files_list:
        if not isinstance(title, str):
            continue
        path_of = vector_source(title)[0] if "|" in title else title
        if "|" not in title and any(Path(path_of + finish_end).exists() for finish_end in ("-wal", "-journal")):
            raise ValueError(f"Unclosed file: {path_of}. Save and close the editor.")
        if path_of not in output:
            output[path_of] = sha(path_of)
            for end in (".msk", ".aux.xml"):
                if Path(path_of + end).exists():
                    output[path_of + end] = sha(path_of + end)
    return output


def title(k):
    if not isinstance(k, str) or not re.fullmatch("[a-z][a-z0-9-]{0,63}", k):
        raise ValueError(f"A name must start with a lowercase letter and hold at most 64 lowercase letters, digits and hyphens: {k}")


def events(rains, pause_s=21600):
    """Trimming trailing zeros or splitting uniform blocks does not make a new verification rain."""
    if not isinstance(rains, dict) or not rains:
        raise ValueError("At least one rain is required.")
    pause = timedelta(seconds=number(pause_s, "pause_s"))
    seen = []
    for ident, e in rains.items():
        title(ident)
        keys_list(e, ("rain", "role", "starts"), ("source", "total_mm"))
        if e["role"] not in ("search", "verification"):
            raise ValueError("Unknown rain role.")
        t = datetime.fromisoformat(e["starts"])
        if t.tzinfo is None:
            raise ValueError("The rain start time needs a time zone.")
        profile_row = []
        for dt, mm in e["rain"]:
            number(dt, "duration", 1e-6)
            number(mm, "rain_mm")
            q = mm / dt
            if profile_row and math.isclose(q, profile_row[-1][1], rel_tol=1e-10, abs_tol=1e-10):
                profile_row[-1][0] += dt
            elif q or profile_row:
                profile_row.append([dt, q])
        if profile_row and not profile_row[-1][1]:
            profile_row.pop()
        if not profile_row:
            raise ValueError("Empty rain.")
        total_sum = sum(v for _, v in e["rain"])
        if not math.isclose(total_sum, e.get("total_mm", total_sum), abs_tol=1e-8):
            raise ValueError(f"The given rain total does not match the data: {ident}")
        end = t + timedelta(seconds=sum(dt for dt, _ in e["rain"]))
        for starts, finish_end, p, role in seen:
            if (starts < end and t < finish_end) or (len(p) == len(profile_row) and np.allclose(
                    p, profile_row, rtol=1e-10, atol=1e-10)):
                raise ValueError(f"Overlapping or identical rain profile: {ident}")
            if e["role"] != role and max(starts-end, t-finish_end) < pause:
                raise ValueError(f"The verification rain is too close to a search rain: {ident}")
        seen.append((t, end, profile_row, e["role"]))


def conflict(rains, pause, old, old_pause):
    for n, new in rains.items():
        if new["role"] == old["role"] == "search":
            continue
        # The check between two separate registers is a separate occasion; a pause is needed there too.
        try:
            events(dict(old=dict(old, role="search"), new=dict(new, role="verification")),
                      max(old_pause, pause))
        except ValueError as h:
            raise ValueError(f"A verification rain already used in the project, or too close to one ({n}). {h}") from h


def claims(log):
    """Search and reservation read the same local record, identified by name."""
    for file_path in sorted(log.iterdir()):
        if not file_path.name.endswith(".rain.json"):
            continue
        if file_path.is_symlink() or not file_path.is_file():
            raise ValueError("The event log may only hold local record files.")
        old = read_file(file_path)
        if not isinstance(old, dict) or file_path.name != ids_taken(old)+".rain.json":
            raise ValueError("Damaged event log.")
        keys_list(old, ("manifest_sha256", "pause_s", "rains", "cause_analysis"))
        events(old["rains"], old["pause_s"])
        if {e["role"] for e in old["rains"].values()} != {"search", "verification"}:
            raise ValueError("Incomplete event log.")
        yield file_path, old


def inputs(k):
    keys_list(k, ("version", "terrain", "states", "rains", "plans", "limits"), ("pause_s",))
    if type(k["version"]) is not int or k["version"] != 1:
        raise ValueError("Unknown trial version.")
    environment = k["terrain"]
    keys_list(environment, ("dem", "boundary", "window_m"),
           ("exclude", "merging", "offset", "outer", "fitting_m", "strip_spacing_m", "half_spacing"))
    if type(environment.get("half_spacing", False)) is not bool:
        raise ValueError("half_spacing must be true or false.")
    if "strip_spacing_m" in environment:
        number(environment["strip_spacing_m"], "strip_spacing_m", .001)
    number(environment["window_m"], "window_m", 1e-6)
    number(environment.get("fitting_m", 0), "fitting_m")
    events(k["rains"], k.get("pause_s", 21600))
    condition = k["limits"]
    mandatory = ("min_cv", "min_mm", "worsening_pct", "earth_m3")
    keys_list(condition, mandatory)
    for key_of in mandatory:
        number(condition[key_of], key_of)
    if (not isinstance(k["states"], dict) or not k["states"] or
            not isinstance(k["plans"], list) or not k["plans"]):
        raise ValueError("At least one state and one plan are required.")
    if not isinstance(environment.get("exclude", []), list) or not isinstance(environment.get("outer", []), list):
        raise ValueError("exclude and outer (run-on points) must be lists.")
    files_list = [environment["dem"], environment["boundary"], *environment.get("exclude", [])]
    for ident, a in k["states"].items():
        title(ident)
        keys_list(a, ("k_mm_h", "suction_mm", "outer_fraction", "dt_s", "after_rain_s", "microrelief_mm",
                   "manning", "width_m", "cross_section_m2", "multiplier", "conducts"),
                ("strip_n", "max_infiltration_mm", "k_factor", "flow", "side_m_s", "rim"))
        # The planner checks here too, before any computation starts.
        if type(a["conducts"]) is not bool:
            raise ValueError("conducts must be true or false.")
        for key_of in ("k_mm_h", "suction_mm"):
            if not isinstance(a[key_of], str):
                number(a[key_of], key_of)
        for key_of in ("after_rain_s", "microrelief_mm", "cross_section_m2", "multiplier", "max_infiltration_mm"):
            if key_of in a and (key_of != "max_infiltration_mm" or a[key_of] is not None):
                number(a[key_of], key_of)
        for key_of in ("dt_s", "manning", "width_m", "strip_n", "side_m_s"):
            if key_of in a and number(a[key_of], key_of) <= 0:
                raise ValueError(f"{key_of} must be positive.")
        number(a["outer_fraction"], "outer_fraction", 0, 1)
        number(a.get("k_factor", 1), "k_factor")
        if a.get("flow", "momentum") not in ("momentum", "diffusive"):
            raise ValueError('flow must be "momentum" or "diffusive".')
        if ("rim" in a and (a["rim"] not in ("dry", "slope")
                or (a.get("flow") == "diffusive" and a["rim"] == "slope"))):
            raise ValueError('rim must be "dry", or "slope" with the momentum engine.')
        if a["outer_fraction"] and not environment.get("outer"):
            raise ValueError("A run-on fraction needs an external catchment (terrain.outer).")
        files_list += [a["k_mm_h"], a["suction_mm"]]
    plans = {}
    machines = set()
    for p in k["plans"]:
        keys_list(p, ("id", "subsoiling"),
                ("rows", "tree_spacing_m", "passes", "delta_m", "metrics", "earthwork_metrics", "skip",
                 "rip_budget_m", "fewest_rip_pieces"))
        title(p["id"])
        if p["id"] in plans:
            raise ValueError("Duplicate plan id.")
        if p["subsoiling"] not in ("none", "tree_row", "row_spacing", "everything"):
            raise ValueError("Unknown subsoiling.")
        if p["subsoiling"] in ("everything", "row_spacing") and not p.get("passes"):
            raise ValueError("Give the passes between the rows.")
        if p["subsoiling"] in ("everything", "tree_row") and not p.get("rows"):
            raise ValueError("Give the tree rows.")
        if ("rows" in p) != ("tree_spacing_m" in p) or ("metrics" in p and "rows" not in p):
            raise ValueError("Tree rows need tree_spacing_m; the geometry check (metrics) needs rows.")
        if "rows" in p:
            number(p["tree_spacing_m"], "tree_spacing_m", 1e-3)
        if "fewest_rip_pieces" in p and ("rip_budget_m" not in p or type(p["fewest_rip_pieces"]) is not bool):
            raise ValueError("fewest_rip_pieces must be a boolean and needs rip_budget_m.")
        if "rip_budget_m" in p:
            number(p["rip_budget_m"], "rip_budget_m", .001)
            if not plans:
                raise ValueError("A rip_budget_m comparison cannot be the baseline. Give the reference plan first.")
            if p["subsoiling"] == "none":
                raise ValueError("rip_budget_m needs a plan with subsoiling.")
            if "metrics" in p:
                raise ValueError("A rip_budget_m comparison cannot use the full drawing's metrics for selection.")
        if "metrics" in p:
            m = read_file(p["metrics"])
            machines.add((m["sha256"]["config"], m["min_turning_radius_m"], m["machine_width_m"]))
            if len(machines) != 1:
                raise ValueError("The machine requirement or the starting configuration is not the same.")
        if "earthwork_metrics" in p and "delta_m" not in p:
            raise ValueError("Earthwork metrics need the complete signed change raster (delta_m).")
        if "skip" in p and p["subsoiling"] == "none":
            raise ValueError("skip can only be set together with subsoiling.")
        file_paths = [p.get(x) for x in (
            "rows", "passes", "delta_m", "metrics", "earthwork_metrics", "skip")]
        if "metrics" in p and "landform.gpkg" in m["sha256"]:
            hill = str(Path(p["rows"].rsplit("|", 1)[0]).with_name("landform.gpkg"))
            if m["file_sha256"].get("landform.gpkg") != sha(hill):
                raise ValueError("The check of the design landform layer differs or is missing.")
            file_paths.append(hill)
        plans[p["id"]] = sources(file_paths)
    return sources(files_list), plans


def earthwork(t, p, forbidden):
    if "delta_m" not in p:
        return t.z, 0., 0., []
    delta = t.read_file(p["delta_m"])
    if not np.isfinite(delta).all():
        raise ValueError("The earthwork grid needs 0, not an empty cell.")
    with rasterio.open(p["delta_m"]) as src:
        unit = (src.units[0] or "").strip().casefold()
        if unit and unit not in {"m", "metre", "meter", "metres", "meters"}:
            raise ValueError(f"Give the earthwork elevation change in metres ({unit}).")
        if np.count_nonzero(src.read(1)) != np.count_nonzero(delta):
            raise ValueError("The earthwork reaches outside the study window.")
    i, j = np.nonzero(delta)
    x, y = t.original @ (j, i)
    cells = shapely.box(x, y - t.original.a, x + t.original.a, y)
    if not np.all(shapely.covers(t.boundary, cells)) or shapely.intersects(forbidden, cells).any():
        raise ValueError("The earthwork reaches beyond the boundary or into an excluded area.")
    # The covered area and the two volumes are checked separately. The signed sum
    # would match even if a pit and a fill both disappeared.
    if not t.is_inside[i // t.n, j // t.n].all():
        raise ValueError("Part of the earthwork would be left out of the water grid. Use a finer grid.")
    a = t.original.a ** 2
    output, incoming = float(-delta[delta < 0].sum()*a), float(delta[delta > 0].sum()*a)
    coarse = merge_up(delta, t.n)
    for x, v in ((-coarse, output), (coarse, incoming)):
        if not math.isclose(float(x[x>0].sum()*t.cell**2), v, rel_tol=1e-10, abs_tol=1e-10):
            raise ValueError("Cut and fill would cancel each other within one cell of the water grid. "
                             "Use a finer grid.")
    return t.z + delta, output, incoming, cells


def continuous(file_path):
    """With the length column lost, the rip gaps must not be bridged."""
    layers = set(pyogrio.list_layers(file_path)[:, 0])
    for title in ("rips", "no_rip"):
        if title in layers and pyogrio.read_info(file_path, layer=title)["features"] != 0:
            raise ValueError(f"The {title} layer exists but the tree rows have no rip_length_m field.")


def plow_strip(df, layer_title, crs):
    """Above a break the tree row may stay continuous; the water path may not."""
    path_of = layer_title.rsplit("|", 1)[0]
    if "rips" not in pyogrio.list_layers(path_of)[:, 0]:
        raise ValueError("The tree rows give a rip length, but the rips layer is missing.")
    expected = dict(zip(df.id.astype(str), df.rip_length_m))
    if not all(isinstance(v, (int, float)) and math.isfinite(v) and v >= 0 for v in expected.values()):
        raise ValueError("Invalid rip length among the tree rows.")
    if not any(expected.values()) and pyogrio.read_info(path_of, layer="rips")["features"] == 0:
        return df.iloc[:0]
    rip = layer_name(path_of+"|rips", crs, line=True)
    rows = dict(zip(df.id.astype(str), df.geometry))
    if "row_id" not in rip or not set(rip.row_id.astype(str)) <= rows.keys():
        raise ValueError("The tree row of a rip cannot be identified.")
    if "length_m" not in rip:
        raise ValueError("The rip pieces have no length_m field.")
    pieces = {i: [] for i in rows}
    for r in rip.itertuples():
        i = str(r.row_id)
        g, h = rows[i], r.geometry
        a, b = sorted(g.project(shapely.Point(h.coords[j])) for j in (0, -1))
        # Saved layers hold vertices rounded to millimetres; the length fields hold
        # four decimals of the unrounded length.
        if (a>=b or not math.isfinite(r.length_m) or r.length_m<=0.
                or abs(h.length-(b-a))>.002 or h.hausdorff_distance(substring(g, a, b))>.0015
                or abs(h.length-r.length_m)>.0015*(len(h.coords)-1)+.00005):
            raise ValueError(f"The rip does not run on its tree row: {r.id}")
        pieces[i].append((a, b, r.length_m))
    for i, d in pieces.items():
        d.sort()
        if (any(x[1]>y[0]+1e-7 for x, y in zip(d, d[1:]))
                or abs(expected[i]-sum(h for _, _, h in d))>.00005*(len(d)+1)+1e-9):
            raise ValueError(f"Overlapping or incomplete rips: {i}")
    return rip


def drawing_layers(m, p):
    """A missing pass layer is accepted only when the drawing tool set it to null explicitly."""
    curve, files_list = m.get("continuous_curve"), m.get("file_sha256")
    if not isinstance(curve, dict) or not isinstance(files_list, dict):
        raise ValueError("The check of the curves or of the layers is missing.")
    if "passes" not in m:
        raise ValueError("It is not known whether passes were made.")
    machine_pass = m["passes"]
    if "passes" not in p:
        if machine_pass is not None or "passes.gpkg" in files_list or "passes" in curve:
            raise ValueError("Also give the passes layer that belongs to the geometry check.")
    elif not isinstance(machine_pass, dict):
        raise ValueError("The geometry report of the given passes is missing.")
    n_items = {"rows": m.get("row_count")}
    if machine_pass is not None:
        n_items["passes"] = machine_pass.get("n_items")
        number(machine_pass.get("min_side_offset_m"), "passes.min_side_offset_m")
    for title, piece in n_items.items():
        if type(piece) is not int or piece <= 0:
            raise ValueError(f"Invalid line count: {title}")
        metrics = curve.get(title)
        faulty = metrics.get("faulty_line_count") if isinstance(metrics, dict) else None
        if type(faulty) is not int or not 0 <= faulty <= piece:
            raise ValueError(f"Incomplete curve check: {title}")
    return n_items


def verified_drawing(m, piece):
    """Continuous curvature of the layers checked by drawing_layers, and the machine side offset."""
    boundary = number(m.get("machine_width_m"), "machine_width_m", 1e-3) / 2 - 1e-7
    return (m.get("version") == 2 and m.get("point_pattern") is False
            and all(m["continuous_curve"][r]["faulty_line_count"] == 0 for r in piece)
            and m.get("geometry_ok") is True and m.get("tight_side_offset_rows") == []
            and number(m.get("min_side_offset_m"), "min_side_offset_m") >= boundary
            and ("passes" not in piece or m["passes"]["min_side_offset_m"] >= boundary))


def soil_side_offset(f):
    """An old plan that only measures cell distance does not prove the continuous shape."""
    places = f.get("places")
    if (not isinstance(places, list) or not places or type(f.get("piece")) is not int
            or len(places) != f["piece"] or type(f.get("places_count")) is not int
            or not isinstance(f.get("reasons"), dict) or f["reasons"].get("is_chosen") != len(places)):
        raise ValueError("Measure all earthwork places again to get the machine side offset.")
    half = number(f["adjustment"]["machine_width_value"], "machine_width_value", 1e-9)/2
    dists = []
    idents = set()
    for h in places:
        if not isinstance(h, dict) or h.get("reason") != "is_chosen":
            raise ValueError("Only the chosen places count for the earthwork side offset.")
        ident = h.get("id")
        if type(ident) is not int or not 1 <= ident <= f["places_count"] or ident in idents:
            raise ValueError("Missing, invalid or duplicate earthwork id.")
        idents.add(ident)
        if "shape_side_offset_m" not in h or "cell_side_offset_m" not in h:
            raise ValueError("Measure the earthwork again with both the cell and the continuous-shape side offset.")
        separation = min(number(h[n], n) for n in ("shape_side_offset_m", "cell_side_offset_m"))
        if separation <= half or separation != number(h.get("side_offset_m"), "side_offset_m"):
            raise ValueError("The machine side offset next to the earthwork is too small or inconsistent.")
        dists.append(separation)
    if min(dists) != number(f.get("min_side_offset_m"), "min_side_offset_m"):
        raise ValueError("The smallest side offset does not match that of the chosen places.")


def centre_pieces(parts, budget, ident, *, fewest=False):
    """Allocate one budget across rows and passes, after all breaks and skips."""
    length = math.fsum(g.length for _, g in parts)
    if budget > length + 1e-8:
        raise ValueError(f"{ident}: only {length:.6f} m is available for {budget:g} m of ripping.")
    if budget >= length:
        return parts
    if fewest:
        # No other n pieces can cover more than the n longest. Ties keep input order.
        lengths = [g.length for _, g in parts]
        order = sorted(range(len(parts)), key=lengths.__getitem__, reverse=True)
        lo, hi = 1, len(parts)
        while lo < hi:
            n = (lo + hi) // 2
            if math.fsum(lengths[i] for i in order[:n]) + 1e-8 >= budget:
                hi = n
            else:
                lo = n + 1
        parts = [parts[i] for i in sorted(order[:lo])]
        length = math.fsum(g.length for _, g in parts)
        if budget >= length:
            return parts
    margin = (1 - budget / length) / 2
    result = []
    for row_id, g in parts:
        piece = substring(g, margin, 1 - margin, normalized=True)
        if piece.length <= 1e-7:
            raise ValueError(f"{ident}: the centre of {row_id} is too short. Increase rip_budget_m.")
        result.append((row_id, piece))
    return result


def survey(boundary, forbidden, dem):
    """The two footprints and work raster measured by the drawing tool."""
    return (hashlib.sha256(shapely.normalize(boundary).wkb).hexdigest(),
            hashlib.sha256(shapely.normalize(forbidden).wkb).hexdigest() if not forbidden.is_empty else None,
            sha(dem))


def check_survey(m, site, spacing):
    boundary, exclude, dem = site
    if m["boundary_sha256"] != boundary or m["exclude_sha256"] != exclude:
        raise ValueError("The boundary or exclusions of the geometry check differ.")
    if not isinstance(m["sha256"], dict) or m["sha256"]["work-dem.tif"] != dem or m["tree_spacing_m"] != spacing:
        raise ValueError("The terrain or tree spacing of the geometry check differs.")


def pattern(t, p, forbidden, strip_spacing=None, width_value=None, half_spacing=False):
    z, output, incoming, cells = earthwork(t, p, forbidden)
    work_dist = {}
    rim, surfaces, straightening = [], [], []
    original_length = 0.
    parts = []
    seen = np.zeros(t.is_inside.size, dtype=bool)
    strips, trees = [], None
    lengths = {"rows": 0., "passes": 0.}
    skip_it = layer_name(p["skip"], t.crs) if "skip" in p else None
    truth = None
    if "metrics" in p:
        m = read_file(p["metrics"])
        check_survey(m, survey(t.boundary, forbidden, t.dem), p["tree_spacing_m"])
        piece = drawing_layers(m, p)
        for k, title in [("rows", "pattern.gpkg"), ("passes", "passes.gpkg")]:
            if k in p and (p[k].rsplit("|", 1)[-1] != k or
                           m["file_sha256"].get(title) != sha(p[k].rsplit("|", 1)[0])):
                raise ValueError(f"The geometry check belongs to a different line: {k}")
        truth = verified_drawing(m, piece)
    if "earthwork_metrics" in p:
        f = read_file(p["earthwork_metrics"])
        boundary, layer_title = t.boundary_path.rsplit("|", 1)
        if (f["delta_sha256"] != sha(p["delta_m"]) or f["source_sha256"]["dem"] != sha(t.dem)
                or f["source_sha256"]["boundary"] != sha(boundary)
                or f["source"]["boundary"].rsplit("|", 1)[-1] != layer_title
                or not math.isclose(f["cut_volume_m3"], output, abs_tol=1e-8)
                or not math.isclose(f["fill_volume_m3"], incoming, abs_tol=1e-8)
                or ("rows" in p and (f["source_sha256"]["rows"] != sha(p["rows"].rsplit("|", 1)[0])
                    or f["source"]["rows"].rsplit("|", 1)[-1] != p["rows"].rsplit("|", 1)[-1]))):
            raise ValueError("The terrain, boundary, rows, change or volume of the earthwork survey differs.")
        if truth and len(cells):
            # A machine narrower than the real one, or a skipped working strip, could
            # make dug cells look acceptable.
            def is_part(prefix, path_of, layer_title):
                return any(k.startswith(prefix) and v.rsplit("|", 1)[-1] == layer_title and
                           f["source_sha256"][k] == sha(path_of) for k, v in f["source"].items())

            pattern_path = p["rows"].rsplit("|", 1)[0]
            turn_area = layer_name(pattern_path+"|headlands", t.crs, may_be_blank=True)
            if (not f["workable_inspection"] or f["adjustment"]["machine_width_value"] < m["machine_width_m"]
                    or (not turn_area.is_empty and not is_part("exclude_", pattern_path, "headlands"))
                    or ("passes" in p and not is_part("pass_", p["passes"].rsplit("|", 1)[0], "passes"))):
                raise ValueError("The earthwork survey lacks the machine check, the passes or the headlands of the same plan.")
            soil_side_offset(f)
            if "landform.gpkg" in m["sha256"]:
                hill = str(Path(pattern_path).with_name("landform.gpkg"))
                if m["file_sha256"].get("landform.gpkg") != sha(hill):
                    raise ValueError("The check file of the areas excluded from cultivation is missing or differs.")
                inner = layer_name(hill+"|excluded_areas", t.crs, may_be_blank=True)
                if not inner.is_empty and (not is_part("exclude_", hill, "excluded_areas")
                                           or shapely.intersects(inner, cells).any()):
                    raise ValueError("The earthwork does not prove that all landform exclusions are respected.")
            if shapely.intersects(turn_area, cells).any():
                raise ValueError("The earthwork touches the headland.")
    elif "delta_m" in p:
        truth = None
    for k, mode in (("rows", "tree_row"), ("passes", "row_spacing")):
        if k not in p:
            continue
        df = layer_name(p[k], t.crs, line=True)
        if "metrics" in p and len(df) != piece[k]:
            raise ValueError(f"The line count of the layer and of the report differ: {k}")
        if not df.covered_by(t.boundary).all() or df.intersects(forbidden).any():
            raise ValueError(f"Line outside the boundary or crossing an exclusion: {k}")
        lengths[k] = float(df.length.sum())
        if len(cells):
            tree_index = shapely.STRtree(df.geometry.array)
            _, separation = tree_index.query_nearest(cells, all_matches=False, return_distance=True)
            work_dist[k] = float(separation.min())
            if truth and work_dist[k] <= m["machine_width_m"]/2:
                truth = False
        if k == "rows":
            f = np.concatenate([shapely.line_interpolate_point(g, np.arange(
                math.floor(g.length / p["tree_spacing_m"]) + 1) * p["tree_spacing_m"]) for g in df.geometry])
            trees = t.index(shapely.get_x(f), shapely.get_y(f))
            if not np.all(t.is_inside[trees]):
                raise ValueError("Tree position outside the grid.")
        if p["subsoiling"] not in (mode, "everything"):
            continue
        if k == "rows":
            if "rip_length_m" in df:
                df = plow_strip(df, p[k], t.crs)
            else:
                continuous(p[k].rsplit("|",1)[0])
        if width_value and len(df) and "rip_budget_m" not in p:
            strip_zone = df.buffer(width_value/2, cap_style="flat", join_style="mitre")
            if not strip_zone.covered_by(t.boundary).all() or strip_zone.intersects(forbidden).any():
                raise ValueError(f"The edge of the subsoiling leaves the area or touches a forbidden area: {k}")
        for row_line in df.itertuples():
            pieces = [row_line.geometry] if skip_it is None else shapely.get_parts(row_line.geometry.difference(skip_it))
            parts.extend((row_line.id, g) for g in pieces if not g.is_empty and g.length > 1e-7)
    if "rip_budget_m" in p:
        eligible = len(parts)
        parts = centre_pieces(parts, p["rip_budget_m"], p["id"], fewest=p.get("fewest_rip_pieces", False))
    piece_lengths = []
    for row_id, g in parts:
        length = g.length
        original_length += length
        piece_lengths.append(length)
        repair_fix = []
        if width_value is not None and strip_spacing != 0:
            g, repair_fix = strip_axis(g, width_value)
            if repair_fix:
                straightening.extend(repair_fix)
        if width_value is not None:
            surface = g.buffer(width_value/2, cap_style="flat", join_style="mitre")
            if repair_fix or "rip_budget_m" in p:
                if not t.boundary.covers(surface) or surface.intersects(forbidden):
                    raise ValueError(f"{row_id}: the fitted strip leaves the area or touches a forbidden area.")
            surfaces.append(surface)
        l = chain(t, z, g) if strip_spacing == 0 else strip_profile(t, z, g, strip_spacing, width_value, half_spacing, rim)
        c = l[:, 0].astype(int)
        # The engine handles a short A-B-A return along one arc.
        if width_value is None or strip_spacing == 0:
            if seen[c].any():
                raise ValueError(f"{row_id}: overlapping or returning subsoiling. Use a finer grid.")
            seen[c] = True
        strips.append(l)
    if surfaces:
        # The side offset measured to the machine does not protect the wider subsoiling.
        # Only the actual strip, after skipping and straightening, is checked.
        a = np.asarray(surfaces)
        strip_tree_index = shapely.STRtree(a)
        if len(cells) and strip_tree_index.query(cells, predicate="intersects").size:
            raise ValueError("The subsoiled strip touches earthwork.")
        # Axes in different cells can still share treated area.
        i, j = strip_tree_index.query(a, predicate="intersects")
        separate = i<j
        if np.any(shapely.area(shapely.intersection(a[i[separate]], a[j[separate]]))>1e-9):
            raise ValueError("Two subsoiled strips overlap each other in width.")
    par = ids_taken({k: v for k, v in p.items() if k not in ("id", "delta_m", "earthwork_metrics")})
    meta = dict(out_m3=output, incoming_m3=incoming, geometry_ok=truth, length_m=lengths, work_side_offset_m=work_dist,
                pair_ident=par, earthwork="delta_m" in p,
                nominal_subsoiling_m=original_length, nominal_piece_count=len(piece_lengths),
                nominal_shortest_piece_m=min(piece_lengths, default=None),
                nominal_median_piece_m=median(piece_lengths) if piece_lengths else None,
                straightening_count=len(straightening),
                max_straightening_m=max(straightening, default=0.),
                rim_reallocation_m2=float(sum(rim)), subsoiling_m=float(sum(a[:, 1].sum() for a in strips)),
                tree_count=0 if trees is None else int(len(trees[0])))
    if "metrics" in p and meta["tree_count"] != m["tree_count"]:
        raise ValueError("The number of tree positions differs from the geometry check.")
    if "rip_budget_m" in p:
        budget = p["rip_budget_m"]
        if p.get("fewest_rip_pieces"):
            meta.update(fewest_rip_pieces=True, eligible_piece_count=eligible)
        if abs(meta["subsoiling_m"] - budget) > min(.001, budget * 1e-5):
            raise ValueError(f"{p['id']}: the measured strips total {meta['subsoiling_m']:.6f} m after fitting. "
                             f"Choose another ripping length instead of {budget:g} m.")
    return merge_up(z, t.n), strips, trees, meta
