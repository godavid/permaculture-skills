# /// script
# requires-python = ">=3.12,<3.13"
# dependencies = [
#   "numpy==2.5.5", "scipy==1.18.1", "rasterio==1.5.2", "pyogrio==0.13.0",
#   "shapely==2.2.0", "geopandas==1.2.0", "pandas==3.1.2", "pyproj==3.8.0", "affine==3.0.1",
# ]
# ///
"""Compare tree rows, subsoiling and earthwork on the same terrain, rain by rain."""
import argparse
from collections import deque
from concurrent.futures import ThreadPoolExecutor
from contextlib import ExitStack
import functools
from importlib.metadata import version
import json
import math
import os
from pathlib import Path
import platform
import stat
import subprocess
import sys

import numpy as np
import rasterio
import shapely

from metrics import windows, matches, check_balance, metric_kind, strip_flag, sequence
from engine import prepare, run_simulation
from terrain import read_in, layer_name, merge_up, exact_entry, number
from plan import ids_taken, inputs, claims, pattern, read_file, sha, conflict


def dir_codes(file_path, info):
    new = file_path.with_suffix(".tmp")
    new.write_text(json.dumps(info, indent=2, ensure_ascii=False, allow_nan=False) + "\n", encoding="utf-8")
    new.replace(file_path)


def shared_log(target):
    if target.parent.is_symlink() or target.is_symlink():
        raise ValueError("The search needs its own local target folder.")
    found = None
    for parent_dir in target.resolve().parents:
        path_of = parent_dir/"event_log"
        if path_of.is_symlink() or (path_of.exists() and not path_of.is_dir()):
            raise ValueError("The event log needs its own local directory.")
        if path_of.is_dir():
            if found is not None:
                raise ValueError("A project may have only one shared event log.")
            found = path_of
    return found


def save_search(target, k):
    """A search checks the shared log before it computes.

    On failure the fresh target folder stays. Use another target folder for a new attempt.
    """
    import fcntl
    sheet = target/"task.json"
    folder = own = None

    def unchanged():
        now_value = os.lstat(sheet.name, dir_fd=folder)
        return (own is not None and stat.S_ISREG(now_value.st_mode) and os.path.samestat(own, now_value)
                and own.st_ctime_ns == now_value.st_ctime_ns and own.st_size == now_value.st_size)

    log = shared_log(target)
    with ExitStack() as finish_end:
        if log is None:
            # A first reservation made later must already see the task.
            target.mkdir(parents=True)
            folder = os.open(target, os.O_RDONLY | os.O_DIRECTORY | os.O_NOFOLLOW)
            finish_end.callback(os.close, folder)
            dir_codes(sheet, k)
        try:
            if folder is not None:
                own = os.lstat(sheet.name, dir_fd=folder)
                log = shared_log(target)
            if log is not None:
                close_it = os.open(log/".lock", os.O_CREAT | os.O_RDONLY | os.O_NOFOLLOW, 0o600)
                finish_end.callback(os.close, close_it)
                fcntl.flock(close_it, fcntl.LOCK_SH)
                for _, old in claims(log):
                    for e in k["rains"].values():
                        if e["role"] == "search":
                            conflict(old["rains"], old["pause_s"], e, k.get("pause_s", 21600))
            if folder is None:
                target.mkdir(parents=True)
                dir_codes(sheet, k)
            elif not os.path.samestat(os.fstat(folder), target.lstat()) or not unchanged():
                raise ValueError("The target folder or the task sheet of the search has changed.")
        except BaseException:
            # Before the lock is released, and in the original folder even after a rename.
            if folder is not None:
                try:
                    if not unchanged():
                        raise OSError("The identity of our own sheet cannot be verified.")
                    os.unlink(sheet.name, dir_fd=folder)
                except OSError as error:
                    print(f"Warning: task.json was not withdrawn. {error}", file=sys.stderr)
            raise


def program():
    folder = Path(__file__).resolve().parent
    names_list = ("terrain.py", "plan.py", "metrics.py", "simulate.py", "engine.py", "engine.cpp", "strip.h")
    turner = subprocess.run(["c++", "--version"], check=True, capture_output=True, text=True)
    return dict(python=platform.python_version(), equipment=platform.machine(), entry_manifest=2, metrics_grid=1,
                turner=turner.stdout.splitlines()[0], gdal=rasterio.__gdal_version__,
                packages={k: version(k) for k in (
                    "numpy", "scipy", "rasterio", "shapely", "pyproj", "geopandas", "pyogrio", "affine")},
                sha256={k: sha(folder / k) for k in names_list})


def rain_series(k, role):
    """Keeps both duration and depth in the original order."""
    return {f"{a}.{n}": tuple(map(tuple, x["rain"]))
            for a in k["states"] for n, x in k["rains"].items() if x["role"] == role}


def block_sums(rows):
    return {title: sum(mm for _, mm in row_line) for title, row_line in rows.items()}


def rain_depths(k, role):
    """The engine applies every block uniformly over the whole grid."""
    return block_sums(rain_series(k, role))


def run_on(k, rain_mm):
    """External input from the given areas, independent of the engine grid."""
    m2 = math.fsum(number(a, "outer area") for _, _, a in k["terrain"].get("outer", []))
    return m2, {n: mm*m2*k["states"][n.split(".", 1)[0]]["outer_fraction"]/1000
                for n, mm in rain_mm.items()}


def entry_manifest(t, a, old=False):
    """In the order of the given points, independent of the result of Terrain.influx."""
    if not a.get("outer"):
        return [], 0.
    # Only the four shared edges count. Beyond the edge of the window there is no inner cell.
    b = np.pad(t.is_inside, 1)
    inner = b[:-2, 1:-1] & b[2:, 1:-1] & b[1:-1, :-2] & b[1:-1, 2:]
    i, j = np.nonzero(t.is_inside & ~inner)
    return fitting(a, i, j, t.entry_grid(old), old)


def fitting(a, i, j, grid, old=False):
    """Chooses among cells sorted by row, then column."""
    x = grid["east_m"] + grid["column0"]*grid["dx_m"] + (j + .5)*(grid["dx_m"]*grid["n"])
    y = grid["north_m"] + grid["row0"]*grid["dy_m"] + (i + .5)*(grid["dy_m"]*grid["n"])
    boundary = number(a.get("fitting_m", 0), "fitting_m")
    items_list = []
    for px, py, m2 in a["outer"]:
        separation = np.hypot(x - number(px, "east", -math.inf), y - number(py, "north", -math.inf))
        d = float(separation.min())
        if old and d > boundary:
            raise ValueError(f"External inflow point for run-on is too far away: {px}, {py} ({d:.2f} m)")
        # On a tie the smaller row, then the smaller column, comes first.
        p = np.flatnonzero(separation == d)[0]
        if not old:
            p, d = exact_entry(grid, i, j, p, px, py, boundary)
        items_list.append(dict(row_line=int(i[p]), column=int(j[p]), area_m2=number(m2, "outer area"), dist_m=d))
    return items_list, max(p["dist_m"] for p in items_list)


def entry_variant(info):
    """0: total only. 1: rounded window. 2: decimal data of the original grid."""
    program = info.get("program", {})
    if not isinstance(program, dict):
        raise ValueError("The program description is invalid for checking external run-on.")
    if "entry_manifest" not in program:
        return 0
    v = program["entry_manifest"]
    if type(v) is not int or v not in (1, 2):
        raise ValueError("Unknown entry list version for external run-on.")
    return v


def checked_influx(t, a, outcome=None):
    """The engine and later map measurements must pass the same test."""
    # Water went onto an old map with the rounding used at run time.
    old = outcome is not None and entry_variant(outcome) < 2
    entries, separation = entry_manifest(t, a, old)
    points, boundary = a.get("outer", []), a.get("fitting_m", 0)
    outer, deviation = t.influx(points, boundary, True) if old else t.influx(points, boundary)
    expected = np.zeros(t.is_inside.shape)
    for p in entries:
        expected[p["row_line"], p["column"]] += p["area_m2"]
    if not np.array_equal(outer, expected) or deviation != separation:
        raise ValueError("The rim cell, area or fitting distance of the external run-on is wrong.")
    return outer, deviation, entries


def check_run_on(tasks, outer, fraction):
    # Even with the same total, which rim cell gets the water matters.
    for n, f in tasks.items():
        if not np.array_equal(f.get("outer_m2"), outer*fraction[n.split(".", 1)[0]]):
            raise ValueError(f"The place or amount of external run-on differs from the task ({n}).")


def old_grid(outcome):
    """Without a marker use the old clip, area mask and measuring windows."""
    if outcome is None:
        return False
    description_text = outcome.get("program", {})
    if not isinstance(description_text, dict):
        raise ValueError("The program description is invalid for checking the metrics grid.")
    if "metrics_grid" not in description_text:
        return True
    if type(description_text["metrics_grid"]) is not int or description_text["metrics_grid"] != 1:
        raise ValueError("Unknown metrics grid version.")
    return False


def saved_balance(e, k, t, mm, group=None):
    old = old_grid(e)
    if getattr(t, "old_grid", old) != old:
        raise ValueError("The metrics grid version differs from that of the saved balance.")
    m2, incoming = run_on(k, mm)
    # In old zone measurements only the total external area can be checked.
    entry_version = entry_variant(e)
    if entry_version or "outer_entries" in e:
        expected, separation = entry_manifest(t, k["terrain"], old=entry_version < 2)
        if (not entry_version or "outer_m2" not in e
                or ids_taken([e.get("outer_entries"), e.get("fitting_m")]) != ids_taken([expected, separation])):
            raise ValueError("The entry list of external run-on differs from the task.")
    if "outer_m2" in e and not matches(m2, number(e["outer_m2"], "outer area")):
        raise ValueError("The external run-on area of the water balance differs from the sum of the given points.")
    if group is None:
        group = windows(t, k["terrain"]["window_m"])
    if "window_count" in e and (type(e["window_count"]) is not int or e["window_count"] != len(group[1])):
        raise ValueError("The number of measuring windows of the water balance differs from the grid.")
    check_balance(e["plans"], e.get("area_m2"), cell_m=e.get("cell_m"),
                       rain_mm=mm, influx_m3=incoming, window_cells=group[1], grid=t)
    return group[0]


def water_grid(k, outcome=None):
    a = k["terrain"]
    return read_in(a["dem"], a["boundary"], a.get("merging", 1), a.get("offset", [0, 0]),
                   old_grid(outcome))


def previous(file_path, shared, candidates, limits, verification, *, task=None, grid=None, group=None):
    """Sources, thresholds and roles are part of the trial too."""
    if not verification and (Path(file_path).parent / "finalization.json").exists():
        raise ValueError("A search that was opened for verification cannot be continued.")
    e = read_file(file_path)
    if (e.pop("id_value") != ids_taken(e) or e["mode"] != "search" or e["shared"] != shared
            or not e["plans"]):
        raise ValueError("Incomplete, modified or different experiment.")
    old = [p["id_value"] for p in e["plans"]]
    if old != candidates[:len(old)] or (verification and old != candidates):
        raise ValueError("An earlier plan, the order or an input has changed.")
    if task is None:
        task = read_file(Path(file_path).with_name("task.json"))
    if task["terrain"].get("outer") and "outer_entries" not in e:
        raise ValueError("Cannot continue: the entry list of external run-on is missing.")
    saved_balance(e, task, water_grid(task, e) if grid is None else grid,
                   rain_depths(task, "search"), group)
    selection, log = sequence(e["plans"], limits)
    if selection != e["chosen"] or log != e["log"]:
        raise ValueError("The earlier order cannot be verified.")
    return e


def finalize(outcome, candidate, diagnostics):
    """Record in the search folder that verification was opened, before its measurements."""
    path_of = Path(outcome).parent / "finalization.json"
    info = dict(search_sha256=sha(outcome), candidate=candidate, diagnostics=bool(diagnostics))
    try:
        with path_of.open("x", encoding="utf-8") as f:
            json.dump(info, f, indent=2, ensure_ascii=False)
            f.write("\n")
    except FileExistsError:
        if read_file(path_of) != info:
            raise ValueError("A finalized result, or the plan under verification, cannot be changed.") from None


def draw_map(t, folder, ident, outcome, base):
    title = folder / ident
    title.mkdir()
    for k in ("infiltration_mm", "throughflow_m3", "net_flux_m3", "surface_peak_l_s_m", "max_surface_mm",
              "outflow_m3", "water_time_s", "surface_mm", "strip_mm",
              "edge_peak_l_s_m", "strip_throughflow_m3", "strip_peak_l_s", "surface_net_m3", "strip_net_m3"):
        t.raster(title / (k.replace("_", "-") + ".tif"), outcome[k])
    if base is not None:
        differences = {}
        for k in base:
            d = outcome[k] - base[k]
            t.raster(title / ("change-" + k.replace("_", "-") + ".tif"), d)
            differences[k] = {
                "decrease_m2": int(np.count_nonzero(d < -1e-8))*t.cell**2,
                "growth_m2": int(np.count_nonzero(d > 1e-8))*t.cell**2,
            }
            for direction, place in [("maximum", np.argmax), ("minimum", np.argmin)]:
                i, j = np.unravel_index(place(np.where(t.is_inside, d, -np.inf if direction == "maximum" else np.inf)),
                                        d.shape)
                x, y = t.transform_fn @ (j+.5, i+.5)
                differences[k][direction] = dict(x=float(x), y=float(y), base=float(base[k][i, j]),
                                             new=float(outcome[k][i, j]), change_delta=float(d[i, j]))
        dir_codes(title / "change.json", differences)
    return {f.name: sha(f) for f in sorted(title.iterdir()) if f.is_file()}


def cases(t, k, role, outer):
    """The same soil map is read only once."""
    soil = functools.lru_cache(None)(t.soil)
    tasks = {}
    for ident, a in k["states"].items():
        param = a.copy()
        param.setdefault("flow", "momentum")
        param["outer_m2"] = outer * param.pop("outer_fraction")
        for key_of in ("k_mm_h", "suction_mm"):
            param[key_of] = soil(param[key_of], key_of)
        if "k_factor" in param:
            param["k_mm_h"] = param["k_mm_h"] * param.pop("k_factor")
        for title, e in k["rains"].items():
            if e["role"] == role:
                tasks[f"{ident}.{title}"] = dict(rain=e["rain"], **param)
    if not tasks:
        raise ValueError(f"No rain with the given role: {role}")
    return tasks


def run_it(k, target, *, verification=None, continuation=None, maps=False, diagnostics=None):
    if verification and continuation:
        raise ValueError("Verification needs the original, finalized search.")
    if diagnostics is not None and not verification:
        raise ValueError("A separately named diagnostic run is only for verifying a finalized search.")
    if target.exists():
        raise FileExistsError(f"The target already exists, give a new folder: {target}")
    source, files_list = inputs(k)
    code = program()
    shared = ids_taken([code, source, {z: v for z, v in k.items() if z != "plans"}])
    plans = k["plans"]
    idents = {p["id"]: ids_taken([p, files_list[p["id"]], shared]) for p in plans}
    role = "verification" if verification else "search"
    values_list = []
    reference_text = None
    checked = None
    t = water_grid(k)
    group = windows(t, k["terrain"]["window_m"])
    if verification or continuation:
        e = previous(verification or continuation, shared, list(idents.values()), k["limits"],
                  bool(verification), task=k, grid=t, group=group)
        reference_text = sha(verification or continuation)
        if verification:
            checked = e["chosen"]
            if diagnostics is not None:
                if checked != plans[0]["id"] or not any(
                        x["id"] == diagnostics and x["geometry_ok"] and not x["earthwork"]
                        for x in e["plans"][1:]):
                    raise ValueError("Only when nothing advanced can a diagnostic run be named, with good geometry and no digging.")
                checked = diagnostics
            if checked == plans[0]["id"]:
                raise ValueError("No plan advanced; the verification rains stay closed.")
            names_list = {plans[0]["id"], checked}
            # The required pair of a finalized earthwork candidate gets the same two rains.
            for row_line in e["log"]:
                if row_line["vs_base"]["candidate"] == checked and row_line["vs_earthwork"]:
                    names_list.add(row_line["vs_earthwork"]["base"])
            plans = [p for p in plans if p["id"] in names_list]
        else:
            if maps:
                raise ValueError("For new maps, rerun the whole selected comparison.")
            values_list = e["plans"]
            plans = plans[len(values_list):]
            if not plans:
                raise ValueError("To continue, add a new plan at the end of the list.")

    a = k["terrain"]
    forbidden = shapely.union_all([layer_name(v, t.crs) for v in a.get("exclude", [])])
    outer, deviation, entries = checked_influx(t, a)
    prescription = rain_series(k, role)
    mm_prescription = block_sums(prescription)
    _, incoming = run_on(k, mm_prescription)
    fraction = {n: p["outer_fraction"] for n, p in k["states"].items()}
    tasks = cases(t, k, role, outer.copy())
    if {n: tuple(map(tuple, f["rain"])) for n, f in tasks.items()} != prescription:
        raise ValueError("The rain series passed to the engine differs from the rain set in the task.")

    check_run_on(tasks, outer, fraction)
    transferred_mm = {n: sum(mm for _, mm in f["rain"]) for n, f in tasks.items()}
    flow = {f.get("flow", "momentum") for f in tasks.values()}
    if len(flow) != 1:
        raise ValueError("The two surface engines need separate runs.")
    strip_spacing = 0. if "diffusive" in flow else a.get("strip_spacing_m")
    rim_dem = merge_up(t.z, t.n)
    prepare()
    if verification:
        finalize(verification, checked, diagnostics)
        target.mkdir(parents=True)
        dir_codes(target / "task.json", k)
    else:
        save_search(target, k)
    base_map = {}
    threads_n = max(1, min(int(os.getenv("DEV_BUDGET_WORKERS", "2")), len(tasks)*len(plans)))

    def launches(executor):
        for p in plans:
            ident = p["id"]
            models, detail = {}, {}
            geom_info = ("rim_reallocation_m2", "straightening_count", "max_straightening_m", "subsoiling_m")
            for breadth in sorted({f["width_m"] for f in tasks.values()}):
                z, strips, trees, meta = pattern(t, p, forbidden, strip_spacing, breadth, a.get("half_spacing", False))
                models[breadth] = functools.partial(run_simulation, z, t.is_inside, t.cell, strips=strips, rim_dem=rim_dem)
                detail[breadth] = {j: meta[j] for j in geom_info}
            # With several widths the plan summary takes the maximum;
            # the exact data of a case belongs to its own result.
            meta.update({j: max(m[j] for m in detail.values()) for j in geom_info})
            plan = dict(id=ident, shared=shared, id_value=idents[ident], cases={}, map_sha256={}, **meta)
            values_list.append(plan)
            if maps:
                (target / ident).mkdir()
            for title, f in tasks.items():
                breadth = f["width_m"]
                yield plan, title, trees, detail[breadth], executor.submit(models[breadth], **f)

    # Run times of the two rains can differ a lot. When the first one finishes, the next
    # plan can already be computed. Evaluation keeps the input order, and at most two
    # batches of results are in memory.
    with ThreadPoolExecutor(max_workers=threads_n) as executor:
        jobs = launches(executor)
        row_line = deque()
        while True:
            while len(row_line) < 2*threads_n and (work := next(jobs, None)) is not None:
                row_line.append(work)
            if not row_line:
                break
            plan, title, trees, detail, run_info = row_line.popleft()
            ident, f, r = plan["id"], tasks[title], run_info.result()
            m = plan["cases"][title] = metric_kind(t, r, group, trees, transferred_mm[title], f["outer_m2"])
            m.update(detail)
            if maps:
                plan["map_sha256"][title] = draw_map(t, target / ident, title, r, base_map.get(title))
                if plan is values_list[0]:
                    base_map[title] = {z: r[z] for z in (
                        "infiltration_mm", "surface_peak_l_s_m", "outflow_m3", "max_surface_mm",
                        "strip_peak_l_s", "edge_peak_l_s_m", "throughflow_m3", "water_time_s",
                        "surface_net_m3", "strip_net_m3")}
            print(f"{ident} · {title} · {m['mean_mm']:.6f} mm, "
                  f"{m['outflow_m3']:.3f} m³ outflow", flush=True)
    if ((source, files_list) != inputs(k) or program() != code or rain_series(k, role) != prescription
            or ids_taken([code, source, {z: v for z, v in k.items() if z != "plans"}]) != shared):
        raise ValueError("The input or the program changed during the run.")
    area_m2 = float(t.cell**2 * t.is_inside.sum())
    check_run_on(tasks, outer, fraction)
    check_balance(values_list, area_m2, cell_m=t.cell, rain_mm=mm_prescription,
                       influx_m3=incoming, window_cells=group[1])
    winner, log = sequence(values_list, k["limits"])
    confirmed = winner == checked if verification and not diagnostics else None
    if verification and not confirmed:
        winner = None
    outcome = dict(version=1, mode="diagnostics" if diagnostics else role, shared=shared,
                    program=code, source=source, files_list=files_list,
                    previous_sha256=reference_text, crs=t.crs.to_string(), cell_m=t.cell,
                    area_m2=area_m2, polygon_m2=float(t.boundary.area),
                    window_count=len(group[1]), outer_m2=float(outer.sum()), fitting_m=deviation,
                    outer_entries=entries, plans=values_list, log=log, chosen=winner,
                    checked=checked, confirmed=confirmed)
    outcome["id_value"] = ids_taken(outcome)
    dir_codes(target / "outcome.json", outcome)
    if diagnostics:
        print(f"Separate counter-check ({checked}), nothing advanced. Results: {target}")
    elif verification:
        success = "yes" if outcome["confirmed"] else "no"
        print(f"The finalized plan ({checked}) meets the conditions: {success}. Results: {target}")
    else:
        print(f"Kept plan ({role}): {winner}. Results: {target}")
    strip_flag(log)
    return outcome


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("task", type=Path, help="Trial JSON file; paths inside are relative to the working directory")
    p.add_argument("--target", type=Path, required=True, help="New target folder")
    p.add_argument("--maps", action="store_true", help="GeoTIFF per case and the difference from the base")
    p.add_argument("--diagnostics", help="Separate counter-check of one finalized plan when nothing advanced")
    mode = p.add_mutually_exclusive_group()
    mode.add_argument("--verification", type=Path, help="Finalized outcome.json; only the candidate and its controls run")
    mode.add_argument("--continuation", type=Path, help="Earlier outcome.json; new candidates at the end of the list")
    a = p.parse_args()
    try:
        run_it(read_file(a.task), a.target, verification=a.verification, continuation=a.continuation, maps=a.maps,
               diagnostics=a.diagnostics)
    except (OSError, ValueError, ArithmeticError, TypeError, KeyError, RuntimeError, subprocess.SubprocessError) as e:
        sys.exit(f"Error: the trial failed: {e}")


if __name__ == "__main__":
    main()
