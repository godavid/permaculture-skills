"""Computes one rain event. Units and the computation are described in references/model.md."""
import ctypes as ct
import functools
import math
import numbers
from pathlib import Path
import subprocess
import sys
import tempfile

import numpy as np


@functools.lru_cache(maxsize=1)
def _engine():
    """Load only our own, freshly compiled library into the process."""
    source = Path(__file__).resolve().with_suffix(".cpp")
    with tempfile.TemporaryDirectory(prefix="keyline-") as folder:
        path_of = Path(folder) / "engine.so"
        switch_flag = "-dynamiclib" if sys.platform == "darwin" else "-shared"
        try:
            subprocess.run(["c++", "-std=c++17", "-O3", "-fPIC", switch_flag, str(source),
                            "-o", str(path_of)], check=True)
        except (OSError, subprocess.CalledProcessError) as error:
            raise RuntimeError("The engine needs a C++17 compiler (c++). Install one and run again.") from error
        try:
            fut = ct.CDLL(str(path_of)).run_simulation_v18
        except (OSError, AttributeError) as error:
            raise RuntimeError("engine.cpp and engine.py must come from the same version.") from error
    grid = np.ctypeslib.ndpointer(dtype=np.float64, ndim=2, flags=("C_CONTIGUOUS", "ALIGNED"))
    mask_arr = np.ctypeslib.ndpointer(dtype=np.bool_, ndim=2, flags=("C_CONTIGUOUS", "ALIGNED"))
    maps = np.ctypeslib.ndpointer(dtype=np.float64, ndim=3, flags=("C_CONTIGUOUS", "ALIGNED", "WRITEABLE"))
    total_sum = np.ctypeslib.ndpointer(dtype=np.float64, shape=(33,), flags=("C_CONTIGUOUS", "ALIGNED", "WRITEABLE"))
    time_series = np.ctypeslib.ndpointer(dtype=np.float64, ndim=1, flags=("C_CONTIGUOUS", "ALIGNED", "WRITEABLE"))
    fut.argtypes = [ct.c_int, ct.c_int, grid, grid, mask_arr, grid, grid, grid,
                    ct.c_int, grid, ct.c_int, grid, *([ct.c_double] * 6), grid, *([ct.c_double] * 3),
                    ct.c_int, ct.c_int, ct.c_int, maps, total_sum, time_series, ct.c_int, time_series, time_series]
    fut.restype = ct.c_int
    return fut


def prepare():
    """Run the compiler on the main thread, before the spatial data is read in parallel.

    A compiler started from a thread could have its child process inherit locks held
    by PROJ and SQLite. Every worker thread reuses the preloaded library.
    """
    _engine()


def _matrix_2d(x, title, shape_hw):
    a = np.asarray(x)
    if (np.ma.is_masked(x) or a.dtype.kind not in "iuf" or a.ndim != 2 or not len(a)
            or a.shape[1] != shape_hw[1] or (shape_hw[0] is not None and a.shape[0] != shape_hw[0])):
        raise ValueError(f"{title}: the matrix has the wrong size or type, or has missing cells.")
    return np.require(a, dtype=np.float64, requirements=["C", "A"])


def _profile(strips, is_inside, breadth, cell_area, momentum):
    # After polygon clipping a theoretically full cell may exceed the limit in the
    # last few digits. The tolerance is proportional to the cell and adds no area.
    upper = cell_area*(1.+64*np.finfo(float).eps)
    flat_low = is_inside.ravel()
    occupied = np.zeros(is_inside.size, dtype=bool)
    covered_part = np.zeros(is_inside.size)
    pieces = []
    for strip_zone in strips:
        column = 5 if momentum and np.ndim(strip_zone) == 2 and np.shape(strip_zone)[1] == 5 else 3
        s = _matrix_2d(strip_zone, "strips", (None, column))
        if (not np.isfinite(s).all() or np.any(s[:, 1] <= 0)
                or np.any(s[:, 1] * breadth > upper) or np.any(s[:, 1] * breadth / cell_area <= 0)
                or np.any(s[:, 0] != np.floor(s[:, 0])) or np.any(s[:, 0] < 0)
                or np.any(s[:, 0] >= is_inside.size)):
            raise ValueError("Invalid cell index, strip length or level.")
        c = s[:, 0].astype(np.intp)
        if np.any(~flat_low[c]) or np.any(occupied[c]) or (column==3 and np.any(covered_part[c])):
            raise ValueError("Two strips share a cell, or a strip cell lies outside the area.")
        if column == 3:
            # In the three-column input one store touches one cell.
            h = s[:, 2]
            s = np.column_stack((s, np.arange(len(s)), np.maximum(h, np.r_[h[1:], h[-1]])))
            cells = c
        else:
            k = s[:, 3]
            new = np.diff(k) == 1
            if (k[0] != 0 or np.any((np.diff(k) != 0) & ~new)
                    or np.any(np.diff(s[:, 2])[~new] != 0) or np.any(np.diff(s[:, 4])[~new] != 0)
                    or np.any(s[:, 4] < s[:, 2]) or np.any(s[:-1, 4][new] < s[1:, 2][new])):
                raise ValueError("Wrong store number, level or sill in the strip.")
            # A store may cover several grid cells. The reader has already summed
            # the parts of one cell within a store.
            if np.unique(k*is_inside.size+c).size != len(k):
                raise ValueError("Repeated cell within a store.")
            begin_at = np.r_[0, np.flatnonzero(new)+1]
            radius = np.add.reduceat(s[:, 1], begin_at)+breadth
            for x in divmod(c, is_inside.shape[1]):
                left_side = np.minimum.reduceat(x, begin_at)
                right_side = np.maximum.reduceat(x, begin_at)
                if (np.any((right_side-left_side-1)*math.sqrt(cell_area) > radius)
                        or np.any(left_side[1:]>right_side[:-1]+1) or np.any(left_side[:-1]>right_side[1:]+1)):
                    raise ValueError("The cells of a store, or neighboring stores, do not touch.")
        if column == 3 and (repetition := len(cells) - np.unique(cells).size):
            finish_end = np.flatnonzero(cells[2:] == cells[:-2]) + 2
            if len(finish_end) != repetition or np.any(np.diff(finish_end) < 3):
                raise ValueError("A strip may only come back in an isolated A-B-A pattern.")
        place, code = np.unique(c, return_inverse=True)
        covered_part[place] += np.bincount(code, weights=s[:, 1])*breadth
        if np.any(covered_part[place] > upper):
            raise ValueError("The strips exceed the cell area.")
        if column==3:
            occupied[c] = True
        if column == 3 and any(np.any(np.abs(np.diff(a)) > 1) for a in divmod(c, is_inside.shape[1])):
            raise ValueError("Consecutive cells of a strip are not neighbors.")
        pieces.append(np.column_stack((s, np.r_[np.ones(len(s)-1), 0.])))
    if sum(map(len, pieces)) > np.iinfo(np.int32).max//6:
        raise ValueError("Too many strip segments.")
    if not pieces:
        return np.empty((0, 6))
    array_data = np.concatenate(pieces)
    if np.any(covered_part > cell_area):
        # Every affected store shrinks by the same ratio. The original strip list
        # stays untouched and the C++ boundary check is unchanged.
        c = array_data[:, 0].astype(np.intp)
        mask = covered_part[c] > cell_area
        v = np.nextafter(cell_area/covered_part[c[mask]], 0.)
        array_data[mask, 1] = np.nextafter(array_data[mask, 1]*v, 0.)
    return array_data


def _fraction(patches, is_inside, z, breadth, cell_area):
    """Mutually exclusive treatments get independent wetting fronts."""
    total_sum = np.zeros(is_inside.shape)
    parts_list = []
    for maps, factor in patches:
        if (not isinstance(factor, numbers.Real) or isinstance(factor, (bool, np.bool_))
                or not math.isfinite(factor) or factor < 0):
            raise ValueError("A patch multiplier must be a finite, non-negative number.")
        ratio = _matrix_2d(maps, "patch area fraction", is_inside.shape)
        if (not np.isfinite(ratio).all() or np.any(ratio < 0) or np.any(ratio > 1)
                or np.any(ratio[~is_inside])):
            raise ValueError("A patch area fraction must be between 0 and 1, and zero outside the area.")
        total_sum += ratio
        if factor != 1:
            c = np.flatnonzero(ratio)
            if c.size:
                parts_list.append((c, ratio.ravel()[c], factor))
    if np.any(total_sum > 1.+64*np.finfo(float).eps):
        raise ValueError("The patch fractions add up to more than the cell area.")
    if not parts_list:
        return np.empty((0,6)), np.empty((0,1))
    n_items = sum(len(c) for c, _, _ in parts_list)
    if n_items > np.iinfo(np.int32).max//6:
        raise ValueError("Too many soil patches.")
    pieces = np.zeros((n_items,6))
    multipliers = np.empty((n_items,1))
    i = 0
    for c, ratio, factor in parts_list:
        keep_mask = slice(i,i+len(c))
        pieces[keep_mask,0] = c
        # Convert the area to the equivalent length the engine uses.
        h = (ratio/np.maximum(1.,total_sum.ravel()[c]))*cell_area/breadth
        h = np.where(h*breadth > cell_area, np.nextafter(h,0.), h)
        if np.any(h*breadth/cell_area <= 0) or not np.isfinite(h).all():
            raise ValueError("The patch area cannot be represented on this grid.")
        pieces[keep_mask,1] = h
        pieces[keep_mask,2] = pieces[keep_mask,4] = z.ravel()[c]
        multipliers[keep_mask,0] = factor
        i += len(c)
    return pieces, multipliers


def _cross_section(line, log, all_items, at, peak):
    """Independent sum onto the sending cells from both directions of each cross-section."""
    finish_end = line[:, 5] == 0.
    last = finish_end | np.r_[line[:-1, 3] != line[1:, 3], True]
    j = np.cumsum(np.r_[0, last[:-1]])
    edge = last & ~finish_end
    x = log.reshape(-1, 4)
    if (not np.isfinite(x).all() or np.any(x < 0.) or np.any(x[~edge])
            or np.any((x[:, :2] > 0.) != (x[:, 2:] > 0.))):
        raise ArithmeticError("Invalid cross-section measurement, or one that crosses a break.")
    # An edge belongs to the last contact of the preceding store.
    a = x[last]
    right_side, left_side, right_q, left_q = a.T
    output = right_side+np.r_[0., left_side[:-1]]
    q = np.maximum(right_q, np.r_[0., left_q[:-1]])
    c = line[:, 0].astype(np.intp)
    length = np.zeros(len(a))
    np.add.at(length, j, line[:, 1])
    weight = line[:, 1]/length[j]
    handover = np.bincount(c, weights=output[j]*weight, minlength=at.size)
    discharge = np.zeros(peak.size)
    np.maximum.at(discharge, c, q[j])
    def matches(a, b):
        # The quantities are non-negative. Use the larger of the two tolerances.
        return np.isfinite(a).all() and np.all(np.abs(a-b) <= np.maximum(1e-10, 1e-8*np.maximum(a, b)))

    if (not matches(output.sum(), all_items) or not matches(handover, at.ravel())
            or not matches(discharge, peak.ravel())):
        raise ArithmeticError("The cross-section measurements and the sending-cell measurements differ.")

    def place(k):
        # Store numbers start at 0, and so do the rows and columns of the water grid.
        start = np.searchsorted(j, k)
        cells = [list(divmod(int(i), at.shape[1])) for i in c[start:np.searchsorted(j, k+1)]]
        return dict(machine_pass=int(finish_end[:start].sum()), storage=int(line[start, 3]), cells=cells)

    def direction(m):
        if not np.any(m):
            return None
        i, back = divmod(int(np.argmax(m)), 2)
        return dict(sender=place(i+back), acceptor=place(i+1-back),
                    volume_m3=float(a[i, back]), counterflow_m3=float(a[i, 1-back]),
                    peak_l_s=float(a[i, 2+back]))

    return dict(edge_count=int(edge.sum()), active_count=int(np.count_nonzero(right_side+left_side)),
                bidirectional_edge_count=int(np.count_nonzero((right_side > 0) & (left_side > 0))),
                max_sender_m3=float(output.max()), max_direction_m3=float(a[:, :2].max()),
                max_bidirectional_m3=float((right_side+left_side).max()),
                largest_volume=direction(a[:, :2]), largest_discharge=direction(a[:, 2:]))


def run_simulation(z, is_inside, cell_m, k_mm_h, suction_mm, rain, *, strips=(), outer_m2=None, patches=None,
             after_rain_s=7200, dt_s=5., microrelief_mm=2., manning=0.24, width_m=0.4,
             cross_section_m2=0.03, multiplier=2., conducts=True, strip_n=0.035, max_infiltration_mm=None,
             flow="momentum", rim=None, side_m_s=.2*math.sqrt(.005), rim_dem=None):
    """One event. Rain rows are [duration s, rainfall depth mm]. Inputs are not modified."""
    numbers_list = (cell_m, dt_s, manning, width_m, strip_n, side_m_s, microrelief_mm, cross_section_m2, multiplier, after_rain_s)
    if max_infiltration_mm is not None:
        numbers_list += (max_infiltration_mm,)
    if (not all(isinstance(x, numbers.Real) and not isinstance(x, bool)
                and math.isfinite(x) and x >= 0 for x in numbers_list)
            or min(numbers_list[:6]) <= 0 or not isinstance(conducts, (bool, np.bool_))):
        raise ValueError("Invalid cell size, time, roughness, depression depth, soil storage or strip parameter.")
    if flow not in ("momentum", "diffusive"):
        raise ValueError('flow must be "momentum" or "diffusive".')
    if rim is None:
        rim = "slope" if flow == "momentum" else "dry"
    if rim not in ("dry", "slope") or (flow == "diffusive" and rim != "dry"):
        raise ValueError('rim must be "dry", or "slope" with the momentum engine.')
    f_max = math.inf if max_infiltration_mm is None else float(max_infiltration_mm) / 1000
    cell_area = float(cell_m) * float(cell_m)
    if not 0 < cell_area < math.inf or not math.isfinite(cross_section_m2 / width_m):
        raise ValueError("The cell size or the strip depth cannot be represented.")
    if np.ma.is_masked(is_inside):
        raise ValueError("The area mask has missing values.")
    is_inside = np.require(is_inside, requirements=["C", "A", "E"])
    if (is_inside.dtype != np.bool_ or is_inside.ndim != 2 or min(is_inside.shape) < 3 or not is_inside.any()
            or is_inside.size > np.iinfo(np.int32).max // 14
            or is_inside[[0, -1], :].any() or is_inside[:, [0, -1]].any()):
        raise ValueError("The area mask must be a non-empty boolean mask with at least one outer cell all around.")
    z = _matrix_2d(z, "z", is_inside.shape)
    required_value = is_inside.copy()
    for axis_line in (0, 1):
        for direction in (-1, 1):
            required_value |= np.roll(is_inside, direction, axis=axis_line)
    if not np.isfinite(z[required_value]).all():
        raise ValueError("Missing ground elevation in the area or at an edge-sharing neighbor.")
    original = z if rim_dem is None else _matrix_2d(rim_dem, "rim_dem", is_inside.shape)
    if rim_dem is not None and (not np.isfinite(original[required_value]).all()
            or not np.array_equal(original[required_value & ~is_inside], z[required_value & ~is_inside])):
        raise ValueError("The shared terrain has gaps, or the levels of the outer neighbors differ.")
    k = _matrix_2d(k_mm_h, "k_mm_h", is_inside.shape)
    a = _matrix_2d(suction_mm, "suction_mm", is_inside.shape)
    for x in (k[is_inside], a[is_inside]):
        if not np.isfinite(x).all() or np.any(x < 0):
            raise ValueError("Soil values must be non-negative, finite numbers.")
    outer = np.zeros_like(z) if outer_m2 is None else _matrix_2d(outer_m2, "outer_m2", is_inside.shape)
    if not np.isfinite(outer).all() or np.any(outer < 0) or np.any(outer[~is_inside]):
        raise ValueError("External run-on takes a non-negative area, on inner cells only.")

    blocks = _matrix_2d(rain, "rain", (None, 2))
    if after_rain_s:
        blocks = np.vstack((blocks, [after_rain_s, 0.]))
    if (len(blocks) > np.iinfo(np.int32).max // 2 or not np.isfinite(blocks).all()
            or np.any(blocks[:, 0] <= 0) or np.any(blocks[:, 1] < 0)
            or not math.isfinite(blocks[:, 0].sum())
            or np.ceil(blocks[:, 0] / dt_s).sum() >= np.iinfo(np.int32).max):
        raise ValueError("Invalid rain series or too many time steps.")
    if patches is not None:
        if (flow != "momentum" or cross_section_m2 != 0 or conducts or multiplier != 1
                or len(_profile(strips, is_inside, width_m, cell_area, True))):
            raise ValueError("Soil patches need a momentum run without strips and a strip multiplier of 1.")
        line, multipliers = _fraction(patches, is_inside, z, width_m, cell_area)
    else:
        line = _profile(strips, is_inside, width_m, cell_area, flow == 'momentum')
        if cross_section_m2 == 0 and multiplier == 1:
            line = np.empty((0, 6))
        multipliers = np.full((len(line),1), multiplier, dtype=float)
    names_list = ("infiltration_mm", "surface_mm", "strip_mm", "max_surface_mm",
             "outflow_m3", "throughflow_m3", "surface_peak_l_s_m", "water_time_s", "net_flux_m3",
             "edge_peak_l_s_m", "strip_throughflow_m3", "strip_peak_l_s",
             "surface_net_m3", "strip_net_m3")
    output = np.zeros((len(names_list), *is_inside.shape))
    counter_ptr = np.zeros(33)
    time_series = np.zeros(len(blocks))
    # For sparse multi-year input, prefer a missing measure over unlimited memory use.
    minute_count = math.ceil(math.fsum(blocks[:, 0])/60.)
    if minute_count > 1_000_000:
        minute_count = 0
    per_minute = np.zeros(2*minute_count)
    measure_it = flow == "momentum" and conducts and cross_section_m2 > 0. and len(line) > 0
    cross_section = np.zeros(4*len(line) if measure_it else 0)
    code = _engine()(is_inside.size, is_inside.shape[1], z, original, is_inside, k, a, outer, len(blocks), blocks,
                   len(line), line, cell_m, dt_s, microrelief_mm / 1000, manning, width_m,
                   cross_section_m2, multipliers, strip_n, f_max, side_m_s, int(conducts), int(flow == "momentum"), int(rim == "slope"), output, counter_ptr, time_series, minute_count, per_minute, cross_section)
    if code:
        raise ArithmeticError({1: "The Green-Ampt equation could not be solved.",
                               2: "A time, geometry or water amount cannot be represented.",
                               3: "The water balance does not close.",
                               5: "The strip water balance cannot be solved even after halving the time step."}.get(code, "The water model stopped before it finished."))
    if not np.isfinite(counter_ptr).all() or not np.isfinite(output).all() or np.any(output[:12] < 0):
        raise ArithmeticError("Non-finite or negative output.")
    # In the signed maps a positive value is a surplus received from other cells.
    # Neither of them includes external run-on or outflow.
    rain_m3 = blocks[:, 1].sum() * (cell_area*is_inside + outer) / 1000
    error = rain_m3 + output[12] + output[13] - output[4] - (output[0]+output[1]+output[2])*(cell_area/1000)
    scale_ref = np.maximum(1., rain_m3 + np.abs(output[12]) + np.abs(output[13]))
    if (not np.all(np.abs(error) <= 1e-8*scale_ref)
            or max(abs(output[12].sum()), abs(output[13].sum())) > 1e-8*max(1., rain_m3.sum())):
        raise ArithmeticError("The local water balance of the surface and strip transfers does not close.")
    stays = output[2].sum()*cell_area*.001 + counter_ptr[27]+counter_ptr[28]
    if not math.isclose(counter_ptr[26], stays, rel_tol=1e-8, abs_tol=1e-8):
        raise ArithmeticError("The strip water balance does not close.")
    if np.any(time_series < 0) or not math.isclose(time_series.sum(), output[4].sum(), rel_tol=1e-8, abs_tol=1e-10):
        raise ArithmeticError("Outflow over time and outflow over space differ.")
    n_items, weight = per_minute[::2], per_minute[1::2]
    if not np.isfinite(per_minute).all() or np.any(per_minute < 0):
        raise ValueError("Invalid per-minute time step log.")
    dt = np.divide(weight, n_items, out=np.zeros_like(weight), where=n_items>0)
    return dict(zip(names_list, output), per_block_m3=time_series.tolist(), dt_per_minute_s=dt.tolist(),
                local_balance_error_m3=float(np.abs(error).max()),
                peak_l_s=float(counter_ptr[0]), balance_error_m3=float(counter_ptr[1]),
                strip_cross_section=_cross_section(line, cross_section, counter_ptr[2], output[10], output[11]) if measure_it else None,
                strip_transfer_m3=float(counter_ptr[2]), step_count=int(counter_ptr[3]),
                limited_ratio=float(counter_ptr[4]),
                limited_volume_ratio=float(counter_ptr[5]), per_minute_peak_l_s=float(counter_ptr[6]),
                peak_end_s=float(counter_ptr[7]), per_minute_peak_end_s=float(counter_ptr[8]),
                depth_peak_s=float(counter_ptr[9]), at_peak_surface_m3=float(counter_ptr[10]),
                at_peak_above_half_m_m2=float(counter_ptr[11]), max_above_half_m_m2=float(counter_ptr[12]),
                surface_limited_ratio=float(counter_ptr[13]), strip_limited_ratio=(
                    float(counter_ptr[14]) if flow == "diffusive" else None),
                froude_above_half=float(counter_ptr[15]) if flow == "momentum" else None,
                froude_above_one=float(counter_ptr[16]) if flow == "momentum" else None,
                discarded_ratio=float(counter_ptr[17]) if flow == "momentum" else None,
                strip_iteration_count=int(counter_ptr[18]),
                strip_iteration_max=int(counter_ptr[19]),
                strip_halving_count=int(counter_ptr[20]),
                strip_halving_max=int(counter_ptr[21]),
                strip_remainder_max_m3=float(counter_ptr[22]),
                dt_min_s=float(counter_ptr[23]),
                dt_max_s=float(counter_ptr[24]),
                dt_time_mean_s=float(counter_ptr[25]),
                strip_entry_m3=float(counter_ptr[26]),
                strip_exit_m3=float(counter_ptr[27]),
                infiltration_from_strip_m3=float(counter_ptr[28]),
                one_percent_s=float(counter_ptr[29]) if counter_ptr[29]>=0. else None,
                one_permille_s=float(counter_ptr[30]) if counter_ptr[30]>=0. else None,
                last_five_min_l_s=float(counter_ptr[31]), rain_end_s=float(counter_ptr[32]))
