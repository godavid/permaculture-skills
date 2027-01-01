"""Long profiles for the keypoints shown on the map, using only the tables from step 03."""
from html import escape
import math

import pandas as pd


def _runs(samples, step_m):
    """Split the sorted profile at missing heights, including omitted step 03 samples."""
    known = [(s, z) for s, z in samples if math.isfinite(s)]
    # Step 03 uses floor(length / step) equal intervals and requires at least
    # three samples. One interval is at most 1.5 steps, two are at least 2.
    # Saved station distances are rounded to four decimals.
    biggest = 1.5 * step_m + .0001
    unknown = len(known) < len(samples)
    gaps = unknown
    runs = [[]]
    for s, z in known:
        if not math.isfinite(z):
            gaps = True
            runs.append([])
            continue
        if runs[-1] and (unknown or s - runs[-1][-1][0] > biggest):
            gaps = True
            runs.append([])
        runs[-1].append((s, z))
    return [run for run in runs if run], gaps


def _limits(values):
    low, high = min(values), max(values)
    # At the map's display precision a tiny rise must not fill the whole chart.
    if 0 < high - low < 0.1:
        return math.floor(low * 10) / 10, math.ceil(high * 10) / 10
    return low, high


def _chart(runs, marks, description):
    # Keep the labels in a separate band. Even coincident points have distinct leaders.
    coords = [pair for run in runs for pair in run] + [(p.s_m, p.z_m) for _, p in marks]
    stations, heights = zip(*coords)
    start, end = _limits(stations)
    low, high = _limits(heights)
    left, width = 78, max(360, 154 * len(marks) + 20)
    right = width - 10

    def x(s):
        return left + (right - left) * ((s - start) / (end - start) if end > start else 0.5)

    def y(z):
        return 78 + 108 * ((high - z) / (high - low) if high > low else 0.5)

    svg = [f'<div style="overflow-x:auto"><svg viewBox="0 0 {width} 234" role="img" '
           f'aria-label="{escape(description)}" style="display:block;width:100%;min-width:{width * .8:g}px;'
           f'max-width:{width * 1.3:g}px;font:14px system-ui,sans-serif;fill:#1d2420">',
           '<text x="0" y="65">Elevation</text>',
           f'<text x="{width / 2}" y="230" text-anchor="middle">Distance downhill from the valley head (m)</text>']
    for z in sorted({low, high}):
        svg.append(f'<path stroke="#b6bdb9" d="M{left} {y(z):.2f}H{right}"/>'
                   f'<text x="{left - 9}" y="{y(z) + 5:.2f}" text-anchor="end">{z:.1f} m</text>')
    for s in sorted({start, end}):
        anchor = "middle" if start == end else "start" if s == start else "end"
        svg.append(f'<text x="{x(s):.2f}" y="209" text-anchor="{anchor}">{s:.1f}</text>')
    for run in runs:
        if len(run) == 1:
            s, z = run[0]
            svg.append(f'<circle cx="{x(s):.2f}" cy="{y(z):.2f}" r="3" fill="#1f6fb5"/>')
        else:
            points = " ".join(f"{x(s):.2f},{y(z):.2f}" for s, z in run)
            svg.append(f'<polyline fill="none" stroke="#1f6fb5" stroke-width="2.5" stroke-linejoin="round" '
                       f'points="{points}"/>')
    for i, (number, p) in enumerate(marks):
        px, py = x(p.s_m), y(p.z_m)
        label = (i + .5) * width / len(marks)
        name = escape(str(p.id)) if len(str(p.id)) <= 9 else f"Point {number}"
        svg.append(f'<path fill="none" stroke="#1d2420" stroke-dasharray="4 3" '
                   f'd="M{label:.2f} 54L{px:.2f} 72V{py:.2f}"/>'
                   f'<text x="{label:.2f}" y="16" text-anchor="middle" font-weight="600">{name}</text>'
                   f'<text x="{label:.2f}" y="33" text-anchor="middle">{p.s_m:.1f} m downhill</text>'
                   f'<text x="{label:.2f}" y="50" text-anchor="middle">{p.z_m:.1f} m elevation</text>'
                   f'<circle cx="{px:.2f}" cy="{py:.2f}" r="5" fill="white" stroke="#111" stroke-width="2">'
                   f'<title>{escape(str(p.id))}</title></circle>')
    return "".join(svg) + "</svg></div>"


def _drop_note(p, drop):
    offset = drop["s_m"] - p.s_m
    place = ("at the selected point" if abs(offset) < .05 else
             f"{abs(offset):.1f} m {'uphill' if offset < 0 else 'downhill'} from the selected point")
    reach = drop["window_m"]
    return (f'{p.id} · Within {reach / 2:g} m, the largest drop in fitted slope at an eligible sample is '
            f'{place} ({drop["s_m"]:.1f} m from the valley head). '
            f'The slopes fitted to samples within {reach:g} m on each side are {drop["above_pct"]:.2f}% above and '
            f'{drop["below_pct"]:.2f}% below. Positive slopes fall downhill. '
            'Check the change on site. The planned point stays in place.')


def profiles(points, samples, step_m, valleys=()) -> str:
    """One self-contained disclosure per selected valley, using the extended step 03 axes."""
    if points is None or points.empty:
        return ""
    ends = {v["valley_id"]: v["length_m"] + v.get("valley_head_extension_m", 0) for v in valleys}
    drops = {v["valley_id"]: v.get("A_local_drops", {}) for v in valleys}
    by_valley = {}
    if samples is not None and not samples.empty:
        selected = samples[samples.valley_id.isin(points.valley_id)]
        for valley, data in selected.groupby("valley_id"):
            by_valley[valley] = data.sort_values("s_m")[["s_m", "z_m"]].to_numpy(float, na_value=math.nan)
    out = []
    for valley, group in points.groupby("valley_id", sort=False):
        rows = list(group.sort_values("s_m").itertuples())
        runs, gaps = _runs(by_valley.get(valley, []), step_m)
        marks, names, descriptions = [], [], []
        for number, p in enumerate(rows, 1):
            prefix = f"{number}. " if len(rows) > 1 else ""
            names.append(prefix + escape(str(p.id)))
            if all(pd.notna(v) and math.isfinite(v) for v in (p.s_m, p.z_m)):
                marks.append((number, p))
                position = f"{p.s_m:.1f} m downhill, {p.z_m:.1f} m elevation"
            else:
                position = "position unavailable"
            descriptions.append(f"Point {number}, {p.id} (type {p.type_name}), {position}.")
        out.append('<details class="valley-profile" style="overflow-wrap:anywhere;border-top:1px solid #d9ddd8">'
                   f'<summary style="cursor:pointer;padding:10px 0"><strong>Valley {escape(str(valley))}</strong>'
                   f' · {" · ".join(names)}</summary>')
        summary = " ".join(descriptions)
        if runs:
            first, last = runs[0][0], runs[-1][-1]
            extent = (f"Elevation from {first[1]:.1f} m at {first[0]:.1f} m downhill "
                      f"to {last[1]:.1f} m at {last[0]:.1f} m downhill.")
            out.append(_chart(runs, marks, f"{extent} {summary}"))
            note = "Distance and elevation use different scales. Values are rounded to 0.1 m."
            if first[0] > 0:
                note += f" The first measured height is {first[0]:.1f} m from the head. The upper reach is missing."
            # The step 03 JSON rounds both lengths to four decimal places.
            if ends.get(valley, 0) > last[0] + 0.001:
                note += (f" The last measured height is {last[0]:.1f} m from the head."
                         f" The lower reach is missing up to {ends[valley]:.1f} m.")
            if gaps:
                note += " Gaps in the samples are left open."
            if sum(map(len, runs)) == 1:
                note += " Only one elevation sample is available."
            if len(marks) != len(rows):
                note += " Points with missing coordinates are omitted."
        else:
            note = f"No elevation samples are available. {summary}"
        out.append(f'<p style="color:#5b655f;margin:8px 0 16px">{escape(note)}</p>')
        if runs and not gaps:
            for _, p in marks:
                drop = drops.get(valley, {}).get(p.id)
                if p.type_name == "A" and drop:
                    out.append(f'<p>{escape(_drop_note(p, drop))}</p>')
        out.append('</details>')
    return "".join(out)
