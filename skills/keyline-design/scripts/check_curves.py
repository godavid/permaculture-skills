"""Check three-point radii along a polyline for every starting position."""
import math

import numpy as np
import shapely


def _det(a, b):
    return a[:, 0]*b[:, 1] - a[:, 1]*b[:, 0]


def _length(a, b):
    """Length bounds of a linearly changing vector over the whole interval."""
    d = b - a
    dd = (d*d).sum(axis=1)
    x = np.divide(-(a*d).sum(axis=1), dd, out=np.zeros_like(dd), where=dd > 0)
    v = a + np.clip(x, 0., 1.)[:, None] * d
    return np.linalg.norm(v, axis=1), np.maximum(np.linalg.norm(a, axis=1), np.linalg.norm(b, axis=1))


def _limits(u0, u1, v0, v1, radius):
    """u and v are the two consecutive chords. 2 R |det(u,v)| = |u| |v| |u+v|.

    The quadratic determinant is a convex combination of the three Bernstein coefficients.
    Their extremes, together with separate bounds on the chord lengths, give a conservative
    result. A collapsed measuring triangle cannot verify the curve.
    """
    a, aa = _length(u0, u1)
    b, bb = _length(v0, v1)
    c, cc = _length(u0+v0, u1+v1)
    d = np.stack((_det(u0, v0), (_det(u0, v1) + _det(u1, v0))*.5, _det(u1, v1)))
    lower = np.maximum(0., np.maximum(d.min(axis=0), -d.max(axis=0)))
    upper = np.abs(d).max(axis=0)
    certain = (a*b*c > 2*radius*upper + 1e-9) & (np.minimum(np.minimum(a, b), c) > 1e-8)
    tight = aa*bb*cc < 2*radius*lower - 1e-9
    return certain, tight


def segments(g, radius, step, *, tolerance_m=.001, uncertain=None):
    """Union of the unverified three-point windows for one measuring distance, in metres.

    The measuring distance is fixed. The point sampling with variable spacing in
    common.resample_again is kept as a separate test. Between the vertex transitions of the
    three points both chords are linear. Only uncertain places are bisected. A place still
    undecided at the tolerance also fails.
    """
    if (not all(math.isfinite(x) and x > 0 for x in (g.length, step, radius, tolerance_m))
            or g.geom_type != "LineString" or not g.is_simple or g.is_closed):
        raise ValueError("Needs a simple open line and a positive, finite length, radius, step and tolerance.")
    xy = shapely.get_coordinates(shapely.remove_repeated_points(g))
    xy -= xy[0].copy()
    s = np.r_[0., np.cumsum(np.linalg.norm(np.diff(xy, axis=0), axis=1))]
    length = s[-1]
    separation = min(step, length/2)
    boundary = np.unique(np.clip(np.r_[s-separation, s, s+separation], separation, length-separation))
    if len(boundary) == 1:  # only the middle station is possible
        boundary = np.repeat(boundary, 2)

    def point_item(t):
        return np.column_stack([np.interp(t, s, x) for x in xy.T])

    middle = point_item(boundary)
    u = middle - point_item(boundary-separation)
    v = point_item(boundary+separation) - middle
    a, b = boundary[:-1], boundary[1:]
    u0, u1, v0, v1 = u[:-1], u[1:], v[:-1], v[1:]
    bad = []
    while len(a):
        good, tight = _limits(u0, u1, v0, v1, radius)
        finish_end = tight | (b-a <= tolerance_m) | (b-a <= np.spacing(b)*2)
        outside = ~good & finish_end
        if uncertain is not None:
            edge_case = outside & ~tight
            uncertain.extend(zip(a[edge_case], b[edge_case]))
        bad.extend(zip(a[outside]-separation, b[outside]+separation))
        question = ~(good | finish_end)
        if not question.any():
            break
        def bisect(x, y):
            x, y = x[question], y[question]
            m = (x+y)*.5
            return np.concatenate((x, m)), np.concatenate((m, y))
        a, b = bisect(a, b)
        u0, u1 = bisect(u0, u1)
        v0, v1 = bisect(v0, v1)

    return unite(bad, g.length)


def unite(bad, length):
    together = []
    for a, b in sorted(bad, key=tuple):
        a, b = max(float(a), 0.), min(float(b), length)
        if together and a <= together[-1][1] + 1e-9:
            together[-1][1] = max(b, together[-1][1])
        else:
            together.append([a, b])
    return together


def measure_it(lines, radius, steps):
    """Merge the overlapping windows by arc length, per ID."""
    errors, n_items, length = [], 0, 0.
    for r in lines.itertuples():
        if not r.geometry.is_simple or r.geometry.is_closed:
            raise ValueError(f"Invalid or closed line: {r.id}")
        open = []
        m = {str(d): segments(r.geometry, radius, d, uncertain=open) for d in steps}
        together = unite((ab for pairs in m.values() for ab in pairs), r.geometry.length)
        if together:
            errors.append({"id": r.id, "steps": m, "united": together,
                          "undecided_middle_m": sum(b-a for a, b in unite(open, r.geometry.length)),
                          "undecided_count": len(open)})
            n_items += len(together)
            length += sum(b-a for a, b in together)
    return dict(faulty_line_count=len(errors), segment_count=n_items, length_m=length, errors=errors)
