import hashlib
import math

import numpy as np
import pytest
import shapely

import common as k
import check_paths
from conftest import write_workable_area, write_rows
from check_curves import segments
from check_paths import verification, limits, follow, pattern, point_item, tight_deviation


def ctx(r):
    alpha_coef = np.linspace(0., np.pi/2, 101)
    return shapely.LineString(r*np.column_stack([np.cos(alpha_coef), np.sin(alpha_coef)]))


def test_known_radii_and_end_points():
    assert follow(ctx(13), 12., .10)["verified"]
    assert not follow(ctx(11), 12., .10)["verified"]
    x = np.array([[0., 0.], [1., 2.], [4., 5.], [6., 8.]])
    b, _, _, _ = limits(x)
    assert np.array_equal(b[0, 0], x[0]) and np.array_equal(b[-1, -1], x[-1])
    assert np.array_equal(b[1:, 0], b[:-1, 3])


def test_kink_in_the_three_point_window_and_at_the_end():
    a = math.radians(9)
    g = shapely.LineString([(0., 0.), (20., 0.), (20+20*math.cos(a), 20*math.sin(a))])
    assert segments(g, 12., 2.) == []
    m = follow(g, 12., .005)
    assert not m["verified"]
    assert m["kink_deg"] == pytest.approx(9.)
    g = shapely.LineString([(0., 0.), (20., 0.), (20+math.cos(a), math.sin(a))])
    assert follow(g, 12., .01)["end_kink_deg"] == pytest.approx(9.)
    assert not follow(g, 12., .01)["verified"]


def test_location_and_direction_of_large_kinks():
    g = shapely.LineString([(0, 0), (5, 0), (5, 3), (5.01, 3)])
    inner, end = follow(g, 12., .1)["large_breaks"]
    assert inner == dict(cross_section_m=5., deg=90., end=False, before_m=5., after_m=3.)
    assert end["end"] and end["deg"] == -90. and end["cross_section_m"] == 8.
    assert end["before_m"] == 3. and end["after_m"] == pytest.approx(.01)
    assert follow(ctx(13), 12., .1)["large_breaks"] == []


def test_opposite_curves_and_area():
    g = shapely.LineString([(0, 0), (4, 0), (6, 1), (8, 0), (12, 0)])
    assert not follow(g, 12., .1)["verified"]
    g = shapely.LineString([(0., 0.), (20., 0.)])
    place = shapely.box(-3., -3., 23., 3.)
    assert follow(g, 12., .01, place, 3.)["verified"]
    assert not follow(g, 12., .01, place, 3.001)["verified"]


def test_curvature_and_offset_dense_independent_check():
    x = np.column_stack([np.arange(31), np.sin(np.arange(31)*.24)])
    b, curv, change_delta, offset = limits(x)
    for t in np.linspace(0., 1., 101):
        v0, v1, v2 = np.diff(b, axis=1).transpose(1, 0, 2)
        v = 3*((1-t)**2*v0+2*t*(1-t)*v1+t**2*v2)
        a = 6*((1-t)*(v1-v0)+t*(v2-v1))
        j = 6*(v2-2*v1+v0)
        r = np.linalg.norm(v, axis=1)
        k = (v[:, 0]*a[:, 1]-v[:, 1]*a[:, 0])/r**3
        dk = (v[:, 0]*j[:, 1]-v[:, 1]*j[:, 0])/r**4 - 3*k*(v*a).sum(axis=1)/r**3
        assert (abs(k) <= curv+1e-12).all()
        assert (abs(dk) <= change_delta+1e-12).all()
        y = np.einsum("ijk,j->ik", b, [(1-t)**3, 3*t*(1-t)**2, 3*t*t*(1-t), t**3])
        assert (np.linalg.norm(y-(1-t)*x[:-1]-t*x[1:], axis=1) <= offset+1e-12).all()


def test_deviation_on_common_stations():
    # The two partial errors peak in different places. Adding their upper bounds
    # needlessly rejected this half circle at the 0.10 m tolerance.
    alpha_coef = np.linspace(0., np.pi, 20)
    g = shapely.LineString(13*np.column_stack([np.cos(alpha_coef), np.sin(alpha_coef)]))
    p, s = point_item(g)
    x, h = pattern(p, s, 2.)
    b, _, _, loose = limits(x)
    tight = tight_deviation(p, s, x)
    assert h+loose == pytest.approx(.13718, abs=1e-5)
    assert tight == pytest.approx(.09731, abs=1e-5)
    m = follow(g, 12., .1, dists=(2.,))
    assert m["verified"] and m["radius_lower_m"] >= 12.8
    assert not follow(g, 12., .05, dists=(2.,))["verified"]
    for t in np.linspace(0., 1., 201):
        y = np.einsum("ijk,j->ik", b, [(1-t)**3, 3*t*(1-t)**2, 3*t*t*(1-t), t**3])
        separation = (np.arange(len(b))+t)*s[-1]/len(b)
        line = shapely.get_coordinates(shapely.line_interpolate_point(g, separation))
        assert np.linalg.norm(y-line, axis=1).max() <= tight+1e-12


def test_side_distance_lost_by_smoothing():
    alpha_coef = np.linspace(0., np.pi/2, 1001)
    unit = np.column_stack([np.cos(alpha_coef), np.sin(alpha_coef)])
    g = shapely.LineString(16*unit)
    tree_index = shapely.LineString(12.999*unit)
    assert g.distance(tree_index) > 3.
    m = follow(g, 12., .1, half=3., tree_rows=shapely.STRtree([tree_index]))
    assert not m["verified"] and m["reasons"] == ["tree_row"] and m["tree_row_distance_lower_m"] < 3.
    good = shapely.LineString(12.5*unit)
    m = follow(g, 12., .1, half=3., tree_rows=shapely.STRtree([good]))
    assert m["verified"] and m["tree_row_distance_lower_m"] >= 3.


def test_repeated_vertex_on_a_straight_line():
    g = shapely.LineString([(0, 0), (0, 0), (1, 0), (1, 0), (4, 0)])
    assert follow(g, 12., .01)["verified"]
    with pytest.raises(ValueError):
        follow(shapely.LineString([(0, 0), (0, 0)]), 12., .01)


def test_drawing_without_passes_and_unclosed_files(project, monkeypatch):
    p = project("b")
    write_workable_area(p)
    write_rows(p, [shapely.LineString([(-120, 100), (120, 100)])], mode="bundle")
    monkeypatch.setattr(check_paths, "precheck", lambda cfg, metrics_only: (p.boundary, None, p.boundary))
    folder = p.path_of.output_dir
    info = dict(geometry_ok=True, row_count=1, passes=None, machine_width_m=5., min_turning_radius_m=10.,
                file_sha256={"pattern.gpkg": hashlib.sha256(p.path_of.pattern.read_bytes()).hexdigest()},
                sha256={"config": k.file_hash(p.config), "landform.gpkg": k.file_hash(p.path_of.landform)})
    k.write_json(folder/"summary.json", info)
    m = verification(p.config, folder, .1)
    assert m["followable"] is None and m["work_segments_verified"]
    assert m["connections_verified"] is None
    assert m["rows"]["n_items"] == 1 and m["passes"]["n_items"] == 0
    for end in ("-wal", "-journal"):
        writing = folder/("pattern.gpkg"+end)
        writing.touch()
        with pytest.raises(ValueError, match="not closed"):
            verification(p.config, folder, .1)
        writing.unlink()
