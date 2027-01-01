"""Sampling-independent counterchecks of the portable interface, the measurement and the search."""
from copy import deepcopy
from pathlib import Path
import tempfile
import unittest

import geopandas as gpd
import numpy as np
import pyogrio
import rasterio
from rasterio.transform import from_origin
import shapely
from shapely.geometry import LineString, box

from metrics import lowest_part, distribution, permille, par, sequence
from simulate import previous, run_it, dir_codes, finalize
from terrain import read_in, valid_values, chain, section_cuts
from plan import ids_taken, inputs, unique_vals, events, pattern, read_file, sha


LIMITS = dict(min_mm=.0001, min_cv=.000001, worsening_pct=1, earth_m3=10)
RAINS = {"a": dict(starts="2020-07-01T12:00:00Z", role="search", rain=[[10, 1], [19, 2]]),
       "b": dict(starts="2021-08-01T12:00:00+02:00", role="verification", rain=[[30, 2]])}


def trial(title, avg=5., cv=.5, peak=100., quarter=2.):
    m = dict(rain_m3=30., influx_m3=0., rain_end_s=60., mean_mm=avg, cv=cv, lower_quarter_mm=quarter, infiltration_m3=avg, peak_l_s=peak,
             outflow_m3=10., loaded_m3=5., loaded_l_s_m=7., max_surface_mm=10.,
             max_l_s_m=9., half_hour_water_m2=4., loaded_throughflow_m3=6., max_edge_peak_l_s_m=10.,
             lower_tenth_mm=1.5, max_strip_peak_l_s=0., max_strip_throughflow_m3=0.)
    return dict(id=title, shared="x", id_value=title, cases={"s.a": m}, geometry_ok=True, incoming_m3=0., out_m3=0.)


def reread(place):
    """Read a saved search back through the checks that a continuation runs."""
    k = read_file(place / "task.json")
    e = read_file(place / "outcome.json")
    return previous(place / "outcome.json", e["shared"], [p["id_value"] for p in e["plans"]], k["limits"], False)


class Comparison(unittest.TestCase):
    def test_infiltration_direction_and_rounding(self):
        a, b = trial("a"), trial("b", 5.+1e-13, .4)
        m = b["cases"]["s.a"]
        for volume in (5., 5.-1e-13):
            m["infiltration_m3"] = volume
            self.assertTrue(par(a, b, dict(LIMITS, min_mm=0.))["improved"])
        m.update(mean_mm=6., infiltration_m3=4.)
        self.assertFalse(par(a, b, LIMITS)["improved"])

    def test_water_load_differs(self):
        for title in ("rain_m3", "influx_m3", "rain_end_s"):
            a, b = trial("a"), trial("b", 6., .4)
            b["cases"]["s.a"][title] += .25
            with self.assertRaisesRegex(ValueError, "water load"):
                par(a, b, LIMITS)

    def test_area_weighting(self):
        x = np.array([10., 4., 1.])
        self.assertAlmostEqual(lowest_part(x, np.array([10, 5, 1]), .25), (1+3*4)/4)
        water = np.array([1., 3., 8.])
        m = distribution(water, (np.array([0, 0, 1]), np.array([2, 1])))
        self.assertEqual(m["lower_quarter_mm"], 2.)
        self.assertEqual(m["du"], .5)
        self.assertAlmostEqual(m["cv"], np.sqrt(8)/4)
        self.assertAlmostEqual(permille(np.r_[100., 4., np.zeros(999)]), (100+.004)/1.001)
        self.assertAlmostEqual(permille(np.array([4., 5.])), 5.)

    def test_water_balance_with_unequal_cell_counts(self):
        from metrics import check_balance

        # The smaller square gets all the water, or one large block is summed.
        for water, index, n_items in ((np.array([0., 0., 3.]), np.array([0, 0, 1]), [2, 1]),
                               (np.r_[0., np.ones(9)], np.arange(10), [1]*10),
                               (np.repeat([0., 2/3, 1.2], [2, 3, 15]), np.repeat([0, 1, 2], [2, 3, 15]), [2, 3, 15]),
                               (np.r_[np.ones(999), 1.+8e-10], np.r_[np.zeros(999, dtype=int), 1], [999, 1]),
                               (np.full(100000, .1), np.zeros(100000, dtype=int), [100000])):
            m = distribution(water, (index, np.array(n_items)))
            m3 = m["mean_mm"]*len(water)/1000
            m.update(rain_m3=m3, infiltration_m3=m3, influx_m3=0., outflow_m3=0.,
                     surface_m3=0., strip_m3=0., retained_mm=0., retained_ratio=0.)
            check_balance([dict(id="base", cases={"s.a": m})], len(water),
                               cell_m=1., rain_mm={"s.a": m["mean_mm"]}, influx_m3={"s.a": 0.},
                               window_cells=n_items)

    def test_conditions_hold_together(self):
        a = trial("a")
        for b in (trial("b", 6., .5), trial("b", 5., .4), trial("b", 6., .4, 102.),
                  trial("b", 6., .4, 100., 1.99), dict(trial("b", 6., .4), geometry_ok=None),
                  dict(trial("b", 6., .4), incoming_m3=6, out_m3=5)):
            self.assertFalse(par(a, b, LIMITS)["improved"])
        self.assertTrue(par(a, trial("c", 6., .4), LIMITS)["improved"])
        with self.assertRaises(ValueError):
            par(a, dict(trial("b"), shared="y"), LIMITS)

    def test_strip_peak_and_throughflow(self):
        for key_of in ("max_strip_peak_l_s", "max_strip_throughflow_m3"):
            a, b = trial("a"), trial("b", 6., .4)
            b["cases"]["s.a"][key_of] = 10.1
            self.assertFalse(par(a, b, LIMITS)["improved"])
            a["cases"]["s.a"][key_of] = 10.
            self.assertTrue(par(a, b, LIMITS)["improved"])
            b["cases"]["s.a"][key_of] += 1e-4
            self.assertFalse(par(a, b, LIMITS)["improved"])

    def test_new_strip_load_is_flagged(self):
        from metrics import new_strips
        for key_of in ("max_strip_peak_l_s", "max_strip_throughflow_m3"):
            for x in (0., 5e-7, 1e-6, np.nextafter(1e-6, np.inf), .1, 10.):
                with self.subTest(counter_ptr=key_of, value=x):
                    a, b = trial("a"), trial("b", 6., .4)
                    b["cases"]["s.a"][key_of] = float(x)
                    winner, steps = sequence([a, b], LIMITS)
                    self.assertEqual(winner, "a" if x > 1e-6 else "b")
                    self.assertEqual(steps[0]["accepted"], x <= 1e-6)
                    reasons = steps[0]["vs_base"]["reasons"]
                    self.assertEqual(reasons, [f"s.a: {key_of} new strip load, awaiting a field check"]
                                     if x > 1e-6 else [])
                    mark = steps[0]["vs_base"]["load"]["s.a"]
                    self.assertIsNone(mark["margin"][key_of])
                    self.assertEqual(mark["new_strip"], {key_of: x} if x > 1e-6 else {})
                    self.assertEqual(list(new_strips(steps)), [("a","b","s.a")] if x > 1e-6 else [])

    def test_limits_against_own_previous_and_base(self):
        a, b, c = trial("a"), trial("b", 6., .4), trial("c", 7., .3)
        d = trial("d", 5.5, .45)
        for r, q in zip((a, b, c, d), (10., 9., 9.5, 9.8)):
            r["cases"]["s.a"]["max_strip_peak_l_s"] = q
        a.update(earthwork=False, pair_ident="a")
        d.update(earthwork=False, pair_ident="p")
        b.update(earthwork=False, pair_ident="b")
        c.update(earthwork=True, pair_ident="p")
        winner, steps = sequence([a, d, b, c], LIMITS)
        self.assertEqual(winner, "b")
        for role, title, value in [("vs_base", "a", 10.), ("vs_previous", "b", 9.), ("vs_earthwork", "d", 9.8)]:
            r = steps[-1][role]
            self.assertEqual(r["base"], title)
            d = r["load"]["s.a"]["margin"]["max_strip_peak_l_s"]
            self.assertAlmostEqual(d, value*1.01 + 1e-6 - 9.5)
            self.assertEqual(d >= 0, r["improved"])

    def test_rejected_transfer_does_not_become_the_reference(self):
        from metrics import new_strips
        a, b, c = trial("a"), trial("b", 7., .3), trial("c", 6., .4)
        b["cases"]["s.a"].update(max_strip_peak_l_s=10., max_strip_throughflow_m3=1.)
        w, n = sequence([a, b, c], LIMITS)
        self.assertEqual(w, "c")
        self.assertEqual(list(new_strips(n)), [("a", "b", "s.a")])
        self.assertEqual(n[1]["vs_previous"]["base"], "a")
        self.assertFalse(n[0]["accepted"])
        self.assertEqual(len(n[0]["vs_base"]["reasons"]), 2)
        self.assertTrue(n[1]["accepted"])

    def test_invalid_strip_discharge(self):
        for x in (-1., np.nan, np.inf):
            a, b = trial("a"), trial("b", 6., .4)
            a["cases"]["s.a"]["max_strip_peak_l_s"] = x
            with self.assertRaisesRegex(ValueError, "runoff"):
                par(a, b, LIMITS)

    def test_accumulating_peak_and_step_back(self):
        a, b, c, d = trial("a"), trial("b", 6, .4, 100.9), trial("c", 7, .3, 101.8), trial("d", 5.5, .2)
        self.assertTrue(par(b, c, LIMITS)["improved"])
        selection, log = sequence([a, b, c, d], LIMITS)
        self.assertEqual(selection, "b")
        self.assertEqual([x["accepted"] for x in log], [True, False, False])

    def test_required_pair_without_earthwork(self):
        a = dict(trial("a"), earthwork=False, pair_ident="1")
        b = dict(trial("b", 6., .6), earthwork=False, pair_ident="2")
        c = dict(trial("c", 5.8, .4), earthwork=True, pair_ident="2", out_m3=8.)
        self.assertEqual(sequence([a, c], LIMITS)[0], "a")
        kept, log = sequence([a, b, c], LIMITS)
        self.assertEqual(kept, "a")
        self.assertTrue(log[-1]["vs_base"]["improved"])
        self.assertFalse(log[-1]["vs_earthwork"]["improved"])
        self.assertEqual(sequence([a, b, dict(c, pair_ident="1")], LIMITS)[0], "c")

    def test_overlapping_and_repeated_rain_series(self):
        for event in (dict(RAINS["b"], starts="2020-07-01T14:00:10+02:00"),
                        dict(RAINS["b"], starts="2020-07-01T12:01:00Z"),
                        dict(RAINS["b"], rain=[[5, 0], [5, .5], [5, .5], [19, 2], [5, 0]]),
                        dict(RAINS["b"], rain=[[10, float("nan")]]),
                        dict(RAINS["b"], total_mm=2.5), dict(RAINS["b"], starts="2022-01-01")):
            with self.assertRaises(ValueError):
                events(dict(RAINS, b=event))
        with self.assertRaises(ValueError):
            unique_vals([("same", 1), ("same", 2)])

    def test_finalization(self):
        from types import SimpleNamespace
        from unittest.mock import patch

        a, b = trial("a"), trial("b", 6, .4)
        for p in (a, b):
            m = p["cases"]["s.a"]
            m.update(outflow_m3=30-m["mean_mm"], surface_m3=0., strip_m3=0., retained_mm=0., retained_ratio=0.,
                     du=m["lower_quarter_mm"]/m["mean_mm"], cell_cv=.6)
        winner, log = sequence([a, b], LIMITS)
        document = dict(mode="search", shared="x", area_m2=1000., cell_m=1., plans=[a, b], chosen=winner, log=log)
        grid = SimpleNamespace(cell=1., is_inside=np.ones((20, 50), dtype=bool), transform_fn=from_origin(0, 20, 1, 1))
        with tempfile.TemporaryDirectory() as d, patch("simulate.read_in", return_value=grid):
            f = Path(d) / "log.json"
            dir_codes(f, dict(document, id_value=ids_taken(document)))
            with self.subTest(case_item="no task"), self.assertRaises(FileNotFoundError):
                previous(f, "x", ["a", "b"], LIMITS, True)
            dir_codes(f.with_name("task.json"), dict(terrain=dict(dem="dem", boundary="boundary", window_m=2),
                                                states={"s": {"outer_fraction": 0}},
                                                rains={"a": dict(role="search", rain=[[60, 30]])}))
            self.assertEqual(previous(f, "x", ["a", "b"], LIMITS, True)["chosen"], "b")
            for names_list in (["a", "c"], ["a", "b", "c"], ["b", "a"]):
                with self.assertRaises(ValueError):
                    previous(f, "x", names_list, LIMITS, True)
            dir_codes(f, dict(document, id_value=ids_taken(document), chosen="a"))
            with self.assertRaises(ValueError):
                previous(f, "x", ["a", "b"], LIMITS, True)
            dir_codes(f, dict(document, id_value=ids_taken(document)))
            finalize(f, "b", None)
            finalize(f, "b", None)
            with self.assertRaises(ValueError):
                finalize(f, "a", None)
            with self.assertRaises(ValueError):
                previous(f, "x", ["a", "b", "c"], LIMITS, False)


class TerrainAndRuns(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.path_of = Path(tmp.name)
        self.tr = from_origin(500000, 5500024, 1, 1)
        self.crs = "EPSG:32633"
        self.z = 101 - .03*np.indices((24, 28))[0]
        self.dem = self.raster("dem", self.z)
        self.boundary = self.layer_name("boundary", box(500004, 5500004, 500024, 5500020))
        self.row_line = self.layer_name("rows", LineString([(500006, 5500012.5), (500022, 5500012.5)]))
        self.t = read_in(self.dem, self.boundary)
        self.p = dict(id="treated", subsoiling="tree_row", rows=self.row_line, tree_spacing_m=4)
        self.k = dict(version=1, terrain=dict(dem=self.dem, boundary=self.boundary, window_m=4),
                      states={"s": dict(k_mm_h=4, suction_mm=3, outer_fraction=0, dt_s=2, after_rain_s=31,
                              microrelief_mm=2, manning=.2, width_m=.3, cross_section_m2=.01, multiplier=2, conducts=True)},
                      rains=deepcopy(RAINS), limits=LIMITS, plans=[dict(id="base", subsoiling="none"), self.p])

    def raster(self, title, z, tr=None, crs=None):
        path_of = self.path_of / (title + ".tif")
        with rasterio.open(path_of, "w", driver="GTiff", width=z.shape[1], height=z.shape[0], count=1,
                           transform=tr or self.tr, dtype="float64", crs=crs or self.crs) as f:
            f.write(z, 1)
        return str(path_of)

    def layer_name(self, title, geom_info):
        g = gpd.GeoDataFrame({"id": ["s"]}, geometry=[geom_info], crs=self.crs)
        path_of = self.path_of / (title + ".gpkg")
        pyogrio.write_dataframe(g, path_of, layer=title)
        return f"{path_of}|{title}"

    def test_layer_comes_from_one_locked_file(self):
        from terrain import layer_name
        from plan import sources
        path_of, title = self.boundary.rsplit("|", 1)
        self.assertEqual(sources([self.boundary]), {path_of: sha(Path(path_of))})
        self.assertGreater(layer_name(self.boundary, self.t.crs).area, 0.)
        outer = self.path_of/"boundary.vrt"
        outer.write_text('<OGRVRTDataSource><OGRVRTLayer name="boundary">'
                         '<SrcDataSource relativeToVRT="1">boundary.gpkg</SrcDataSource>'
                         '<SrcLayer>boundary</SrcLayer></OGRVRTLayer></OGRVRTDataSource>')
        for n in ("boundary.vrt", "boundary.shp"):
            p = self.path_of/n
            if p.suffix == ".shp":
                pyogrio.write_dataframe(pyogrio.read_dataframe(path_of, layer=title), p, driver="ESRI Shapefile")
            for h in (lambda: sources([str(p)+"|boundary"]), lambda: layer_name(str(p)+"|boundary", self.t.crs)):
                with self.subTest(title=n), self.assertRaisesRegex(ValueError, "GeoPackage"):
                    h()
        for end in ("-wal", "-journal"):
            p = Path(path_of+end)
            p.touch()
            for h in (lambda: sources([self.boundary]), lambda: layer_name(self.boundary, self.t.crs)):
                with self.assertRaisesRegex(ValueError, "Unclosed"):
                    h()
            p.unlink()

    def test_mask_of_the_file_name_cannot_be_lost(self):
        self.raster("is_masked_cell", self.z)
        original = self.path_of/"is_masked_cell.tif"
        with rasterio.Env(GDAL_TIFF_INTERNAL_MASK="NO"):
            with rasterio.open(original, "r+") as ds:
                m = np.ones(ds.shape, dtype=bool)
                m[2, 3] = False
                ds.write_mask(m)
        self.assertTrue(Path(str(original)+".msk").is_file())
        for type_name in ("symbolic", "hard"):
            file_path = self.path_of/(type_name+".tif")
            if type_name == "symbolic":
                file_path.symlink_to(original)
            else:
                file_path.hardlink_to(original)
            with self.subTest(type_name=type_name), self.assertRaisesRegex(ValueError, "file link"):
                self.t.read_file(str(file_path))

    def test_sidecar_cannot_hide_scale_or_offset(self):
        with rasterio.Env(GDAL_PAM_ENABLED="YES", GDAL_DISABLE_READDIR_ON_OPEN="FALSE"):
            for title, scale_max, offset in (("multiplier", .01, 0.), ("offset", 1., -100.)):
                file_path = Path(self.raster(title, self.z * 100))
                with rasterio.open(file_path, "r+") as ds:
                    ds.scales = (scale_max,)
                    ds.offsets = (offset,)
                with self.subTest(title=title):
                    with self.assertRaises(ValueError):
                        read_in(str(file_path), self.boundary)
                    Path(str(file_path) + ".aux.xml").write_text(
                        '<PAMDataset><PAMRasterBand band="1"><Scale>1</Scale><Offset>0</Offset>'
                        '</PAMRasterBand></PAMDataset>', encoding="utf-8")
                    with self.assertRaises(ValueError):
                        read_in(str(file_path), self.boundary)

    def test_sidecar_cannot_add_a_nodata_tag(self):
        z = self.z.copy()
        z[11, 11] = 5.
        file_path = self.raster("nodata-tag", z)
        sidecar = Path(file_path+".aux.xml")
        with rasterio.Env(GDAL_PAM_ENABLED="YES", GDAL_DISABLE_READDIR_ON_OPEN="FALSE"):
            original = self.t.read_file(file_path)
            self.assertEqual((original == 5).sum(), 1)
            for title in ("NODATA_VALUES", "NoData_Values"):
                with self.subTest(title=title):
                    sidecar.write_text(f'<PAMDataset><Metadata><MDI key="{title}">5</MDI>'
                                         '</Metadata></PAMDataset>', encoding="utf-8")
                    with rasterio.open(file_path) as src:
                        self.assertEqual(src.nodatavals, (None,))
                        self.assertEqual((src.read_masks(1) == 0).sum(), 1)
                    with self.assertRaisesRegex(ValueError, "Sidecar file"):
                        self.t.read_file(file_path)
            # The main file's own tag stays valid beside a sidecar with the same content.
            sidecar.unlink()
            with rasterio.open(file_path, "r+") as ds:
                ds.update_tags(NODATA_VALUES="5")
            original = self.t.read_file(file_path)
            self.assertEqual(np.isnan(original).sum(), 1)
            sidecar.write_text('<PAMDataset><Metadata><MDI key="NODATA_VALUES">5</MDI>'
                                 '</Metadata></PAMDataset>', encoding="utf-8")
            np.testing.assert_array_equal(self.t.read_file(file_path), original)

    def test_mask_of_a_name_that_differs_only_in_case(self):
        self.raster("field", self.z)
        self.raster("FIELD", self.z)
        lower, upper = self.path_of / "field.tif", self.path_of / "FIELD.tif"
        if lower.samefile(upper):
            self.skipTest("This file system ignores case.")
        with rasterio.Env(GDAL_TIFF_INTERNAL_MASK="NO"), rasterio.open(lower, "r+") as src:
            src.write_mask(np.ones(self.z.shape, bool))
        self.assertFalse(Path(str(upper) + ".msk").exists())
        with self.assertRaisesRegex(ValueError, "Sidecar file"):
            self.t.read_file(str(upper))

    def test_statistics_with_and_without_external_mask(self):
        with rasterio.Env(GDAL_PAM_ENABLED="YES", GDAL_DISABLE_READDIR_ON_OPEN="FALSE",
                          GDAL_TIFF_INTERNAL_MASK="NO"):
            for separate in (False, True):
                file_path = self.raster(f"stat-{separate}", self.z)
                if separate:
                    m = np.ones(self.z.shape, bool)
                    m[11, 11] = False
                    with rasterio.open(file_path, "r+") as ds:
                        ds.write_mask(m)
                    self.assertTrue(Path(file_path+".msk").is_file())
                original = self.t.read_file(file_path)
                self.assertEqual(np.isnan(original).sum(), int(separate))
                Path(file_path+".aux.xml").write_text(
                    '<PAMDataset><PAMRasterBand band="1"><Metadata><MDI key="STATISTICS_MAXIMUM">101</MDI>'
                    '</Metadata></PAMRasterBand></PAMDataset>', encoding="utf-8")
                np.testing.assert_array_equal(self.t.read_file(file_path), original)

    def test_contradicting_external_mask(self):
        for n, (mark, other_crs, offset) in enumerate(((12, False, 0), (14, False, 0), (2, True, 0),
                                                     (2, False, 1), (2, False, 0))):
            with self.subTest(mark=mark, other_crs=other_crs, offset=offset), rasterio.Env(
                    GDAL_DISABLE_READDIR_ON_OPEN="FALSE"):
                title = f"outer-mask_arr-{n}"
                self.raster(title, self.z)
                path_of = self.path_of/(title+".tif")
                with rasterio.open(path_of) as main:
                    tr, (h, w) = main.transform, main.shape
                with rasterio.open(str(path_of)+".msk", "w", driver="GTiff", count=1, width=w, height=h,
                                   dtype="uint8", transform=tr @ tr.translation(offset, 0),
                                   crs="EPSG:32634" if other_crs else self.crs) as src:
                    info = np.full(src.shape, 255, dtype="uint8")
                    info[11, 11] = 0
                    src.write(info, 1)
                    src.update_tags(INTERNAL_MASK_FLAGS_1=str(mark))
                if mark != 2 or other_crs or offset:
                    with self.assertRaisesRegex(ValueError, "Sidecar file"):
                        self.t.read_file(str(path_of))
                else:
                    self.assertTrue(np.isnan(self.t.read_file(str(path_of))).any())

    def test_listed_but_skipped_external_mask(self):
        for n, (mark, surplus) in enumerate(((None, 0), ("1", 0), ("255", 0), ("2", 3))):
            with self.subTest(mark=mark, surplus=surplus), rasterio.Env(GDAL_DISABLE_READDIR_ON_OPEN="FALSE"):
                title = f"mask_arr-{n}"
                self.raster(title, self.z)
                path_of = self.path_of / (title + ".tif")
                mask_arr = Path(str(path_of)+".msk")
                with rasterio.open(path_of) as main:
                    tr, (h, w) = main.transform, main.shape
                with rasterio.open(mask_arr, "w", driver="GTiff", count=1, width=w+surplus, height=h,
                                   dtype="uint8", transform=tr) as src:
                    info = np.full(src.shape, 255, dtype="uint8")
                    info[11, 11] = 0
                    src.write(info, 1)
                    if mark is not None:
                        src.update_tags(INTERNAL_MASK_FLAGS_1=mark)
                with self.assertRaisesRegex(ValueError, "Sidecar file"):
                    self.t.read_file(str(path_of))

    def test_hidden_or_ambiguous_sidecar(self):
        # Names that differ only in case would share one mask: GDAL ignores case when it looks for it.
        for n, end in enumerate((".msk", ".MSK", ".aux.xml", "faulty", "both")):
            with self.subTest(end=end):
                title = f"sidecar-{n}"
                self.raster(title, self.z)
                path_of = self.path_of / (title + ".tif")
                outer = Path(str(path_of)+".msk")
                if end == ".aux.xml":
                    Path(str(path_of)+end).write_text(
                        '<PAMDataset><Metadata><MDI key="NODATA_VALUES">100</MDI>'
                        '</Metadata></PAMDataset>', encoding="utf-8")
                elif end == "faulty":
                    outer.write_bytes(b"")
                else:
                    mask_arr = np.ones(self.z.shape, bool)
                    mask_arr[11, 11] = False
                    with rasterio.Env(GDAL_TIFF_INTERNAL_MASK="NO"), rasterio.open(path_of, "r+") as src:
                        src.write_mask(mask_arr)
                    if end == "both":
                        # The two masks block two different cells.
                        saved = outer.read_bytes()
                        outer.unlink()
                        mask_arr[11, 11], mask_arr[12, 11] = True, False
                        with rasterio.Env(GDAL_TIFF_INTERNAL_MASK="YES"), rasterio.open(path_of, "r+") as src:
                            src.write_mask(mask_arr)
                        outer.write_bytes(saved)
                    else:
                        outer.rename(str(path_of)+end)
                with rasterio.Env(GDAL_DISABLE_READDIR_ON_OPEN="EMPTY_DIR", GDAL_PAM_ENABLED="NO"):
                    with self.assertRaisesRegex(ValueError, "Sidecar file"):
                        self.t.read_file(str(path_of))
                if end in ("faulty", "both"):
                    with rasterio.Env(GDAL_DISABLE_READDIR_ON_OPEN="FALSE", GDAL_PAM_ENABLED="YES"):
                        with self.assertRaisesRegex(ValueError, "Sidecar file"):
                            self.t.read_file(str(path_of))
                if end == ".aux.xml":
                    Path(str(path_of)+end).write_text(
                        '<PAMDataset><PAMRasterBand band="1"><Metadata><MDI key="STATISTICS_MAXIMUM">100</MDI>'
                        '</Metadata></PAMRasterBand></PAMDataset>', encoding="utf-8")
                    with rasterio.Env(GDAL_DISABLE_READDIR_ON_OPEN="EMPTY_DIR", GDAL_PAM_ENABLED="NO"):
                        self.t.read_file(str(path_of))

    def test_both_nodata_tags_apply_beside_a_mask(self):
        z = self.z.copy()
        z[11, 11], z[12, 11] = 5., 9999.
        mask_arr = np.ones(z.shape, bool)
        mask_arr[13, 11] = False
        for inner, title in (("NO", "NODATA_VALUES"), ("YES", "NoData_Values")):
            with self.subTest(inner=inner), rasterio.Env(GDAL_TIFF_INTERNAL_MASK=inner,
                    GDAL_PAM_ENABLED="YES", GDAL_DISABLE_READDIR_ON_OPEN="FALSE"):
                file_path = self.raster("mask-"+inner, z)
                with rasterio.open(file_path, "r+") as ds:
                    ds.nodata = 9999.
                    ds.write_mask(mask_arr)
                    ds.update_tags(**{title: "5"})
                self.assertEqual(Path(file_path+".msk").is_file(), inner == "NO")
                self.assertEqual(np.isnan(self.t.read_file(file_path)[self.t.is_inside]).sum(), 3)
                Path(file_path+".aux.xml").write_text(
                    '<PAMDataset><PAMRasterBand band="1"><Metadata><MDI key="STATISTICS_MAXIMUM">101</MDI>'
                    '</Metadata></PAMRasterBand></PAMDataset>', encoding="utf-8")
                with self.assertRaisesRegex(ValueError, "missing elevation"):
                    read_in(file_path, self.boundary)
                with self.assertRaisesRegex(ValueError, "Missing"):
                    self.t.soil(file_path)

    def test_multi_band_nodata_tag_is_not_read_per_band(self):
        file_path = self.path_of/"both.tif"
        with rasterio.open(file_path, "w", driver="GTiff", count=2, width=3, height=3,
                           dtype="uint8", transform=self.tr, crs=self.crs) as ds:
            ds.write(np.full((2, 3, 3), 5, dtype=np.uint8))
        with rasterio.open(file_path) as ds:
            np.testing.assert_array_equal(valid_values(ds, strip_zone=2), np.full((3, 3), 5.))
        with rasterio.open(file_path, "r+") as ds:
            ds.update_tags(NODATA_VALUES="5 6")
        with rasterio.open(file_path) as ds, self.assertRaisesRegex(ValueError, "multi-band raster"):
            valid_values(ds, strip_zone=2)

    def test_invalid_nodata_tag(self):
        for mark in ("none", "5 6", "1_2", "inf", "1e-500"):
            with self.subTest(mark=mark):
                with rasterio.open(self.dem, "r+") as ds:
                    ds.update_tags(NODATA_VALUES=mark)
                with self.assertRaisesRegex(ValueError, "Invalid NODATA_VALUES"):
                    self.t.read_file(self.dem)

    def test_valid_mask_does_not_override_missing_data(self):
        z = self.z.copy()
        z[11, 11] = 9999
        with rasterio.Env(GDAL_TIFF_INTERNAL_MASK="YES"):
            with rasterio.open(self.dem, "r+") as ds:
                ds.nodata = 9999
                ds.write(z, 1)
                m = np.ones(z.shape, bool)
                m[0, 0] = False
                ds.write_mask(m)
        with self.assertRaisesRegex(ValueError, "missing elevation"):
            read_in(self.dem, self.boundary)
        with self.assertRaisesRegex(ValueError, "Missing"):
            self.t.soil(self.dem)
        self.assertEqual(np.isnan(self.t.read_file(self.dem)[self.t.is_inside]).sum(), 1)

    def test_external_raster_and_swapped_soil(self):
        from rasterio.shutil import copy

        # The descriptor stays byte-identical even after the actual soil is swapped.
        soil = self.raster("soil", np.ones_like(self.z))
        descriptor = str(self.path_of/"soil.vrt")
        copy(soil, descriptor, driver="VRT")
        original = sha(descriptor)
        self.k["states"]["s"]["k_mm_h"] = descriptor
        for k in (1., 40.):
            self.raster("soil", np.full_like(self.z, k))
            self.assertEqual(original, sha(descriptor))
            with rasterio.open(descriptor) as src:
                self.assertEqual(src.read(1)[2, 2], k)
            with self.assertRaisesRegex(ValueError, "GeoTIFF"):
                run_it(self.k, self.path_of/"computation")
            self.assertFalse((self.path_of/"computation").exists())
        # Conductivity, suction, digging and elevation are affected in the same way.
        with self.assertRaisesRegex(ValueError, "GeoTIFF"):
            self.t.soil(descriptor, "suction_mm")
        with self.assertRaisesRegex(ValueError, "GeoTIFF"):
            self.t.read_file(descriptor)
        with self.assertRaisesRegex(ValueError, "GeoTIFF"):
            read_in(descriptor, self.boundary)
        self.assertEqual(float(self.t.soil(soil)[self.t.is_inside].mean()), 40.)
        # A search can start from a standalone file. After replacing it the old numbers must not be built on.
        self.k["states"]["s"]["k_mm_h"] = soil
        run_it(self.k, self.path_of/"first")
        self.raster("soil", np.ones_like(self.z))
        self.k["plans"].append(dict(self.p, id="added", tree_spacing_m=3))
        with self.assertRaisesRegex(ValueError, "different experiment"):
            run_it(self.k, self.path_of/"added", continuation=self.path_of/"first/outcome.json")
        self.assertFalse((self.path_of/"added").exists())

    def test_diagonal_boundary_loses_no_cell_on_either_side(self):
        dem = self.raster("diagonal", self.z, from_origin(100, 124, 1, 1))
        n_items = []
        for n, peak in enumerate([(104, 104), (114, 114)]):
            g = shapely.Polygon([(104, 114), peak, (114, 104)])
            t = read_in(dem, self.layer_name(f"half{n}", g))
            n_items.append(t.is_inside.sum())
        self.assertEqual(sorted(n_items), [45, 55])

    def test_angle_and_corner(self):
        v = LineString([(500005, 5500019), (500011, 5500013)])
        self.assertEqual(len(section_cuts(v, self.tr)), 7)
        l = chain(self.t, self.t.z, v)
        self.assertAlmostEqual(l[:, 1].sum(), v.length)
        np.testing.assert_allclose(l[:, 1], np.sqrt(2))
        np.testing.assert_allclose(np.diff(l[:, 2]), -.03)
        reverse = chain(self.t, self.t.z, LineString(list(v.coords)[::-1]))
        np.testing.assert_allclose(reverse, l[::-1])

    def test_vertices_on_grid_edges(self):
        straight = LineString([(500006.25, 5500010.5), (500014.75, 5500010.5)])
        vertices = LineString([straight.coords[0], *[(500000+x, 5500010.5) for x in range(7, 15)],
                              straight.coords[-1]])
        a = chain(self.t, self.t.z, straight)
        self.assertEqual(len(a), 9)
        np.testing.assert_allclose(chain(self.t, self.t.z, vertices), a)

    def test_corner_is_not_an_inflow_point(self):
        t = self.t
        i, j = np.nonzero(t.is_inside)
        t.is_inside[i[0], j[0]] = False
        x, y = t.transform_fn @ (j[0]+1.5, i[0]+1.5)
        with self.assertRaisesRegex(ValueError, "too far"):
            t.influx([[float(x), float(y), 12]], .5)
        v, d = t.influx([[float(x), float(y), 12]], 1.)
        self.assertEqual((v.sum(), d), (12, 1.))

    def test_grid_fitting(self):
        for n, edge in ((1, [0, 0]), (2, [0, 1])):
            t = read_in(self.dem, self.boundary, n, edge)
            self.assertEqual(t.is_inside.sum()*t.cell**2, 320)
            k, d = t.influx([[500004.5, 5500010.5, 10], [500004.5, 5500010.5, 15]], 2)
            self.assertEqual(k.sum(), 25)
            self.assertLessEqual(d, 2)
            with self.assertRaises(ValueError):
                t.influx([[510000, 5500000, 15]], 2)
        for edge in ([1, 0], [0, 1], [1, 1]):
            t = read_in(self.dem, self.boundary, 2, edge)
            self.assertEqual(t.is_inside.sum()*t.cell**2, 320)
            self.assertTrue(t.is_inside[t.index(500004., 5500019.9)])
        faulty = self.z.copy()
        faulty[10, 12] = np.nan
        with self.assertRaises(ValueError):
            read_in(self.raster("hole", faulty), self.boundary)
        with self.assertRaises(ValueError):
            read_in(self.raster("deg", self.z, crs="EPSG:4326"), self.boundary)
        with self.assertRaises(ValueError):
            self.t.soil(self.raster("shifted", self.z, self.tr @ self.tr.translation(1, 0)))
        soil = np.ones_like(self.z)*3
        soil[11, 10] = -1
        with self.assertRaises(ValueError):
            read_in(self.dem, self.boundary, 2).soil(self.raster("negative", soil))

    def test_continuous_row_with_two_subsoiled_sections(self):
        path_of = self.path_of/"segments.gpkg"
        def line(x, y, north=5500012.5):
            return LineString([(500000+x, north), (500000+y, north)])
        row_line = gpd.GeoDataFrame({"id": ["s"], "rip_length_m": [10.]},
                               geometry=[line(6, 22)], crs=self.crs)
        rip = gpd.GeoDataFrame({"id": ["left_side", "right_side"], "row_id": ["s", "s"], "length_m": [5., 5.]},
                                geometry=[line(6, 11), line(17, 22)], crs=self.crs)
        pyogrio.write_dataframe(row_line, path_of, layer="rows")
        pyogrio.write_dataframe(rip, path_of, layer="rips")
        plan = dict(self.p, rows=str(path_of)+"|rows")
        _, strip_zone, tree_index, meta = pattern(self.t, plan, shapely.Polygon(), width_value=.4)
        self.assertEqual((len(strip_zone), len(tree_index[0]), meta["tree_count"]), (2, 5, 5))
        self.assertAlmostEqual(meta["subsoiling_m"], 10.)
        self.assertEqual(meta["length_m"]["rows"], 16.)
        self.assertEqual(meta["nominal_subsoiling_m"], 10.)
        self.assertEqual(meta["nominal_piece_count"], 2)
        self.assertEqual(meta["nominal_shortest_piece_m"], 5.)
        self.assertEqual(meta["nominal_median_piece_m"], 5.)

        # The mask leaves 2, 1 and 5 m of rips. A 12 m pass shares the same 10 m budget.
        skip = self.layer_name("skip", box(500008, 5500012, 500010, 5500013))
        passes = self.layer_name("passes", line(8, 20, 5500016.5))
        limited = dict(plan, skip=skip, passes=passes, subsoiling="everything", rip_budget_m=10.)
        inputs(dict(self.k, plans=[self.k["plans"][0], limited]))
        _, strips, trees, limited_meta = pattern(self.t, limited, shapely.Polygon(), strip_spacing=0.)
        expected = [line(6.5, 7.5), line(10.25, 10.75), line(18.25, 20.75), line(11, 17, 5500016.5)]
        for strip, middle in zip(strips, expected, strict=True):
            np.testing.assert_allclose(strip, chain(self.t, self.t.z, middle))
        self.assertEqual(limited_meta["length_m"], {"rows": 16., "passes": 12.})
        self.assertAlmostEqual(limited_meta["subsoiling_m"], 10.)
        self.assertEqual(limited_meta["nominal_subsoiling_m"], 10.)
        self.assertEqual(limited_meta["nominal_piece_count"], 4)
        self.assertEqual(limited_meta["nominal_shortest_piece_m"], .5)
        self.assertEqual(limited_meta["nominal_median_piece_m"], 1.75)
        np.testing.assert_array_equal(trees, tree_index)

        # The one pass is long enough. A larger budget needs the longer of the two row sections as well.
        compact = dict(limited, fewest_rip_pieces=True)
        inputs(dict(self.k, plans=[self.k["plans"][0], compact]))
        _, one, fixed, info = pattern(self.t, compact, shapely.Polygon(), strip_spacing=0.)
        self.assertEqual(info["eligible_piece_count"], 4)
        self.assertEqual(info["nominal_piece_count"], 1)
        self.assertTrue(info["fewest_rip_pieces"])
        np.testing.assert_allclose(one[0], chain(self.t, self.t.z, line(9, 19, 5500016.5)))
        np.testing.assert_array_equal(fixed, tree_index)
        _, two, _, info = pattern(self.t, dict(compact, rip_budget_m=17.), shapely.Polygon(), strip_spacing=0.)
        self.assertEqual(info["nominal_piece_count"], 2)
        np.testing.assert_allclose(two[0], chain(self.t, self.t.z, line(17, 22)))
        np.testing.assert_allclose(two[1], chain(self.t, self.t.z, line(8, 20, 5500016.5)))

        pyogrio.write_dataframe(row_line.drop(columns=["rip_length_m"]), path_of, layer="rows")
        with self.assertRaisesRegex(ValueError, "rip_length_m"):
            pattern(self.t, plan, shapely.Polygon(), width_value=.4)
        pyogrio.write_dataframe(row_line, path_of, layer="rows")
        for bad in (line(10, 15), line(17, 21)):
            rip.loc[1, "geometry"] = bad
            pyogrio.write_dataframe(rip, path_of, layer="rips")
            with self.assertRaises(ValueError):
                pattern(self.t, plan, shapely.Polygon(), width_value=.4)

    def test_several_widths_and_threads(self):
        import os
        from unittest.mock import patch
        k = deepcopy(self.k)
        k["states"]["t"] = dict(k["states"]["s"], width_m=.8)
        k["plans"].append(dict(self.p, id="added", tree_spacing_m=3))
        results = []
        import engine
        import threading
        # The very first load must happen before the worker threads start.
        # An earlier test may have filled the cache, so the entry is measured.
        original = engine._engine
        for n_items in (1, 2):
            first = []
            def load():
                if not first:
                    first.append(threading.current_thread())
                return original()
            with patch.dict(os.environ, DEV_BUDGET_WORKERS=str(n_items)), patch.object(engine, "_engine", load):
                results.append(run_it(k, self.path_of/f"thread-{n_items}", maps=True))
            self.assertEqual(first, [threading.main_thread()])
        self.assertEqual(*results)
        self.assertEqual([r["id"] for r in results[0]["plans"]], ["base", "treated", "added"])
        m = results[0]["plans"][-1]
        self.assertEqual(list(m["cases"]), ["s.a", "t.a"])
        self.assertEqual(m["rim_reallocation_m2"], max(e["rim_reallocation_m2"] for e in m["cases"].values()))

    def test_diagnostics(self):
        # The hand-made report tries the file bindings; it is not a machine verdict.
        import hashlib
        f = self.path_of/"metrics.json"
        dir_codes(f, dict(geometry_ok=True, row_count=1, passes=None, sha256={"config": "test", "work-dem.tif": sha(self.dem)},
                   version=2, point_pattern=False, continuous_curve={"rows": {"faulty_line_count": 0}},
                   file_sha256={"pattern.gpkg": sha(self.row_line.split("|")[0])}, tree_spacing_m=4, tree_count=5,
                   min_turning_radius_m=12, machine_width_m=6, exclude_sha256=None,
                   min_side_offset_m=3., tight_side_offset_rows=[],
                   boundary_sha256=hashlib.sha256(shapely.normalize(self.t.boundary).wkb).hexdigest()))
        treated = dict(self.p, metrics=str(f), subsoiling="none")
        # A drawing tool without passes hands over an explicit null.
        _, strips, _, m = pattern(self.t, dict(treated, subsoiling="tree_row"), shapely.Polygon(), width_value=.4)
        self.assertTrue(m["geometry_ok"] and len(strips))
        with self.assertRaisesRegex(ValueError, "report of the given passes is missing"):
            pattern(self.t, dict(treated, passes=self.row_line), shapely.Polygon())
        for part_no in ({"passes": {"n_items": 1}}, {"passes": []},
                     {"continuous_curve": {"passes": {}}}, {"file_sha256": {"passes.gpkg": "test"}}):
            path_of = self.path_of/"contradiction.json"
            dir_codes(path_of, dict(read_file(f), **part_no))
            with self.assertRaisesRegex(ValueError, "passes"):
                pattern(self.t, dict(treated, metrics=str(path_of)), shapely.Polygon())
        for part_no in ({"row_count": 2}, {"continuous_curve": None}, {"continuous_curve": {"rows": None}},
                     {"row_count": True}, {"min_side_offset_m": None}):
            dir_codes(path_of, dict(read_file(f), **part_no))
            with self.assertRaises(ValueError):
                pattern(self.t, dict(treated, metrics=str(path_of)), shapely.Polygon())
        incomplete = read_file(f)
        del incomplete["passes"]
        dir_codes(path_of, incomplete)
        with self.assertRaisesRegex(ValueError, "passes"):
            pattern(self.t, dict(treated, metrics=str(path_of)), shapely.Polygon())
        k = dict(self.k, plans=[self.k["plans"][0], treated])
        run_it(k, self.path_of/"trial")
        search_file = self.path_of/"trial/outcome.json"
        e = run_it(k, self.path_of/"verification", verification=search_file, diagnostics="treated")
        self.assertEqual(e["mode"], "diagnostics")
        self.assertIsNone(e["confirmed"])
        self.assertIsNone(e["chosen"])
        self.assertEqual(list(e["plans"][1]["cases"]), ["s.b"])
        with self.assertRaises(ValueError):
            run_it(k, self.path_of/"again", continuation=search_file)

    def test_earthwork(self):
        d = np.zeros_like(self.z)
        d[10, 10], d[11, 11] = -.1, .08
        p = dict(self.p, delta_m=self.raster("change_delta", d))
        z, _, _, m = pattern(self.t, p, box(0, 0, 1, 1))
        self.assertEqual((m["out_m3"], m["incoming_m3"]), (.1, .08))
        self.assertEqual(m["work_side_offset_m"], {"rows": 0.})
        self.assertAlmostEqual(float((z-self.t.z).sum()), -.02)
        with self.assertRaises(ValueError):
            pattern(self.t, p, box(500010, 5500013, 500011, 5500014))
        coarse = read_in(self.dem, self.boundary, 2)
        with self.assertRaisesRegex(ValueError, "cancel each other"):
            pattern(coarse, p, box(0, 0, 1, 1))
        one = d.copy()
        one[11, 11] = 0.
        p2 = dict(p, delta_m=self.raster("only-output", one))
        _, _, _, balance = pattern(coarse, p2, box(0, 0, 1, 1))
        self.assertEqual((balance["out_m3"], balance["incoming_m3"]), (.1, 0.))
        # A fine cell can lie fully inside the boundary while the center of the
        # coarse water cell that holds it is already outside.
        part_no = self.layer_name("part_no", box(500004, 5500004, 500011, 5500020))
        t = read_in(self.dem, part_no, 2)
        with self.assertRaisesRegex(ValueError, "left out of the water grid"):
            pattern(t, dict(delta_m=p2["delta_m"], subsoiling="none"), box(0, 0, 1, 1))
        d[1, 1] = .01
        with self.assertRaises(ValueError):
            pattern(self.t, dict(p, delta_m=self.raster("outside", d)), box(0, 0, 1, 1))

    def test_line_with_skipped_part(self):
        skip = self.layer_name("skip", box(500011, 5500012, 500013, 5500014))
        _, strips, trees, m = pattern(self.t, dict(self.p, skip=skip), box(0, 0, 1, 1))
        self.assertEqual(len(strips), 2)
        self.assertEqual(m["subsoiling_m"], 14.)
        self.assertEqual(len(trees[0]), 5)
        full = dict(self.p, skip=skip, rip_budget_m=14.)
        _, same, _, _ = pattern(self.t, full, shapely.Polygon())
        for a, b in zip(strips, same, strict=True):
            np.testing.assert_array_equal(a, b)
        with self.assertRaises(ValueError):
            pattern(self.t, dict(full, rip_budget_m=14.01), shapely.Polygon())
        covered = self.layer_name("covered", box(500005, 5500012, 500023, 5500014))
        for plan in (dict(self.p, skip=covered), dict(self.p, subsoiling="none")):
            _, strips, _, empty = pattern(self.t, plan, shapely.Polygon())
            self.assertEqual(strips, [])
            self.assertEqual(empty["nominal_subsoiling_m"], 0.)
            self.assertEqual(empty["nominal_piece_count"], 0)
            self.assertIsNone(empty["nominal_shortest_piece_m"])
            self.assertIsNone(empty["nominal_median_piece_m"])
        with self.assertRaises(ValueError):
            pattern(self.t, dict(full, skip=covered), shapely.Polygon())
        with self.assertRaises(ValueError):
            pattern(self.t, dict(self.p, subsoiling="everything", passes=self.row_line), box(0, 0, 1, 1))
        with self.assertRaises(ValueError):
            inputs(dict(self.k, plans=[self.p, self.p]))
        with self.assertRaises(ValueError):
            inputs(dict(self.k, terrain=dict(self.k["terrain"], win=2)))

    def test_rip_budget_checks_the_width_of_the_part_actually_ripped(self):
        # The 0.4 m strip touches this exclusion only in the first two metres.
        edge = box(500006, 5500012.65, 500008, 5500013)
        with self.assertRaisesRegex(ValueError, "edge of the subsoiling"):
            pattern(self.t, self.p, edge, width_value=.4)
        limited = dict(self.p, rip_budget_m=8.)
        _, _, _, m = pattern(self.t, limited, edge, width_value=.4)
        self.assertAlmostEqual(m["subsoiling_m"], 8.)
        with self.assertRaisesRegex(ValueError, "fitted strip"):
            pattern(self.t, limited, box(500012, 5500012.65, 500014, 5500013), width_value=.4)
        with self.assertRaisesRegex(ValueError, "crossing an exclusion"):
            pattern(self.t, limited, box(500006, 5500012, 500008, 5500013), width_value=.4)
        diagonal = self.layer_name("diagonal", LineString([(500004, 5500008), (500020, 5500016)]))
        passes = dict(id="pass", subsoiling="row_spacing", passes=diagonal)
        with self.assertRaisesRegex(ValueError, "edge of the subsoiling"):
            pattern(self.t, passes, shapely.Polygon(), width_value=.4)
        _, _, _, m = pattern(self.t, dict(passes, rip_budget_m=8.), shapely.Polygon(), width_value=.4)
        self.assertAlmostEqual(m["subsoiling_m"], 8.)

    def test_rip_budget_keeps_nominal_piece_lengths_before_strip_fitting(self):
        # A 1 mm bend near the start is straightened to fit the 40 cm strip.
        line = LineString([(500006, 5500012.5), (500006.005, 5500012.501), (500022, 5500012.5)])
        plan = dict(self.p, rows=self.layer_name("bend", line), rip_budget_m=line.length)
        _, _, _, m = pattern(self.t, plan, shapely.Polygon(), width_value=.4)
        self.assertEqual(m["straightening_count"], 1)
        self.assertAlmostEqual(m["subsoiling_m"], 16.)
        self.assertEqual(m["nominal_piece_count"], 1)
        self.assertEqual(m["nominal_subsoiling_m"], line.length)
        self.assertEqual(m["nominal_shortest_piece_m"], line.length)
        self.assertEqual(m["nominal_median_piece_m"], line.length)

    def test_fewest_rip_pieces_requires_an_explicit_budget_and_boolean(self):
        base = self.k["plans"][0]
        for options in (dict(fewest_rip_pieces=True), dict(fewest_rip_pieces=False),
                        *(dict(rip_budget_m=1., fewest_rip_pieces=x) for x in ("true", None, 1, []))):
            with self.subTest(options=options), self.assertRaisesRegex(ValueError, "fewest_rip_pieces"):
                inputs(dict(self.k, plans=[base, dict(self.p, **options)]))

    def test_fewest_rip_pieces_uses_the_longest_after_skips_and_keeps_input_order(self):
        from plan import centre_pieces

        def piece(name, length):
            return name, LineString([(0., 0.), (length, 0.)])

        parts = [piece("first", 4.), piece("second", 4.), piece("long", 8.)]
        for budget, names, lengths in ((8., ["long"], [8.]), (9., ["first", "long"], [3., 6.]),
                                       (12., ["first", "long"], [4., 8.]),
                                       (16., ["first", "second", "long"], [4., 4., 8.])):
            with self.subTest(budget=budget):
                kept = centre_pieces(parts, budget, "test", fewest=True)
                self.assertEqual([row for row, _ in kept], names)
                np.testing.assert_allclose([g.length for _, g in kept], lengths)
        with self.assertRaisesRegex(ValueError, "only"):
            centre_pieces(parts, 16.1, "test", fewest=True)

    def test_rip_budget_requires_a_positive_length_and_treatment(self):
        base = self.k["plans"][0]
        inputs(dict(self.k, plans=[base, dict(self.p, rip_budget_m=.001)]))
        with self.assertRaisesRegex(ValueError, "rip_budget_m.*baseline"):
            inputs(dict(self.k, plans=[dict(self.p, rip_budget_m=5.), base]))
        with self.assertRaisesRegex(ValueError, "rip_budget_m.*metrics"):
            inputs(dict(self.k, plans=[base, dict(self.p, rip_budget_m=5., metrics="full-drawing.json")]))
        for value in (None, True, "4", 0, -1, .0009, np.inf, np.nan):
            with self.subTest(value=value), self.assertRaises(ValueError):
                inputs(dict(self.k, plans=[base, dict(self.p, rip_budget_m=value)]))
        with self.assertRaises(ValueError):
            inputs(dict(self.k, plans=[base, dict(base, id="skipped", rip_budget_m=1.)]))

    def test_numbers_checked_before_handover(self):
        a = next(iter(self.k["states"].values()))
        for key_of, value in (("k_mm_h", -1), ("suction_mm", True), ("dt_s", 0), ("multiplier", -1),
                             ("manning", 0), ("side_m_s", 0), ("after_rain_s", -1), ("conducts", 1),
                             ("strip_n", 0), ("max_infiltration_mm", -1), ("width_m", 0)):
            with self.subTest(key_of=key_of), self.assertRaisesRegex(ValueError, key_of):
                inputs(dict(self.k, states={"s": dict(a, **{key_of: value})}))
        inputs(dict(self.k, states={"s": dict(a, k_mm_h=0, suction_mm=0, after_rain_s=0, microrelief_mm=0,
                cross_section_m2=0, multiplier=0, max_infiltration_mm=0, conducts=False)}))

    def test_water_balance_area_and_uniformity(self):
        k = self.k
        k["rains"]["c"] = dict(role="search", starts="2021-01-01T12:00:00Z", rain=[[60, 4]])
        k["states"]["zero"] = dict(k["states"]["s"], k_mm_h=0., cross_section_m2=0., conducts=False)
        place = self.path_of/"water"
        e = run_it(k, place)
        self.assertEqual(e["area_m2"], 320.)
        base = e["plans"][0]["cases"]
        self.assertAlmostEqual(base["s.c"]["rain_m3"], 1.28)
        self.assertGreater(base["s.c"]["mean_mm"], 0.)
        self.assertEqual(base["zero.c"]["mean_mm"], 0.)
        self.assertIsNone(base["zero.c"]["cv"])
        del e["id_value"]

        def check(title, sheet, faulty=True):
            sheet["chosen"], sheet["log"] = sequence(sheet["plans"], k["limits"])
            dir_codes(place/"outcome.json", dict(sheet, id_value=ids_taken(sheet)))
            with self.subTest(case_item=title):
                if faulty:
                    with self.assertRaisesRegex(ValueError, "water balance"):
                        reread(place)
                else:
                    self.assertEqual(reread(place)["chosen"], e["chosen"])

        check("control", deepcopy(e), False)
        exchange = deepcopy(e)
        exchange["area_m2"] /= 2
        for p in exchange["plans"]:
            for m in p["cases"].values():
                for n in ("mean_mm", "retained_mm", "lower_tenth_mm", "lower_quarter_mm"):
                    m[n] *= 2
        check("halved area, doubled depths", exchange)
        exchange = deepcopy(e)
        exchange["cell_m"] *= 2
        check("other cell size", exchange)
        exchange = deepcopy(e)
        exchange["area_m2"] /= 2
        for p in exchange["plans"]:
            for m in p["cases"].values():
                for n, v in m.items():
                    if n.endswith("_m3"):
                        m[n] = [x/2 for x in v] if isinstance(v, list) else v/2
        check("halved area and volumes", exchange)
        avg = base["s.c"]["mean_mm"]
        for title, error in (("tenth", dict(lower_tenth_mm=20.)), ("quarter", dict(lower_quarter_mm=20.)),
                          ("layers", dict(lower_tenth_mm=0., lower_quarter_mm=avg, du=1., cv=.4, cell_cv=.5)),
                          ("layers with a different mean", dict(lower_tenth_mm=0., lower_quarter_mm=.9*avg,
                                                         du=.9, cv=.4, cell_cv=.5)),
                          ("scatter of a uniform field", dict(lower_tenth_mm=avg, lower_quarter_mm=avg,
                                                      du=1., cv=.4, cell_cv=.5)),
                          ("ratio", dict(du=.4)), ("negative scatter", dict(cv=-.1)),
                          ("scatter too small", dict(lower_tenth_mm=0., lower_quarter_mm=0., du=0., cv=0.)),
                          ("scatter of three layers", dict(lower_tenth_mm=0., lower_quarter_mm=.4*avg,
                                                       du=.4, cv=.36, cell_cv=.5)),
                          ("cell scatter", dict(cell_cv=0., cv=.5)), ("upper bound", dict(cv=20., cell_cv=20.)),
                          ("zero scatter", dict(cv=0.)), ("zero ratio", dict(du=1.)),
                          ("rounding", dict(lower_tenth_mm=base["s.c"]["lower_quarter_mm"]+1e-13))):
            sheet = deepcopy(e)
            case_item = "zero.c" if title.startswith("zero") else "s.c"
            sheet["plans"][0]["cases"][case_item].update(error)
            check(title, sheet, title != "rounding")

    def test_area_of_shifted_water_grid(self):
        k = self.k
        k["plans"] = k["plans"][:1]
        boundary = self.layer_name("shifted", box(500004.4, 5500004.3, 500023.4, 5500019.7))
        k["terrain"].update(boundary=boundary, merging=2, offset=[1, 1])
        place = self.path_of/"shifted"
        e = run_it(k, place)
        self.assertAlmostEqual(e["polygon_m2"], 292.6)
        self.assertEqual(e["area_m2"], 9*7*4)
        self.assertEqual(reread(place)["area_m2"], 252.)

    def test_run_on_swapped_rim_cells(self):
        from unittest.mock import patch

        # The top left corner of the 1 m clip is (500003, 5500021); numbering starts at zero.
        k = self.k
        k["terrain"]["outer"] = [[500004.5, 5500010.5, 120.], [500023.5, 5500014.5, 200.]]
        k["states"]["s"]["outer_fraction"] = .5
        original = type(self.t).influx

        def faulty(*args):
            a, d = original(*args)
            self.assertEqual((a[10, 1], a[6, 20]), (120., 200.))
            if mode == "exchange":
                a[10, 1], a[6, 20] = a[6, 20], a[10, 1]
            elif mode == "relocate":
                a[11, 1], a[10, 1] = a[10, 1], 0.
            elif mode == "duplicate":
                a[11, 1] = a[10, 1]
            else:
                d = .01
            if mode != "duplicate":
                self.assertAlmostEqual(a.sum()*.5*3/1000, .48)
            return a, d

        for mode in ("exchange", "relocate", "duplicate", "distance"):
            target = self.path_of/mode
            with self.subTest(mode=mode), patch.object(type(self.t), "influx", faulty):
                with self.assertRaisesRegex(ValueError, "run-on"):
                    run_it(k, target)
                self.assertFalse(target.exists())

    def test_run_on_first_step(self):
        from engine import run_simulation
        from simulate import cases

        # 36 mm/h, a single second, impervious surface. The 2 mm store does not fill anywhere.
        t, k = self.t, self.k
        outer, _ = t.influx([[500004.5, 5500010.5, 120.], [500023.5, 5500014.5, 200.]], 0.)
        k["rains"]["a"]["rain"] = [[1., .01]]
        k["states"]["s"].update(k_mm_h=0., suction_mm=0., after_rain_s=0., dt_s=1.)
        k["states"]["half"] = dict(k["states"]["s"], outer_fraction=.5)
        f = cases(t, k, "search", outer)
        base, half = [run_simulation(t.z, t.is_inside, t.cell, **f[n]) for n in ("s.a", "half.a")]
        self.assertEqual((base["step_count"], half["step_count"]), (1, 1))
        expected = np.zeros(t.is_inside.shape)
        expected[10, 1], expected[6, 20] = .6, 1.
        np.testing.assert_allclose(half["surface_mm"]-base["surface_mm"], expected, atol=1e-12, rtol=0.)

    def test_run_on_corner_and_distance(self):
        from simulate import entry_manifest

        # Cell (2, 2) lacks a neighbor only at its corner.
        self.t.is_inside[1, 1] = False
        a = dict(outer=[[500005.5, 5500018.5, 42]], fitting_m=1.)
        self.assertEqual(entry_manifest(self.t, a),
                         ([dict(row_line=1, column=2, area_m2=42, dist_m=1.)], 1.))
        a["fitting_m"] = float(np.nextafter(1., 0.))
        with self.assertRaisesRegex(ValueError, "too far"):
            entry_manifest(self.t, a)
        t = read_in(self.dem, self.boundary, 2, [1, 1])
        a = dict(outer=[[500004.5, 5500010.5, 15]], fitting_m=1.)
        self.assertEqual(entry_manifest(t, a),
                         ([dict(row_line=6, column=1, area_m2=15, dist_m=.5**.5)], .5**.5))

    def test_run_on_reported_distance(self):
        from simulate import checked_influx

        # Early rounding of the square would put 0.14999999990000001 m into the list.
        a = dict(outer=[[500004.3500000001, 5500010.5, 42.]], fitting_m=.1499999999)
        _, separation, items_list = checked_influx(self.t, a)
        self.assertEqual(separation, a["fitting_m"])
        self.assertEqual(items_list[0]["dist_m"], separation)
        a["fitting_m"] = float(np.nextafter(separation, 0.))
        with self.assertRaisesRegex(ValueError, "too far"):
            checked_influx(self.t, a)

    def test_run_on_decimal_midpoints(self):
        from decimal import Decimal
        from simulate import checked_influx

        for crs, x, y in (("EPSG:32634", 744000, 303580), ("EPSG:32633", 500000, 5500024)):
            self.crs = crs
            for h in (.1, .2, .25, .3, .4, .5):
                with self.subTest(crs=crs, h=h):
                    title = crs[-5:]+str(h).replace(".", "")
                    dem = self.raster("dem"+title, np.ones((64, 64)), from_origin(x, y, h, h), crs)
                    g = box(x+10*h, y-54*h, x+54*h, y-10*h).difference(box(x+27*h, y-37*h, x+37*h, y-27*h))
                    t = read_in(dem, self.layer_name("plot"+title, g))
                    dx, edge = Decimal(str(h)), Decimal("10.5")
                    i, j = int(t.win.row_off), int(t.win.col_off)
                    # Row and column 10 of the full raster. Grid edge 12 comes after cell 11.
                    points = [[float(x+dx*u), float(y-dx*edge), 40.] for u in range(12, 53)]
                    points += [[float(x+dx*edge), float(y-dx*u), 40.] for u in range(12, 53)]
                    expected = [(10-i, u-1-j) for u in range(12, 53)]+[(u-1-i, 10-j) for u in range(12, 53)]
                    _, d, items_list = checked_influx(t, dict(outer=points, fitting_m=h/2))
                    self.assertEqual(d, h/2)
                    self.assertEqual([(p["row_line"], p["column"], p["dist_m"]) for p in items_list],
                                     [(s, o, h/2) for s, o in expected])
                    with self.assertRaisesRegex(ValueError, "too far"):
                        checked_influx(t, dict(outer=points[:1], fitting_m=float(np.nextafter(h/2, 0))))
                    px, py, m2 = points[0]
                    sides = [[float(np.nextafter(px, target)), py, m2] for target in (-np.inf, np.inf)]
                    _, _, both = checked_influx(t, dict(outer=sides, fitting_m=h/2))
                    self.assertEqual([p["column"] for p in both], [11-j, 12-j])

    def test_run_on_midpoint_on_shifted_merged_grid(self):
        from simulate import checked_influx

        # The two centers are 14 and 16 original cells from the left edge of the full DEM.
        tr = from_origin(500000.1, 5500024.2, .3, .3)
        dem = self.raster("shifted-dem", np.ones((64, 64)), tr)
        g = box(500003.4, 5500008.3, 500016., 5500020.9)
        t = read_in(dem, self.layer_name("shifted-plot", g), 2, [1, 1])
        a = dict(outer=[[500004.6, 5500020.6, 12.]], fitting_m=.3)
        _, d, items_list = checked_influx(t, a)
        self.assertEqual(d, .3)
        self.assertEqual((items_list[0]["row_line"], items_list[0]["column"]),
                         ((11-t.win.row_off)//2, (13-t.win.col_off)//2))

    def test_run_on_midpoint_in_old_entry_list(self):
        from simulate import checked_influx
        self.crs = "EPSG:32634"
        dem = self.raster("old", np.ones((64, 64)), from_origin(744000., 303580., .1, .1))
        t = read_in(dem, self.layer_name("old", box(744001., 303574.6, 744005.4, 303579.)))
        a = dict(outer=[[744001.3, 303578.95, .1]], fitting_m=.1)
        for program, column in (({}, 4), ({"entry_manifest": 1}, 4), ({"entry_manifest": 2}, 3)):
            _, _, items_list = checked_influx(t, a, {"program": program})
            self.assertEqual(items_list[0]["column"], column)

    def test_run_on_entry_list(self):
        k = self.k
        # Two points reach the same cell; for two others the row, or the column, decides.
        k["terrain"].update(outer=[[500004.5, 5500010.5, 100], [500004., 5500010.5, 20],
                                 [500023.5, 5500014., 120], [500010., 5500019.5, 50],
                                 [500018.5, 5500004.5, 30]], fitting_m=.5)
        k["states"]["s"]["outer_fraction"] = .5
        target = self.path_of/"entry"
        sheet = run_it(k, target)
        expected = [(10, 1, 100, 0.), (10, 1, 20, .5), (6, 20, 120, .5), (1, 6, 50, .5), (16, 15, 30, 0.)]
        from simulate import rain_depths, saved_balance
        self.assertEqual(sheet["program"]["entry_manifest"], 2)
        for v in (True, None, 0, 3):
            faulty = deepcopy(sheet)
            faulty["program"]["entry_manifest"] = v
            with self.subTest(version=v), self.assertRaisesRegex(ValueError, "run-on"):
                saved_balance(faulty, k, self.t, rain_depths(k, "search"))
        self.assertEqual(sheet["outer_entries"],
                         [dict(row_line=i, column=j, area_m2=m, dist_m=d) for i, j, m, d in expected])
        self.assertAlmostEqual(sheet["plans"][0]["cases"]["s.a"]["influx_m3"], .48)
        self.recheck(target, deepcopy(sheet), None)
        for title in ("row_line", "column", "area_m2", "dist_m", "fitting_m", "missing", "dupla"):
            new = deepcopy(sheet)
            if title == "missing":
                del new["outer_entries"]
            elif title == "dupla":
                new["outer_entries"].append(new["outer_entries"][0])
            elif title == "fitting_m":
                new[title] = 0.
            else:
                new["outer_entries"][0][title] += 1
            with self.subTest(title=title):
                self.recheck(target, new, "run-on")

    def test_run_on_location(self):
        from unittest.mock import patch
        from simulate import cases

        k = self.k
        k["terrain"]["outer"] = [[500004.5, 5500010.5, 320.]]
        k["states"]["s"]["outer_fraction"] = .5

        def altered(*args):
            tasks = cases(*args)
            x = tasks["s.a"]["outer_m2"]
            i, j = np.argwhere(x > 0)[0]
            if mode == "left_out":
                x[i, j] = 0.
            else:
                # The sum and the water balance stay the same. The location changes.
                x[i, j], x[i+1, j] = 0., x[i, j]
            return tasks

        for mode in ("left_out", "relocated"):
            target = self.path_of/mode
            with self.subTest(mode=mode), patch("simulate.cases", altered):
                with self.assertRaisesRegex(ValueError, "run-on"):
                    run_it(k, target)
                self.assertFalse((target/"outcome.json").exists())

    def test_run_on_at_start(self):
        from unittest.mock import patch
        from simulate import cases

        def surplus(*args):
            tasks = cases(*args)
            tasks["s.a"]["outer_m2"][tuple(np.argwhere(self.t.is_inside)[0])] = 320.
            return tasks

        target = self.path_of/"surplus"
        with patch("simulate.cases", surplus), self.assertRaisesRegex(ValueError, "run-on"):
            run_it(self.k, target)
        self.assertFalse((target/"outcome.json").exists())

    def test_run_on_balance(self):
        from unittest.mock import patch
        from metrics import metric_kind

        def surplus(*args):
            x = metric_kind(*args)
            x["influx_m3"] += .96
            x["outflow_m3"] += .96
            x["retained_ratio"] = (x["surface_m3"] + x["strip_m3"]) / (x["rain_m3"] + x["influx_m3"])
            return x

        target = self.path_of/"surplus"
        with patch("simulate.metric_kind", surplus), self.assertRaisesRegex(ValueError, "run-on"):
            run_it(self.k, target)
        self.assertFalse((target/"outcome.json").exists())

    def recheck(self, target, sheet, error):
        del sheet["id_value"]
        sheet["chosen"], sheet["log"] = sequence(sheet["plans"], self.k["limits"])
        dir_codes(target/"outcome.json", dict(sheet, id_value=ids_taken(sheet)))
        if error:
            with self.assertRaisesRegex(ValueError, error):
                reread(target)
        else:
            self.assertEqual(reread(target), sheet)

    def test_run_on_reread(self):
        k = self.k
        # Two outer areas at one entry point, two different fractions.
        k["terrain"]["outer"] = [[500004.5, 5500010.5, a] for a in (120., 200.)]
        k["states"]["half"] = dict(k["states"]["s"], outer_fraction=.5)
        target = self.path_of/"outer"
        sheet = run_it(k, target)
        self.assertAlmostEqual(sheet["plans"][0]["cases"]["half.a"]["influx_m3"], .48)
        self.recheck(target, deepcopy(sheet), None)
        for case_item in ("s.a", "half.a"):
            new = deepcopy(sheet)
            for p in new["plans"]:
                x = p["cases"][case_item]
                x["influx_m3"] += .96
                x["outflow_m3"] += .96
                x["retained_ratio"] = (x["surface_m3"] + x["strip_m3"]) / (x["rain_m3"] + x["influx_m3"])
            with self.subTest(case_item=case_item):
                self.recheck(target, new, "run-on")

    def test_measuring_window_extremes(self):
        from metrics import windows

        for side, piece in ((1., 320), (100., 1)):
            with self.subTest(side=side):
                self.k["terrain"]["window_m"] = side
                target = self.path_of/str(piece)
                sheet = run_it(self.k, target)
                self.assertEqual(len(windows(self.t, side)[1]), piece)
                self.recheck(target, deepcopy(sheet), None)
                x = sheet["plans"][1]["cases"]["s.a"]
                self.assertGreater(x["cell_cv"], .02)
                self.assertAlmostEqual(x["cv"], x["cell_cv"] if piece == 320 else 0.)
                x["cv"] = .7*x["cell_cv"]
                x["du"] = 1.-x["cv"]
                x["lower_tenth_mm"] = x["lower_quarter_mm"] = x["mean_mm"]*x["du"]
                self.recheck(target, sheet, "measuring windows")

    def test_hidden_change_of_rain_series(self):
        from unittest.mock import patch
        from simulate import cases

        def altered(*args):
            tasks = cases(*args)
            tasks["s.a"]["rain"] = rain
            return tasks

        for title, rain in (("total_sum", [[10, 1], [19, 2+1e-9]]), ("duration", [[11, 1], [18, 2]]),
                         ("quantity", [[10, .5], [19, 2.5]]), ("sequence", [[19, 2], [10, 1]])):
            place = self.path_of/title
            with self.subTest(case_item=title), patch("simulate.cases", altered):
                with self.assertRaisesRegex(ValueError, "rain series"):
                    run_it(self.k, place)
                self.assertFalse((place/"outcome.json").exists())

    def test_rain_rewritten_during_run(self):
        from unittest.mock import patch
        from metrics import metric_kind

        def rewritten(*args):
            m = metric_kind(*args)
            # On the 320 m² grid 1 mm more rain and 0.32 m³ more outflow would also close.
            self.k["rains"]["a"]["rain"][1][1] += 1
            m["rain_m3"] += .32
            m["outflow_m3"] += .32
            m["retained_ratio"] = (m["surface_m3"]+m["strip_m3"])/m["rain_m3"]
            return m

        self.k["plans"] = self.k["plans"][:1]
        place = self.path_of/"rewritten"
        with patch("simulate.metric_kind", rewritten), self.assertRaises(ValueError):
            run_it(self.k, place)
        self.assertFalse((place/"outcome.json").exists())

    def test_faulty_new_balance_is_not_saved(self):
        from unittest.mock import patch
        from metrics import metric_kind

        def faulty(*args):
            return dict(metric_kind(*args), cv=-.1)

        place = self.path_of/"faulty"
        with patch("simulate.metric_kind", faulty), self.assertRaisesRegex(ValueError, "water balance"):
            run_it(self.k, place)
        self.assertFalse((place/"outcome.json").exists())

    def test_reidentified_water_balance(self):
        k = self.k
        k["terrain"].update(dem=self.raster("flat", np.full((30, 46), 100.)),
                          boundary=self.layer_name("table_data", box(500003, 5499997, 500043, 5500022)))
        k["rains"]["a"]["rain"] = [[60, 15]]
        place = self.path_of/"balance"
        e = run_it(k, place)
        self.assertEqual(e["area_m2"], 1000.)
        # The artificial balances of predecessor and candidate both close. Only the units disagree.
        del e["id_value"]
        a, b = e["plans"]
        b["geometry_ok"] = True
        a["cases"]["s.a"].update(mean_mm=5., cv=.5, infiltration_m3=5., outflow_m3=10.,
                                    lower_quarter_mm=2., surface_m3=0., strip_m3=0., retained_mm=0., retained_ratio=0.)
        m = b["cases"]["s.a"] = dict(a["cases"]["s.a"], mean_mm=6., cv=.4, infiltration_m3=6.,
                                     outflow_m3=8., surface_m3=.75, strip_m3=.25, retained_mm=1., retained_ratio=1/15)

        def save():
            for p in (a, b):
                x = p["cases"]["s.a"]
                x.update(per_block_m3=[x["outflow_m3"], 0.], lower_tenth_mm=1.5,
                         cell_cv=.6, du=x["lower_quarter_mm"]/x["mean_mm"])
            e["chosen"], e["log"] = sequence(e["plans"], k["limits"])
            dir_codes(place/"outcome.json", dict(e, id_value=ids_taken(e)))

        save()
        original = m.copy()
        self.assertEqual(reread(place)["chosen"], "treated")
        e["area_m2"] = 999.
        save()
        with self.subTest(error="area"), self.assertRaisesRegex(ValueError, "water balance"):
            reread(place)
        e["area_m2"] = 1000.
        for error in (dict(infiltration_m3=4., outflow_m3=10.),
                     dict(infiltration_m3=7., outflow_m3=7.), dict(retained_mm=.5),
                     dict(retained_ratio=.5), dict(outflow_m3=9.)):
            with self.subTest(error=error):
                m.update(error)
                save()
                with self.assertRaisesRegex(ValueError, "water balance"):
                    reread(place)
                if m["infiltration_m3"] == 4.:
                    self.assertEqual(e["chosen"], "base")
            m.update(original)
        save()

    def test_full_run(self):
        from unittest.mock import patch

        file_path = self.path_of / "a/outcome.json"
        before = sha(self.dem)
        r = run_it(self.k, file_path.parent, maps=True)
        self.assertEqual(r, read_file(file_path))
        self.assertEqual(r["chosen"], "base")
        self.assertEqual(list(r["plans"][1]["cases"]), ["s.a"])
        self.assertNotIn("s.b", r["plans"][1]["cases"])
        self.assertEqual(sha(self.dem), before)
        self.assertEqual(r["plans"][1]["map_sha256"]["s.a"]["infiltration-mm.tif"],
                         sha(self.path_of/"a/treated/s.a/infiltration-mm.tif"))
        with rasterio.open(self.path_of/"a/treated/s.a/change-infiltration-mm.tif") as f:
            self.assertEqual(f.crs.to_epsg(), 32633)
            self.assertEqual(f.read(1, masked=True).count(), 320)
        with self.assertRaises(FileExistsError):
            run_it(self.k, file_path.parent)
        with self.assertRaises(ValueError):
            run_it(self.k, self.path_of/"b", verification=file_path)
        new = dict(self.k, plans=[*self.k["plans"], dict(self.p, id="third", tree_spacing_m=3)])
        with patch("simulate.read_in", wraps=read_in) as reading:
            b = run_it(new, self.path_of/"c", continuation=file_path)
            reading.assert_called_once()
        self.assertEqual(b["plans"][:2], r["plans"])
        self.assertEqual(b["plans"][2]["cases"]["s.a"]["mean_mm"],
                         r["plans"][1]["cases"]["s.a"]["mean_mm"])
        self.assertNotEqual(b["plans"][1]["tree_count"], b["plans"][2]["tree_count"])
        with self.assertRaises(ValueError):
            run_it(dict(new, limits=dict(LIMITS, min_mm=.1)), self.path_of/"d", continuation=file_path)


if __name__ == "__main__":
    unittest.main()
