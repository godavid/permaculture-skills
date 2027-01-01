"""Small cases for the profile comparison. Run with python test_reference.py."""
from contextlib import closing
import json
from pathlib import Path
import sqlite3
from tempfile import TemporaryDirectory
from unittest import TestCase, main

from reference import E0, N0, keypoints


class KeypointTest(TestCase):
    def test_random_position_uses_only_eligible_stations(self):
        with TemporaryDirectory() as temp:
            site = Path(temp) / "two_valleys"
            plan = site / "plan"
            (plan / "base/report").mkdir(parents=True)
            valley = dict(valley_id="V1", C=dict(s_m=20), profile_length_m=200, s_mouth_m=180,
                          A=[dict(id="V1-A1", s_m=100)])
            short = dict(valley_id="V2", candidates=[], no_candidate_reason="too little elevation data")
            (plan / "base/report/03-keypoints.json").write_text(json.dumps({"valleys": [valley, short]}))
            with closing(sqlite3.connect(plan / "base/keypoint.gpkg")) as db:
                db.execute("CREATE TABLE valley_profiles (valley_id, s_m, x, y)")
                # Outside, at C, eligible, eligible, at mouth, half window missing.
                db.executemany("INSERT INTO valley_profiles VALUES ('V1', ?, ?, ?)",
                               [(s, E0 + x, N0 + y) for s, x, y in [(30, -1, 180), (20, 50, 200), (70, 50, 148),
                                                                    (100, 50, 139), (170, 50, 90), (199, 50, 70)]])
                db.commit()
            config = "[keypoint]\ngradient_window_m.value=20\nmouth_dist_m.value=10\n[decisions]\n"
            (plan / "keyline.toml").write_text(config)
            self.assertEqual(keypoints(site), ("0/2", "–", "–"))
            chosen = config + 'keypoints.value=["V1-A1"]\n'
            (plan / "keyline.toml").write_text(chosen)
            self.assertEqual(keypoints(site), ("1/2", "1.00 m", "4.50 m"))
            # Admit station 170 at the mouth. The longer window alone must exclude it.
            (plan / "keyline.toml").write_text(chosen.replace("m.value=20", "m.value=40").replace("m.value=10", "m.value=0"))
            self.assertEqual(keypoints(site), ("1/2", "1.00 m", "4.50 m"))


if __name__ == "__main__":
    main()
