"""Common coordinates of the synthetic slopes and a check on the chosen keypoints."""
from contextlib import closing
import json
import sqlite3
from statistics import fmean
import tomllib

E0, N0, SIDE, PAD = 500000.0, 5200000.0, 260, 40
# Distance north of the southern boundary where the slope changes, and number of valleys.
BREAKS = {"one_valley": (130, 1), "two_valleys": (140, 2), "bent_valley": (120, 1)}


def keypoints(site):
    """Mean north-south error, paired with the mean for a random profile sample in the same valley."""
    offset, expected = BREAKS[site.name]
    folder = site / "plan"
    cfg = tomllib.loads((folder / "keyline.toml").read_text(encoding="utf-8"))
    chosen = cfg["decisions"].get("keypoints", {}).get("value", [])
    window = cfg["keypoint"]["gradient_window_m"]["value"]
    mouth = cfg["keypoint"]["mouth_dist_m"]["value"]
    report = json.loads((folder / "base/report/03-keypoints.json").read_text(encoding="utf-8"))
    source = (folder / "base/keypoint.gpkg").resolve().as_uri()
    errors, references = [], []
    with closing(sqlite3.connect(source + "?mode=ro", uri=True)) as db:
        for v in report["valleys"]:
            for point in v.get("A", []):
                if point["id"] not in chosen:
                    continue
                samples = db.execute("SELECT s_m, x, y FROM valley_profiles WHERE valley_id = ?", (v["valley_id"],))
                # The synthetic fields are squares without exclusions. Use full windows below C.
                distances = {s: abs(y - (N0 + offset)) for s, x, y in samples
                             if E0 <= x <= E0 + SIDE and N0 <= y <= N0 + SIDE and s > v["C"]["s_m"]
                             and window <= s <= v["profile_length_m"] - window
                             and (v["s_mouth_m"] is None or s < v["s_mouth_m"] - mouth)}
                if point["s_m"] not in distances:
                    raise ValueError(f"{site.name} {point['id']} has no matching eligible profile sample.")
                errors.append(distances[point["s_m"]])
                references.append(fmean(distances.values()))
    return (f"{len(errors)}/{expected}", f"{fmean(errors):.2f} m" if errors else "–",
            f"{fmean(references):.2f} m" if references else "–")
