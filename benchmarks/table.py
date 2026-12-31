"""One Markdown table from the finished benchmark folders."""
import json
from pathlib import Path
import sys

print("| Terrain | Plan | Passed | Rows | Row length | Longest | To valley | Soaked in | Unevenness |")
print("|---|---|---|---:|---:|---:|---:|---:|---:|")
missing = 0
for site in sorted(p for p in Path(sys.argv[1]).iterdir() if p.is_dir()):
    result = site / "plan" / "result" / "plan.json"
    if not result.exists():
        print(f"| {site.name} | no result | | | | | | | |")
        missing = 1
        continue
    plan = json.loads(result.read_text(encoding="utf-8"))
    rain = site / "rain" / "outcome.json"
    cases = {p["id"]: p["cases"] for p in json.loads(rain.read_text(encoding="utf-8"))["plans"]} if rain.exists() else {}
    for p in plan["plans"]:
        water, even = "–", "–"
        if p["id"] in cases:
            pairs = [(cases[p["id"]][c], cases["untreated"][c]) for c in cases["untreated"]]
            water = f"{sum(a['infiltration_m3'] / b['infiltration_m3'] - 1 for a, b in pairs) / len(pairs):+.2%}"
            even = f"{sum(a['cv'] - b['cv'] for a, b in pairs) / len(pairs):+.4f}"
        star = " ★" if p["id"] == plan["recommended"] else ""
        print(f"| {plan['name']} | {p['title']}{star} | {'yes' if p['ok'] else 'no'} | {p['rows']} | {p['length_m']:.0f} m | "
              f"{p['longest_m']:.0f} m | {p['to_valley_m'] / p['length_m']:.1%} | {water} | {even} |")
sys.exit(missing)
