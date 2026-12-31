"""Status of the keyline project, step by step.

Prints the state of every step and marks a step stale when one of its input hashes or its
configuration hash differs from the current one, together with every later step. Prints the
open decisions and the missing required steps (01–07 and 09; 08 is optional).
"Continue" points at the first stale, stopped, faulty or open-decision step; if there is
none, at the first missing required step. A step that is "done, but a condition is not met"
(code 2) is not a continuation point: it can be a closed decision (for example the block
variant that was not chosen). The script lists these separately, and the report must say
why they stay.
`load_config` checks the configuration keys against the defaults file (mismatch: code 1).
Steps 05–06 can run on two routes: bundle pattern (`05-bundles`, one script, also covers 06)
or block route (`05-block-*`, `06-pattern`). If both routes have entries, the one that ran
later is active and the other is skipped as an inactive route (`draw_bundles` also deletes
the block route entries when it runs, because it overwrites their output).
Exit code: 0 if every required step is done and up to date and the coverage is verified,
otherwise 2 (1: invalid configuration).

Run from the project root:
  bash <skill>/scripts/run.sh project_status --config gis/keyline/keyline.toml
"""
import json
from pathlib import Path

import common as k

BUNDLE_STEP = "05-bundles"
BLOCK_PATHS = ("05-block-straight", "05-block-curved", "06-pattern")
# 04-stakeout is an extra check of the chosen start lines.
# The same step number alone does not prove that 04-guidelines exists.
REQUIRED_STEPS = {
    "01": {"01-prepare"}, "02": {"02-landform"}, "03": {"03-keypoints"},
    "04": {"04-guidelines"}, "05": {BUNDLE_STEP, *BLOCK_PATHS[:2]}, "06": {BUNDLE_STEP, "06-pattern"},
    "07": {"07-measure"}, "09": {"09-stakeout"},
}
STATUS_TEXT = {"done": "done", "stopped": "stopped (decision needed)",
                  "failed": "done, but a condition is not met", "error": "error"}


def stakeout_coverage_ok(summary_data):
    """At least one start line is required. The curved k = 0 rows are added to these."""
    line, curved, stake, pattern = (summary_data.get(title) for title in
                                ("line_count", "curved_line_count", "stake_count", "median_sample_count"))
    if (any(type(n_items) is not int for n_items in (line, curved, stake, pattern))
            or not 0 <= curved < line or stake < 2*line
            or pattern < 2*curved or (pattern == 0) != (curved == 0)):
        return False
    for title, n_items in (("stake_dem_coverage", stake), ("median_coverage", pattern)):
        f = summary_data.get(title)
        if (not isinstance(f, dict) or f.get("status") != ("complete" if n_items else "no_pattern")
                or type(f.get("examined_count")) is not int or f["examined_count"] != n_items
                or type(f.get("weak_count")) is not int or f["weak_count"] != 0):
            return False
    return True


def _metrics_report(path_of, step, info):
    """Only a report that matches the status and covers every measured stake is usable."""
    summary_data = info.get("summary", {})
    code = {"done": 0, "failed": 2}.get(info.get("status"))
    try:
        sheet = json.loads((path_of.report_dir / (step + ".json")).read_text(encoding="utf-8"))
        metrics = sheet["field"]
        if (sheet["step"] != step or sheet["guidelines_only"] is not (step == "04-stakeout")
                or sheet["summary"] != summary_data or sheet["code"] != code or summary_data["code"] != code
                or sheet["failed"] != summary_data["failed"] or type(metrics["metrics_count"]) is not int
                or not 0 < metrics["metrics_count"] == metrics["evaluated_count"]):
            return None
        if code == 0 and sheet["failed"] == [] and metrics["flagged"] == []:
            return metrics
        # The only fault of step 04 may be the field deviation. Step 09 cannot close a faulty line.
        if (code == 2 and step == "04-stakeout" and len(sheet["failed"]) == 1 and metrics["flagged"]
                and len(sheet["lines"]) == summary_data["line_count"] > 0
                and all(v["spacing_ok"] and v["ends_ok"] and v["z_dem_missing_count"] == v["z_plan_missing_count"] == 0
                        for v in sheet["lines"])):
            return metrics
    except (OSError, ValueError, TypeError, KeyError):
        pass
    return None


def _adopted_field_sheet(path_of, steps, change_delta):
    """Only a field sheet reused in a complete, verified stakeout can be closed."""
    complete = steps["09-stakeout"]
    summary_data = complete.get("summary", {})
    earlier_one, original = k.stakeout_field_sheet(steps["04-stakeout"], path_of)
    title, new = k.stakeout_field_sheet(complete, path_of)
    if (not original or not new or new == original or summary_data.get("field_sha256") != new
            or summary_data.get("plan_coords_match") is not True
            or not summary_data.get("stakeout_sha256") or not all(summary_data["stakeout_sha256"].values())):
        return False
    if change_delta:
        # Another file with the same content does not explain an overwritten original either.
        try:
            if change_delta[1] != new or not Path(earlier_one).samefile(title):
                return False
        except OSError:
            return False
    # The same file name and count do not prove that the same stakes were taken over.
    if summary_data.get("adopted_04_field_sha256") != original:
        return False
    old = _metrics_report(path_of, "04-stakeout", steps["04-stakeout"])
    final_one = _metrics_report(path_of, "09-stakeout", complete)
    return (old is not None and final_one is not None and final_one["metrics_count"] >= old["metrics_count"]
            and final_one.get("plan_coords_match") is True)


def _old_sheet_stakes(first, second):
    """An early step 09 did not prove that it took over every stake of a separately kept step 04."""
    import csv
    import stake_out as t

    a, b = t.original_field_sheet(*first), t.original_field_sheet(*second)
    if a is None or b is None:
        return False
    try:
        old, _ = t._field_data(a, old_keys=True)
        new, _ = t._field_data(b, old_keys=True)
        return old.keys() <= new.keys()
    except (OSError, ValueError, csv.Error):
        return False


def check(cfg):
    """State of the steps compared with the current inputs and configuration.

    Returns list[dict(step, status, reasons, open_decision, elapsed, coverage_unchecked,
    stale)] in step key order. A step is stale if its own input or configuration changed, or
    an earlier step is stale. Without fingerprints of the old grids, the coverage of the
    preparation and of the active stakeout is unchecked. That alone does not prove a change.
    """
    st = k.read_status(cfg)
    path_of = k.file_paths(cfg)
    grids = {str(path_of.valley_distance_raster), str(path_of.flow_raster)}
    if "01-prepare" not in st.get("steps", {}):
        grids.update((str(path_of.work_dem), str(path_of.slope_raster), str(path_of.coverage_raster)))
    output = []
    metrics_changed = None
    uncertain_header = None
    # The step 09 stakeout takes the place of step 04. Only the latest complete output counts.
    stakeout = "09-stakeout" if "09-stakeout" in st.get("steps", {}) else "04-stakeout"
    first = st.get("steps", {}).get("01-prepare")
    prepare = first.get("summary") if isinstance(first, dict) else None
    if not isinstance(prepare, dict):
        prepare = {}
    for step in sorted(set(st.get("steps", {})) - set(inactive_nodes(st))):
        e = st["steps"][step]
        reasons = []
        if not isinstance(e, dict):
            reasons.append("the step entry is invalid")
            e = {}
        unchecked = step in ("01-prepare", stakeout) and "grid_sha256" not in prepare
        input_files = e.get("input_sha256")
        if not isinstance(input_files, dict):
            reasons.append("the list of earlier inputs cannot be verified")
            input_files = {}
        summary_data = e.get("summary")
        if not isinstance(summary_data, dict):
            reasons.append("the step summary is missing or invalid")
            summary_data = {}
        if step == "01-prepare":
            if e.get("status") not in k.STATUSES or "open_decision" not in e:
                reasons.append("the preparation status is missing or invalid")
            error = k.grid_error(cfg, path_of, e)
            if error:
                reasons.append(error)
        expected = summary_data.get("stakeout_sha256")
        if step in ("04-stakeout", "09-stakeout"):
            import stake_out as t
            measured = summary_data.get("field_sha256") or (isinstance(expected, dict) and expected.get("field_deviations"))
            title, sheet_mark = k.stakeout_field_sheet(e, path_of)
            coverage = "grid_sha256" in prepare or path_of.coverage_raster.exists()
            error = t.manifest_error(cfg, path_of, step, e, coverage if step == stakeout else None)
            if error:
                reasons.append(error)
            if expected is None and "stake_count" in summary_data:
                import csv
                try:
                    report = path_of.report_dir/(step+".json")
                    sheet = json.loads(report.read_text(encoding="utf-8"))
                    if sheet["summary"] != summary_data or sheet["step"] != step:
                        raise ValueError("the earlier report and the status differ")
                    measured = sheet["field"] is not None
                    if step == stakeout:
                        t.old_stakeout_places(cfg, path_of, step, e)
                        exists_flag = "field_deviations" in k.gpkg_layers(path_of.stakeout)
                        if measured != exists_flag:
                            raise ValueError("the earlier measurement and the layer list differ")
                        if measured and sheet_mark:
                            t.old_metrics_check(
                                e, report, title, sheet_mark, k.read_gpkg(path_of.stakeout, "stake_points"),
                                k.read_gpkg(path_of.stakeout, "field_deviations"))
                except (OSError, ValueError, KeyError, TypeError, AttributeError, csv.Error) as error:
                    reasons.append(f"the completeness of the old stakeout cannot be verified ({error})")
            if measured and not sheet_mark:
                reasons.append("the earlier field sheet cannot be verified from the input list")
        if step == stakeout:
            if not unchecked:
                if str(path_of.coverage_raster) not in input_files or not stakeout_coverage_ok(summary_data):
                    reasons.append("the coverage check of the stakes or midpoint samples is incomplete or contradictory")
            if expected is not None and k.stakeout_fingerprint(path_of) != expected:
                reasons.append("the stakeout CSV or one of its layers is missing or changed")
            for layer_name in k.gpkg_layers(path_of.stakeout):
                if layer_name in k.SCHEMA["stakeout"]:
                    error = k.layer_crs_error(cfg, path_of.stakeout, layer_name)
                    if error:
                        reasons.append(error)
        if step == "02-landform":
            # The per-layer fingerprint does not show a layer added to or removed from the list.
            base = {str(path_of.work_dem), str(path_of.slope_raster), k.value(cfg, "project.boundary")}
            old = set(input_files) - base
            if old != set(k.value(cfg, "project.excluded_layers") or []):
                reasons.append("the list of excluded layers changed")
        for f, h in sorted(input_files.items()):
            if step == "01-prepare":
                continue  # grid_error, shared with direct stakeout, already checked the step 01 inputs.
            now_value = k.file_hash(f)
            if now_value != h:
                error = f"input {'is missing' if now_value is None else 'has changed'}: {f}"
                if (step == "04-stakeout" and stakeout == "09-stakeout" and h and now_value
                        and (f, h) == k.stakeout_field_sheet(e, path_of)):
                    metrics_changed = error, now_value
                else:
                    reasons.append(error)
            elif (step in ("04-stakeout", "09-stakeout") and sheet_mark and f == title
                  and summary_data.get("plan_coords_match") is not True
                  and summary_data.get("three_column_field_sheet") is not True):
                # An unchanged old sheet can also contain coordinates that were skipped earlier.
                import stake_out as t
                if t.old_sheet_coords(e, title, sheet_mark, path_of.report_dir/(step+".json"), path_of.stakeout) is None:
                    uncertain_header = step
            elif now_value is not None and f in grids:
                # Every step after the first use inherits the fault.
                grids.remove(f)
                error = k.work_grid_error(f)
                if error:
                    reasons.append(error)
            elif now_value is not None:
                reasons.extend(k.gpkg_crs_list(cfg, path_of, step, f))
        # A step 04 sheet left in a separate file can also only be cleared by a verified takeover.
        if (step == stakeout and uncertain_header
                and (uncertain_header == step or not _adopted_field_sheet(path_of, st["steps"], None))):
            reasons.append(f"the header or planned coordinates of the old field sheet cannot be verified ({uncertain_header}). "
                        "Repeat the stakeout with the issued x,y planned coordinates.")
        if step == "09-stakeout":
            adopted = summary_data.get("adopted_04_field_sha256")
            first = k.stakeout_field_sheet(st["steps"].get("04-stakeout", {}), path_of)
            if "04-stakeout" not in st["steps"] and (path_of.report_dir / "04-stakeout.json").exists():
                reasons.append("the step 04 stakeout report exists, but its status entry is missing")
            if adopted and adopted != first[1]:
                reasons.append("the step 04 history of the field sheet taken over in step 09 cannot be verified")
            if (not adopted and not metrics_changed and first[1] and first[1] != sheet_mark
                    and not _old_sheet_stakes(first, (title, sheet_mark))):
                reasons.append("the transfer of all stakes of the step 04 field sheet cannot be verified. "
                            "Copy the missing measurements into the step 09 field sheet.")
        code_k = e.get("config_keys")
        dk = e.get("decision_keys")
        if code_k is None or dk is None:
            reasons.append("the entry has no list of configuration keys")
        else:
            try:
                if k.config_hash(cfg, code_k, dk) != e.get("config_sha256"):
                    reasons.append("the configuration or a decision changed")
            except KeyError as error:
                reasons.append(f"the configuration changed: {error}")
        output.append({"step": step, "status": e.get("status"),
                   "reasons": reasons, "open_decision": e.get("open_decision"),
                   "elapsed": e.get("elapsed"), "coverage_unchecked": unchecked})
    # Step 09 may accept the same sheet with new elevations. First check everything
    # else, then propagate staleness.
    old = next((e for e in output if e["step"] == "04-stakeout"), None)
    if old and stakeout == "09-stakeout" and (metrics_changed or old["status"] == "failed"):
        if ("04-guidelines" in st["steps"] and all(
                (e["status"] == "done" or e is old and e["status"] == "failed")
                and not e["reasons"] and not e["open_decision"]
                and not e["coverage_unchecked"] for e in output)
                and _adopted_field_sheet(path_of, st["steps"], metrics_changed)):
            old["finalized_metrics"] = True
        elif metrics_changed:
            old["reasons"].append(f"{metrics_changed[0]} (the transfer of the measurements cannot be verified)")
    was_stale = False
    for e in output:
        if not e["reasons"] and was_stale:
            e["reasons"].append("an earlier step is stale")
        e["stale"] = was_stale = bool(e["reasons"])
    return output


def inactive_nodes(st):
    """Entries of the inactive 05–06 route: if both the bundle and the block route have run,
    those of the earlier one (by `elapsed`)."""
    step_map = st.get("steps", {})
    block = [x for x in BLOCK_PATHS if x in step_map]
    if BUNDLE_STEP not in step_map or not block:
        return []
    bundle_time = str(step_map[BUNDLE_STEP].get("elapsed") or "")
    block_time = max(str(step_map[x].get("elapsed") or "") for x in block)
    return [BUNDLE_STEP] if block_time > bundle_time else block


def main(argv=None):
    ap = k.base_cli("Status of the keyline project, step by step")
    a = ap.parse_args(argv)
    cfg = k.load_config(a.config)
    path_of = k.file_paths(cfg)
    if not path_of.status.exists():
        print(f"No status file ({path_of.status}): no step has run yet. Start with step 01.")
        return k.CODE_CONDITION_FAILED

    steps = check(cfg)
    print(f"Keyline status: {path_of.status}")
    for e in steps:
        mark = "STALE" if e["stale"] else STATUS_TEXT.get(e["status"], str(e["status"]))
        if e["coverage_unchecked"] and not e["stale"] and e["status"] == "done":
            mark = "NOT VERIFIED"
        if e.get("finalized_metrics") and e["status"] == "failed":
            mark = "earlier field deviation (2), closed in step 09"
        print(f"  {e['step']:<16s} {mark}" + (f"  ({e['elapsed']})" if e["elapsed"] else ""))
        if e.get("finalized_metrics"):
            print("      Step 09 re-checked the corrected step 04 sheet (closed measurement).")
        if e["coverage_unchecked"]:
            if e["step"] == "01-prepare":
                print("      The preparation has no fingerprint of the working grids.")
            else:
                print("      The source coverage of the stakeout elevation samples is unchecked.")
        if not a.quiet:
            for o in e["reasons"]:
                print(f"      – {o}")
    open = [(e["step"], e["open_decision"]) for e in steps if e["open_decision"]]
    if open:
        print("Open decisions:")
        for step, d in open:
            print(f"  {step}: {d}")
    inactive = inactive_nodes(k.read_status(cfg))
    if inactive:
        print("Inactive route (the other 05–06 route ran later): " + ", ".join(inactive))
    existing = {e["step"] for e in steps}
    absent = [n for n, names_list in REQUIRED_STEPS.items() if existing.isdisjoint(names_list)]
    if absent:
        print("Required steps not run yet: " + ", ".join(absent))
    unchecked = any(e["coverage_unchecked"] for e in steps)
    all_ok = (not absent and not open and not unchecked
               and all((e["status"] == "done" or e.get("finalized_metrics"))
                       and not e["stale"] for e in steps))
    first = next((e["step"] for e in steps
                 if e["stale"] or e["status"] in ("stopped", "error") or e["open_decision"]),
                None)
    failed = [e["step"] for e in steps
              if e["status"] == "failed" and not e.get("finalized_metrics")
              and not e["stale"] and not e["open_decision"]]
    if failed:
        print("Done, but a measurable condition is not met (this can be a closed decision; check the step "
              "report and state in the plan report why it stays): "
              + ", ".join(failed))
    if all_ok:
        print("All required steps are done and up to date.")
    elif unchecked:
        print("Continue: repeat the preparation in a separate output folder (01-prepare).")
    elif first:
        print(f"Continue at step {first}.")
    elif absent:
        print(f"Continue at step {absent[0]}.")
    else:
        print("Nothing to continue: every step has run and is up to date; close the code 2 "
              "steps listed above with the project owner.")
    return k.CODE_DONE if all_ok else k.CODE_CONDITION_FAILED


if __name__ == "__main__":
    raise SystemExit(main())
