#!/usr/bin/env python3
import csv
import json
import math
import pathlib
from collections import defaultdict

OUT_ROOT = pathlib.Path("/project/outputs")
REEVAL_ROOT = OUT_ROOT / "eval_fix" / "reeval_final"
SUMMARY_CSV = OUT_ROOT / "eval_fix" / "reeval_final_summary.csv"
BY_CONFIG_JSON = OUT_ROOT / "eval_fix" / "reeval_final_by_config.json"
CONSISTENCY_JSON = OUT_ROOT / "eval_fix" / "reeval_final_consistency_check.json"

METRICS_EVAL = [
    ("xy_rmse_m", "yaw4dof_xy_rmse_m"),
    ("z_rmse_m", "yaw4dof_z_rmse_m"),
    ("t0_z_rmse_m", "t0_z_rmse_m"),
    ("t0_z_end_err_m", "t0_z_end_err_m"),
    ("tilt_abs_rms_deg", "tilt_abs_rms_deg"),
    ("tilt_abs_end_deg", "tilt_abs_end_deg"),
    ("tilt_drift_rms_deg", "tilt_drift_rms_deg"),
    ("tilt_drift_max_deg", "tilt_drift_max_deg"),
    ("tilt_drift_end_deg", "tilt_drift_end_deg"),
    ("yaw_drift_end_deg", "yaw_drift_end_deg"),
]


def parse_rel(rel_parts):
    group = rel_parts[0]
    if group in ("step1", "e3", "e3_smoke", "e5") and len(rel_parts) >= 4 and rel_parts[3].startswith("rep"):
        return group, rel_parts[1], rel_parts[2], rel_parts[3]
    if group == "rko_mech" and len(rel_parts) >= 3:
        return group, rel_parts[1], rel_parts[2], "rep1"
    if group == "rko" and len(rel_parts) >= 2:
        return group, "default", rel_parts[1], "rep1"
    if group in ("e1-v2", "e1-window"):
        if rel_parts[1] == "_invalidated_p10" and len(rel_parts) >= 3:
            return group, "_invalidated_p10/" + rel_parts[2], "", "rep1"
        return group, rel_parts[1], "", "rep1"
    return group, "/".join(rel_parts[1:]), "", "rep1"


def get_ape(off_dict):
    if "ape_t0_m" in off_dict:
        return off_dict["ape_t0_m"]
    return off_dict.get("ape_first_frame_m")


def check_consistency(orig_dir: pathlib.Path, reeval_dir: pathlib.Path):
    eval_diffs = []
    off_diffs = []
    orig_ev = json.loads((orig_dir / "eval.json").read_text())
    none_ev = json.loads((reeval_dir / "eval_none.json").read_text())
    for k, v in orig_ev.items():
        if k in ("gt_cal", "gt_cal_sha256"):
            continue
        nv = none_ev.get(k)
        if v != nv:
            if isinstance(v, float) and isinstance(nv, float) and math.isclose(v, nv, rel_tol=0.0, abs_tol=1e-9):
                continue
            eval_diffs.append({"key": k, "orig": v, "none": nv})

    orig_off_p = orig_dir / "official_metrics.json"
    if not orig_off_p.exists():
        off_status = "missing_orig"
    else:
        orig_off = json.loads(orig_off_p.read_text())
        none_off = json.loads((reeval_dir / "official_metrics_none.json").read_text())
        for k in ("ape_t0_m", "ape_first_frame_m", "rpe_100m_m", "kitti_pct"):
            if k in orig_off and k in none_off:
                if not math.isclose(float(orig_off[k]), float(none_off[k]), rel_tol=0.0, abs_tol=1e-4):
                    off_diffs.append({"key": k, "orig": orig_off[k], "none": none_off[k]})
        off_status = "ok" if not off_diffs else "diff"
    return eval_diffs, off_status, off_diffs


def main():
    rows = []
    eval_inconsistent = []
    off_inconsistent = []
    off_missing_orig = []

    for ev_p in sorted(REEVAL_ROOT.rglob("eval.json")):
        reeval_dir = ev_p.parent
        rel = reeval_dir.relative_to(REEVAL_ROOT)
        orig_dir = OUT_ROOT / rel

        ev_od = json.loads(ev_p.read_text())
        ev_no = json.loads((reeval_dir / "eval_none.json").read_text())
        off_od = json.loads((reeval_dir / "official_metrics.json").read_text())
        off_no = json.loads((reeval_dir / "official_metrics_none.json").read_text())

        eval_diffs, off_status, off_diffs = check_consistency(orig_dir, reeval_dir)
        if eval_diffs:
            eval_inconsistent.append({"rel": str(rel), "diffs": eval_diffs})
        if off_status == "diff":
            off_inconsistent.append({"rel": str(rel), "diffs": off_diffs})
        elif off_status == "missing_orig":
            off_missing_orig.append(str(rel))

        group, config, seq_from_path, rep = parse_rel(rel.parts)
        seq = ev_od.get("seq") or seq_from_path
        algo = ev_od.get("algo")

        row = {
            "rel_path": str(rel),
            "group": group,
            "config": config,
            "seq": seq,
            "rep": rep,
            "algo": algo,
            "none_rpe_100m_m": off_no.get("rpe_100m_m"),
            "odyssey_rpe_100m_m": off_od.get("rpe_100m_m"),
            "none_kitti_pct": off_no.get("kitti_pct"),
            "odyssey_kitti_pct": off_od.get("kitti_pct"),
            "none_ape_m": get_ape(off_no),
            "odyssey_ape_m": get_ape(off_od),
        }
        for short_name, key in METRICS_EVAL:
            row[f"none_{short_name}"] = ev_no.get(key)
            row[f"odyssey_{short_name}"] = ev_od.get(key)
        rows.append(row)

    fieldnames = list(rows[0].keys())
    with SUMMARY_CSV.open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fieldnames)
        w.writeheader()
        w.writerows(rows)

    metric_cols = [c for c in fieldnames if c.startswith("none_") or c.startswith("odyssey_")]
    grouped = defaultdict(list)
    for r in rows:
        grouped[(r["group"], r["config"], r["seq"], r["algo"])].append(r)

    by_cfg = {}
    for (group, config, seq, algo), items in sorted(grouped.items()):
        key = f"{group}/{config}/{seq}"
        entry = {
            "group": group,
            "config": config,
            "seq": seq,
            "algo": algo,
            "n_runs": len(items),
            "none": {},
            "odyssey": {},
        }
        for mc in metric_cols:
            vals = [float(it[mc]) for it in items if it[mc] is not None]
            mean_v = round(sum(vals) / len(vals), 4) if vals else None
            if mc.startswith("none_"):
                entry["none"][mc[5:]] = mean_v
            else:
                entry["odyssey"][mc[8:]] = mean_v
        by_cfg[key] = entry

    BY_CONFIG_JSON.write_text(json.dumps(by_cfg, indent=2) + "\n")
    CONSISTENCY_JSON.write_text(json.dumps({
        "total_runs": len(rows),
        "eval_inconsistent_count": len(eval_inconsistent),
        "eval_inconsistent": eval_inconsistent,
        "off_inconsistent_count": len(off_inconsistent),
        "off_inconsistent": off_inconsistent,
        "off_missing_orig": off_missing_orig,
    }, indent=2) + "\n")


    # Generate reeval_final_vs_v1.csv: all config x seq x metric comparing v1 vs final
    v1_path = OUT_ROOT / "eval_fix" / "reeval_by_config.json"
    vs_v1_csv = OUT_ROOT / "eval_fix" / "reeval_final_vs_v1.csv"
    if v1_path.exists():
        v1_cfg = json.loads(v1_path.read_text(encoding="utf-8"))
        all_keys = sorted(set(v1_cfg.keys()) | set(by_cfg.keys()))
        vs_rows = []
        for k in all_keys:
            e1 = v1_cfg.get(k)
            ef = by_cfg.get(k)
            ref = ef or e1
            od1 = (e1 or {}).get("odyssey", {})
            odf = (ef or {}).get("odyssey", {})
            metrics = sorted(set(od1.keys()) | set(odf.keys()))
            for m in metrics:
                v1_val = od1.get(m)
                fn_val = odf.get(m)
                diff = round(float(fn_val) - float(v1_val), 4) if (v1_val is not None and fn_val is not None) else None
                rel_pct = (
                    round((float(fn_val) - float(v1_val)) / abs(float(v1_val)) * 100.0, 2)
                    if (v1_val is not None and fn_val is not None and abs(float(v1_val)) > 1e-12)
                    else None
                )
                vs_rows.append({
                    "key": k,
                    "group": ref["group"],
                    "config": ref["config"],
                    "seq": ref["seq"],
                    "algo": ref["algo"],
                    "n_runs_v1": (e1 or {}).get("n_runs"),
                    "n_runs_final": (ef or {}).get("n_runs"),
                    "metric": m,
                    "v1_val": v1_val,
                    "final_val": fn_val,
                    "diff_final_minus_v1": diff,
                    "rel_pct": rel_pct,
                })
        if vs_rows:
            with vs_v1_csv.open("w", newline="", encoding="utf-8") as f:
                w = csv.DictWriter(f, fieldnames=list(vs_rows[0].keys()))
                w.writeheader()
                w.writerows(vs_rows)
            print(f"Wrote {vs_v1_csv} ({len(vs_rows)} rows)")

    print(f"Total runs: {len(rows)}")
    print(f"eval.json inconsistent: {len(eval_inconsistent)}")
    print(f"official_metrics.json inconsistent: {len(off_inconsistent)}, missing_orig: {len(off_missing_orig)}")
    if eval_inconsistent:
        print("Sample eval inconsistent:", eval_inconsistent[:5])
    if off_inconsistent:
        print("Sample off inconsistent:", off_inconsistent[:5])


if __name__ == "__main__":
    main()
