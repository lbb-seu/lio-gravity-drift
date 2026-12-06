#!/usr/bin/env python3
"""VS-2 pre-registered criteria judge (LOCKED PRELOCK_VS2.md).

Host: 9950x (container lio-lab, /project).
Locked PRELOCK_VS2.md sha256: 3de1520aa47161a5bd051632af50f5d80a123f2ebef40eefc5e132f2ee694577.
Reuses evaluation functions from /project/scripts/vs1/judge_vs1.py (not overwritten).
"""
import argparse
import json
import os
import pathlib
import sys
from typing import Any, Dict, List

os.environ.setdefault("OMP_NUM_THREADS", "4")

PROJECT_ROOT = pathlib.Path("/project")
sys.path.insert(0, str(PROJECT_ROOT / "scripts/vs1"))
import judge_vs1 as j1  # noqa: E402

DEFAULT_VS2_ROOT = PROJECT_ROOT / "outputs/vs2"
DEFAULT_VS1_VERDICT = PROJECT_ROOT / "outputs/vs1/verdict.json"
PRELOCK_SHA = PROJECT_ROOT / "experiments/vag-stable/prelock/PRELOCK_VS2.sha256"
BINARY_SHA = DEFAULT_VS2_ROOT / "binary.sha256"

EXPECTED_CONFIGS = [
    ("OFF",      "Beltway1",       1),
    ("V2",       "Beltway1",       3),
    ("V2_PG",    "ParkingGarage1", 3),
    ("MK",       "Beltway1",       3),
    ("MK_PG",    "ParkingGarage1", 1),
    ("INIT_PG",  "ParkingGarage1", 1),
    ("X2_W3",    "Beltway1",       3),
    ("X2_PG_W3", "ParkingGarage1", 3),
    ("X2_A15",   "Beltway1",       1),
    ("X2_A25",   "Beltway1",       1),
]


def build_summary_md(verdict: Dict[str, Any]) -> str:
    lines = []
    lines.append("# VS-2 判定报告（PRELOCK_VS2.md 锁定口径）")
    lines.append("")
    lines.append("- **主机**: 9950x（容器 `lio-lab`，`/project`）")
    lines.append(f"- **预锁校验**: `{verdict['prelock_sha256']}`")
    lines.append(f"- **二进制校验**: `{verdict['binary_sha256']}`")
    lines.append(f"- **外参口径**: `--gt-cal {verdict['gt_cal']}`")
    lines.append(f"- **总判定**: **{verdict['overall_verdict']}**")
    if verdict["failed_gates"]:
        lines.append(f"- **未通过项**: {', '.join(verdict['failed_gates'])}")
    lines.append("")

    lines.append("## P0–P4 锁定判据逐项结果")
    lines.append("")
    lines.append("| 组 | 判据 | 实测值 | 阈值 | 结果 |")
    lines.append("| --- | --- | --- | --- | --- |")
    for gate in verdict["gates"]:
        status = "PASS" if gate["pass"] else "FAIL"
        lines.append(
            f"| {gate['group']} | {gate['criterion']} | {gate['measured_str']} | "
            f"{gate['threshold_str']} | **{status}** |"
        )
    lines.append("")

    lines.append("## P3 α 压力测试（V2, X2_A15, X2_A25）")
    lines.append("")
    lines.append(
        "| 配置 | α | tilt_drift_max (°) | 失控 (>5°) | 4-DoF Z (m) | 100 m RPE (m) | "
        "Roll 1.5–3 Hz (%) | Pitch 1.5–3 Hz (%) | drot_mean (°) |"
    )
    lines.append("| --- | --- | --- | --- | --- | --- | --- | --- | --- |")
    for row in verdict["p3_alpha_sweep"]:
        lines.append(
            f"| {row['name']} | {row['alpha']:.2f} | {row['tilt_drift_max_deg']:.3f} | "
            f"{'YES' if row['diverged'] else 'NO'} | {row['yaw4dof_z_rmse_m']:.3f} | "
            f"{row['rpe_100m_m']:.4f} | {row['roll_1p5_3p0_welch_pct']:.2f} | "
            f"{row['pitch_1p5_3p0_welch_pct']:.2f} | {row['drot_mean_deg']:.5f} |"
        )
    lines.append("")

    lines.append("## 消融与对照汇总（只报告）")
    lines.append("")
    lines.append(
        "| 配置 | 序列 | n | 4-DoF Z (m) | 4-DoF XY (m) | 100 m RPE (m) | 首段 0–100 m RPE (m) | "
        "Roll 1.5–3 Hz (%) | Pitch 1.5–3 Hz (%) | drot_mean (°) | tilt_drift_max (°) | max‖Δrot‖(t≥10s, °) |"
    )
    lines.append("| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |")
    for row in verdict["ablation_table"]:
        lines.append(
            f"| {row['name']} | {row['seq']} | {row['n_reps']} | {row['yaw4dof_z_rmse_m']:.3f} | "
            f"{row['yaw4dof_xy_rmse_m']:.3f} | {row['rpe_100m_m']:.4f} | {row['rpe_first_0_100m_m']:.4f} | "
            f"{row['roll_1p5_3p0_welch_pct']:.2f} | {row['pitch_1p5_3p0_welch_pct']:.2f} | "
            f"{row['drot_mean_deg']:.5f} | {row['tilt_drift_max_deg']:.3f} | {row['drot_max_after_10s_deg']:.4f} |"
        )
    lines.append("")
    return "\n".join(lines)


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--vs2-root", type=pathlib.Path, default=DEFAULT_VS2_ROOT)
    p.add_argument("--vs1-verdict", type=pathlib.Path, default=DEFAULT_VS1_VERDICT)
    p.add_argument("--gt-cal", choices=["none", "odyssey"], default="odyssey")
    p.add_argument("--verdict-json", type=pathlib.Path, default=DEFAULT_VS2_ROOT / "verdict.json")
    p.add_argument("--summary-md", type=pathlib.Path, default=DEFAULT_VS2_ROOT / "verdict_summary.md")
    args = p.parse_args()

    prelock_sha_str = PRELOCK_SHA.read_text().strip() if PRELOCK_SHA.exists() else "MISSING"
    binary_sha_str = BINARY_SHA.read_text().strip() if BINARY_SHA.exists() else "MISSING"

    vs1_v = json.loads(args.vs1_verdict.read_text())
    c0_ref = vs1_v["configs"]["C0"]["summary"]
    v05_ref = vs1_v["configs"]["V05"]["summary"]
    c0_pg_ref = vs1_v["configs"]["C0_PG"]["summary"]
    v05_pg_ref = vs1_v["configs"]["V05_PG"]["summary"]

    configs_data: Dict[str, Any] = {}
    for name, seq, expected_reps in EXPECTED_CONFIGS:
        reps = []
        for k in range(1, expected_reps + 1):
            rdir = args.vs2_root / name / f"rep{k}"
            reps.append(j1.eval_rep(seq, rdir, gt_cal=args.gt_cal))
        configs_data[name] = {
            "seq": seq,
            "n_reps": len(reps),
            "reps": reps,
            "summary": j1.agg_stats(reps, j1.AGG_KEYS),
        }

    off = configs_data["OFF"]["reps"][0]
    v2 = configs_data["V2"]["summary"]
    v2_pg = configs_data["V2_PG"]["summary"]
    x2_w3 = configs_data["X2_W3"]["summary"]
    x2_pg_w3 = configs_data["X2_PG_W3"]["summary"]
    x2_a15 = configs_data["X2_A15"]["reps"][0]

    gates: List[Dict[str, Any]] = []

    # P0: Regression (OFF vs VS-1 V05 mean)
    z_rel_diff = abs(off["yaw4dof_z_rmse_m"] - v05_ref["yaw4dof_z_rmse_m"]["mean"]) / v05_ref["yaw4dof_z_rmse_m"]["mean"]
    gates.append({
        "group": "P0",
        "id": "P0_off_4dof_z",
        "criterion": "OFF 4-DoF Z 与 VS-1 V05 均值差 <= 3%",
        "measured": round(z_rel_diff * 100.0, 4),
        "threshold": 3.0,
        "measured_str": f"{off['yaw4dof_z_rmse_m']:.4f} m vs {v05_ref['yaw4dof_z_rmse_m']['mean']:.4f} m (diff={z_rel_diff*100:.2f}%)",
        "threshold_str": "<= 3.00%",
        "pass": z_rel_diff <= 0.03,
    })

    xy_rel_diff = abs(off["yaw4dof_xy_rmse_m"] - v05_ref["yaw4dof_xy_rmse_m"]["mean"]) / v05_ref["yaw4dof_xy_rmse_m"]["mean"]
    gates.append({
        "group": "P0",
        "id": "P0_off_4dof_xy",
        "criterion": "OFF 4-DoF XY 与 VS-1 V05 均值差 <= 3%",
        "measured": round(xy_rel_diff * 100.0, 4),
        "threshold": 3.0,
        "measured_str": f"{off['yaw4dof_xy_rmse_m']:.4f} m vs {v05_ref['yaw4dof_xy_rmse_m']['mean']:.4f} m (diff={xy_rel_diff*100:.2f}%)",
        "threshold_str": "<= 3.00%",
        "pass": xy_rel_diff <= 0.03,
    })

    tilt_diff = abs(off["tilt_drift_max_deg"] - v05_ref["tilt_drift_max_deg"]["mean"])
    gates.append({
        "group": "P0",
        "id": "P0_off_tilt_drift_max",
        "criterion": "OFF tilt_drift_max 与 VS-1 V05 均值差 <= 0.05 deg",
        "measured": round(tilt_diff, 6),
        "threshold": 0.05,
        "measured_str": f"{off['tilt_drift_max_deg']:.3f} vs {v05_ref['tilt_drift_max_deg']['mean']:.3f} deg (diff={tilt_diff:.4f} deg)",
        "threshold_str": "<= 0.050 deg",
        "pass": tilt_diff <= 0.05,
    })

    pitch_diff_pp = abs(off["pitch_1p5_3p0_welch_pct"] - v05_ref["pitch_1p5_3p0_welch_pct"]["mean"])
    gates.append({
        "group": "P0",
        "id": "P0_off_pitch_positive_ctrl",
        "criterion": "OFF 俯仰 1.5-3.0 Hz 占比与 VS-1 V05 差 <= 3 pp 且 > 53% (阳性对照)",
        "measured": {"off_pct": off["pitch_1p5_3p0_welch_pct"], "diff_pp": round(pitch_diff_pp, 4)},
        "threshold": {"diff_pp_max": 3.0, "min_pct": 53.0},
        "measured_str": f"{off['pitch_1p5_3p0_welch_pct']:.2f}% vs {v05_ref['pitch_1p5_3p0_welch_pct']['mean']:.2f}% (diff={pitch_diff_pp:.2f} pp)",
        "threshold_str": "diff <= 3.00 pp & > 53.00%",
        "pass": (pitch_diff_pp <= 3.0) and (off["pitch_1p5_3p0_welch_pct"] > 53.0),
    })

    # P1: Accuracy (V2, 3-run mean vs VS-1 C0 mean)
    gates.append({
        "group": "P1",
        "id": "P1_v2_4dof_z",
        "criterion": "V2 4-DoF Z 均值 <= 1.30 m",
        "measured": v2["yaw4dof_z_rmse_m"]["mean"],
        "threshold": 1.30,
        "measured_str": f"{v2['yaw4dof_z_rmse_m']['mean']:.4f} m",
        "threshold_str": "<= 1.3000 m",
        "pass": v2["yaw4dof_z_rmse_m"]["mean"] <= 1.30,
    })

    rpe_lim = 1.05 * c0_ref["rpe_100m_m"]["mean"]
    gates.append({
        "group": "P1",
        "id": "P1_v2_rpe_100m",
        "criterion": "V2 100 m RPE 均值 <= 1.05 x VS-1 C0 均值",
        "measured": v2["rpe_100m_m"]["mean"],
        "threshold": round(rpe_lim, 6),
        "measured_str": f"{v2['rpe_100m_m']['mean']:.4f} m",
        "threshold_str": f"<= {rpe_lim:.4f} m (1.05 x {c0_ref['rpe_100m_m']['mean']:.4f})",
        "pass": v2["rpe_100m_m"]["mean"] <= rpe_lim,
    })

    xy_lim = 1.10 * c0_ref["yaw4dof_xy_rmse_m"]["mean"]
    gates.append({
        "group": "P1",
        "id": "P1_v2_4dof_xy",
        "criterion": "V2 4-DoF XY 均值 <= 1.10 x VS-1 C0 均值",
        "measured": v2["yaw4dof_xy_rmse_m"]["mean"],
        "threshold": round(xy_lim, 6),
        "measured_str": f"{v2['yaw4dof_xy_rmse_m']['mean']:.4f} m",
        "threshold_str": f"<= {xy_lim:.4f} m (1.10 x {c0_ref['yaw4dof_xy_rmse_m']['mean']:.4f})",
        "pass": v2["yaw4dof_xy_rmse_m"]["mean"] <= xy_lim,
    })

    # P2: Stability proxy (V2)
    v2_roll = v2["roll_1p5_3p0_welch_pct"]["mean"]
    v2_pitch = v2["pitch_1p5_3p0_welch_pct"]["mean"]
    gates.append({
        "group": "P2",
        "id": "P2_v2_roll_pitch_1p5_3p0",
        "criterion": "V2 横滚/俯仰 1.5-3.0 Hz 功率占比均值均 <= 45%",
        "measured": {"roll_pct": v2_roll, "pitch_pct": v2_pitch},
        "threshold": 45.0,
        "measured_str": f"roll={v2_roll:.2f}%, pitch={v2_pitch:.2f}%",
        "threshold_str": "both <= 45.00%",
        "pass": (v2_roll <= 45.0) and (v2_pitch <= 45.0),
    })

    gates.append({
        "group": "P2",
        "id": "P2_v2_drot_mean",
        "criterion": "V2 ||drot|| 均值 <= 0.035 deg",
        "measured": v2["drot_mean_deg"]["mean"],
        "threshold": 0.035,
        "measured_str": f"{v2['drot_mean_deg']['mean']:.5f} deg",
        "threshold_str": "<= 0.03500 deg",
        "pass": v2["drot_mean_deg"]["mean"] <= 0.035,
    })

    v2_tilts = v2["tilt_drift_max_deg"]["values"]
    gates.append({
        "group": "P2",
        "id": "P2_v2_tilt_drift_max_all",
        "criterion": "V2 tilt_drift_max <= 1.0 deg (3/3)",
        "measured": v2_tilts,
        "threshold": 1.0,
        "measured_str": ", ".join(f"{t:.3f} deg" for t in v2_tilts),
        "threshold_str": "all <= 1.000 deg",
        "pass": all(t <= 1.0 for t in v2_tilts),
    })

    # P3: Stress
    xw3_tilts = x2_w3["tilt_drift_max_deg"]["values"]
    gates.append({
        "group": "P3",
        "id": "P3_X2_W3_all",
        "criterion": "X2_W3 Beltway1 3/3 不失控 (tilt_drift_max <= 5.0 deg)",
        "measured": xw3_tilts,
        "threshold": 5.0,
        "measured_str": ", ".join(f"{t:.3f} deg" for t in xw3_tilts),
        "threshold_str": "all <= 5.000 deg",
        "pass": all(t <= 5.0 for t in xw3_tilts),
    })

    xpg_drots = x2_pg_w3["drot_max_after_10s_deg"]["values"]
    gates.append({
        "group": "P3",
        "id": "P3_X2_PG_W3_all",
        "criterion": "X2_PG_W3 PG1 3/3 不失控 (t>=10s max||drot|| <= 1.0 deg)",
        "measured": xpg_drots,
        "threshold": 1.0,
        "measured_str": ", ".join(f"{d:.4f} deg" for d in xpg_drots),
        "threshold_str": "all <= 1.0000 deg",
        "pass": all(d <= 1.0 for d in xpg_drots),
    })

    xa15_tilt = x2_a15["tilt_drift_max_deg"]
    gates.append({
        "group": "P3",
        "id": "P3_X2_A15_margin",
        "criterion": "X2_A15 不失控 (tilt_drift_max <= 5.0 deg, 裕度 >= 3x)",
        "measured": xa15_tilt,
        "threshold": 5.0,
        "measured_str": f"{xa15_tilt:.3f} deg",
        "threshold_str": "<= 5.000 deg",
        "pass": xa15_tilt <= 5.0,
    })

    # P4: PG1 (V2_PG 3-run mean vs VS-1 C0_PG mean)
    pg_rpe_lim = 1.15 * c0_pg_ref["rpe_100m_m"]["mean"]
    gates.append({
        "group": "P4",
        "id": "P4_v2_pg_rpe_100m",
        "criterion": "V2_PG 100 m RPE 均值 <= 1.15 x VS-1 C0_PG 均值",
        "measured": v2_pg["rpe_100m_m"]["mean"],
        "threshold": round(pg_rpe_lim, 6),
        "measured_str": f"{v2_pg['rpe_100m_m']['mean']:.4f} m",
        "threshold_str": f"<= {pg_rpe_lim:.4f} m (1.15 x {c0_pg_ref['rpe_100m_m']['mean']:.4f})",
        "pass": v2_pg["rpe_100m_m"]["mean"] <= pg_rpe_lim,
    })

    pg_f100_lim = 2.0 * c0_pg_ref["rpe_first_0_100m_m"]["mean"]
    gates.append({
        "group": "P4",
        "id": "P4_v2_pg_first_0_100m_rpe",
        "criterion": "V2_PG 首段 0-100 m RPE 均值 <= 2.0 x VS-1 C0_PG 首段均值",
        "measured": v2_pg["rpe_first_0_100m_m"]["mean"],
        "threshold": round(pg_f100_lim, 6),
        "measured_str": f"{v2_pg['rpe_first_0_100m_m']['mean']:.4f} m",
        "threshold_str": f"<= {pg_f100_lim:.4f} m (2.0 x {c0_pg_ref['rpe_first_0_100m_m']['mean']:.4f})",
        "pass": v2_pg["rpe_first_0_100m_m"]["mean"] <= pg_f100_lim,
    })

    pg_z_lim = c0_pg_ref["yaw4dof_z_rmse_m"]["mean"]
    gates.append({
        "group": "P4",
        "id": "P4_v2_pg_4dof_z",
        "criterion": "V2_PG 4-DoF Z 均值 <= VS-1 C0_PG 均值",
        "measured": v2_pg["yaw4dof_z_rmse_m"]["mean"],
        "threshold": round(pg_z_lim, 6),
        "measured_str": f"{v2_pg['yaw4dof_z_rmse_m']['mean']:.4f} m",
        "threshold_str": f"<= {pg_z_lim:.4f} m",
        "pass": v2_pg["yaw4dof_z_rmse_m"]["mean"] <= pg_z_lim,
    })

    # P3 alpha sweep report
    alpha_sweep = []
    for alpha_val, cname in [(0.05, "V2"), (0.15, "X2_A15"), (0.25, "X2_A25")]:
        s = configs_data[cname]["summary"]
        tilt_val = s["tilt_drift_max_deg"]["max"] if cname == "V2" else s["tilt_drift_max_deg"]["mean"]
        alpha_sweep.append({
            "name": cname,
            "alpha": alpha_val,
            "tilt_drift_max_deg": tilt_val,
            "diverged": tilt_val > 5.0,
            "yaw4dof_z_rmse_m": s["yaw4dof_z_rmse_m"]["mean"],
            "rpe_100m_m": s["rpe_100m_m"]["mean"],
            "roll_1p5_3p0_welch_pct": s["roll_1p5_3p0_welch_pct"]["mean"],
            "pitch_1p5_3p0_welch_pct": s["pitch_1p5_3p0_welch_pct"]["mean"],
            "drot_mean_deg": s["drot_mean_deg"]["mean"],
        })

    # Ablation & reference summary table
    def make_row(name: str, seq: str, n_reps: int, s: Dict[str, Any]) -> Dict[str, Any]:
        return {
            "name": name,
            "seq": seq,
            "n_reps": n_reps,
            "yaw4dof_z_rmse_m": s["yaw4dof_z_rmse_m"]["mean"],
            "yaw4dof_xy_rmse_m": s["yaw4dof_xy_rmse_m"]["mean"],
            "rpe_100m_m": s["rpe_100m_m"]["mean"],
            "rpe_first_0_100m_m": s["rpe_first_0_100m_m"]["mean"],
            "roll_1p5_3p0_welch_pct": s["roll_1p5_3p0_welch_pct"]["mean"],
            "pitch_1p5_3p0_welch_pct": s["pitch_1p5_3p0_welch_pct"]["mean"],
            "drot_mean_deg": s["drot_mean_deg"]["mean"],
            "tilt_drift_max_deg": s["tilt_drift_max_deg"]["max"],
            "drot_max_after_10s_deg": s["drot_max_after_10s_deg"]["max"],
        }

    ablation_table = [
        make_row("C0 (VS-1)", "Beltway1", 3, c0_ref),
        make_row("V05 (VS-1)", "Beltway1", 3, v05_ref),
        make_row("OFF", "Beltway1", 1, configs_data["OFF"]["summary"]),
        make_row("MK", "Beltway1", 3, configs_data["MK"]["summary"]),
        make_row("V2", "Beltway1", 3, configs_data["V2"]["summary"]),
        make_row("X2_W3", "Beltway1", 3, configs_data["X2_W3"]["summary"]),
        make_row("X2_A15", "Beltway1", 1, configs_data["X2_A15"]["summary"]),
        make_row("X2_A25", "Beltway1", 1, configs_data["X2_A25"]["summary"]),
        make_row("C0_PG (VS-1)", "ParkingGarage1", 3, c0_pg_ref),
        make_row("V05_PG (VS-1)", "ParkingGarage1", 3, v05_pg_ref),
        make_row("MK_PG", "ParkingGarage1", 1, configs_data["MK_PG"]["summary"]),
        make_row("INIT_PG", "ParkingGarage1", 1, configs_data["INIT_PG"]["summary"]),
        make_row("V2_PG", "ParkingGarage1", 3, configs_data["V2_PG"]["summary"]),
        make_row("X2_PG_W3", "ParkingGarage1", 3, configs_data["X2_PG_W3"]["summary"]),
    ]

    failed_gates = [g["id"] for g in gates if not g["pass"]]
    overall_verdict = "PASS" if not failed_gates else "FAIL"

    verdict = {
        "host": "9950x",
        "prelock_spec": "experiments/vag-stable/prelock/PRELOCK_VS2.md",
        "prelock_sha256": prelock_sha_str,
        "binary_sha256": binary_sha_str,
        "gt_cal": args.gt_cal,
        "vs1_reference_verdict": str(args.vs1_verdict),
        "overall_verdict": overall_verdict,
        "failed_gates": failed_gates,
        "gates": gates,
        "p3_alpha_sweep": alpha_sweep,
        "ablation_table": ablation_table,
        "configs": configs_data,
    }

    args.verdict_json.parent.mkdir(parents=True, exist_ok=True)
    args.verdict_json.write_text(json.dumps(verdict, indent=2, ensure_ascii=False) + "\n")
    args.summary_md.write_text(build_summary_md(verdict) + "\n")
    print(f"Overall verdict: {overall_verdict} (failed={failed_gates})")
    print(f"Wrote {args.verdict_json} and {args.summary_md}")


if __name__ == "__main__":
    main()
