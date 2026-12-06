#!/usr/bin/env python3
"""VS-4 pre-registered criteria judge (LOCKED PRELOCK_VS4.md).

Host: 9950x (container lio-lab, /project).
Locked PRELOCK_VS4.md sha256: dfe1be07ac418abbcb1ca6fdc8f800f28e5bd3d54c5d470241736a2496da1409.
Adapted from /project/scripts/vs3/judge_vs3.py (not overwritten).
Reuses evaluation functions from /project/scripts/vs1/judge_vs1.py (not overwritten).
Baselines: same-batch, same-build (ws_vs2) C0 and C0_PG 3-run means.
"""
import argparse
import hashlib
import json
import os
import pathlib
import re
import sys
from typing import Any, Dict, List

os.environ.setdefault("OMP_NUM_THREADS", "4")

PROJECT_ROOT = pathlib.Path("/project")
sys.path.insert(0, str(PROJECT_ROOT / "scripts/vs1"))
import judge_vs1 as j1  # noqa: E402

DEFAULT_VS4_ROOT = PROJECT_ROOT / "outputs/vs4"
PRELOCK_MD = PROJECT_ROOT / "experiments/vag-stable/prelock/PRELOCK_VS4.md"
PRELOCK_SHA = PROJECT_ROOT / "experiments/vag-stable/prelock/PRELOCK_VS4.sha256"
BINARY_SHA = DEFAULT_VS4_ROOT / "binary.sha256"

EXPECTED_CONFIGS = [
    ("C0",        "Beltway1",       3),
    ("V2",        "Beltway1",       3),
    ("V7",        "Beltway1",       3),
    ("C0_PG",     "ParkingGarage1", 3),
    ("V7_PG",     "ParkingGarage1", 3),
    ("X7_A15",    "Beltway1",       1),
    ("X7_PG_A15", "ParkingGarage1", 1),
]
TOTAL_EXPECTED_RUNS = sum(n for _, _, n in EXPECTED_CONFIGS)


def parse_eff_rate(player_log: pathlib.Path):
    if not player_log.exists():
        return None
    rates = re.findall(r"eff_rate=([0-9.]+)x", player_log.read_text(errors="ignore"))
    return float(rates[-1]) if rates else None


def parse_vag_log_line(fastlio_log: pathlib.Path):
    if not fastlio_log.exists():
        return None
    for line in fastlio_log.read_text(errors="ignore").splitlines():
        if "[VAG] Enabled:" in line:
            return line.strip()
    return None


def verify_prelock():
    sha_line = PRELOCK_SHA.read_text().strip() if PRELOCK_SHA.exists() else "MISSING"
    expected_hash = sha_line.split()[0] if sha_line != "MISSING" else "MISSING"
    actual_hash = hashlib.sha256(PRELOCK_MD.read_bytes()).hexdigest() if PRELOCK_MD.exists() else "MISSING"
    return {
        "prelock_sha_line": sha_line,
        "expected_hash": expected_hash,
        "actual_hash": actual_hash,
        "match": (expected_hash == actual_hash and expected_hash != "MISSING"),
    }


def build_summary_md(verdict: Dict[str, Any]) -> str:
    lines = []
    lines.append("# VS-4 判定报告（PRELOCK_VS4.md 锁定口径，W=7 单因素确认）")
    lines.append("")
    lines.append("- **主机**: 9950x（容器 `lio-lab`，`/project`）")
    lines.append(f"- **预锁校验**: `{verdict['prelock_sha256']}` (match={verdict['prelock_match']})")
    lines.append(f"- **二进制校验**: `{verdict['binary_sha256']}`")
    lines.append(f"- **外参口径**: `--gt-cal {verdict['gt_cal']}`")
    lines.append("- **基线来源**: 本批同构建（`ws_vs2`）C0 / C0_PG 3 次均值")
    lines.append("- **同批 V2 对照**: 仅报告（不参与判定）")
    lines.append(f"- **总判定**: **{verdict['overall_verdict']}**")
    if verdict["failed_gates"]:
        lines.append(f"- **未通过项**: {', '.join(verdict['failed_gates'])}")
    lines.append("")

    lines.append("## 锁定判据逐项结果（资格门 / P1 / P2 / P3 / P4）")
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

    v2_ctrl = verdict["v2_control"]
    lines.append("## 同批 V2 对照（仅报告）")
    lines.append("")
    roll_v2_vals = ", ".join(f"{x:.2f}%" for x in v2_ctrl["roll_1p5_3p0_welch_pct_values"])
    pitch_v2_vals = ", ".join(f"{x:.2f}%" for x in v2_ctrl["pitch_1p5_3p0_welch_pct_values"])
    lines.append(f"- **V2 Roll 1.5–3.0 Hz**: 均值 {v2_ctrl['roll_1p5_3p0_welch_pct_mean']:.2f}% (逐次: {roll_v2_vals})")
    lines.append(f"- **V2 Pitch 1.5–3.0 Hz**: 均值 {v2_ctrl['pitch_1p5_3p0_welch_pct_mean']:.2f}% (逐次: {pitch_v2_vals})")
    lines.append(
        f"- **V2 4-DoF Z / XY / 100 m RPE / drot_mean / tilt_max**: "
        f"{v2_ctrl['yaw4dof_z_rmse_m_mean']:.4f} m / {v2_ctrl['yaw4dof_xy_rmse_m_mean']:.4f} m / "
        f"{v2_ctrl['rpe_100m_m_mean']:.4f} m / {v2_ctrl['drot_mean_deg_mean']:.5f}° / "
        f"{v2_ctrl['tilt_drift_max_deg_max']:.3f}°"
    )
    lines.append("")

    lines.append("## 同批同构建各配置汇总（均值；tilt/drot_max 为最大值）")
    lines.append("")
    lines.append(
        "| 配置 | 序列 | n | 4-DoF Z (m) | 4-DoF XY (m) | 100 m RPE (m) | 首段 0–100 m RPE (m) | "
        "Roll 1.5–3 Hz (%) | Pitch 1.5–3 Hz (%) | drot_mean (°) | tilt_drift_max (°) | max‖Δrot‖(t≥10s, °) |"
    )
    lines.append("| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |")
    for row in verdict["summary_table"]:
        lines.append(
            f"| {row['name']} | {row['seq']} | {row['n_reps']} | {row['yaw4dof_z_rmse_m']:.4f} | "
            f"{row['yaw4dof_xy_rmse_m']:.4f} | {row['rpe_100m_m']:.4f} | {row['rpe_first_0_100m_m']:.4f} | "
            f"{row['roll_1p5_3p0_welch_pct']:.2f} | {row['pitch_1p5_3p0_welch_pct']:.2f} | "
            f"{row['drot_mean_deg']:.5f} | {row['tilt_drift_max_deg']:.3f} | {row['drot_max_after_10s_deg']:.4f} |"
        )
    lines.append("")

    lines.append("## 逐次运行明细（资格门与关键指标）")
    lines.append("")
    lines.append(
        "| 配置 | rep | eff_rate | coverage (%) | 4-DoF Z (m) | 4-DoF XY (m) | 100 m RPE (m) | "
        "首段 0–100 m RPE (m) | Roll 1.5–3 Hz (%) | Pitch 1.5–3 Hz (%) | drot_mean (°) | tilt_drift_max (°) | max‖Δrot‖(t≥10s, °) |"
    )
    lines.append("| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |")
    for name, _seq, _n in EXPECTED_CONFIGS:
        for idx, r in enumerate(verdict["configs"][name]["reps"], 1):
            eff_s = f"{r['eff_rate']:.3f}x" if r.get("eff_rate") is not None else "N/A"
            cov_s = f"{r['coverage_pct']:.2f}" if r.get("coverage_pct") is not None else "N/A"
            lines.append(
                f"| {name} | rep{idx} | {eff_s} | {cov_s} | {r['yaw4dof_z_rmse_m']:.4f} | "
                f"{r['yaw4dof_xy_rmse_m']:.4f} | {r['rpe_100m_m']:.4f} | {r['rpe_first_0_100m_m']:.4f} | "
                f"{r['roll_1p5_3p0_welch_pct']:.2f} | {r['pitch_1p5_3p0_welch_pct']:.2f} | "
                f"{r['drot_mean_deg']:.5f} | {r['tilt_drift_max_deg']:.3f} | {r['drot_max_after_10s_deg']:.4f} |"
            )
    lines.append("")
    return "\n".join(lines)


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--vs4-root", type=pathlib.Path, default=DEFAULT_VS4_ROOT)
    p.add_argument("--gt-cal", choices=["none", "odyssey"], default="odyssey")
    p.add_argument("--verdict-json", type=pathlib.Path, default=DEFAULT_VS4_ROOT / "verdict.json")
    p.add_argument("--summary-md", type=pathlib.Path, default=DEFAULT_VS4_ROOT / "verdict_summary.md")
    args = p.parse_args()

    prelock_info = verify_prelock()
    if not prelock_info["match"]:
        raise RuntimeError(f"PRELOCK_VS4 sha256 mismatch: {prelock_info}")

    binary_sha_str = BINARY_SHA.read_text().strip() if BINARY_SHA.exists() else "MISSING"

    configs_data: Dict[str, Any] = {}
    all_eff_rates = []
    all_coverages = []
    vel_win_checks = []
    for name, seq, expected_reps in EXPECTED_CONFIGS:
        reps = []
        for k in range(1, expected_reps + 1):
            rdir = args.vs4_root / name / f"rep{k}"
            rec = j1.eval_rep(seq, rdir, gt_cal=args.gt_cal)
            eff = parse_eff_rate(rdir / "player.log")
            ev = json.loads((rdir / "eval.json").read_text()) if (rdir / "eval.json").exists() else {}
            cov = ev.get("coverage_pct")
            vag_line = parse_vag_log_line(rdir / "fastlio2.log")
            rec["eff_rate"] = eff
            rec["coverage_pct"] = cov
            rec["vag_log_line"] = vag_line
            all_eff_rates.append((f"{name}_rep{k}", eff))
            all_coverages.append((f"{name}_rep{k}", cov))
            if name in ("V7", "V7_PG", "X7_A15", "X7_PG_A15"):
                vel_win_checks.append((f"{name}_rep{k}", bool(vag_line and "vel_win=7" in vag_line)))
            elif name == "V2":
                vel_win_checks.append((f"{name}_rep{k}", bool(vag_line and "vel_win=5" in vag_line)))
            reps.append(rec)
        configs_data[name] = {
            "seq": seq,
            "n_reps": len(reps),
            "reps": reps,
            "summary": j1.agg_stats(reps, j1.AGG_KEYS),
        }

    c0 = configs_data["C0"]["summary"]
    v2 = configs_data["V2"]["summary"]
    v7 = configs_data["V7"]["summary"]
    c0_pg = configs_data["C0_PG"]["summary"]
    v7_pg = configs_data["V7_PG"]["summary"]
    x7_a15 = configs_data["X7_A15"]["summary"]
    x7_pg_a15 = configs_data["X7_PG_A15"]["summary"]

    gates: List[Dict[str, Any]] = []

    # Eligibility gate (same as VS-3: eff_rate >= 1.45x, coverage >= 99.5%)
    eff_vals = [v for _, v in all_eff_rates if v is not None]
    min_eff = min(eff_vals) if len(eff_vals) == TOTAL_EXPECTED_RUNS else None
    cov_vals = [float(v) for _, v in all_coverages if v is not None]
    min_cov = min(cov_vals) if len(cov_vals) == TOTAL_EXPECTED_RUNS else None
    elig_pass = (
        min_eff is not None and min_eff >= 1.45
        and min_cov is not None and min_cov >= 99.5
    )
    gates.append({
        "group": "ELIG",
        "id": "ELIG_rate_and_coverage",
        "criterion": f"{TOTAL_EXPECTED_RUNS} 次运行 eff_rate >= 1.45x 且 coverage >= 99.5%",
        "measured": {"min_eff_rate": min_eff, "min_coverage_pct": min_cov, "n_runs": len(eff_vals)},
        "threshold": {"eff_rate_min": 1.45, "coverage_pct_min": 99.5},
        "measured_str": (
            f"min eff={min_eff:.3f}x, min cov={min_cov:.2f}% ({len(eff_vals)}/{TOTAL_EXPECTED_RUNS})"
            if (min_eff is not None and min_cov is not None) else "MISSING"
        ),
        "threshold_str": "eff >= 1.45x & cov >= 99.5%",
        "pass": elig_pass,
    })

    # P1: Beltway1 V7 (3-run mean, baseline = same-batch C0 mean)
    gates.append({
        "group": "P1",
        "id": "P1_v7_4dof_z",
        "criterion": "V7 4-DoF Z 均值 <= 1.30 m",
        "measured": v7["yaw4dof_z_rmse_m"]["mean"],
        "threshold": 1.30,
        "measured_str": f"{v7['yaw4dof_z_rmse_m']['mean']:.4f} m",
        "threshold_str": "<= 1.3000 m",
        "pass": v7["yaw4dof_z_rmse_m"]["mean"] <= 1.30,
    })

    rpe_lim = 1.05 * c0["rpe_100m_m"]["mean"]
    rpe_ratio = v7["rpe_100m_m"]["mean"] / c0["rpe_100m_m"]["mean"]
    gates.append({
        "group": "P1",
        "id": "P1_v7_rpe_100m",
        "criterion": "V7 100 m RPE 均值 <= 1.05 x 本批 C0 均值",
        "measured": v7["rpe_100m_m"]["mean"],
        "ratio": round(rpe_ratio, 6),
        "baseline_c0": c0["rpe_100m_m"]["mean"],
        "threshold": round(rpe_lim, 6),
        "measured_str": f"{v7['rpe_100m_m']['mean']:.4f} m ({rpe_ratio:.4f}x C0)",
        "threshold_str": f"<= {rpe_lim:.4f} m (1.05 x {c0['rpe_100m_m']['mean']:.4f})",
        "pass": v7["rpe_100m_m"]["mean"] <= rpe_lim,
    })

    xy_lim = 1.10 * c0["yaw4dof_xy_rmse_m"]["mean"]
    xy_ratio = v7["yaw4dof_xy_rmse_m"]["mean"] / c0["yaw4dof_xy_rmse_m"]["mean"]
    gates.append({
        "group": "P1",
        "id": "P1_v7_4dof_xy",
        "criterion": "V7 4-DoF XY 均值 <= 1.10 x 本批 C0 均值",
        "measured": v7["yaw4dof_xy_rmse_m"]["mean"],
        "ratio": round(xy_ratio, 6),
        "baseline_c0": c0["yaw4dof_xy_rmse_m"]["mean"],
        "threshold": round(xy_lim, 6),
        "measured_str": f"{v7['yaw4dof_xy_rmse_m']['mean']:.4f} m ({xy_ratio:.4f}x C0)",
        "threshold_str": f"<= {xy_lim:.4f} m (1.10 x {c0['yaw4dof_xy_rmse_m']['mean']:.4f})",
        "pass": v7["yaw4dof_xy_rmse_m"]["mean"] <= xy_lim,
    })

    # P2: Beltway1 V7 stability proxy (Welch 256, Hann, 50%, v_gt >= 0.5 m/s)
    # PRELOCK_VS4: roll & pitch 1.5-3.0 Hz <= 45%, AND all 3 reps <= 45%
    v7_roll_mean = v7["roll_1p5_3p0_welch_pct"]["mean"]
    v7_pitch_mean = v7["pitch_1p5_3p0_welch_pct"]["mean"]
    v7_roll_vals = v7["roll_1p5_3p0_welch_pct"]["values"]
    v7_pitch_vals = v7["pitch_1p5_3p0_welch_pct"]["values"]
    p2_band_pass = (
        v7_roll_mean <= 45.0
        and v7_pitch_mean <= 45.0
        and all(x <= 45.0 for x in v7_roll_vals)
        and all(x <= 45.0 for x in v7_pitch_vals)
    )
    roll_vals_str = ",".join(f"{x:.2f}" for x in v7_roll_vals)
    pitch_vals_str = ",".join(f"{x:.2f}" for x in v7_pitch_vals)
    gates.append({
        "group": "P2",
        "id": "P2_v7_roll_pitch_1p5_3p0",
        "criterion": "V7 横滚/俯仰 1.5-3.0 Hz 占比均值及 3/3 单次均 <= 45%",
        "measured": {
            "roll_mean_pct": v7_roll_mean,
            "pitch_mean_pct": v7_pitch_mean,
            "roll_values_pct": v7_roll_vals,
            "pitch_values_pct": v7_pitch_vals,
        },
        "threshold": 45.0,
        "measured_str": f"roll={v7_roll_mean:.2f}% ({roll_vals_str}), pitch={v7_pitch_mean:.2f}% ({pitch_vals_str})",
        "threshold_str": "mean & 3/3 all <= 45.00%",
        "pass": p2_band_pass,
    })

    gates.append({
        "group": "P2",
        "id": "P2_v7_drot_mean",
        "criterion": "V7 ||drot|| 均值 <= 0.035 deg",
        "measured": v7["drot_mean_deg"]["mean"],
        "threshold": 0.035,
        "measured_str": f"{v7['drot_mean_deg']['mean']:.5f} deg",
        "threshold_str": "<= 0.03500 deg",
        "pass": v7["drot_mean_deg"]["mean"] <= 0.035,
    })

    v7_tilts = v7["tilt_drift_max_deg"]["values"]
    gates.append({
        "group": "P2",
        "id": "P2_v7_tilt_drift_max_all",
        "criterion": "V7 tilt_drift_max <= 1.0 deg (3/3)",
        "measured": v7_tilts,
        "threshold": 1.0,
        "measured_str": ", ".join(f"{t:.3f} deg" for t in v7_tilts),
        "threshold_str": "all <= 1.000 deg",
        "pass": all(t <= 1.0 for t in v7_tilts),
    })

    # P3: Stress tests (X7_A15 x 1, X7_PG_A15 x 1)
    x7_tilt = x7_a15["tilt_drift_max_deg"]["max"]
    gates.append({
        "group": "P3",
        "id": "P3_X7_A15_tilt_drift_max",
        "criterion": "X7_A15 Beltway1 tilt_drift_max <= 5.0 deg",
        "measured": x7_tilt,
        "threshold": 5.0,
        "measured_str": f"{x7_tilt:.3f} deg",
        "threshold_str": "<= 5.000 deg",
        "pass": x7_tilt <= 5.0,
    })

    x7_pg_drot = x7_pg_a15["drot_max_after_10s_deg"]["max"]
    gates.append({
        "group": "P3",
        "id": "P3_X7_PG_A15_drot_max_after_10s",
        "criterion": "X7_PG_A15 PG1 t>=10s max||drot|| <= 1.0 deg",
        "measured": x7_pg_drot,
        "threshold": 1.0,
        "measured_str": f"{x7_pg_drot:.4f} deg",
        "threshold_str": "<= 1.0000 deg",
        "pass": x7_pg_drot <= 1.0,
    })

    # P4: PG1 V7_PG (3-run mean, baseline = same-batch C0_PG mean)
    pg_rpe_lim = 1.15 * c0_pg["rpe_100m_m"]["mean"]
    pg_rpe_ratio = v7_pg["rpe_100m_m"]["mean"] / c0_pg["rpe_100m_m"]["mean"]
    gates.append({
        "group": "P4",
        "id": "P4_v7_pg_rpe_100m",
        "criterion": "V7_PG 100 m RPE 均值 <= 1.15 x 本批 C0_PG 均值",
        "measured": v7_pg["rpe_100m_m"]["mean"],
        "ratio": round(pg_rpe_ratio, 6),
        "baseline_c0_pg": c0_pg["rpe_100m_m"]["mean"],
        "threshold": round(pg_rpe_lim, 6),
        "measured_str": f"{v7_pg['rpe_100m_m']['mean']:.4f} m ({pg_rpe_ratio:.4f}x C0_PG)",
        "threshold_str": f"<= {pg_rpe_lim:.4f} m (1.15 x {c0_pg['rpe_100m_m']['mean']:.4f})",
        "pass": v7_pg["rpe_100m_m"]["mean"] <= pg_rpe_lim,
    })

    pg_f100_lim = 2.0 * c0_pg["rpe_first_0_100m_m"]["mean"]
    pg_f100_ratio = v7_pg["rpe_first_0_100m_m"]["mean"] / c0_pg["rpe_first_0_100m_m"]["mean"]
    gates.append({
        "group": "P4",
        "id": "P4_v7_pg_first_0_100m_rpe",
        "criterion": "V7_PG 首段 0-100 m RPE 均值 <= 2.0 x 本批 C0_PG 首段均值",
        "measured": v7_pg["rpe_first_0_100m_m"]["mean"],
        "ratio": round(pg_f100_ratio, 6),
        "baseline_c0_pg": c0_pg["rpe_first_0_100m_m"]["mean"],
        "threshold": round(pg_f100_lim, 6),
        "measured_str": f"{v7_pg['rpe_first_0_100m_m']['mean']:.4f} m ({pg_f100_ratio:.4f}x C0_PG)",
        "threshold_str": f"<= {pg_f100_lim:.4f} m (2.0 x {c0_pg['rpe_first_0_100m_m']['mean']:.4f})",
        "pass": v7_pg["rpe_first_0_100m_m"]["mean"] <= pg_f100_lim,
    })

    pg_z_lim = 1.02 * c0_pg["yaw4dof_z_rmse_m"]["mean"]
    pg_z_ratio = v7_pg["yaw4dof_z_rmse_m"]["mean"] / c0_pg["yaw4dof_z_rmse_m"]["mean"]
    gates.append({
        "group": "P4",
        "id": "P4_v7_pg_4dof_z",
        "criterion": "V7_PG 4-DoF Z 均值 <= 1.02 x 本批 C0_PG 均值",
        "measured": v7_pg["yaw4dof_z_rmse_m"]["mean"],
        "ratio": round(pg_z_ratio, 6),
        "baseline_c0_pg": c0_pg["yaw4dof_z_rmse_m"]["mean"],
        "threshold": round(pg_z_lim, 6),
        "measured_str": f"{v7_pg['yaw4dof_z_rmse_m']['mean']:.4f} m ({pg_z_ratio:.4f}x C0_PG)",
        "threshold_str": f"<= {pg_z_lim:.4f} m (1.02 x {c0_pg['yaw4dof_z_rmse_m']['mean']:.4f})",
        "pass": v7_pg["yaw4dof_z_rmse_m"]["mean"] <= pg_z_lim,
    })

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

    summary_table = [
        make_row(name, seq, n_reps, configs_data[name]["summary"])
        for name, seq, n_reps in EXPECTED_CONFIGS
    ]

    v2_control = {
        "roll_1p5_3p0_welch_pct_mean": v2["roll_1p5_3p0_welch_pct"]["mean"],
        "roll_1p5_3p0_welch_pct_values": v2["roll_1p5_3p0_welch_pct"]["values"],
        "pitch_1p5_3p0_welch_pct_mean": v2["pitch_1p5_3p0_welch_pct"]["mean"],
        "pitch_1p5_3p0_welch_pct_values": v2["pitch_1p5_3p0_welch_pct"]["values"],
        "yaw4dof_z_rmse_m_mean": v2["yaw4dof_z_rmse_m"]["mean"],
        "yaw4dof_xy_rmse_m_mean": v2["yaw4dof_xy_rmse_m"]["mean"],
        "rpe_100m_m_mean": v2["rpe_100m_m"]["mean"],
        "drot_mean_deg_mean": v2["drot_mean_deg"]["mean"],
        "tilt_drift_max_deg_max": v2["tilt_drift_max_deg"]["max"],
    }

    failed_gates = [g["id"] for g in gates if not g["pass"]]
    overall_verdict = "PASS" if not failed_gates else "FAIL"

    verdict = {
        "host": "9950x",
        "prelock_spec": "experiments/vag-stable/prelock/PRELOCK_VS4.md",
        "prelock_sha256": prelock_info["prelock_sha_line"],
        "prelock_match": prelock_info["match"],
        "binary_sha256": binary_sha_str,
        "gt_cal": args.gt_cal,
        "baseline_source": "same_batch_ws_vs2",
        "vel_win_runtime_checks": dict(vel_win_checks),
        "all_vel_win_verified": all(ok for _, ok in vel_win_checks),
        "overall_verdict": overall_verdict,
        "failed_gates": failed_gates,
        "gates": gates,
        "v2_control": v2_control,
        "summary_table": summary_table,
        "configs": configs_data,
    }

    args.verdict_json.parent.mkdir(parents=True, exist_ok=True)
    args.verdict_json.write_text(json.dumps(verdict, indent=2, ensure_ascii=False) + "\n")
    args.summary_md.write_text(build_summary_md(verdict) + "\n")
    print(f"Overall verdict: {overall_verdict} (failed={failed_gates})")
    print(f"All vel_win verified: {verdict['all_vel_win_verified']}")
    print(f"Wrote {args.verdict_json} and {args.summary_md}")


if __name__ == "__main__":
    main()
