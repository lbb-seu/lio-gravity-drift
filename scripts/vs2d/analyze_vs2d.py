#!/usr/bin/env python3
"""VS-2D diagnostic analysis script (read-only on VS-1/VS-2, writes outputs/vs2d/summary.{json,md}).

Host: 9950x (container lio-lab, /project).
Reuses exact evaluation functions from /project/scripts/vs1/judge_vs1.py (not overwritten).
"""
import datetime
import json
import math
import os
import pathlib
import sys
from typing import Any, Dict, List, Tuple

os.environ["OMP_NUM_THREADS"] = "4"

import numpy as np

REPO = pathlib.Path("/project")
sys.path.insert(0, str(REPO / "scripts/vs1"))
import judge_vs1 as j1  # noqa: E402

VS2D_ROOT = REPO / "outputs/vs2d"
VS1_VERDICT = REPO / "outputs/vs1/verdict.json"
VS2_VERDICT = REPO / "outputs/vs2/verdict.json"

GROUPS = [
    ("C0",  "ws_e1",  "configs/step1/C0_base.yaml"),
    ("V05", "ws_e1",  "configs/vs1/V05_rep1.yaml"),
    ("OFF", "ws_vs2", "configs/vs2/OFF_rep1.yaml"),
    ("V2",  "ws_vs2", "configs/vs2/V2_rep1.yaml"),
]

METRICS = [
    "yaw4dof_xy_rmse_m",
    "yaw4dof_z_rmse_m",
    "rpe_100m_m",
    "tilt_drift_max_deg",
    "pitch_1p5_3p0_welch_pct",
    "roll_1p5_3p0_welch_pct",
    "drot_mean_deg",
    "se3_ate_rmse_m",
    "yaw_drift_end_deg",
    "abs_yaw_drift_end_deg",
]


def pearson_linreg(x: List[float], y: List[float]) -> Dict[str, Any]:
    xa = np.asarray(x, dtype=float)
    ya = np.asarray(y, dtype=float)
    n = len(xa)
    if n < 2 or np.std(xa) == 0 or np.std(ya) == 0:
        return {"n": n, "r": None, "r2": None, "slope": None, "intercept": None}
    r = float(np.corrcoef(xa, ya)[0, 1])
    slope, intercept = np.polyfit(xa, ya, 1)
    return {
        "n": n,
        "r": round(r, 6),
        "r2": round(r * r, 6),
        "slope": round(float(slope), 6),
        "intercept": round(float(intercept), 6),
    }


def spearman_corr(x: List[float], y: List[float]) -> float:
    xa = np.asarray(x, dtype=float)
    ya = np.asarray(y, dtype=float)
    if len(xa) < 2:
        return float("nan")
    rx = np.argsort(np.argsort(xa)).astype(float)
    ry = np.argsort(np.argsort(ya)).astype(float)
    if np.std(rx) == 0 or np.std(ry) == 0:
        return float("nan")
    return round(float(np.corrcoef(rx, ry)[0, 1]), 6)


def eval_vs2d_rep(name: str, ws: str, rep: int) -> Dict[str, Any]:
    rdir = VS2D_ROOT / name / f"rep{rep}"
    d = j1.eval_rep("Beltway1", rdir, gt_cal="odyssey")
    ev = json.loads((rdir / "eval.json").read_text())
    yaw_end = float(ev["yaw_drift_end_deg"])
    d["ws"] = ws
    d["rep"] = rep
    d["group"] = name
    d["yaw_drift_end_deg"] = yaw_end
    d["abs_yaw_drift_end_deg"] = abs(yaw_end)
    d["roll_drift_end_deg"] = float(ev["roll_drift_end_deg"])
    d["pitch_drift_end_deg"] = float(ev["pitch_drift_end_deg"])
    return d


def load_historical() -> Dict[str, Any]:
    vs1 = json.loads(VS1_VERDICT.read_text())
    vs2 = json.loads(VS2_VERDICT.read_text())
    hist = {}
    mapping = [
        ("C0",  "VS-1", vs1, "outputs/vs1/verdict.json"),
        ("V05", "VS-1", vs1, "outputs/vs1/verdict.json"),
        ("OFF", "VS-2", vs2, "outputs/vs2/verdict.json"),
        ("V2",  "VS-2", vs2, "outputs/vs2/verdict.json"),
    ]
    for name, batch_label, vdata, src_file in mapping:
        cfg = vdata["configs"][name]
        reps_ext = []
        for idx, r in enumerate(cfg["reps"], start=1):
            ev_path = pathlib.Path(r["eval_json"])
            ev = json.loads(ev_path.read_text())
            yaw_end = float(ev["yaw_drift_end_deg"])
            reps_ext.append({
                "rep": idx,
                "eval_json": str(ev_path),
                "yaw4dof_xy_rmse_m": float(r["yaw4dof_xy_rmse_m"]),
                "yaw4dof_z_rmse_m": float(r["yaw4dof_z_rmse_m"]),
                "rpe_100m_m": float(r["rpe_100m_m"]),
                "tilt_drift_max_deg": float(r["tilt_drift_max_deg"]),
                "pitch_1p5_3p0_welch_pct": float(r["pitch_1p5_3p0_welch_pct"]),
                "roll_1p5_3p0_welch_pct": float(r["roll_1p5_3p0_welch_pct"]),
                "yaw_drift_end_deg": yaw_end,
                "abs_yaw_drift_end_deg": abs(yaw_end),
            })
        hist[name] = {
            "batch": batch_label,
            "source_verdict": src_file,
            "n_reps": len(reps_ext),
            "reps": reps_ext,
            "summary": j1.agg_stats(reps_ext, [
                "yaw4dof_xy_rmse_m",
                "yaw4dof_z_rmse_m",
                "rpe_100m_m",
                "tilt_drift_max_deg",
                "pitch_1p5_3p0_welch_pct",
                "yaw_drift_end_deg",
                "abs_yaw_drift_end_deg",
            ]),
        }
    return hist


def fmt_vals(vals: List[float], digits: int = 3) -> str:
    return ", ".join(f"{v:.{digits}f}" for v in vals)


def build_md(summary: Dict[str, Any]) -> str:
    lines: List[str] = []
    lines.append("# VS-2D：XY 跨批波动诊断报告（仅诊断，不改判定、不改代码）")
    lines.append("")
    lines.append(f"- **主机**: 9950x（容器 `lio-lab`，`/project`）")
    lines.append(f"- **生成时间 (UTC)**: `{summary['generated_utc']}`")
    lines.append("- **实验设计**: 同批交错排队（`C0, V05, OFF, V2` 轮流提交 x3，共 12 次），全部使用 `Beltway1`，`SLOT_MAX=4`，回放 `1.5x`，评测口径与 VS-1/VS-2 完全一致（`--gt-cal odyssey`，Welch(256, Hann, 50%)）。")
    lines.append(f"- **批健康状态**: {summary['batch_health']['n_healthy']}/{summary['batch_health']['n_jobs']} healthy，总耗时 {summary['batch_health']['batch_wall_s']} s，load1 峰值 {summary['batch_health']['load1_peak']}，残留进程 {len(summary['batch_health']['post_leftover_procs'])}。")
    lines.append(f"- **数据来源**: `outputs/vs2d/summary.json`、`outputs/vs2d/_batch_logs/latest_health.json`、`outputs/vs1/verdict.json`、`outputs/vs2/verdict.json`。")
    lines.append("")

    # Section 1: Per-group 3 reps and mean
    lines.append("## 1. 同批各组 3 次实测值与均值（Beltway1）")
    lines.append("")
    lines.append("| 组别 | ws | 4-DoF XY (m) [rep1, rep2, rep3] | XY 均值±std (m) | 4-DoF Z 均值 (m) | 100 m RPE 均值 (m) | tilt_drift_max 均值 (°) | Pitch 1.5–3 Hz 均值 (%) | yaw_drift_end 均值 (°) |")
    lines.append("| --- | --- | --- | --- | --- | --- | --- | --- | --- |")
    for name, ws, _ in GROUPS:
        g = summary["groups"][name]["summary"]
        xy_s = g["yaw4dof_xy_rmse_m"]
        z_s = g["yaw4dof_z_rmse_m"]
        rpe_s = g["rpe_100m_m"]
        tilt_s = g["tilt_drift_max_deg"]
        pitch_s = g["pitch_1p5_3p0_welch_pct"]
        yaw_s = g["yaw_drift_end_deg"]
        lines.append(
            f"| {name} | `{ws}` | [{fmt_vals(xy_s['values'], 3)}] | {xy_s['mean']:.4f} ± {xy_s['std']:.4f} | "
            f"{z_s['mean']:.4f} | {rpe_s['mean']:.4f} | {tilt_s['mean']:.3f} | {pitch_s['mean']:.2f} | {yaw_s['mean']:.3f} |"
        )
    lines.append("")

    lines.append("### 各组全部 5 项指标逐次明细")
    lines.append("")
    lines.append("| 组别 | rep | ws | 4-DoF XY (m) | 4-DoF Z (m) | 100 m RPE (m) | tilt_drift_max (°) | Pitch 1.5–3 Hz (%) | yaw_drift_end (°) | 来源 |")
    lines.append("| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |")
    for name, ws, _ in GROUPS:
        for r in summary["groups"][name]["reps"]:
            lines.append(
                f"| {name} | rep{r['rep']} | `{ws}` | {r['yaw4dof_xy_rmse_m']:.3f} | {r['yaw4dof_z_rmse_m']:.3f} | "
                f"{r['rpe_100m_m']:.4f} | {r['tilt_drift_max_deg']:.3f} | {r['pitch_1p5_3p0_welch_pct']:.2f} | "
                f"{r['yaw_drift_end_deg']:.3f} | `outputs/vs2d/{name}/rep{r['rep']}/eval.json` |"
            )
    lines.append("")

    # Section 2: Same-batch ratios
    ratios = summary["same_batch_xy_ratios"]
    lines.append("## 2. 同批 XY 比值")
    lines.append("")
    lines.append("| 比值项 | 含义 | 同批 VS-2D 比值 | 同批分子 / 分母 (m) | 历史跨批比值 (VS-1/VS-2) |")
    lines.append("| --- | --- | --- | --- | --- |")
    for key, label, desc in [
        ("OFF_over_V05", "OFF / V05", "二进制/构建差异（开关全关 ws_vs2 vs ws_e1）"),
        ("V2_over_C0",   "V2 / C0",   "VS-2 主判据口径（P1 阈值 <= 1.10）"),
        ("V05_over_C0",  "V05 / C0",  "VS-1 主判据口径（P1 阈值 <= 1.10）"),
        ("V2_over_OFF",  "V2 / OFF",  "同二进制下 V2 开关净效应"),
        ("V2_over_V05",  "V2 / V05",  "V2 相对 V05 总变化"),
    ]:
        r = ratios[key]
        lines.append(
            f"| `{label}` | {desc} | **{r['ratio']:.4f}** ({(r['ratio']-1)*100:+.2f}%) | "
            f"{r['num_mean']:.4f} / {r['den_mean']:.4f} | {r['hist_ratio']:.4f} ({(r['hist_ratio']-1)*100:+.2f}%) |"
        )
    lines.append("")

    # Section 3: Comparison with VS-1 and VS-2 historical values
    lines.append("## 3. 与 VS-1 / VS-2 历史值对比")
    lines.append("")
    lines.append("| 组别 | 历史批次 (n) | 历史 XY 均值 [逐次] (m) | VS-2D XY 均值 [逐次] (m) | ΔXY (VS-2D - 历史) | 历史 Z 均值 (m) | VS-2D Z 均值 (m) | 历史 Pitch 1.5–3 Hz (%) | VS-2D Pitch 1.5–3 Hz (%) |")
    lines.append("| --- | --- | --- | --- | --- | --- | --- | --- | --- |")
    for name, _, _ in GROUPS:
        h = summary["historical"][name]
        hs = h["summary"]
        cs = summary["groups"][name]["summary"]
        dxy = cs["yaw4dof_xy_rmse_m"]["mean"] - hs["yaw4dof_xy_rmse_m"]["mean"]
        dxy_pct = dxy / hs["yaw4dof_xy_rmse_m"]["mean"] * 100.0
        lines.append(
            f"| {name} | {h['batch']} (n={h['n_reps']}) | {hs['yaw4dof_xy_rmse_m']['mean']:.4f} [{fmt_vals(hs['yaw4dof_xy_rmse_m']['values'], 3)}] | "
            f"{cs['yaw4dof_xy_rmse_m']['mean']:.4f} [{fmt_vals(cs['yaw4dof_xy_rmse_m']['values'], 3)}] | "
            f"{dxy:+.4f} m ({dxy_pct:+.2f}%) | {hs['yaw4dof_z_rmse_m']['mean']:.4f} | {cs['yaw4dof_z_rmse_m']['mean']:.4f} | "
            f"{hs['pitch_1p5_3p0_welch_pct']['mean']:.2f} | {cs['pitch_1p5_3p0_welch_pct']['mean']:.2f} |"
        )
    lines.append("")

    # Section 4: Yaw drift end vs XY relationship
    yr = summary["yaw_xy_relationship"]
    lines.append("## 4. XY 误差来源分析：终点航向误差 (`yaw_drift_end_deg`) 与 4-DoF XY 关系")
    lines.append("")
    lines.append("| 样本集 | n | Pearson r (|yaw_end| vs XY) | R² | 线性斜率 (m/deg) | Spearman ρ | Pearson r (signed yaw_end vs XY) |")
    lines.append("| --- | --- | --- | --- | --- | --- | --- |")
    for key, label in [
        ("vs2d_all_12", "VS-2D 同批全部运行"),
        ("combined_all_22", "VS-2D + 历史 VS-1/VS-2 合并"),
    ]:
        st = yr[key]
        lines.append(
            f"| {label} | {st['abs_yaw']['n']} | {st['abs_yaw']['r']:.4f} | {st['abs_yaw']['r2']:.4f} | "
            f"{st['abs_yaw']['slope']:.4f} | {st['abs_yaw_spearman']:.4f} | {st['signed_yaw']['r']:.4f} |"
        )
    lines.append("")
    lines.append("### 各组 `yaw_drift_end_deg` 历史 vs VS-2D 对照")
    lines.append("")
    lines.append("| 组别 | 历史 yaw_drift_end (°) [逐次] | 历史均值 (°) | VS-2D yaw_drift_end (°) [逐次] | VS-2D 均值 (°) | VS-2D XY 均值 (m) |")
    lines.append("| --- | --- | --- | --- | --- | --- |")
    for name, _, _ in GROUPS:
        h_y = summary["historical"][name]["summary"]["yaw_drift_end_deg"]
        c_y = summary["groups"][name]["summary"]["yaw_drift_end_deg"]
        c_xy = summary["groups"][name]["summary"]["yaw4dof_xy_rmse_m"]["mean"]
        lines.append(
            f"| {name} | [{fmt_vals(h_y['values'], 3)}] | {h_y['mean']:.3f} | "
            f"[{fmt_vals(c_y['values'], 3)}] | {c_y['mean']:.3f} | {c_xy:.4f} |"
        )
    lines.append("")

    # Section 5: Automated diagnostic takeaway
    lines.append("## 5. 诊断归因摘要（只诊断，不改判定）")
    lines.append("")
    for bullet in summary["diagnostic_notes"]:
        lines.append(f"- {bullet}")
    lines.append("")
    return "\n".join(lines)


def main():
    health_path = VS2D_ROOT / "_batch_logs/latest_health.json"
    batch_health = json.loads(health_path.read_text()) if health_path.exists() else {}

    groups_data: Dict[str, Any] = {}
    all_vs2d_reps: List[Dict[str, Any]] = []
    for name, ws, src_cfg in GROUPS:
        reps = [eval_vs2d_rep(name, ws, rep) for rep in (1, 2, 3)]
        all_vs2d_reps.extend(reps)
        groups_data[name] = {
            "ws": ws,
            "source_config": src_cfg,
            "n_reps": len(reps),
            "reps": reps,
            "summary": j1.agg_stats(reps, METRICS),
        }

    historical = load_historical()

    def make_ratio(num_name: str, den_name: str) -> Dict[str, Any]:
        num_m = groups_data[num_name]["summary"]["yaw4dof_xy_rmse_m"]["mean"]
        den_m = groups_data[den_name]["summary"]["yaw4dof_xy_rmse_m"]["mean"]
        h_num = historical[num_name]["summary"]["yaw4dof_xy_rmse_m"]["mean"]
        h_den = historical[den_name]["summary"]["yaw4dof_xy_rmse_m"]["mean"]
        return {
            "num": num_name,
            "den": den_name,
            "num_mean": round(num_m, 6),
            "den_mean": round(den_m, 6),
            "ratio": round(num_m / den_m, 6),
            "hist_num_mean": round(h_num, 6),
            "hist_den_mean": round(h_den, 6),
            "hist_ratio": round(h_num / h_den, 6),
        }

    same_batch_xy_ratios = {
        "OFF_over_V05": make_ratio("OFF", "V05"),
        "V2_over_C0":   make_ratio("V2",  "C0"),
        "V05_over_C0":  make_ratio("V05", "C0"),
        "V2_over_OFF":  make_ratio("V2",  "OFF"),
        "V2_over_V05":  make_ratio("V2",  "V05"),
    }

    # Yaw vs XY correlation (VS-2D 12 runs, and combined 22 runs)
    x_abs_12 = [r["abs_yaw_drift_end_deg"] for r in all_vs2d_reps]
    x_sig_12 = [r["yaw_drift_end_deg"] for r in all_vs2d_reps]
    y_xy_12 = [r["yaw4dof_xy_rmse_m"] for r in all_vs2d_reps]

    hist_reps_all = [r for g in historical.values() for r in g["reps"]]
    x_abs_22 = x_abs_12 + [r["abs_yaw_drift_end_deg"] for r in hist_reps_all]
    x_sig_22 = x_sig_12 + [r["yaw_drift_end_deg"] for r in hist_reps_all]
    y_xy_22 = y_xy_12 + [r["yaw4dof_xy_rmse_m"] for r in hist_reps_all]

    yaw_xy_rel = {
        "vs2d_all_12": {
            "abs_yaw": pearson_linreg(x_abs_12, y_xy_12),
            "abs_yaw_spearman": spearman_corr(x_abs_12, y_xy_12),
            "signed_yaw": pearson_linreg(x_sig_12, y_xy_12),
        },
        "combined_all_22": {
            "abs_yaw": pearson_linreg(x_abs_22, y_xy_22),
            "abs_yaw_spearman": spearman_corr(x_abs_22, y_xy_22),
            "signed_yaw": pearson_linreg(x_sig_22, y_xy_22),
        },
    }

    # Build data-driven diagnostic notes
    off_v05 = same_batch_xy_ratios["OFF_over_V05"]["ratio"]
    v2_off = same_batch_xy_ratios["V2_over_OFF"]["ratio"]
    v2_c0 = same_batch_xy_ratios["V2_over_C0"]["ratio"]
    v05_c0 = same_batch_xy_ratios["V05_over_C0"]["ratio"]
    c0_dxy = groups_data["C0"]["summary"]["yaw4dof_xy_rmse_m"]["mean"] - historical["C0"]["summary"]["yaw4dof_xy_rmse_m"]["mean"]
    v05_dxy = groups_data["V05"]["summary"]["yaw4dof_xy_rmse_m"]["mean"] - historical["V05"]["summary"]["yaw4dof_xy_rmse_m"]["mean"]
    off_dxy = groups_data["OFF"]["summary"]["yaw4dof_xy_rmse_m"]["mean"] - historical["OFF"]["summary"]["yaw4dof_xy_rmse_m"]["mean"]
    v2_dxy = groups_data["V2"]["summary"]["yaw4dof_xy_rmse_m"]["mean"] - historical["V2"]["summary"]["yaw4dof_xy_rmse_m"]["mean"]
    r_12 = yaw_xy_rel["vs2d_all_12"]["abs_yaw"]["r"]
    r2_12 = yaw_xy_rel["vs2d_all_12"]["abs_yaw"]["r2"]

    notes = [
        f"二进制/构建效应（同批 OFF/V05）：{off_v05:.4f}（{(off_v05-1)*100:+.2f}%），相对历史跨批 OFF/V05={same_batch_xy_ratios['OFF_over_V05']['hist_ratio']:.4f}。",
        f"V2 开关净效应（同批 V2/OFF）：{v2_off:.4f}（{(v2_off-1)*100:+.2f}%）。",
        f"同批主判据比值：V05/C0={v05_c0:.4f}，V2/C0={v2_c0:.4f}（历史跨批 V2/C0={same_batch_xy_ratios['V2_over_C0']['hist_ratio']:.4f}）。",
        f"跨批漂移（VS-2D 均值 - 历史均值）：C0 {c0_dxy:+.4f} m，V05 {v05_dxy:+.4f} m，OFF {off_dxy:+.4f} m，V2 {v2_dxy:+.4f} m。",
        f"终点航向误差与 XY 相关性（VS-2D n=12）：|yaw_drift_end| vs 4-DoF XY Pearson r={r_12:.4f}（R²={r2_12:.4f}），斜率={yaw_xy_rel['vs2d_all_12']['abs_yaw']['slope']:.4f} m/deg。",
    ]

    summary = {
        "host": "9950x",
        "generated_utc": datetime.datetime.utcnow().isoformat(timespec="seconds") + "Z",
        "gt_cal": "odyssey",
        "batch_health": {
            "n_jobs": batch_health.get("n_jobs"),
            "n_healthy": batch_health.get("n_healthy"),
            "n_failed": batch_health.get("n_failed"),
            "batch_wall_s": batch_health.get("batch_wall_s"),
            "load1_peak": batch_health.get("load1_peak"),
            "mem_avail_min_mib": batch_health.get("mem_avail_min_mib"),
            "post_leftover_procs": batch_health.get("post_leftover_procs", []),
        },
        "groups": groups_data,
        "same_batch_xy_ratios": same_batch_xy_ratios,
        "historical": historical,
        "yaw_xy_relationship": yaw_xy_rel,
        "diagnostic_notes": notes,
    }

    (VS2D_ROOT / "summary.json").write_text(json.dumps(summary, indent=2, ensure_ascii=False))
    md = build_md(summary)
    (VS2D_ROOT / "summary.md").write_text(md)
    print(md)


if __name__ == "__main__":
    main()
