#!/usr/bin/env python3
"""Generate paper draft figures (PNG + PDF) and README for IE-v2 blind test.

Host: 9950x (container lio-lab, /project).
Outputs (in outputs/paper/blind_figs/):
  - fig_<seq_id>.{png,pdf} for 7 sequences (3-panel: top-down 4-DoF, delta-z vs dist, t0 tilt vs time)
  - fig_overview_ratios.{png,pdf} (log-scale Z/XY/RPE ratios vs C0 across 7 sequences)
  - README.md
"""
import json
import pathlib
import sys
from typing import Dict, List, Tuple

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import yaml

REPO = pathlib.Path("/project")
MATRIX_PATH = REPO / "configs/blind/matrix.yaml"
CALIB_DIR = REPO / "outputs/blind/judge/calib"
IN_ROOT = REPO / "outputs/blind"
METRICS_JSON = REPO / "outputs/paper/blind_tables/metrics.json"
OUT_DIR = REPO / "outputs/paper/blind_figs"

TARGET_SEQS = [
    "Boreas_freeway",
    "Boreas_skyway",
    "CountryRoad1",
    "ForestRoad1",
    "Highway1",
    "InnerCity1",
    "Suburb1",
]

MODE_STYLES: Dict[str, dict] = {
    "C0": {"color": "#d62728", "ls": "-", "lw": 1.4, "alpha": 0.90, "zorder": 3, "label": "C0"},
    "IEV2_noTheta": {"color": "#ff7f0e", "ls": "-.", "lw": 1.35, "alpha": 0.90, "zorder": 3, "label": "IEV2_noTheta"},
    "IEV2": {"color": "#1f77b4", "ls": "-", "lw": 1.7, "alpha": 0.95, "zorder": 4, "label": "IEV2"},
    "IEV2_cold": {"color": "#2ca02c", "ls": "-", "lw": 1.7, "alpha": 0.95, "zorder": 4, "label": "IEV2_cold"},
}

sys.path.insert(0, str(REPO / "scripts/blind"))
import judge_blind as J  # noqa: E402


def configure_matplotlib() -> None:
    plt.rcParams.update({
        "font.family": "DejaVu Sans",
        "font.size": 10,
        "axes.titlesize": 11,
        "axes.labelsize": 10,
        "legend.fontsize": 8.5,
        "xtick.labelsize": 9,
        "ytick.labelsize": 9,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "savefig.dpi": 200,
        "pdf.fonttype": 42,
        "ps.fonttype": 42,
    })


def compute_run_curves(run_dir: pathlib.Path, gt: dict) -> dict:
    """Compute 4-DoF top-down trajectory, elevation error vs GT distance, and t0-aligned tilt vs time."""
    tum = np.loadtxt(run_dir / "trajectory.tum")
    if tum.ndim == 1:
        tum = tum[None, :]
    est_t = tum[:, 0]
    p_est = tum[:, 1:4]
    R_est = J.quat_xyzw_to_R(tum[:, 4:8])

    ie, ig = J.associate(est_t, gt["gt_t"], max_dt=0.06)
    p_e = p_est[ie]
    R_e = R_est[ie]
    dR_cal = gt["dR_cal"]
    R_e_cal = np.einsum("nij,jk->nik", R_e, dR_cal) if dR_cal is not None else R_e

    t_st, g_st = J.extract_grav_traj(run_dir)
    if t_st is not None and len(g_st) > 0:
        g0 = g_st[0]
        up_init = -g0 if g0[2] < 0 else g0
        R_level_est = J.align_vec_to_z(up_init / np.linalg.norm(up_init))
    else:
        R_level_est = gt["R_level"]

    p_g_lvl = gt["p_lvl"][ig]
    p_e_lvl = (R_level_est @ p_e.T).T
    R_yaw, t_yaw, _ = J.align_yaw_xyz(p_e_lvl, p_g_lvl)
    p_al = (R_yaw @ p_e_lvl.T).T + t_yaw

    # Cumulative GT distance (km) along gt["p_lvl"]
    d_gt_m = np.r_[0.0, np.cumsum(np.linalg.norm(np.diff(gt["p_lvl"], axis=0), axis=1))]
    d_km = d_gt_m[ig] / 1000.0
    err_z = p_al[:, 2] - p_g_lvl[:, 2]
    z_rmse = float(np.sqrt(np.mean(err_z ** 2)))

    # Tilt error vs time (t0 alignment, matching outputs/blind/diag2.py)
    R_e_lvl = np.einsum("ij,njk->nik", R_level_est, R_e_cal)
    R_g = gt["R_lvl"][ig]
    R_al = np.einsum("ij,njk->nik", R_g[0] @ R_e_lvl[0].T, R_e_lvl)
    tilt_al_deg = np.degrees(
        np.arccos(np.clip(np.sum(R_g[:, 2, :] * R_al[:, 2, :], axis=1), -1.0, 1.0))
    )
    t_rel_s = gt["gt_t"][ig] - gt["t0"]

    return {
        "p_al": p_al,
        "d_km": d_km,
        "err_z": err_z,
        "z_rmse": z_rmse,
        "t_rel_s": t_rel_s,
        "tilt_al_deg": tilt_al_deg,
        "tilt_max_deg": float(np.max(tilt_al_deg)),
    }


def downsample_idx(n: int, max_pts: int = 3500) -> np.ndarray:
    if n <= max_pts:
        return np.arange(n)
    return np.linspace(0, n - 1, max_pts, dtype=int)


def plot_sequence_figure(sid: str, s_cfg: dict, gt: dict, modes: List[str]) -> dict:
    curves: Dict[str, dict] = {}
    for mode in modes:
        rd = IN_ROOT / sid / mode / "rep1"
        curves[mode] = compute_run_curves(rd, gt)

    fig, axes = plt.subplots(1, 3, figsize=(15.6, 4.7), constrained_layout=True)
    ax_xy, ax_z, ax_tilt = axes

    # Panel 1: Top-down trajectory (4-DoF aligned)
    p_gt = gt["p_lvl"]
    idx_gt = downsample_idx(len(p_gt))
    ax_xy.plot(
        p_gt[idx_gt, 0], p_gt[idx_gt, 1],
        color="#111111", ls="--", lw=1.8, zorder=2, label="GT",
    )
    ax_xy.scatter(
        [p_gt[0, 0]], [p_gt[0, 1]],
        marker="*", s=90, color="#111111", zorder=6, label="Start",
    )
    for mode in modes:
        st = MODE_STYLES[mode]
        p_al = curves[mode]["p_al"]
        idx = downsample_idx(len(p_al))
        ax_xy.plot(
            p_al[idx, 0], p_al[idx, 1],
            color=st["color"], ls=st["ls"], lw=st["lw"], alpha=st["alpha"],
            zorder=st["zorder"], label=f"{st['label']} (rep1)",
        )
    ax_xy.set_aspect("equal", adjustable="datalim")
    ax_xy.grid(True, alpha=0.3)
    ax_xy.set_xlabel("X (m)")
    ax_xy.set_ylabel("Y (m)")
    ax_xy.set_title("(a) Top-down Trajectory (4-DoF Aligned)")
    ax_xy.legend(loc="best", frameon=True, framealpha=0.88)

    # Panel 2: Elevation error vs distance
    ax_z.axhline(0.0, color="#666666", ls=":", lw=1.0, zorder=1)
    for mode in modes:
        st = MODE_STYLES[mode]
        c = curves[mode]
        idx = downsample_idx(len(c["d_km"]))
        ax_z.plot(
            c["d_km"][idx], c["err_z"][idx],
            color=st["color"], ls=st["ls"], lw=st["lw"], alpha=st["alpha"],
            zorder=st["zorder"],
            label=f"{st['label']} (RMSE {c['z_rmse']:.2f} m)",
        )
    ax_z.grid(True, alpha=0.3)
    ax_z.set_xlabel("Distance (km)")
    ax_z.set_ylabel("Elevation Error Δz (m)")
    ax_z.set_title("(b) Elevation Error vs. Distance")
    ax_z.legend(loc="best", frameon=True, framealpha=0.88)

    # Panel 3: Tilt error vs time (t0 aligned, matching diag2.py)
    ax_tilt.axhline(1.0, color="#444444", ls="--", lw=1.0, zorder=1, label="1.0° ref")
    for mode in modes:
        st = MODE_STYLES[mode]
        c = curves[mode]
        idx = downsample_idx(len(c["t_rel_s"]))
        ax_tilt.plot(
            c["t_rel_s"][idx], c["tilt_al_deg"][idx],
            color=st["color"], ls=st["ls"], lw=st["lw"], alpha=st["alpha"],
            zorder=st["zorder"],
            label=f"{st['label']} (max {c['tilt_max_deg']:.2f}°)",
        )
    tilt_title = "(c) Tilt Error vs. Time (t0-Aligned)"
    if not gt["qualified"]:
        tilt_title = "(c) Tilt Error vs. Time (t0-Aligned; fallback: none)"
    elif sid == "InnerCity1":
        tilt_title = "(c) Tilt Error vs. Time (t0-Aligned; ~2.0° init offset)"
    ax_tilt.grid(True, alpha=0.3)
    ax_tilt.set_xlabel("Time (s)")
    ax_tilt.set_ylabel("Tilt Error (deg)")
    ax_tilt.set_title(tilt_title)
    ax_tilt.legend(loc="best", frameon=True, framealpha=0.88)

    path_km = float(np.sum(np.linalg.norm(np.diff(p_gt, axis=0), axis=1)) / 1000.0)
    proto_lbl = "Protocol B (warm)" if s_cfg["eval_protocol"] == "B" else (
        "Protocol D (cold-start)" if s_cfg["eval_protocol"] == "D_stress" else "Protocol A"
    )
    fig.suptitle(
        f"{sid} ({s_cfg['dataset']}, {path_km:.2f} km, {proto_lbl}) — rep1 Comparison",
        fontsize=12.5, fontweight="bold",
    )

    stem = f"fig_{sid}"
    fig.savefig(OUT_DIR / f"{stem}.png", dpi=200)
    fig.savefig(OUT_DIR / f"{stem}.pdf")
    plt.close(fig)

    return {
        "seq_id": sid,
        "files": [f"{stem}.png", f"{stem}.pdf"],
        "modes": modes,
        "path_km": round(path_km, 3),
        "z_rmse_rep1": {m: round(curves[m]["z_rmse"], 3) for m in modes},
        "tilt_max_rep1": {m: round(curves[m]["tilt_max_deg"], 3) for m in modes},
    }


def plot_overview_ratios(metrics: dict) -> dict:
    """Plot 7-sequence overview log-scale ratio bar chart (IEV2 / C0 for Z, XY, 100m RPE)."""
    summary = metrics["summary"]
    seq_meta = metrics["sequences"]

    labels = []
    z_ratios = []
    xy_ratios = []
    rpe_ratios = []
    used_modes = {}

    for sid in TARGET_SEQS:
        mode = "IEV2_cold" if sid == "Suburb1" else "IEV2"
        used_modes[sid] = mode
        s = summary[sid][mode]
        zr = float(s["proto_a_z_m"]["ratio_vs_c0"])
        xyr = float(s["proto_a_xy_m"]["ratio_vs_c0"])
        rper = float(s["proto_a_rpe_100m_m"]["ratio_vs_c0"])
        z_ratios.append(zr)
        xy_ratios.append(xyr)
        rpe_ratios.append(rper)
        if sid == "Suburb1":
            labels.append("Suburb1\n(IEV2_cold)")
        elif seq_meta[sid]["eval_protocol"] == "B":
            labels.append(f"{sid}\n(t>=5s)")
        else:
            labels.append(sid)

    x = np.arange(len(TARGET_SEQS))
    w = 0.25

    fig, ax = plt.subplots(figsize=(12.2, 5.2), constrained_layout=True)
    b1 = ax.bar(x - w, z_ratios, width=w, color="#1f77b4", label="Z RMSE Ratio (IEV2 / C0)")
    b2 = ax.bar(x, xy_ratios, width=w, color="#2ca02c", label="XY RMSE Ratio (IEV2 / C0)")
    b3 = ax.bar(x + w, rpe_ratios, width=w, color="#ff7f0e", label="100 m RPE Ratio (IEV2 / C0)")

    ax.axhline(1.0, color="#d62728", ls="--", lw=1.4, zorder=2, label="C0 Baseline (1.0)")
    ax.set_yscale("log")
    ax.set_ylim(0.004, 2.5)
    ax.set_xticks(x)
    ax.set_xticklabels(labels)
    ax.set_ylabel("Ratio vs. C0 (log scale, lower is better)")
    ax.set_title("Blind Test Summary: IEV2 Relative to C0 across 7 Sequences (4-DoF Protocol A)")
    ax.grid(True, which="both", axis="y", alpha=0.28)
    ax.legend(loc="lower right", frameon=True, framealpha=0.92, ncol=2)

    for bars in (b1, b2, b3):
        for bar in bars:
            h = bar.get_height()
            txt = f"{h:.3f}" if h < 0.05 else f"{h:.2f}"
            ax.annotate(
                txt,
                xy=(bar.get_x() + bar.get_width() / 2.0, h),
                xytext=(0, 3),
                textcoords="offset points",
                ha="center", va="bottom",
                fontsize=7.6, rotation=0,
            )

    stem = "fig_overview_ratios"
    fig.savefig(OUT_DIR / f"{stem}.png", dpi=200)
    fig.savefig(OUT_DIR / f"{stem}.pdf")
    plt.close(fig)

    return {
        "files": [f"{stem}.png", f"{stem}.pdf"],
        "used_modes": used_modes,
        "ratios": {
            sid: {"Z": round(z, 4), "XY": round(xy, 4), "RPE": round(r, 4)}
            for sid, z, xy, r in zip(TARGET_SEQS, z_ratios, xy_ratios, rpe_ratios)
        },
    }


def write_readme(seq_records: List[dict], overview_info: dict) -> None:
    lines = [
        "# 盲测草图说明与数据来源（blind_figs）",
        "",
        "- **主机与仓库**：`9950x`（容器 `lio-lab`，`/project`）",
        "- **生成脚本**：`scripts/paper/blind_figs.py`",
        "- **矩阵与标定配置**：`configs/blind/matrix.yaml`、`outputs/blind/judge/calib/`",
        "- **坐标系与口径说明**：",
        "  - ① 俯视轨迹：复用 `scripts/blind/judge_blind.py`（`extract_grav_traj` + `align_vec_to_z` 调平 + `align_yaw_xyz` 4 自由度对齐）将估计轨迹对齐到 GT 重力调平系 `p_lvl`，叠加 GT 俯视轨迹。",
        "  - ② 高程误差：4 自由度对齐后的高程残差 `Δz = z_est_aligned - z_gt_lvl`（m），横轴为 GT 累计行驶距离（km）。",
        "  - ③ 倾角误差：按 `outputs/blind/diag2.py` 的 `t0` 对齐口径（`R_al = (R_g[0] @ R_e_lvl[0].T) @ R_e_lvl`，计算与 GT 重力上轴夹角，单位 °），横轴为相对 `gt['t0']` 的时间（s）。",
        "  - 总览柱状图：读取 `outputs/paper/blind_tables/metrics.json` 中的口径 A（`n=3` 均值比 C0 均值），纵轴取对数，红色虚线标出 `1.0` 基准线。",
        "",
        "## 1. 逐序列 3 联图（均取 `rep1`）",
        "",
        "| 序列 | 输出文件 | 里程 (km) | 对比配置（均取 `rep1`） | 数据来源目录 | 备注 |",
        "| --- | --- | ---: | --- | --- | --- |",
    ]
    for r in seq_records:
        sid = r["seq_id"]
        note = "—"
        if sid == "ForestRoad1":
            note = "外参未通过质检（`fallback: none`），倾角图含未标定残余"
        elif sid == "InnerCity1":
            note = "动态起步，`t0` 对齐倾角含初始 ~2.0° 常值偏移（t=5s 已收敛至 <0.15°）"
        elif sid == "Suburb1":
            note = "冷启动序列，无 `IEV2`/`IEV2_noTheta`，对比 `C0` 与 `IEV2_cold`"
        src = f"`outputs/blind/{sid}/{{{','.join(r['modes'])}}}/rep1/`"
        files_s = f"`fig_{sid}.png`, `fig_{sid}.pdf`"
        lines.append(
            f"| {sid} | {files_s} | {r['path_km']:.2f} | {', '.join(r['modes'])} | {src} | {note} |"
        )

    lines += [
        "",
        "## 2. 总览柱状图",
        "",
        "- **输出文件**：`fig_overview_ratios.png`、`fig_overview_ratios.pdf`",
        "- **数据来源**：`outputs/paper/blind_tables/metrics.json`（由 `scripts/paper/blind_tables.py` 汇总全部 3 次重复实验生成）",
        "- **口径说明**：",
        "  - 纵轴为对数坐标的比值 `mean(IEV2) / mean(C0)`（`Suburb1` 取 `mean(IEV2_cold) / mean(C0)`），越低越好；虚线为 `1.0`。",
        "  - A/D 组序列取全程 4-DoF 指标；B 组序列（`Highway1`、`InnerCity1`）按判定同口径取 `t >= 5 s` 切片 4-DoF 指标。",
        "",
        "| 序列 | 选用配置 | Z 比 C0 | XY 比 C0 | 100 m RPE 比 C0 |",
        "| --- | --- | ---: | ---: | ---: |",
    ]
    for sid in TARGET_SEQS:
        rt = overview_info["ratios"][sid]
        lines.append(
            f"| {sid} | {overview_info['used_modes'][sid]} | {rt['Z']:.4f}× | {rt['XY']:.4f}× | {rt['RPE']:.4f}× |"
        )

    (OUT_DIR / "README.md").write_text("\n".join(lines) + "\n")


def main() -> None:
    configure_matplotlib()
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    matrix = yaml.safe_load(MATRIX_PATH.read_text())
    seq_map = {s["seq_id"]: s for s in matrix["sequences"]}
    ds_map = matrix["datasets"]
    metrics = json.loads(METRICS_JSON.read_text())

    seq_records = []
    for sid in TARGET_SEQS:
        s_cfg = seq_map[sid]
        ds_cfg = ds_map[s_cfg["dataset"]]
        ext_info = J.resolve_extrinsic_for_sequence(s_cfg, ds_cfg, CALIB_DIR)
        gt = J.load_gt_cache_generic(s_cfg, ds_cfg, ext_info)
        modes = ["C0", "IEV2_cold"] if sid == "Suburb1" else ["C0", "IEV2", "IEV2_noTheta"]
        rec = plot_sequence_figure(sid, s_cfg, gt, modes)
        seq_records.append(rec)
        print(f"Generated {rec['files']}")

    overview_info = plot_overview_ratios(metrics)
    print(f"Generated {overview_info['files']}")
    write_readme(seq_records, overview_info)
    print(f"Wrote {OUT_DIR / 'README.md'}")


if __name__ == "__main__":
    main()
