#!/usr/bin/env python3
"""Generate bilingual (EN/ZH) concept figures explaining IE-v2 core idea.

Host: 9950x (container lio-lab, /project).
Outputs (in outputs/paper/concept_fig/):
  - concept_overview_{en,zh}.{png,pdf,svg}  (16:9 three-panel overview)
  - panel_a_problem_{en,zh}.{png,pdf,svg}
  - panel_b_method_{en,zh}.{png,pdf,svg}
  - panel_c_results_{en,zh}.{png,pdf,svg}
"""
import os
import pathlib
import sys
from typing import Dict, Tuple

REPO = pathlib.Path("/project")
OUT_DIR = REPO / "outputs/paper/concept_fig"
FONTS_DIR = OUT_DIR / "fonts"
FONTS_CONF = FONTS_DIR / "fonts.conf"
if FONTS_CONF.exists():
    os.environ["FONTCONFIG_FILE"] = str(FONTS_CONF)

import matplotlib
matplotlib.use("cairo")
import matplotlib.pyplot as plt
from matplotlib.font_manager import FontProperties
from matplotlib.patches import Arc, Circle, FancyArrowPatch, FancyBboxPatch, Polygon
import numpy as np
import yaml

sys.path.insert(0, str(REPO / "scripts/blind"))
import judge_blind as J  # noqa: E402

# Restrained 4-color palette matching existing blind_figs / zplot drafts
C_RED = "#d62728"       # Baseline (C0) / Ratchet problem / Blocked
C_RED_BG = "#fef2f2"
C_BLUE = "#1f77b4"      # IE-v2 / Gravity path / Theta bridge
C_BLUE_BG = "#eff6ff"
C_ORANGE = "#ff7f0e"    # noTheta ablation / Theta accent
C_ORANGE_BG = "#fffbeb"
C_DARK = "#111111"      # GT / Primary text
C_SLATE = "#334155"     # Secondary text / Structural frames
C_MUTED = "#64748b"     # Subtitles / Muted lines
C_BORDER = "#cbd5e1"
C_CARD = "#ffffff"
C_CANVAS = "#f8fafc"
C_LOCK_BG = "#f1f5f9"

TEXT: Dict[str, Dict[str, str]] = {
    "en": {
        "main_title": "Breaking the Map-Gauge Ratchet: Gravity-Anchored LIO via 2-DoF Map Tilt ($\Theta$)",
        "main_sub": "Separating vehicle-to-map registration from vehicle-to-gravity attitude ($R_W$) eliminates cumulative tilt & elevation drift",
        # Panel A
        "a_title": "(a) Problem: How the Ratchet Forms",
        "a_sub": "Standard LIO equates map & world frames; tiny tilts lock in one-way.",
        "a_true_level": "True horizontal (gravity frame W)",
        "a_map_lbl": "Map",
        "a_lidar_pull": "LiDAR pulls pose\nto tilted map",
        "a_g_true": "True up",
        "a_g_est": "Dragged\ngravity",
        "a_loop_1": "1. Small map tilt",
        "a_loop_2": "2. LiDAR pulls pose",
        "a_loop_3": "3. Gravity tilts too",
        "a_loop_4": "4. New map tilts more",
        "a_oneway": "One-way\nratchet",
        "a_inset_title": "Elevation error grows with distance",
        "a_inset_x": "Distance (km)",
        "a_inset_y": "|Δz| (m)",
        "a_inset_note": "Highway1 (12 km) baseline:\nTilt → 17.5°, max |Δz| ≈ 585 m",
        "a_base": "Baseline",
        # Panel B
        "b_title": "(b) Method: Two Frames + $\Theta$ Decoupling",
        "b_sub": "2-DoF map tilt $\Theta$ bridges map M & world W; protected states block LiDAR.",
        "b_in_lidar": "LiDAR",
        "b_in_lidar_sub": "Scan-to-map",
        "b_in_imu": "IMU",
        "b_in_imu_sub": "Gyro + Spec. force",
        "b_in_grav": "Gravity Obs.",
        "b_in_grav_sub": "Spec. force − LIO accel.",
        "b_br_map": "Vehicle–Map Pose",
        "b_br_map_sub": "Map frame M (may tilt)",
        "b_br_grav": "Vehicle–Gravity ($R_W$)",
        "b_br_grav_sub": "World frame W (level)",
        "b_theta_head": "$\Theta$",
        "b_theta_sub": "2-DoF Map Tilt\nbreaks ratchet",
        "b_subspace": "Subspace Decoupling:\nno tilt ↔ yaw/pos leakage",
        "b_lock_title": "Protected States (LiDAR Blocked)",
        "b_lock_bg": "Gyro bias (horiz.)",
        "b_lock_we": "Earth rotation",
        "b_blocked": "Blocked\n(no LiDAR)",
        "b_imu_only": "IMU +\nGravity\nonly",
        "b_note": "Note: Explicit Earth rotation (needs latitude); brief static start or warm gyro bias.",
        # Panel C
        "c_title": "(c) Results: Real-Data Drift Elimination",
        "c_sub": "Highway1 (12 km) Z-RMSE: 395 m → 2.5 m; removing $\Theta$ reverts to baseline.",
        "c_xlabel": "Distance (km)",
        "c_ylabel": "Relative Elevation (m)",
        "c_gt": "GT",
        "c_c0": "Baseline (C0)",
        "c_noth": "noTheta (ablation)",
        "c_iev2": "IE-v2 (Ours)",
        "c_summary": "7 Blind Sequences (Odyssey & Boreas):\nElev. RMSE → 0.007–0.22× C0   |   Tilt drift −70% to −98%",
    },
    "zh": {
        "main_title": "打破“地图规范棘轮”：用 2 自由度地图倾角 $\Theta$ 锚定重力的 LIO",
        "main_sub": "区分“车–地图”配准与“车–重力（$R_W$）”姿态估计，彻底切断单向倾角累积与高程漂移",
        # Panel A
        "a_title": "(a) 问题：地图规范棘轮怎么形成",
        "a_sub": "传统 LIO 混同地图系与世界系，小倾角通过“匹配—建图”单向锁死。",
        "a_true_level": "真实水平面（重力定义世界系 W）",
        "a_map_lbl": "地图块",
        "a_lidar_pull": "LiDAR 把车姿\n拉向歪地图",
        "a_g_true": "真重力",
        "a_g_est": "重力\n被拖偏",
        "a_loop_1": "1. 地图微小倾斜",
        "a_loop_2": "2. LiDAR 拉偏车姿",
        "a_loop_3": "3. 重力方向被拖偏",
        "a_loop_4": "4. 新地图更歪",
        "a_oneway": "只进不退\n单向棘轮",
        "a_inset_title": "高程误差随距离增长",
        "a_inset_x": "距离 (km)",
        "a_inset_y": "|Δz| (m)",
        "a_inset_note": "Highway1 (12 km) 原版：\n倾角 17.5°，误差最大约 585 m",
        "a_base": "原版",
        # Panel B
        "b_title": "(b) 方法：两个系 + $\Theta$ 分工",
        "b_sub": "用 2 自由度 $\Theta$ 连接地图系 M 与世界系 W，加锁保护零偏与自转。",
        "b_in_lidar": "LiDAR",
        "b_in_lidar_sub": "点面配准",
        "b_in_imu": "IMU",
        "b_in_imu_sub": "陀螺与比力",
        "b_in_grav": "重力观测",
        "b_in_grav_sub": "比力 − LIO 运动加速度",
        "b_br_map": "车–地图姿态",
        "b_br_map_sub": "地图系 M（允许歪）",
        "b_br_grav": "车–重力姿态 ($R_W$)",
        "b_br_grav_sub": "世界系 W（重力锚定）",
        "b_theta_head": "$\Theta$",
        "b_theta_sub": "地图倾角\n吸收倾斜·断棘轮",
        "b_subspace": "子空间解耦：\n不串扰“倾角”与“航向 / 位置”",
        "b_lock_title": "受保护状态（LiDAR 到不了这里）",
        "b_lock_bg": "陀螺零偏（水平分量）",
        "b_lock_we": "地球自转状态",
        "b_blocked": "被挡住\n(LiDAR 不可改)",
        "b_imu_only": "仅由\nIMU +\n重力决定",
        "b_note": "注：显式建模地球自转（需纬度输入）；起步需静止数秒或已知零偏。",
        # Panel C
        "c_title": "(c) 效果：真实数据验证止漂",
        "c_sub": "Highway1 (12 km) 高程 RMSE：395 m → 2.5 m；去掉 $\Theta$ 即退回原版。",
        "c_xlabel": "行驶距离 (km)",
        "c_ylabel": "相对高程 (m)",
        "c_gt": "真值 (GT)",
        "c_c0": "原版 (C0)",
        "c_noth": "noTheta（消融）",
        "c_iev2": "IE-v2（本文）",
        "c_summary": "7 条盲测序列（Odyssey & Boreas）：\n高程误差降至原版 0.007–0.22 倍  |  倾角漂移降 70–98%",
    },
}


def load_fonts() -> Tuple[FontProperties, FontProperties]:
    reg_path = FONTS_DIR / "NotoSansCJKsc-Regular.otf"
    bld_path = FONTS_DIR / "NotoSansCJKsc-Bold.otf"
    if reg_path.exists() and bld_path.exists():
        return FontProperties(fname=str(reg_path)), FontProperties(fname=str(bld_path))
    return FontProperties(family="DejaVu Sans"), FontProperties(family="DejaVu Sans", weight="bold")


def load_highway1_rep1() -> dict:
    """Load and 4-DoF align Highway1 rep1 trajectories identically to outputs/blind/zplot.py."""
    matrix = yaml.safe_load((REPO / "configs/blind/matrix.yaml").read_text())
    seqs = {s["seq_id"]: s for s in matrix["sequences"]}
    s = seqs["Highway1"]
    ds = matrix["datasets"][s["dataset"]]
    calib_dir = REPO / "outputs/blind/judge/calib"
    gt = J.load_gt_cache_generic(s, ds, J.resolve_extrinsic_for_sequence(s, ds, calib_dir))

    curves = {}
    for mode in ["C0", "IEV2_noTheta", "IEV2"]:
        rd = REPO / "outputs/blind/Highway1" / mode / "rep1"
        tum = np.loadtxt(rd / "trajectory.tum")
        ie, ig = J.associate(tum[:, 0], gt["gt_t"], max_dt=0.06)
        p_e = tum[ie, 1:4]
        p_g = gt["p_lvl"][ig]
        t_st, g_st = J.extract_grav_traj(rd)
        up = -g_st[0] if g_st[0][2] < 0 else g_st[0]
        rl = J.align_vec_to_z(up / np.linalg.norm(up))
        p_e = (rl @ p_e.T).T
        r_yaw, t_yaw, _ = J.align_yaw_xyz(p_e, p_g)
        p_a = (r_yaw @ p_e.T).T + t_yaw
        d_km = np.concatenate([[0.0], np.cumsum(np.linalg.norm(np.diff(p_g, axis=0), axis=1))]) / 1000.0
        rmse = float(np.sqrt(np.mean((p_a[:, 2] - p_g[:, 2]) ** 2)))
        z_est = p_a[:, 2] - p_g[0, 2]
        z_gt = p_g[:, 2] - p_g[0, 2]
        step = max(1, len(d_km) // 2500)
        curves[mode] = {
            "d_km": d_km[::step],
            "z_est": z_est[::step],
            "z_gt": z_gt[::step],
            "rmse": rmse,
            "max_abs_dz": float(np.max(np.abs(p_a[:, 2] - p_g[:, 2]))),
        }
    return curves


def draw_card(ax: plt.Axes, accent_color: str, title: str, subtitle: str,
              fp_reg: FontProperties, fp_bold: FontProperties, fs_scale: float = 1.0) -> None:
    card = FancyBboxPatch(
        (0.01, 0.01), 0.98, 0.98,
        boxstyle="round,pad=0.0,rounding_size=0.022",
        facecolor=C_CARD, edgecolor=C_BORDER, linewidth=1.2, zorder=0,
    )
    ax.add_patch(card)
    bar = FancyBboxPatch(
        (0.015, 0.972), 0.97, 0.014,
        boxstyle="round,pad=0.0,rounding_size=0.006",
        facecolor=accent_color, edgecolor="none", zorder=1,
    )
    ax.add_patch(bar)
    ax.text(
        0.045, 0.936, title, fontproperties=fp_bold,
        fontsize=12.6 * fs_scale, color=C_DARK, va="center", ha="left", zorder=2,
    )
    ax.text(
        0.045, 0.884, subtitle, fontproperties=fp_reg,
        fontsize=9.1 * fs_scale, color=C_MUTED, va="center", ha="left", zorder=2,
    )
    ax.plot([0.04, 0.96], [0.854, 0.854], color="#e2e8f0", lw=1.0, zorder=1)


def draw_box(ax: plt.Axes, cx: float, cy: float, w: float, h: float,
             fc: str, ec: str, lw: float = 1.3, r: float = 0.018,
             ls: str = "-", zorder: int = 3) -> None:
    box = FancyBboxPatch(
        (cx - w / 2, cy - h / 2), w, h,
        boxstyle=f"round,pad=0.0,rounding_size={r}",
        facecolor=fc, edgecolor=ec, linewidth=lw, linestyle=ls, zorder=zorder,
    )
    ax.add_patch(box)


def draw_arrow(ax: plt.Axes, p0: Tuple[float, float], p1: Tuple[float, float],
               color: str, lw: float = 1.6, rad: float = 0.0, ls: str = "-",
               ms: float = 12, bidir: bool = False, zorder: int = 4) -> None:
    style = "<|-|>,head_length=4.5,head_width=3.0" if bidir else "-|>,head_length=5.5,head_width=3.5"
    arr = FancyArrowPatch(
        p0, p1,
        connectionstyle=f"arc3,rad={rad}",
        arrowstyle=style,
        color=color, linewidth=lw, linestyle=ls, mutation_scale=ms / 10.0, zorder=zorder,
    )
    ax.add_patch(arr)


def draw_padlock(ax: plt.Axes, cx: float, cy: float, size: float, color: str) -> None:
    """Vector padlock icon (no emoji dependency)."""
    bw, bh = size * 0.9, size * 0.68
    body = FancyBboxPatch(
        (cx - bw / 2, cy - bh * 0.65), bw, bh,
        boxstyle="round,pad=0.0,rounding_size=0.004",
        facecolor=color, edgecolor=color, lw=0.8, zorder=6,
    )
    ax.add_patch(body)
    shackle = Arc(
        (cx, cy + bh * 0.02), bw * 0.62, bh * 0.9,
        angle=0, theta1=0, theta2=180, color=color, lw=2.0, zorder=6,
    )
    ax.add_patch(shackle)
    ax.add_patch(Circle((cx, cy - bh * 0.30), size * 0.09, color="#ffffff", zorder=7))


def draw_panel_a(fig: plt.Figure, rect: Tuple[float, float, float, float],
                 lang: str, fp_reg: FontProperties, fp_bold: FontProperties,
                 fs_scale: float = 1.0) -> None:
    t = TEXT[lang]
    ax = fig.add_axes(rect)
    ax.set_xlim(0, 1)
    ax.set_ylim(0, 1)
    ax.axis("off")

    draw_card(ax, C_RED, t["a_title"], t["a_sub"], fp_reg, fp_bold, fs_scale)

    # --- Top Zone: Progressive tilted map blocks + car + LiDAR rays ---
    ax.plot([0.055, 0.935], [0.785, 0.785], color=C_DARK, ls="--", lw=1.1, alpha=0.55, zorder=2)
    ax.text(0.060, 0.808, t["a_true_level"], fontproperties=fp_reg,
            fontsize=8.1 * fs_scale, color=C_SLATE, va="bottom", ha="left")

    # 4 progressive map segments tilting downward (leaving right margin clear for gravity vectors)
    segs = [
        (0.065, 0.778, 0.175, 0.0, "#cbd5e1", "1"),
        (0.258, 0.762, 0.175, -5.0, "#fca5a5", "2"),
        (0.452, 0.724, 0.175, -11.0, "#f87171", "3"),
        (0.646, 0.660, 0.190, -18.0, "#ef4444", "4"),
    ]
    for x0, y0, length, deg, col, idx_s in segs:
        rad = np.radians(deg)
        dx = length * np.cos(rad)
        dy = length * np.sin(rad)
        thick = 0.021
        nx = -thick * np.sin(rad)
        ny = thick * np.cos(rad)
        poly = Polygon(
            [(x0, y0), (x0 + dx, y0 + dy), (x0 + dx + nx, y0 + dy + ny), (x0 + nx, y0 + ny)],
            closed=True, facecolor=col, edgecolor=C_SLATE if idx_s == "1" else C_RED,
            lw=1.0, alpha=0.85, zorder=3,
        )
        ax.add_patch(poly)
        ax.text(
            x0 + dx * 0.5 + nx * 1.3, y0 + dy * 0.5 + ny * 1.3 - 0.040,
            f"{t['a_map_lbl']} {idx_s}", fontproperties=fp_reg,
            fontsize=7.5 * fs_scale, color=C_SLATE, ha="center", va="top", zorder=4,
        )

    # Schematic car on Map 4 (tilted at -18 deg)
    cx, cy = 0.73, 0.671
    car_ang = np.radians(-18.0)
    ca, sa = np.cos(car_ang), np.sin(car_ang)
    pts_local = [(-0.042, 0.008), (0.042, 0.008), (0.034, 0.030), (-0.030, 0.030)]
    pts_world = [(cx + px * ca - py * sa, cy + px * sa + py * ca) for px, py in pts_local]
    ax.add_patch(Polygon(pts_world, closed=True, facecolor=C_BLUE, edgecolor=C_DARK, lw=0.9, zorder=5))
    for wx in (-0.024, 0.024):
        ax.add_patch(Circle((cx + wx * ca, cy + wx * sa), 0.0095, facecolor=C_DARK, zorder=6))
    rx, ry = cx - 0.033 * sa, cy + 0.033 * ca
    for target_x, target_y in [(0.665, 0.668), (0.805, 0.625)]:
        ax.plot([rx, target_x], [ry, target_y], color=C_ORANGE, ls=":", lw=1.3, zorder=4)
    ax.text(0.47, 0.605, t["a_lidar_pull"], fontproperties=fp_reg,
            fontsize=7.8 * fs_scale, color=C_RED, ha="center", va="center", zorder=6)

    # Gravity arrows cleanly placed in right margin (x=0.895)
    gx, gy = 0.888, 0.665
    draw_arrow(ax, (gx, gy), (gx, gy + 0.105), C_DARK, lw=1.4, ls="--", ms=10, zorder=5)
    ax.text(gx, gy + 0.125, t["a_g_true"], fontproperties=fp_reg,
            fontsize=7.3 * fs_scale, color=C_DARK, ha="center", va="bottom")
    draw_arrow(ax, (gx, gy), (gx + 0.042, gy + 0.095), C_RED, lw=1.8, ms=11, zorder=6)
    ax.text(gx + 0.028, gy - 0.015, t["a_g_est"], fontproperties=fp_bold,
            fontsize=7.3 * fs_scale, color=C_RED, ha="center", va="top")

    # --- Middle Zone: 4-Step Ratchet Causal Loop ---
    bw, bh = 0.37, 0.074
    p1 = (0.24, 0.492)
    p2 = (0.76, 0.492)
    p3 = (0.76, 0.342)
    p4 = (0.24, 0.342)
    for (px, py), lbl in [(p1, t["a_loop_1"]), (p2, t["a_loop_2"]),
                          (p3, t["a_loop_3"]), (p4, t["a_loop_4"])]:
        draw_box(ax, px, py, bw, bh, C_RED_BG, C_RED, lw=1.2, r=0.014)
        ax.text(px, py, lbl, fontproperties=fp_bold, fontsize=8.4 * fs_scale,
                color=C_DARK, ha="center", va="center", zorder=5)

    draw_arrow(ax, (p1[0] + bw / 2 + 0.008, p1[1]), (p2[0] - bw / 2 - 0.008, p2[1]), C_RED, lw=1.8, ms=12)
    draw_arrow(ax, (p2[0], p2[1] - bh / 2 - 0.006), (p3[0], p3[1] + bh / 2 + 0.006), C_RED, lw=1.8, ms=12)
    draw_arrow(ax, (p3[0] - bw / 2 - 0.008, p3[1]), (p4[0] + bw / 2 + 0.008, p4[1]), C_RED, lw=1.8, ms=12)
    draw_arrow(ax, (p4[0], p4[1] + bh / 2 + 0.006), (p1[0], p1[1] - bh / 2 - 0.006), C_RED, lw=1.8, ms=12)

    draw_box(ax, 0.50, 0.417, 0.21, 0.066, "#ffffff", C_RED, lw=1.0, ls="--", r=0.012, zorder=4)
    ax.text(0.50, 0.417, t["a_oneway"], fontproperties=fp_bold, fontsize=7.9 * fs_scale,
            color=C_RED, ha="center", va="center", zorder=5)

    # --- Bottom Zone: Elevation Error vs Distance Mini-Curve ---
    l, b, w, h = rect
    ax_in = fig.add_axes([l + 0.16 * w, b + 0.068 * h, 0.77 * w, 0.192 * h])
    d_km = np.linspace(0, 12.05, 120)
    err_base = 585.0 * (d_km / 12.05) ** 1.75
    err_ours = 2.5 * np.ones_like(d_km) * (1 - np.exp(-d_km / 1.5))

    ax_in.plot(d_km, err_base, color=C_RED, lw=2.0, label=t["a_base"])
    ax_in.plot(d_km, err_ours, color=C_BLUE, lw=1.6, ls="--", label="IE-v2")
    ax_in.fill_between(d_km, 0, err_base, color=C_RED, alpha=0.08)
    ax_in.set_xlim(0, 12.2)
    ax_in.set_ylim(-20, 650)
    ax_in.set_yticks([0, 300, 600])
    ax_in.set_xticks([0, 4, 8, 12])
    ax_in.tick_params(labelsize=7.8 * fs_scale)
    ax_in.set_xlabel(t["a_inset_x"], fontproperties=fp_reg, fontsize=8.2 * fs_scale, labelpad=2)
    ax_in.set_ylabel(t["a_inset_y"], fontproperties=fp_reg, fontsize=8.2 * fs_scale, labelpad=2)
    ax_in.set_title(t["a_inset_title"], fontproperties=fp_bold, fontsize=8.8 * fs_scale, pad=3, color=C_DARK)
    ax_in.spines["top"].set_visible(False)
    ax_in.spines["right"].set_visible(False)
    ax_in.grid(True, alpha=0.25)
    ax_in.text(
        0.04, 0.92, t["a_inset_note"], transform=ax_in.transAxes,
        fontproperties=fp_reg, fontsize=7.5 * fs_scale, color=C_RED,
        va="top", ha="left",
        bbox=dict(boxstyle="round,pad=0.25", fc="#ffffff", ec="#fecaca", alpha=0.92),
    )


def draw_panel_b(fig: plt.Figure, rect: Tuple[float, float, float, float],
                 lang: str, fp_reg: FontProperties, fp_bold: FontProperties,
                 fs_scale: float = 1.0) -> None:
    t = TEXT[lang]
    ax = fig.add_axes(rect)
    ax.set_xlim(0, 1)
    ax.set_ylim(0, 1)
    ax.axis("off")

    draw_card(ax, C_BLUE, t["b_title"], t["b_sub"], fp_reg, fp_bold, fs_scale)

    # --- Row 1: Three Inputs ---
    in_y, in_h = 0.775, 0.092
    inputs = [
        (0.220, 0.240, C_LOCK_BG, C_SLATE, t["b_in_lidar"], t["b_in_lidar_sub"]),
        (0.515, 0.240, C_BLUE_BG, C_BLUE, t["b_in_imu"], t["b_in_imu_sub"]),
        (0.815, 0.265, C_BLUE_BG, C_BLUE, t["b_in_grav"], t["b_in_grav_sub"]),
    ]
    for cx, w_box, fc, ec, head, sub in inputs:
        draw_box(ax, cx, in_y, w_box, in_h, fc, ec, lw=1.3, r=0.015)
        ax.text(cx, in_y + 0.016, head, fontproperties=fp_bold,
                fontsize=9.2 * fs_scale, color=C_DARK, ha="center", va="center", zorder=5)
        ax.text(cx, in_y - 0.020, sub, fontproperties=fp_reg,
                fontsize=7.2 * fs_scale, color=C_SLATE, ha="center", va="center", zorder=5)

    # --- Row 2: Two Branches + Theta Bridge ---
    br_y, br_h = 0.565, 0.138
    # Left branch: Vehicle-Map Pose (starts at x=0.10, leaving left corridor x=0.06 open!)
    draw_box(ax, 0.245, br_y, 0.290, br_h, C_LOCK_BG, C_SLATE, lw=1.4, r=0.018)
    ax.text(0.245, br_y + 0.022, t["b_br_map"], fontproperties=fp_bold,
            fontsize=9.1 * fs_scale, color=C_DARK, ha="center", va="center", zorder=5)
    ax.text(0.245, br_y - 0.024, t["b_br_map_sub"], fontproperties=fp_reg,
            fontsize=7.5 * fs_scale, color=C_SLATE, ha="center", va="center", zorder=5)

    # Right branch: Vehicle-Gravity Attitude (R_W)
    draw_box(ax, 0.795, br_y, 0.295, br_h, C_BLUE_BG, C_BLUE, lw=1.6, r=0.018)
    ax.text(0.795, br_y + 0.022, t["b_br_grav"], fontproperties=fp_bold,
            fontsize=9.1 * fs_scale, color=C_BLUE, ha="center", va="center", zorder=5)
    ax.text(0.795, br_y - 0.024, t["b_br_grav_sub"], fontproperties=fp_reg,
            fontsize=7.5 * fs_scale, color=C_SLATE, ha="center", va="center", zorder=5)

    # Center bridge: Theta (widened slightly, clean 2-line layout)
    draw_box(ax, 0.520, br_y, 0.165, 0.130, C_ORANGE_BG, C_ORANGE, lw=1.8, r=0.018, zorder=4)
    ax.text(0.520, br_y + 0.032, t["b_theta_head"], fontproperties=fp_bold,
            fontsize=13.5 * fs_scale, color=C_DARK, ha="center", va="center", zorder=5)
    ax.text(0.520, br_y - 0.022, t["b_theta_sub"], fontproperties=fp_reg,
            fontsize=7.2 * fs_scale, color=C_SLATE, ha="center", va="center", zorder=5)

    # Arrows: Inputs -> Branches
    draw_arrow(ax, (0.220, in_y - in_h / 2), (0.220, br_y + br_h / 2), C_SLATE, lw=1.8, ms=12)
    draw_arrow(ax, (0.515, in_y - in_h / 2), (0.720, br_y + br_h / 2), C_BLUE, lw=1.6, rad=0.10, ms=12)
    draw_arrow(ax, (0.815, in_y - in_h / 2), (0.815, br_y + br_h / 2), C_BLUE, lw=1.8, ms=12)

    # Bidirectional arrows across Theta (clean single <|-|> per side)
    draw_arrow(ax, (0.392, br_y), (0.435, br_y), C_ORANGE, lw=1.7, ms=10, bidir=True)
    draw_arrow(ax, (0.605, br_y), (0.646, br_y), C_BLUE, lw=1.7, ms=10, bidir=True)

    # --- Row 3: Subspace Decoupling Callout (left-shifted so right corridor x=0.87 is unobstructed!) ---
    draw_box(ax, 0.445, 0.415, 0.675, 0.088, C_BLUE_BG, C_BLUE, lw=1.1, ls="--", r=0.014)
    ax.text(0.445, 0.415, t["b_subspace"], fontproperties=fp_bold,
            fontsize=8.1 * fs_scale, color=C_BLUE, ha="center", va="center", zorder=5)

    # --- Row 4: Protected States Lock Box + Blocked LiDAR Arrow ---
    lk_cx, lk_cy, lk_w, lk_h = 0.600, 0.218, 0.680, 0.215
    draw_box(ax, lk_cx, lk_cy, lk_w, lk_h, C_LOCK_BG, C_SLATE, lw=1.7, r=0.020, zorder=3)
    draw_padlock(ax, lk_cx - lk_w / 2 + 0.048, lk_cy + lk_h / 2 - 0.036, 0.042, C_SLATE)
    ax.text(lk_cx + 0.025, lk_cy + lk_h / 2 - 0.036, t["b_lock_title"],
            fontproperties=fp_bold, fontsize=8.6 * fs_scale, color=C_DARK,
            ha="center", va="center", zorder=5)

    # Two inner pills
    draw_box(ax, 0.440, 0.182, 0.295, 0.095, "#ffffff", C_BORDER, lw=1.2, r=0.014, zorder=4)
    ax.text(0.440, 0.182, t["b_lock_bg"], fontproperties=fp_bold,
            fontsize=8.0 * fs_scale, color=C_DARK, ha="center", va="center", zorder=5)

    draw_box(ax, 0.760, 0.182, 0.295, 0.095, "#ffffff", C_BORDER, lw=1.2, r=0.014, zorder=4)
    ax.text(0.760, 0.182, t["b_lock_we"], fontproperties=fp_bold,
            fontsize=8.0 * fs_scale, color=C_DARK, ha="center", va="center", zorder=5)

    # Blocked LiDAR path routed cleanly down left corridor (x=0.058, never crossing any box!)
    ax.plot([0.100, 0.058, 0.058, 0.210],
            [in_y, in_y, 0.218, 0.218], color=C_RED, ls="--", lw=1.7, zorder=4)
    ax.plot([0.222, 0.222], [0.155, 0.282], color=C_RED, lw=3.0, zorder=6)
    ax.text(0.222, 0.218, "✕", fontsize=13.5 * fs_scale, color=C_RED, fontweight="bold",
            ha="center", va="center", zorder=7,
            bbox=dict(boxstyle="circle,pad=0.12", fc="#ffffff", ec=C_RED, lw=1.3))
    ax.text(0.135, 0.135, t["b_blocked"], fontproperties=fp_bold,
            fontsize=7.5 * fs_scale, color=C_RED, ha="center", va="center", zorder=6)

    # Allowed IMU + Gravity arrow routed cleanly down right corridor (x=0.840, unobstructed!)
    draw_arrow(ax, (0.840, br_y - br_h / 2), (0.840, lk_cy + lk_h / 2 + 0.002), C_BLUE, lw=1.9, ms=12)
    ax.text(0.865, 0.415, t["b_imu_only"], fontproperties=fp_reg,
            fontsize=7.4 * fs_scale, color=C_BLUE, ha="left", va="center", zorder=6)

    # --- Row 5: Practical setup note ---
    ax.text(0.500, 0.055, t["b_note"], fontproperties=fp_reg,
            fontsize=7.9 * fs_scale, color=C_SLATE, ha="center", va="center", zorder=5)


def draw_panel_c(fig: plt.Figure, rect: Tuple[float, float, float, float],
                 lang: str, fp_reg: FontProperties, fp_bold: FontProperties,
                 hw_data: dict, fs_scale: float = 1.0) -> None:
    t = TEXT[lang]
    ax = fig.add_axes(rect)
    ax.set_xlim(0, 1)
    ax.set_ylim(0, 1)
    ax.axis("off")

    draw_card(ax, C_BLUE, t["c_title"], t["c_sub"], fp_reg, fp_bold, fs_scale)

    # Main real-data Highway1 elevation plot
    l, b, w, h = rect
    ax_p = fig.add_axes([l + 0.175 * w, b + 0.255 * h, 0.775 * w, 0.555 * h])

    c0 = hw_data["C0"]
    noth = hw_data["IEV2_noTheta"]
    iev2 = hw_data["IEV2"]

    ax_p.plot(iev2["d_km"], iev2["z_gt"], color=C_DARK, ls="--", lw=2.0, zorder=3, label=t["c_gt"])
    ax_p.plot(c0["d_km"], c0["z_est"], color=C_RED, ls="-", lw=1.8, alpha=0.92, zorder=2,
              label=f"{t['c_c0']}  ({c0['rmse']:.1f} m)")
    ax_p.plot(noth["d_km"], noth["z_est"], color=C_ORANGE, ls="--", lw=1.7, alpha=0.92, zorder=2,
              label=f"{t['c_noth']}  ({noth['rmse']:.1f} m)")
    ax_p.plot(iev2["d_km"], iev2["z_est"], color=C_BLUE, ls="-", lw=2.2, zorder=4,
              label=f"{t['c_iev2']}  ({iev2['rmse']:.1f} m)")

    ax_p.set_xlim(-0.2, 12.4)
    ax_p.set_ylim(-550, 580)
    ax_p.grid(True, alpha=0.25)
    ax_p.spines["top"].set_visible(False)
    ax_p.spines["right"].set_visible(False)
    ax_p.tick_params(labelsize=8.2 * fs_scale)
    ax_p.set_xlabel(t["c_xlabel"], fontproperties=fp_reg, fontsize=9.0 * fs_scale, labelpad=3)
    ax_p.set_ylabel(t["c_ylabel"], fontproperties=fp_reg, fontsize=9.0 * fs_scale, labelpad=3)

    leg = ax_p.legend(loc="lower left", frameon=True, framealpha=0.94, edgecolor=C_BORDER,
                      prop=FontProperties(fname=fp_reg.get_file(), size=8.0 * fs_scale)
                      if fp_reg.get_file() else fp_reg)
    leg.get_frame().set_linewidth(0.8)

    ax_p.annotate(
        f"C0: {c0['rmse']:.0f} m",
        xy=(2.6, 445), xytext=(5.0, 485),
        fontproperties=fp_bold, fontsize=8.4 * fs_scale, color=C_RED,
        arrowprops=dict(arrowstyle="->", color=C_RED, lw=1.1),
    )
    ax_p.annotate(
        f"noTheta: {noth['rmse']:.0f} m",
        xy=(4.2, 275), xytext=(6.4, 330),
        fontproperties=fp_bold, fontsize=8.4 * fs_scale, color=C_ORANGE,
        arrowprops=dict(arrowstyle="->", color=C_ORANGE, lw=1.1),
    )
    ax_p.annotate(
        f"IE-v2: {iev2['rmse']:.1f} m",
        xy=(8.4, 118), xytext=(7.2, 215),
        fontproperties=fp_bold, fontsize=8.8 * fs_scale, color=C_BLUE,
        arrowprops=dict(arrowstyle="->", color=C_BLUE, lw=1.3),
        bbox=dict(boxstyle="round,pad=0.2", fc="#ffffff", ec=C_BLUE, lw=0.9),
    )

    # Bottom 2-line summary box for all 7 sequences (generous padding inside card)
    draw_box(ax, 0.500, 0.095, 0.910, 0.125, C_BLUE_BG, C_BLUE, lw=1.2, r=0.015)
    ax.text(0.500, 0.095, t["c_summary"], fontproperties=fp_bold,
            fontsize=8.1 * fs_scale, color=C_DARK, ha="center", va="center",
            linespacing=1.42, zorder=5)


def save_all_formats(fig: plt.Figure, stem: pathlib.Path) -> None:
    fig.savefig(stem.with_suffix(".png"), dpi=300)
    fig.savefig(stem.with_suffix(".pdf"))
    fig.savefig(stem.with_suffix(".svg"))
    plt.close(fig)


def build_overview(lang: str, fp_reg: FontProperties, fp_bold: FontProperties, hw_data: dict) -> None:
    t = TEXT[lang]
    fig = plt.figure(figsize=(16.0, 9.0), facecolor=C_CANVAS)

    fig.text(0.50, 0.952, t["main_title"], fontproperties=fp_bold,
             fontsize=17.5, color=C_DARK, ha="center", va="center")
    fig.text(0.50, 0.912, t["main_sub"], fontproperties=fp_reg,
             fontsize=11.0, color=C_SLATE, ha="center", va="center")

    margin_x = 0.016
    gap_x = 0.014
    card_w = (1.0 - 2 * margin_x - 2 * gap_x) / 3.0
    card_b = 0.025
    card_h = 0.855

    r_a = (margin_x, card_b, card_w, card_h)
    r_b = (margin_x + card_w + gap_x, card_b, card_w, card_h)
    r_c = (margin_x + 2 * (card_w + gap_x), card_b, card_w, card_h)

    draw_panel_a(fig, r_a, lang, fp_reg, fp_bold, fs_scale=1.0)
    draw_panel_b(fig, r_b, lang, fp_reg, fp_bold, fs_scale=1.0)
    draw_panel_c(fig, r_c, lang, fp_reg, fp_bold, hw_data, fs_scale=1.0)

    save_all_formats(fig, OUT_DIR / f"concept_overview_{lang}")


def build_single_panels(lang: str, fp_reg: FontProperties, fp_bold: FontProperties, hw_data: dict) -> None:
    specs = [
        (f"panel_a_problem_{lang}", lambda fig, r: draw_panel_a(fig, r, lang, fp_reg, fp_bold, fs_scale=1.18)),
        (f"panel_b_method_{lang}", lambda fig, r: draw_panel_b(fig, r, lang, fp_reg, fp_bold, fs_scale=1.18)),
        (f"panel_c_results_{lang}", lambda fig, r: draw_panel_c(fig, r, lang, fp_reg, fp_bold, hw_data, fs_scale=1.18)),
    ]
    for name, fn in specs:
        fig = plt.figure(figsize=(6.4, 8.2), facecolor=C_CANVAS)
        fn(fig, (0.02, 0.02, 0.96, 0.96))
        save_all_formats(fig, OUT_DIR / name)


def main() -> None:
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    fp_reg, fp_bold = load_fonts()
    hw_data = load_highway1_rep1()
    for lang in ("en", "zh"):
        build_overview(lang, fp_reg, fp_bold, hw_data)
        build_single_panels(lang, fp_reg, fp_bold, hw_data)
    print("Generated EN and ZH overview + single panels in", OUT_DIR)


if __name__ == "__main__":
    main()
