#!/usr/bin/env python3
"""Dual-protocol evaluation tables (4-DoF Protocol A + SE3 Umeyama Protocol B) for blind test.

Host: 9950x (container lio-lab, /project).
Outputs:
  - outputs/paper/blind_tables/metrics.json
  - outputs/paper/blind_tables/tables.md
"""
import datetime as dt
import json
import math
import pathlib
import sys
from typing import Any, Dict, List, Optional

import numpy as np
import yaml

REPO = pathlib.Path("/project")
MATRIX_PATH = REPO / "configs/blind/matrix.yaml"
CALIB_DIR = REPO / "outputs/blind/judge/calib"
IN_ROOT = REPO / "outputs/blind"
OUT_DIR = REPO / "outputs/paper/blind_tables"

TARGET_SEQS = [
    "Boreas_freeway",
    "Boreas_skyway",
    "CountryRoad1",
    "ForestRoad1",
    "Highway1",
    "InnerCity1",
    "Suburb1",
]
MODE_ORDER = ["C0", "C0_warm", "IEV2", "IEV2_noTheta", "IEV2_cold"]

sys.path.insert(0, str(REPO / "scripts/blind"))
import judge_blind as J  # noqa: E402


def compute_se3_position_metrics(run_dir: pathlib.Path, gt: dict, dataset: str) -> Dict[str, Any]:
    """Protocol B: position-only SE3 Umeyama ATE & vertical RMSE.

    - Boreas: vertical axis is refsys/gravity_up.txt (which equals +Z of gt['p_lvl']).
      We verify invariance between raw p_gt + gravity_up projection and p_lvl + Z projection.
    - Odyssey: GT uses gt['p_lvl'] (leveled by GT attitude + refsys/imu.txt gravity),
      while estimated positions undergo SE3 Umeyama alignment only.
    """
    tum = np.loadtxt(run_dir / "trajectory.tum")
    if tum.ndim == 1:
        tum = tum[None, :]
    ie, ig = J.associate(tum[:, 0], gt["gt_t"], max_dt=0.06)
    p_e = tum[ie, 1:4]
    p_g_lvl = gt["p_lvl"][ig]
    R_se3, t_se3 = J.umeyama_se3(p_e, p_g_lvl)
    err_se3 = (R_se3 @ p_e.T).T + t_se3 - p_g_lvl
    ate_rmse = float(np.sqrt(np.mean(np.sum(err_se3 ** 2, axis=1))))
    vert_rmse = float(np.sqrt(np.mean(err_se3[:, 2] ** 2)))

    max_frame_diff = None
    if dataset == "boreas":
        g_up_path = gt["seq_dir"] / "refsys/gravity_up.txt"
        g_up = np.loadtxt(g_up_path).reshape(3)
        u = g_up / np.linalg.norm(g_up)
        p_g_raw = gt["p_gt"][ig]
        R_raw, t_raw = J.umeyama_se3(p_e, p_g_raw)
        err_raw = (R_raw @ p_e.T).T + t_raw - p_g_raw
        ate_raw = float(np.sqrt(np.mean(np.sum(err_raw ** 2, axis=1))))
        vert_raw = float(np.sqrt(np.mean((err_raw @ u) ** 2)))
        max_frame_diff = float(max(abs(ate_rmse - ate_raw), abs(vert_rmse - vert_raw)))
        if max_frame_diff > 1e-6:
            raise RuntimeError(
                f"Boreas SE3 frame check failed for {run_dir}: diff={max_frame_diff}"
            )

    return {
        "n_assoc_se3": int(len(ie)),
        "se3_ate_rmse_m": ate_rmse,
        "se3_vert_rmse_m": vert_rmse,
        "boreas_frame_invariance_diff_m": max_frame_diff,
    }


def agg_metric(vals: List[Optional[float]], c0_mean: Optional[float] = None) -> Dict[str, Any]:
    clean = [float(v) for v in vals if v is not None and not math.isnan(float(v))]
    if not clean:
        return {"n": 0, "mean": None, "std": None, "min": None, "max": None, "ratio_vs_c0": None, "values": []}
    mean_v = float(np.mean(clean))
    std_v = float(np.std(clean, ddof=1)) if len(clean) > 1 else None
    ratio = (mean_v / c0_mean) if (c0_mean is not None and c0_mean != 0.0) else None
    return {
        "n": len(clean),
        "mean": mean_v,
        "std": std_v,
        "min": float(np.min(clean)),
        "max": float(np.max(clean)),
        "ratio_vs_c0": ratio,
        "values": clean,
    }


def fmt_ms(stat: dict, dec: int = 3) -> str:
    m, s = stat.get("mean"), stat.get("std")
    if m is None:
        return "—"
    if s is None:
        return f"{m:.{dec}f}"
    return f"{m:.{dec}f} ± {s:.{dec}f}"


def fmt_ratio(stat: dict, is_c0: bool = False) -> str:
    if stat.get("mean") is None:
        return "—"
    if is_c0:
        return "1.000×"
    r = stat.get("ratio_vs_c0")
    if r is None:
        return "—"
    return f"{r:.3f}×"


def main() -> None:
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    matrix = yaml.safe_load(MATRIX_PATH.read_text())
    seq_map = {s["seq_id"]: s for s in matrix["sequences"]}
    ds_map = matrix["datasets"]

    all_runs: Dict[str, Dict[str, List[dict]]] = {}
    all_summaries: Dict[str, Dict[str, dict]] = {}
    seq_meta: Dict[str, dict] = {}

    for sid in TARGET_SEQS:
        s_cfg = seq_map[sid]
        ds_cfg = ds_map[s_cfg["dataset"]]
        ext_info = J.resolve_extrinsic_for_sequence(s_cfg, ds_cfg, CALIB_DIR)
        gt = J.load_gt_cache_generic(s_cfg, ds_cfg, ext_info)
        path_km = float(np.sum(np.linalg.norm(np.diff(gt["p_lvl"], axis=0), axis=1)) / 1000.0)
        seq_meta[sid] = {
            "seq_id": sid,
            "seq": s_cfg["seq"],
            "group": s_cfg["group"],
            "dataset": s_cfg["dataset"],
            "eval_protocol": s_cfg["eval_protocol"],
            "duration_s": s_cfg.get("duration_s"),
            "path_km": round(path_km, 3),
            "qualified": bool(ext_info["qualified"]),
            "gt_cal": ext_info["gt_cal"],
            "calib_source": ext_info["source"],
        }

        all_runs[sid] = {}
        all_summaries[sid] = {}
        runs_cfg = s_cfg.get("runs", {})
        modes_present = [m for m in MODE_ORDER if m in runs_cfg]

        for mode in modes_present:
            n_rep = int(runs_cfg[mode])
            recs = []
            for rep in range(1, n_rep + 1):
                run_dir = IN_ROOT / sid / mode / f"rep{rep}"
                if not (run_dir / "trajectory.tum").exists():
                    raise FileNotFoundError(f"Missing trajectory.tum: {run_dir}")
                ev, off = J.eval_run_inmem(run_dir, gt)
                t5 = J.compute_rpe_t5_and_bend_metrics(run_dir, gt)
                drot_t10 = J.compute_drot_max_after_10s(run_dir, gt) if gt["qualified"] else None
                se3_b = compute_se3_position_metrics(run_dir, gt, s_cfg["dataset"])

                is_b = s_cfg["eval_protocol"] == "B"
                rec = {
                    "rep": rep,
                    "run_dir": str(run_dir.relative_to(REPO)),
                    "proto_a_z_m": float(t5["yaw4dof_z_t5_rmse_m"] if is_b else ev["yaw4dof_z_rmse_m"]),
                    "proto_a_xy_m": float(t5["yaw4dof_xy_t5_rmse_m"] if is_b else ev["yaw4dof_xy_rmse_m"]),
                    "proto_a_rpe_100m_m": float(t5["rpe_100m_t5_m"] if is_b else off["rpe_100m_m"]),
                    "proto_a_tilt_drift_max_deg": (
                        t5["tilt_drift_max_t5_deg"] if is_b else ev["tilt_drift_max_deg"]
                    ),
                    "z_full_m": float(ev["yaw4dof_z_rmse_m"]),
                    "xy_full_m": float(ev["yaw4dof_xy_rmse_m"]),
                    "rpe_full_m": float(off["rpe_100m_m"]),
                    "tilt_full_deg": ev["tilt_drift_max_deg"],
                    "z_t5_m": float(t5["yaw4dof_z_t5_rmse_m"]),
                    "xy_t5_m": float(t5["yaw4dof_xy_t5_rmse_m"]),
                    "rpe_t5_m": float(t5["rpe_100m_t5_m"]),
                    "rpe_seg0_t5_m": float(t5["rpe_seg0_t5_m"]),
                    "tilt_t5_deg": t5["tilt_drift_max_t5_deg"],
                    "drot_t10_deg": drot_t10,
                    "se3_ate_rmse_m": se3_b["se3_ate_rmse_m"],
                    "se3_vert_rmse_m": se3_b["se3_vert_rmse_m"],
                    "se3_ate_eval_rounded_m": float(ev["se3_ate_rmse_m"]),
                    "boreas_frame_invariance_diff_m": se3_b["boreas_frame_invariance_diff_m"],
                }
                recs.append(rec)
            all_runs[sid][mode] = recs

        metric_keys = [
            "proto_a_z_m",
            "proto_a_xy_m",
            "proto_a_rpe_100m_m",
            "proto_a_tilt_drift_max_deg",
            "z_full_m",
            "xy_full_m",
            "rpe_full_m",
            "tilt_full_deg",
            "z_t5_m",
            "xy_t5_m",
            "rpe_t5_m",
            "tilt_t5_deg",
            "drot_t10_deg",
            "se3_ate_rmse_m",
            "se3_vert_rmse_m",
        ]
        c0_means: Dict[str, Optional[float]] = {}
        c0_recs = all_runs[sid]["C0"]
        for mk in metric_keys:
            c0_agg = agg_metric([r[mk] for r in c0_recs])
            c0_means[mk] = c0_agg["mean"]

        for mode, recs in all_runs[sid].items():
            all_summaries[sid][mode] = {
                "n": len(recs),
                **{mk: agg_metric([r[mk] for r in recs], c0_means[mk]) for mk in metric_keys},
            }

    payload = {
        "host": "9950x",
        "generated_utc": dt.datetime.now(dt.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "matrix_path": str(MATRIX_PATH.relative_to(REPO)),
        "calib_dir": str(CALIB_DIR.relative_to(REPO)),
        "notes": {
            "protocol_a": "4-DoF yaw+xyz alignment (full-span for Group A/D; t>=5s slice for Group B matching verdict gates). ForestRoad1 tilt skipped due to unqualified extrinsic (fallback none).",
            "protocol_b": "Position-only SE3 Umeyama against gravity-leveled GT (Boreas: refsys/gravity_up.txt; Odyssey: p_lvl from load_gt_cache_generic, estimation side SE3 only).",
            "std_definition": "Sample standard deviation (ddof=1) when n>1; null when n=1.",
            "ratio_definition": "mode mean / C0 mean.",
        },
        "sequences": seq_meta,
        "summary": all_summaries,
        "runs": all_runs,
    }
    (OUT_DIR / "metrics.json").write_text(json.dumps(payload, indent=2, ensure_ascii=False) + "\n")

    lines = [
        "# 盲测结果双口径指标汇总表",
        "",
        "- **主机与仓库**：`9950x`（容器 `lio-lab`，`/project`）",
        "- **数据来源**：`outputs/blind/<seq_id>/<mode>/rep<k>/`，评测函数复用 `scripts/blind/judge_blind.py`",
        "- **统计口径**：各配置均值 ± 样本标准差（`n=3`；Group A 的 `IEV2_cold` 仅 `n=1`，不报标准差），比例统一为相对同序列 `C0` 均值之比",
        "- **口径 A（4 自由度，与判定同口径）**：A/D 组取全程；B 组（`Highway1`、`InnerCity1`）按判定口径取 `t>=5s` 切片（B 组全程与 `max‖Δrot‖(t≥10s)` 另见表 3）。`ForestRoad1` 因外参未通过质检（`fallback: none`）省略局部倾角指标",
        "- **口径 B（SE3 Umeyama，仅位置）**：Boreas 以 `refsys/gravity_up.txt` 为竖直方向；Odyssey 以 `load_gt_cache_generic` 返回的 `p_lvl`（GT 重力调平系）为目标，估计轨迹仅做 SE3 Umeyama 对齐",
        "",
        "## 表 1：口径 A（4 自由度，与判定同口径）",
        "",
        "| 序列 | 组别 | 配置 | n | Z 误差 (m) | Z 比 C0 | XY 误差 (m) | XY 比 C0 | 100 m RPE (m) | RPE 比 C0 | 最大倾角漂移 (°) | 倾角比 C0 |",
        "| --- | :---: | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |",
    ]
    for sid in TARGET_SEQS:
        meta = seq_meta[sid]
        grp_lbl = f"{meta['group']} ({'t≥5s' if meta['eval_protocol']=='B' else '全程'})"
        for mode, s in all_summaries[sid].items():
            is_c0 = mode == "C0"
            lines.append(
                f"| {sid} | {grp_lbl} | {mode} | {s['n']} | "
                f"{fmt_ms(s['proto_a_z_m'], 3)} | {fmt_ratio(s['proto_a_z_m'], is_c0)} | "
                f"{fmt_ms(s['proto_a_xy_m'], 3)} | {fmt_ratio(s['proto_a_xy_m'], is_c0)} | "
                f"{fmt_ms(s['proto_a_rpe_100m_m'], 4)} | {fmt_ratio(s['proto_a_rpe_100m_m'], is_c0)} | "
                f"{fmt_ms(s['proto_a_tilt_drift_max_deg'], 3)} | {fmt_ratio(s['proto_a_tilt_drift_max_deg'], is_c0)} |"
            )

    lines += [
        "",
        "## 表 2：口径 B（SE3 Umeyama，仅位置）",
        "",
        "| 序列 | 数据集 | 里程 (km) | 配置 | n | SE3 ATE (m) | ATE 比 C0 | 竖直方向 RMSE (m) | 竖直比 C0 |",
        "| --- | --- | ---: | --- | ---: | ---: | ---: | ---: | ---: |",
    ]
    for sid in TARGET_SEQS:
        meta = seq_meta[sid]
        for mode, s in all_summaries[sid].items():
            is_c0 = mode == "C0"
            lines.append(
                f"| {sid} | {meta['dataset']} | {meta['path_km']:.2f} | {mode} | {s['n']} | "
                f"{fmt_ms(s['se3_ate_rmse_m'], 3)} | {fmt_ratio(s['se3_ate_rmse_m'], is_c0)} | "
                f"{fmt_ms(s['se3_vert_rmse_m'], 3)} | {fmt_ratio(s['se3_vert_rmse_m'], is_c0)} |"
            )

    lines += [
        "",
        "## 表 3：B 组序列（Highway1、InnerCity1）全程切片与判定倾角补充对照",
        "",
        "| 序列 | 配置 | n | 全程 Z (m) | 全程 XY (m) | 全程 RPE (m) | 全程倾角 (°) | t≥5s 倾角 (°) | max‖Δrot‖(t≥10s) 均值±标准差 / 最大值 (°) |",
        "| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |",
    ]
    for sid in ["Highway1", "InnerCity1"]:
        for mode, s in all_summaries[sid].items():
            drot_ms = fmt_ms(s["drot_t10_deg"], 4)
            drot_mx = f"{s['drot_t10_deg']['max']:.4f}" if s["drot_t10_deg"]["max"] is not None else "—"
            lines.append(
                f"| {sid} | {mode} | {s['n']} | "
                f"{fmt_ms(s['z_full_m'], 3)} | {fmt_ms(s['xy_full_m'], 3)} | "
                f"{fmt_ms(s['rpe_full_m'], 4)} | {fmt_ms(s['tilt_full_deg'], 3)} | "
                f"{fmt_ms(s['tilt_t5_deg'], 3)} | {drot_ms} / {drot_mx} |"
            )

    (OUT_DIR / "tables.md").write_text("\n".join(lines) + "\n")
    print(f"Wrote {OUT_DIR / 'metrics.json'} and {OUT_DIR / 'tables.md'}")


if __name__ == "__main__":
    main()
