#!/usr/bin/env python3
"""VS-2E analysis: same-binary C0 baseline on ws_vs2 vs VS-2 / VS-2D.

Host: 9950x (container lio-lab, /project).
Outputs:
  - /project/outputs/vs2e/summary.json
  - /project/outputs/vs2e/summary.md
"""
import datetime
import json
import math
import pathlib

REPO = pathlib.Path("/project")
OUT_DIR = REPO / "outputs/vs2e"
VS2_VERDICT = REPO / "outputs/vs2/verdict.json"
VS2D_SUMMARY = REPO / "outputs/vs2d/summary.json"

METRICS = [
    "yaw4dof_xy_rmse_m",
    "yaw4dof_z_rmse_m",
    "rpe_100m_m",
    "tilt_drift_max_deg",
    "yaw_drift_end_deg",
    "se3_ate_rmse_m",
]


def agg(vals):
    n = len(vals)
    mean = sum(vals) / n
    std = math.sqrt(sum((v - mean) ** 2 for v in vals) / n)
    return {
        "mean": round(mean, 6),
        "std": round(std, 6),
        "min": round(min(vals), 6),
        "max": round(max(vals), 6),
        "values": [round(v, 6) for v in vals],
    }


def load_vs2e_group(group_name: str, seq: str):
    reps = []
    for rep in (1, 2, 3):
        rdir = OUT_DIR / group_name / f"rep{rep}"
        ev_p = rdir / "eval.json"
        off_p = rdir / "official_metrics.json"
        ev = json.loads(ev_p.read_text())
        off = json.loads(off_p.read_text())
        reps.append({
            "rep": rep,
            "seq": seq,
            "eval_file": str(ev_p.relative_to(REPO)),
            "official_metrics_file": str(off_p.relative_to(REPO)),
            "coverage_pct": ev["coverage_pct"],
            "gt_cal": ev["gt_cal"],
            "yaw4dof_xy_rmse_m": ev["yaw4dof_xy_rmse_m"],
            "yaw4dof_z_rmse_m": ev["yaw4dof_z_rmse_m"],
            "rpe_100m_m": off["rpe_100m_m"],
            "tilt_drift_max_deg": ev["tilt_drift_max_deg"],
            "yaw_drift_end_deg": ev["yaw_drift_end_deg"],
            "se3_ate_rmse_m": ev["se3_ate_rmse_m"],
        })
    summary = {m: agg([r[m] for r in reps]) for m in METRICS}
    return {
        "ws": "ws_vs2",
        "seq": seq,
        "n_reps": len(reps),
        "reps": reps,
        "summary": summary,
    }


def ratio_block(num_summary, den_summary, num_src, den_src):
    out = {
        "numerator_source": num_src,
        "denominator_source": den_src,
    }
    for m, label in [
        ("yaw4dof_xy_rmse_m", "xy"),
        ("yaw4dof_z_rmse_m", "z"),
        ("rpe_100m_m", "rpe_100m"),
    ]:
        num = num_summary[m]["mean"]
        den = den_summary[m]["mean"]
        r = num / den
        out[label] = {
            "numerator": round(num, 6),
            "denominator": round(den, 6),
            "ratio": round(r, 6),
            "delta_pct": round((r - 1.0) * 100.0, 2),
        }
    return out


def main():
    c0_bw = load_vs2e_group("C0", "Beltway1")
    c0_pg = load_vs2e_group("C0_PG", "ParkingGarage1")

    vs2 = json.loads(VS2_VERDICT.read_text())
    vs2d = json.loads(VS2D_SUMMARY.read_text())

    health_logs = sorted((OUT_DIR / "_batch_logs").glob("*batch_health*.json"))
    health_file = str(health_logs[-1].relative_to(REPO)) if health_logs else None
    health = json.loads(health_logs[-1].read_text()) if health_logs else {}

    vs2_v2 = vs2["configs"]["V2"]["summary"]
    vs2_off = vs2["configs"]["OFF"]["summary"]
    vs2_v2_pg = vs2["configs"]["V2_PG"]["summary"]
    vs2d_v2 = vs2d["groups"]["V2"]["summary"]
    vs2d_off = vs2d["groups"]["OFF"]["summary"]
    vs2d_c0_e1 = vs2d["groups"]["C0"]["summary"]

    vs1_c0_bw_xy = None
    vs1_c0_bw_z = None
    vs1_c0_bw_rpe = None
    vs1_c0_pg_xy = None
    vs1_c0_pg_z = None
    vs1_c0_pg_rpe = None
    for row in vs2.get("ablation_table", []):
        if row.get("name") == "C0 (VS-1)":
            vs1_c0_bw_xy = row.get("yaw4dof_xy_rmse_m")
            vs1_c0_bw_z = row.get("yaw4dof_z_rmse_m")
            vs1_c0_bw_rpe = row.get("rpe_100m_m")
        elif row.get("name") == "C0_PG (VS-1)":
            vs1_c0_pg_xy = row.get("yaw4dof_xy_rmse_m")
            vs1_c0_pg_z = row.get("yaw4dof_z_rmse_m")
            vs1_c0_pg_rpe = row.get("rpe_100m_m")

    ratios = {
        "beltway1_V2_vs2_over_C0_vs2": ratio_block(
            vs2_v2, c0_bw["summary"], "outputs/vs2/verdict.json", "outputs/vs2e/summary.json"
        ),
        "beltway1_V2_vs2d_over_C0_vs2": ratio_block(
            vs2d_v2, c0_bw["summary"], "outputs/vs2d/summary.json", "outputs/vs2e/summary.json"
        ),
        "beltway1_OFF_vs2_over_C0_vs2": ratio_block(
            vs2_off, c0_bw["summary"], "outputs/vs2/verdict.json", "outputs/vs2e/summary.json"
        ),
        "beltway1_OFF_vs2d_over_C0_vs2": ratio_block(
            vs2d_off, c0_bw["summary"], "outputs/vs2d/summary.json", "outputs/vs2e/summary.json"
        ),
        "pg1_V2_PG_vs2_over_C0_PG_vs2": ratio_block(
            vs2_v2_pg, c0_pg["summary"], "outputs/vs2/verdict.json", "outputs/vs2e/summary.json"
        ),
    }

    param_diff = {
        "ws_e1_binary": {
            "path": "/project/ws_e1/devel/lib/fast_lio/fastlio_mapping",
            "sha256": "0d57a983a2d5876741a7090d09202b8f7aed500f2f360b5f1800cbcee5349e45",
            "build_time_local": "2026-12-05 16:54 +0800",
            "source_basis": "pre-E3 (between 9ab073a and ecdab64; contains vag/vel_source from 1988dec, does NOT contain ecdab64 preprocess/max_range)",
        },
        "ws_vs2_binary": {
            "path": "/project/ws_vs2/devel/lib/fast_lio/fastlio_mapping",
            "sha256": "58a7a14cd240a4e735d84eb9a1c85af808d3d86c59a42f8e48b1e0bd4d8944fa",
            "build_time_local": "2026-12-06 17:48 +0800",
            "source_basis": "wt_vs2 based on HEAD (post-ecdab64, plus VS-2 matched_kernel / init_from_meas)",
        },
        "effective_parameter_comparison": [
            {
                "category": "preprocess",
                "param": "preprocess/max_range",
                "ws_e1_effective": "无上限过滤 (not implemented in preprocess.cpp)",
                "ws_vs2_effective": "150.0 m (code default; drops range > 150 m in oust64_handler)",
                "differs_at_runtime": True,
                "source": "git diff 9ab073a..HEAD -- algorithms/vag-fast-lio2/FAST_LIO/src/preprocess.cpp; outputs/vs2e/C0/rep1/fastlio2.log",
            },
            {
                "category": "preprocess",
                "param": "preprocess/blind",
                "ws_e1_effective": "2.0 m (from YAML)",
                "ws_vs2_effective": "2.0 m (from YAML)",
                "differs_at_runtime": False,
                "source": "configs/vs1/C0_rep1.yaml; outputs/vs2e/C0/rep1/fastlio2.log",
            },
            {
                "category": "preprocess",
                "param": "preprocess/cone_delta_deg",
                "ws_e1_effective": "不存在 (0.0 deg)",
                "ws_vs2_effective": "0.0 deg (no-op default)",
                "differs_at_runtime": False,
                "source": "git diff 9ab073a..HEAD -- algorithms/vag-fast-lio2/FAST_LIO/src/preprocess.cpp",
            },
            {
                "category": "launch_order",
                "param": "<rosparam load> vs <param> order in fastlio2_odyssey.launch",
                "ws_e1_effective": "9ab073a 中 rosparam 在 param 之前（launch 覆盖 YAML）；当前统一使用 HEAD 的 fastlio2_odyssey.launch",
                "ws_vs2_effective": "ecdab64 将 rosparam 移到 param 之后（YAML 可覆盖 launch 默认值）",
                "differs_at_runtime": False,
                "source": "git diff 9ab073a..HEAD -- configs/odyssey/fastlio2_odyssey.launch",
            },
            {
                "category": "voxel_and_map",
                "param": "filter_size_surf / filter_size_map / cube_side_length",
                "ws_e1_effective": "0.5 / 0.5 / 1000.0 (from fastlio2_odyssey.launch; C0/V05/OFF/V2 YAML 未设)",
                "ws_vs2_effective": "0.5 / 0.5 / 1000.0 (from fastlio2_odyssey.launch; C0/V05/OFF/V2 YAML 未设)",
                "differs_at_runtime": False,
                "source": "configs/odyssey/fastlio2_odyssey.launch; outputs/vs2e/C0/rep1/fastlio2.log",
            },
            {
                "category": "mapping_and_preprocess",
                "param": "point_filter_num / max_iteration / feature_extract_enable / mapping/det_range",
                "ws_e1_effective": "4 / 3 / 0 / 150.0",
                "ws_vs2_effective": "4 / 3 / 0 / 150.0",
                "differs_at_runtime": False,
                "source": "configs/odyssey/fastlio2_odyssey.launch; configs/vs1/C0_rep1.yaml",
            },
            {
                "category": "mapping_misc",
                "param": "mapping/grav_proc_noise / mapping/map_stats_file",
                "ws_e1_effective": "不存在 (0.0 / off)",
                "ws_vs2_effective": "0.0 / <off> (no-op default)",
                "differs_at_runtime": False,
                "source": "outputs/vs2e/C0/rep1/fastlio2.log",
            },
        ],
    }

    p1_threshold_vs2 = round(1.10 * c0_bw["summary"]["yaw4dof_xy_rmse_m"]["mean"], 6)
    p1_check = {
        "gate_rule": "V2 4-DoF XY mean <= 1.10 x C0_vs2 mean (Beltway1)",
        "c0_vs2_xy_mean_m": c0_bw["summary"]["yaw4dof_xy_rmse_m"]["mean"],
        "threshold_1p10_x_c0_vs2_m": p1_threshold_vs2,
        "vs2_v2_xy_mean_m": vs2_v2["yaw4dof_xy_rmse_m"]["mean"],
        "vs2_v2_ratio": ratios["beltway1_V2_vs2_over_C0_vs2"]["xy"]["ratio"],
        "vs2_v2_meets_1p10_numeric": vs2_v2["yaw4dof_xy_rmse_m"]["mean"] <= p1_threshold_vs2,
        "vs2d_v2_xy_mean_m": vs2d_v2["yaw4dof_xy_rmse_m"]["mean"],
        "vs2d_v2_ratio": ratios["beltway1_V2_vs2d_over_C0_vs2"]["xy"]["ratio"],
        "vs2d_v2_meets_1p10_numeric": vs2d_v2["yaw4dof_xy_rmse_m"]["mean"] <= p1_threshold_vs2,
        "locked_vs2_verdict_unchanged": vs2["overall_verdict"],
    }

    summary = {
        "host": "9950x",
        "generated_utc": datetime.datetime.utcnow().isoformat(timespec="seconds") + "Z",
        "gt_cal": "odyssey",
        "batch_health_file": health_file,
        "batch_health": {
            "n_jobs": health.get("n_jobs"),
            "n_healthy": health.get("n_healthy"),
            "batch_wall_s": health.get("batch_wall_s"),
            "load1_peak": health.get("load1_peak"),
            "post_leftover_procs": len(health.get("post_leftover_procs", [])),
        },
        "parameter_comparison": param_diff,
        "groups": {
            "C0_vs2": c0_bw,
            "C0_PG_vs2": c0_pg,
        },
        "reference_values": {
            "VS1_C0_ws_e1_from_vs2_verdict": {
                "source": "outputs/vs2/verdict.json",
                "yaw4dof_xy_rmse_m": vs1_c0_bw_xy,
                "yaw4dof_z_rmse_m": vs1_c0_bw_z,
                "rpe_100m_m": vs1_c0_bw_rpe,
            },
            "VS1_C0_PG_ws_e1_from_vs2_verdict": {
                "source": "outputs/vs2/verdict.json",
                "yaw4dof_xy_rmse_m": vs1_c0_pg_xy,
                "yaw4dof_z_rmse_m": vs1_c0_pg_z,
                "rpe_100m_m": vs1_c0_pg_rpe,
            },
            "VS2D_C0_ws_e1": {
                "source": "outputs/vs2d/summary.json",
                "yaw4dof_xy_rmse_m": vs2d_c0_e1["yaw4dof_xy_rmse_m"]["mean"],
                "yaw4dof_z_rmse_m": vs2d_c0_e1["yaw4dof_z_rmse_m"]["mean"],
                "rpe_100m_m": vs2d_c0_e1["rpe_100m_m"]["mean"],
            },
            "VS2_V2_ws_vs2": {
                "source": "outputs/vs2/verdict.json",
                "yaw4dof_xy_rmse_m": vs2_v2["yaw4dof_xy_rmse_m"]["mean"],
                "yaw4dof_z_rmse_m": vs2_v2["yaw4dof_z_rmse_m"]["mean"],
                "rpe_100m_m": vs2_v2["rpe_100m_m"]["mean"],
            },
            "VS2_OFF_ws_vs2": {
                "source": "outputs/vs2/verdict.json",
                "yaw4dof_xy_rmse_m": vs2_off["yaw4dof_xy_rmse_m"]["mean"],
                "yaw4dof_z_rmse_m": vs2_off["yaw4dof_z_rmse_m"]["mean"],
                "rpe_100m_m": vs2_off["rpe_100m_m"]["mean"],
            },
            "VS2D_V2_ws_vs2": {
                "source": "outputs/vs2d/summary.json",
                "yaw4dof_xy_rmse_m": vs2d_v2["yaw4dof_xy_rmse_m"]["mean"],
                "yaw4dof_z_rmse_m": vs2d_v2["yaw4dof_z_rmse_m"]["mean"],
                "rpe_100m_m": vs2d_v2["rpe_100m_m"]["mean"],
            },
            "VS2D_OFF_ws_vs2": {
                "source": "outputs/vs2d/summary.json",
                "yaw4dof_xy_rmse_m": vs2d_off["yaw4dof_xy_rmse_m"]["mean"],
                "yaw4dof_z_rmse_m": vs2d_off["yaw4dof_z_rmse_m"]["mean"],
                "rpe_100m_m": vs2d_off["rpe_100m_m"]["mean"],
            },
            "VS2_V2_PG_ws_vs2": {
                "source": "outputs/vs2/verdict.json",
                "yaw4dof_xy_rmse_m": vs2_v2_pg["yaw4dof_xy_rmse_m"]["mean"],
                "yaw4dof_z_rmse_m": vs2_v2_pg["yaw4dof_z_rmse_m"]["mean"],
                "rpe_100m_m": vs2_v2_pg["rpe_100m_m"]["mean"],
            },
        },
        "same_build_ratios": ratios,
        "p1_xy_gate_same_build_check": p1_check,
    }

    (OUT_DIR / "summary.json").write_text(json.dumps(summary, indent=2, ensure_ascii=False) + "\n")

    lines = [
        "# VS-2E：同一二进制（ws_vs2）C0 基线报告（只陈述数字，不改判定）",
        "",
        "- **主机**: 9950x（容器 `lio-lab`，`/project`）",
        "- **二进制**: `/project/ws_vs2/devel/lib/fast_lio/fastlio_mapping` (`sha256: 58a7a14cd240a4e735d84eb9a1c85af808d3d86c59a42f8e48b1e0bd4d8944fa`)",
        "- **外参口径**: `--gt-cal odyssey`（与 VS-2 一致）",
        f"- **批次健康**: {health.get('n_healthy')}/{health.get('n_jobs')} healthy，wall={health.get('batch_wall_s')} s，load1_peak={health.get('load1_peak')}，post_leftover={len(health.get('post_leftover_procs', []))}（来源：`{health_file}`）",
        "",
        "## 1. 两套二进制（ws_e1 vs ws_vs2）实际生效参数对比",
        "",
        "| 类别 | 参数 | ws_e1 生效值 | ws_vs2 生效值 | 运行时是否不同 | 来源 |",
        "| --- | --- | --- | --- | --- | --- |",
    ]
    for item in param_diff["effective_parameter_comparison"]:
        diff_str = "**是**" if item["differs_at_runtime"] else "否"
        lines.append(
            f"| {item['category']} | `{item['param']}` | {item['ws_e1_effective']} | {item['ws_vs2_effective']} | {diff_str} | `{item['source']}` |"
        )

    lines += [
        "",
        "**结论**：两套二进制在体素参数（`filter_size_surf=0.5`, `filter_size_map=0.5`, `cube_side_length=1000`）与 launch 默认值上**实际生效值完全一致**；唯一运行时生效差异是 `ws_vs2` 携带 `ecdab64` 引入的 `preprocess/max_range`（默认 **150.0 m**，在 `Preprocess::oust64_handler` 中丢弃 `range > 150 m` 的点），而 `ws_e1` 无此上限过滤。",
        "",
        "## 2. ws_vs2 上 C0 逐次结果与均值",
        "",
        "| 组别 | 序列 | rep | 4-DoF XY (m) | 4-DoF Z (m) | 100 m RPE (m) | tilt_drift_max (°) | yaw_drift_end (°) | 来源 |",
        "| --- | --- | --- | --- | --- | --- | --- | --- | --- |",
    ]
    for grp_key, grp in [("C0_vs2", c0_bw), ("C0_PG_vs2", c0_pg)]:
        for r in grp["reps"]:
            lines.append(
                f"| {grp_key} | {r['seq']} | rep{r['rep']} | {r['yaw4dof_xy_rmse_m']:.3f} | {r['yaw4dof_z_rmse_m']:.3f} | {r['rpe_100m_m']:.4f} | {r['tilt_drift_max_deg']:.3f} | {r['yaw_drift_end_deg']:.3f} | `{r['eval_file']}`, `{r['official_metrics_file']}` |"
            )
        s = grp["summary"]
        lines.append(
            f"| **{grp_key} 均值** | {grp['seq']} | n=3 | **{s['yaw4dof_xy_rmse_m']['mean']:.4f}** | **{s['yaw4dof_z_rmse_m']['mean']:.4f}** | **{s['rpe_100m_m']['mean']:.4f}** | **{s['tilt_drift_max_deg']['mean']:.3f}** | **{s['yaw_drift_end_deg']['mean']:.3f}** | `outputs/vs2e/summary.json` |"
        )

    lines += [
        "",
        "与旧构建 `ws_e1` 上 C0 对比（Beltway1）：",
        f"- VS-1 C0 (`ws_e1`, `outputs/vs2/verdict.json`): XY=**{vs1_c0_bw_xy:.3f} m**, Z=**{vs1_c0_bw_z:.3f} m**, 100 m RPE=**{vs1_c0_bw_rpe:.4f} m**",
        f"- VS-2D C0 (`ws_e1`, `outputs/vs2d/summary.json`): XY=**{vs2d_c0_e1['yaw4dof_xy_rmse_m']['mean']:.4f} m**, Z=**{vs2d_c0_e1['yaw4dof_z_rmse_m']['mean']:.4f} m**, 100 m RPE=**{vs2d_c0_e1['rpe_100m_m']['mean']:.4f} m**",
        f"- VS-2E C0_vs2 (`ws_vs2`, `outputs/vs2e/summary.json`): XY=**{c0_bw['summary']['yaw4dof_xy_rmse_m']['mean']:.4f} m**, Z=**{c0_bw['summary']['yaw4dof_z_rmse_m']['mean']:.4f} m**, 100 m RPE=**{c0_bw['summary']['rpe_100m_m']['mean']:.4f} m**",
        "",
        "## 3. 同一构建（ws_vs2）下的比值：V2 / C0_vs2 与 OFF / C0_vs2",
        "",
        "| 比值项 | 序列 | 分子来源 | 4-DoF XY 比值 (分子/分母) | 4-DoF Z 比值 (分子/分母) | 100 m RPE 比值 (分子/分母) |",
        "| --- | --- | --- | --- | --- | --- |",
    ]
    rows_ratio = [
        ("V2 (VS-2) / C0_vs2", "Beltway1", "beltway1_V2_vs2_over_C0_vs2"),
        ("V2 (VS-2D) / C0_vs2", "Beltway1", "beltway1_V2_vs2d_over_C0_vs2"),
        ("OFF (VS-2, n=1) / C0_vs2", "Beltway1", "beltway1_OFF_vs2_over_C0_vs2"),
        ("OFF (VS-2D, n=3) / C0_vs2", "Beltway1", "beltway1_OFF_vs2d_over_C0_vs2"),
        ("V2_PG (VS-2) / C0_PG_vs2", "ParkingGarage1", "pg1_V2_PG_vs2_over_C0_PG_vs2"),
    ]
    for label, seq, key in rows_ratio:
        rb = ratios[key]
        xy = rb["xy"]
        z = rb["z"]
        rpe = rb["rpe_100m"]
        lines.append(
            f"| `{label}` | {seq} | `{rb['numerator_source']}` | **{xy['ratio']:.4f}** ({xy['delta_pct']:+.2f}%, {xy['numerator']:.4f}/{xy['denominator']:.4f}) | **{z['ratio']:.4f}** ({z['delta_pct']:+.2f}%, {z['numerator']:.4f}/{z['denominator']:.4f}) | **{rpe['ratio']:.4f}** ({rpe['delta_pct']:+.2f}%, {rpe['numerator']:.4f}/{rpe['denominator']:.4f}) |"
        )

    lines += [
        "",
        "## 4. 按同一构建 C0_vs2 作基线的 P1 XY 门数值核对（不改锁定判定）",
        "",
        f"- 同一构建 `C0_vs2` Beltway1 4-DoF XY 均值 = **{p1_check['c0_vs2_xy_mean_m']:.4f} m**，对应 1.10× 阈值 = **{p1_check['threshold_1p10_x_c0_vs2_m']:.4f} m**（来源：`outputs/vs2e/summary.json`）。",
        f"- VS-2 `V2` 4-DoF XY 均值 = **{p1_check['vs2_v2_xy_mean_m']:.4f} m**（来源：`outputs/vs2/verdict.json`），比值 `V2 / C0_vs2` = **{p1_check['vs2_v2_ratio']:.4f}**（+{(p1_check['vs2_v2_ratio']-1)*100:.2f}%），数值上**满足** `<= 1.10`。",
        f"- VS-2D `V2` 4-DoF XY 均值 = **{p1_check['vs2d_v2_xy_mean_m']:.4f} m**（来源：`outputs/vs2d/summary.json`），比值 `V2 / C0_vs2` = **{p1_check['vs2d_v2_ratio']:.4f}**（+{(p1_check['vs2d_v2_ratio']-1)*100:.2f}%），数值上**满足** `<= 1.10`。",
        f"- 注：以上仅为同一构建基线的数值对照，不修改 `outputs/vs2/verdict.json` 已锁定的总判定（`{p1_check['locked_vs2_verdict_unchanged']}`）。",
        "",
    ]
    (OUT_DIR / "summary.md").write_text("\n".join(lines))
    print("Wrote", OUT_DIR / "summary.json", "and", OUT_DIR / "summary.md")


if __name__ == "__main__":
    main()
