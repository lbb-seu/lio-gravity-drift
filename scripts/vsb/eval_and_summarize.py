#!/usr/bin/env python3
"""VS-B evaluator and summarizer.
Evaluates outputs/vsb/<name>/rep<k>/ using eval_odyssey.py --gt-cal odyssey and metrics_step1.py,
reads C0 and step1 L050 from outputs/eval_fix/reeval_final* (read-only),
and writes outputs/vsb/summary.json and outputs/vsb/summary.md.
"""
import csv
import json
import os
import pathlib
import subprocess
import numpy as np

PROJECT = pathlib.Path("/project")
OUT_ROOT = PROJECT / "outputs/vsb"
REEVAL_JSON = PROJECT / "outputs/eval_fix/reeval_final_by_config.json"
REEVAL_CSV = PROJECT / "outputs/eval_fix/reeval_final_summary.csv"

DEV_SEQS = ["Beltway1", "ParkingGarage1"]
NEW_BASELINES = [
    ("G0", "fastlio2", "G0 (FAST-LIO2 lock_g, ws_e1 + C3_lockg.yaml)"),
    ("rko_default", "rko-lio", "RKO-LIO default (v0.4.3, ws_rko/venv)"),
]
REF_BASELINES = [
    ("C0_base", "step1/C0_base", "C0 (FAST-LIO2 online-g, step1)"),
    ("L050", "step1/L050", "step1 L050 (VAG alpha=0.15, w=0.50)"),
]

METRIC_KEYS = [
    ("yaw4dof_z_rmse_m", "4-DoF Z (m)", "eval"),
    ("yaw4dof_xy_rmse_m", "4-DoF XY (m)", "eval"),
    ("rpe_100m_m", "100m RPE (m)", "off"),
    ("kitti_pct", "KITTI (%)", "off"),
    ("tilt_drift_max_deg", "tilt_drift_max (deg)", "eval"),
]


def ensure_eval(seq: str, algo: str, run_dir: pathlib.Path):
    env = os.environ.copy()
    env["OMP_NUM_THREADS"] = "4"
    ev_path = run_dir / "eval.json"
    off_path = run_dir / "official_metrics.json"
    if not ev_path.exists():
        subprocess.run(
            [
                "python3", str(PROJECT / "scripts/odyssey/eval_odyssey.py"),
                "--seq-dir", f"/mnt/sata/datasets/odyssey/{seq}",
                "--run-dir", str(run_dir),
                "--algo", algo,
                "--gt-cal", "odyssey",
            ],
            check=True,
            env=env,
            stdout=subprocess.DEVNULL,
        )
    if not off_path.exists():
        subprocess.run(
            [
                "python3", str(PROJECT / "scripts/step1/metrics_step1.py"),
                "--seq", seq,
                "--run-dir", str(run_dir),
                "--gt-cal", "odyssey",
            ],
            check=True,
            env=env,
            stdout=subprocess.DEVNULL,
        )
    return json.loads(ev_path.read_text()), json.loads(off_path.read_text())


def agg_stats(vals):
    arr = np.array(vals, dtype=np.float64)
    return {
        "mean": round(float(np.mean(arr)), 4),
        "std": round(float(np.std(arr, ddof=0)), 4),
        "min": round(float(np.min(arr)), 4),
        "max": round(float(np.max(arr)), 4),
        "values": [round(float(v), 4) for v in arr],
    }


def load_ref_from_reeval(group_cfg: str, seq: str, reeval_by_cfg: dict, reeval_rows: list):
    key = f"{group_cfg}/{seq}"
    entry = reeval_by_cfg[key]["odyssey"]
    group, cfg = group_cfg.split("/", 1)
    matched = [r for r in reeval_rows if r["group"] == group and r["config"] == cfg and r["seq"] == seq]
    matched.sort(key=lambda r: r["rep"])

    csv_col_map = {
        "yaw4dof_z_rmse_m": "odyssey_z_rmse_m",
        "yaw4dof_xy_rmse_m": "odyssey_xy_rmse_m",
        "rpe_100m_m": "odyssey_rpe_100m_m",
        "kitti_pct": "odyssey_kitti_pct",
        "tilt_drift_max_deg": "odyssey_tilt_drift_max_deg",
    }
    json_key_map = {
        "yaw4dof_z_rmse_m": "z_rmse_m",
        "yaw4dof_xy_rmse_m": "xy_rmse_m",
        "rpe_100m_m": "rpe_100m_m",
        "kitti_pct": "kitti_pct",
        "tilt_drift_max_deg": "tilt_drift_max_deg",
    }
    metrics = {}
    for mk, _, _ in METRIC_KEYS:
        vals = [float(r[csv_col_map[mk]]) for r in matched]
        st = agg_stats(vals)
        st["reeval_by_config_mean"] = entry[json_key_map[mk]]
        metrics[mk] = st
    return {
        "n_reps": len(matched),
        "source_json": "outputs/eval_fix/reeval_final_by_config.json",
        "source_csv": "outputs/eval_fix/reeval_final_summary.csv",
        "reeval_key": key,
        "metrics": metrics,
    }


def main():
    reeval_by_cfg = json.loads(REEVAL_JSON.read_text())
    with open(REEVAL_CSV, newline="") as f:
        reeval_rows = list(csv.DictReader(f))

    summary = {
        "host": "9950x",
        "eval_protocol": {
            "eval_script": "scripts/odyssey/eval_odyssey.py --gt-cal odyssey",
            "official_metrics_script": "scripts/step1/metrics_step1.py --gt-cal odyssey",
            "dev_seqs": DEV_SEQS,
            "repeats": 3,
        },
        "arxiv_2609_13675_assessment": {
            "repo": "github.com/jiejie567/rethink-lio-gravity",
            "online_gravity_vs_C0": "equivalent",
            "online_gravity_notes": (
                "Standard 23D FAST-LIO2 (online g in S^2 and ba in R^3, extrinsic_est_en=false, "
                "nominal b_acc_cov=1e-4) matches our C0 (configs/step1/C0_base.yaml); "
                "only evaluation alignment protocol differs (prefix SE(3) vs Odyssey 4-DoF/t0)."
            ),
            "fixed_gravity_vs_G0": "not_strictly_equivalent",
            "fixed_gravity_differences": [
                "State manifold implementation: arXiv:2609.13675 FixG removes g at compile time (23D->21D executable), "
                "whereas our G0 (ws_e1 lock_gravity=true) keeps the 23D state and resets x.grav=g_init while zeroing "
                "gravity covariance cross-terms and clamping P_gg=1e-10 after each update.",
                "Accelerometer bias random walk: arXiv:2609.13675 nominal FixG keeps b_acc_cov=1e-4 (same as Online; "
                "reduced b_acc_cov is tested separately in exp_tuning_tightba.yaml), whereas our G0 "
                "(configs/step1/C3_lockg.yaml) lowers b_acc_cov by 100x to 1e-6."
            ],
            "rerun_decision": "Not rerun per VS-B instructions.",
        },
        "baselines": {},
    }

    for seq in DEV_SEQS:
        summary["baselines"][seq] = {}
        # Reference baselines (read-only)
        for short_name, group_cfg, label in REF_BASELINES:
            summary["baselines"][seq][short_name] = {
                "label": label,
                "kind": "existing_readonly",
                **load_ref_from_reeval(group_cfg, seq, reeval_by_cfg, reeval_rows),
            }
        # New baselines (VS-B)
        for short_name, algo, label in NEW_BASELINES:
            name_dir = f"{short_name}_{seq}"
            reps_data = []
            health = []
            for rep in (1, 2, 3):
                run_dir = OUT_ROOT / name_dir / f"rep{rep}"
                ev, off = ensure_eval(seq, algo, run_dir)
                reps_data.append((rep, ev, off))
                health.append({
                    "rep": rep,
                    "coverage_pct": ev["coverage_pct"],
                    "n_assoc": ev["n_assoc"],
                    "n_gt": ev["n_gt"],
                    "gt_cal": ev["gt_cal"],
                    "gt_cal_sha256": ev["gt_cal_sha256"],
                    "eval_file": f"outputs/vsb/{name_dir}/rep{rep}/eval.json",
                    "official_file": f"outputs/vsb/{name_dir}/rep{rep}/official_metrics.json",
                })
            metrics = {}
            for mk, _, src_kind in METRIC_KEYS:
                vals = [(ev[mk] if src_kind == "eval" else off[mk]) for _, ev, off in reps_data]
                metrics[mk] = agg_stats(vals)
            summary["baselines"][seq][short_name] = {
                "label": label,
                "kind": "new_vsb",
                "n_reps": len(reps_data),
                "source_dir": f"outputs/vsb/{name_dir}/rep{{1..3}}/",
                "metrics": metrics,
                "health": health,
            }

    (OUT_ROOT / "summary.json").write_text(json.dumps(summary, indent=2) + "\n")

    # Render summary.md
    lines = [
        "# VS-B 开发集基线对比汇总（9950x）",
        "",
        "- **评测口径**：`scripts/odyssey/eval_odyssey.py --gt-cal odyssey` + `scripts/step1/metrics_step1.py --gt-cal odyssey`",
        "- **开发集序列**：`Beltway1`、`ParkingGarage1`（各配置 3 次重复，下表为 3 次均值 ± 标准差）",
        "",
        "## 1. 基线指标对比表",
        "",
    ]
    order = ["C0_base", "G0", "rko_default", "L050"]
    for seq in DEV_SEQS:
        lines.append(f"### {seq}")
        lines.append("")
        lines.append("| 配置 | 4-DoF Z (m) | 4-DoF XY (m) | 100m RPE (m) | KITTI (%) | tilt_drift_max (deg) | 数据来源 |")
        lines.append("|---|---:|---:|---:|---:|---:|---|")
        for key in order:
            b = summary["baselines"][seq][key]
            m = b["metrics"]
            def fmt(mk, dec=3):
                return f"{m[mk]['mean']:.{dec}f} ± {m[mk]['std']:.{dec}f}"
            if b["kind"] == "existing_readonly":
                src = f"`{b['source_json']}` (`{b['reeval_key']}`), `{b['source_csv']}`"
            else:
                src = f"`{b['source_dir']}{{eval,official_metrics}}.json`"
            lines.append(
                f"| {b['label']} | {fmt('yaw4dof_z_rmse_m')} | {fmt('yaw4dof_xy_rmse_m')} | "
                f"{fmt('rpe_100m_m')} | {fmt('kitti_pct')} | {fmt('tilt_drift_max_deg')} | {src} |"
            )
        lines.append("")

    lines += [
        "## 2. arXiv:2609.13675 (`jiejie567/rethink-lio-gravity`) 等价性判断",
        "",
        "- **Online gravity (23D) vs C0 (`configs/step1/C0_base.yaml`)**：**等价**（标准 23D FAST-LIO2，在线估计 `g ∈ S^2` 与 `ba`，`extrinsic_est_en=false`，标称 `b_acc_cov=1e-4`；仅论文评测用前缀 SE(3) 对齐而非 Odyssey 4-DoF/t0）。",
        "- **Fixed gravity (`FixG`, 21D) vs G0 (`configs/step1/C3_lockg.yaml`)**：**不完全等价**，存在两处差异（本次不另跑）：",
        "  1. **状态实现**：2609.13675 在编译期将重力从状态流形彻底移除（23D→21D 独立二进制）；我们的 G0（`ws_e1`, `lock_gravity=true`）保留 23D 状态，在更新前后重置 `x.grav=g_init` 并将协方差重力行列清零、对角钳制为 `1e-10`。",
        "  2. **加速度计偏置噪声**：2609.13675 标称 `FixG` 维持 `b_acc_cov=1e-4`（另在 `exp_tuning_tightba.yaml` 单独测试紧缩）；我们的 G0（`C3_lockg.yaml`）将 `b_acc_cov` 降至 `1e-6`。",
        "",
        "## 3. 运行健康状况",
        "",
        "| 配置 | 序列 | rep | coverage (%) | n_assoc / n_gt | gt_cal | 来源文件 |",
        "|---|---|---:|---:|---:|---|---|",
    ]
    for seq in DEV_SEQS:
        for short_name, _, _ in NEW_BASELINES:
            b = summary["baselines"][seq][short_name]
            for h in b["health"]:
                lines.append(
                    f"| {short_name} | {seq} | rep{h['rep']} | {h['coverage_pct']:.1f} | "
                    f"{h['n_assoc']} / {h['n_gt']} | {h['gt_cal']} | `{h['eval_file']}` |"
                )
    lines.append("")
    (OUT_ROOT / "summary.md").write_text("\n".join(lines))
    print("Wrote outputs/vsb/summary.json and outputs/vsb/summary.md")


if __name__ == "__main__":
    main()
