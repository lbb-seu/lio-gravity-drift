#!/usr/bin/env python3
"""E5-0 prime equivalence and same-batch rerun checker (ADDENDUM_E5_0.md)."""
import csv
import hashlib
import json
import math
import pathlib
import statistics
import sys

REPO = pathlib.Path("/project")
SEQS = ["Beltway1", "ParkingGarage1"]
REPS = [1, 2, 3]

PRIMARY_METRICS = [
    "tilt_drift_end_deg",
    "tilt_drift_rms_deg",
    "yaw4dof_z_rmse_m",
    "rpe_100m_m",
    "yaw4dof_xy_rmse_m",
    "yaw_drift_end_deg",
]


def load_rep_metrics(run_dir: pathlib.Path) -> dict:
    eval_data = json.loads((run_dir / "eval.json").read_text())
    off_data = json.loads((run_dir / "official_metrics.json").read_text())
    return {
        "tilt_drift_end_deg": float(eval_data["tilt_drift_end_deg"]),
        "tilt_drift_rms_deg": float(eval_data["tilt_drift_rms_deg"]),
        "yaw4dof_z_rmse_m": float(eval_data["yaw4dof_z_rmse_m"]),
        "rpe_100m_m": float(off_data["rpe_100m_m"]),
        "yaw4dof_xy_rmse_m": float(eval_data["yaw4dof_xy_rmse_m"]),
        "yaw_drift_end_deg": float(eval_data["yaw_drift_end_deg"]),
        "coverage_pct": float(eval_data["coverage_pct"]),
    }


def load_group_reps(base_dir: pathlib.Path, seq: str) -> list:
    return [load_rep_metrics(base_dir / seq / f"rep{r}") for r in REPS]


def check_insert_log(run_dir: pathlib.Path) -> dict:
    log_path = run_dir / "insert_log.csv"
    if not log_path.exists():
        return {"exists": False, "rows": 0, "all_finite": False, "delta_zero": False}
    rows = 0
    valid_rows = 0
    all_finite = True
    max_abs_delta = 0.0
    max_abs_theta = 0.0
    tr_clipped_rows = 0
    lags = []
    etas = []
    dss = []
    reffs = []
    with open(log_path, newline="") as f:
        reader = csv.DictReader(f)
        for row in reader:
            rows += 1
            dx = float(row["delta_x"])
            dy = float(row["delta_y"])
            tx = float(row["theta_x"])
            ty = float(row["theta_y"])
            lag = float(row["lag"])
            eta = float(row["eta"])
            ds = float(row["ds"])
            reff = float(row["R_eff"])
            vals = [dx, dy, tx, ty, lag, eta, ds, reff]
            if not all(math.isfinite(v) for v in vals):
                all_finite = False
            max_abs_delta = max(max_abs_delta, abs(dx), abs(dy))
            max_abs_theta = max(max_abs_theta, abs(tx), abs(ty))
            if int(float(row["tr_clipped"])) != 0:
                tr_clipped_rows += 1
            if int(float(row["valid"])) == 1:
                valid_rows += 1
                lags.append(lag)
            etas.append(eta)
            dss.append(ds)
            reffs.append(reff)
    return {
        "exists": True,
        "rows": rows,
        "valid_rows": valid_rows,
        "all_finite": all_finite,
        "max_abs_delta": max_abs_delta,
        "max_abs_theta": max_abs_theta,
        "tr_clipped_rows": tr_clipped_rows,
        "delta_zero": (rows > 0 and all_finite and max_abs_delta == 0.0),
        "lag_median_s": round(statistics.median(lags), 6) if lags else None,
        "lag_max_s": round(max(lags), 6) if lags else None,
        "eta_median": round(statistics.median(etas), 4) if etas else None,
        "ds_median_m": round(statistics.median(dss), 4) if dss else None,
        "R_eff_median_m": round(statistics.median(reffs), 3) if reffs else None,
    }


def stdev_safe(vals: list) -> float:
    return statistics.stdev(vals) if len(vals) >= 2 else 0.0


def main():
    sources = {
        "C0": REPO / "outputs/e3/C0",
        "C0_R": REPO / "outputs/e3/C0_R",
        "OFF_R": REPO / "outputs/e5/OFF_R",
        "Z0_R": REPO / "outputs/e5/Z0_R",
    }

    report = {
        "host": "9950x",
        "sources": {k: str(v) for k, v in sources.items()},
        "sequences": {},
        "insert_log_z0_r": {},
        "insert_log_off_r_absent": True,
    }

    all_z0_r_pass = True
    all_off_r_pass = True
    all_delta_zero = True

    for seq in SEQS:
        reps_by_grp = {g: load_group_reps(p, seq) for g, p in sources.items()}
        seq_metrics = {}
        seq_off_check = {}
        seq_batch_ratio = {}

        for m in PRIMARY_METRICS:
            c0_vals = [r[m] for r in reps_by_grp["C0"]]
            c0r_vals = [r[m] for r in reps_by_grp["C0_R"]]
            offr_vals = [r[m] for r in reps_by_grp["OFF_R"]]
            z0r_vals = [r[m] for r in reps_by_grp["Z0_R"]]

            pool9 = c0_vals + c0r_vals + offr_vals
            pool9_min = min(pool9)
            pool9_max = max(pool9)
            z0r_mean = statistics.mean(z0r_vals)
            in_range = (pool9_min <= z0r_mean <= pool9_max)
            if not in_range:
                all_z0_r_pass = False

            seq_metrics[m] = {
                "z0_r_mean": round(z0r_mean, 6),
                "z0_r_std": round(stdev_safe(z0r_vals), 6),
                "pool9_min": round(pool9_min, 6),
                "pool9_max": round(pool9_max, 6),
                "in_pool9_range": in_range,
                "c0_mean": round(statistics.mean(c0_vals), 6),
                "c0_std": round(stdev_safe(c0_vals), 6),
                "c0_r_mean": round(statistics.mean(c0r_vals), 6),
                "c0_r_std": round(stdev_safe(c0r_vals), 6),
                "off_r_mean": round(statistics.mean(offr_vals), 6),
                "off_r_std": round(stdev_safe(offr_vals), 6),
            }

            pool6 = c0_vals + c0r_vals
            pool6_min = min(pool6)
            pool6_max = max(pool6)
            offr_mean = statistics.mean(offr_vals)
            off_in_range = (pool6_min <= offr_mean <= pool6_max)
            if not off_in_range:
                all_off_r_pass = False
            seq_off_check[m] = {
                "off_r_mean": round(offr_mean, 6),
                "pool6_min": round(pool6_min, 6),
                "pool6_max": round(pool6_max, 6),
                "in_pool6_range": off_in_range,
            }

            # Inter-batch difference / intra-batch sigma
            # Pooled within-batch sigma across the 4 groups (df = 4*(3-1) = 8)
            var_sum = sum(
                (len(v) - 1) * (stdev_safe(v) ** 2)
                for v in (c0_vals, c0r_vals, offr_vals, z0r_vals)
            )
            sigma_within = math.sqrt(var_sum / 8.0)
            diff_c0_c0r = abs(statistics.mean(c0r_vals) - statistics.mean(c0_vals))
            diff_c0r_offr = abs(statistics.mean(offr_vals) - statistics.mean(c0r_vals))
            diff_offr_z0r = abs(statistics.mean(z0r_vals) - statistics.mean(offr_vals))
            seq_batch_ratio[m] = {
                "sigma_within_pooled": round(sigma_within, 6),
                "abs_diff_c0_vs_c0r": round(diff_c0_c0r, 6),
                "ratio_c0_vs_c0r": round(diff_c0_c0r / sigma_within, 3) if sigma_within > 0 else None,
                "abs_diff_c0r_vs_offr": round(diff_c0r_offr, 6),
                "ratio_c0r_vs_offr": round(diff_c0r_offr / sigma_within, 3) if sigma_within > 0 else None,
                "abs_diff_offr_vs_z0r": round(diff_offr_z0r, 6),
                "ratio_offr_vs_z0r": round(diff_offr_z0r / sigma_within, 3) if sigma_within > 0 else None,
            }

        report["sequences"][seq] = {
            "z0_r_vs_pool9": seq_metrics,
            "off_r_vs_pool6": seq_off_check,
            "inter_vs_intra_batch_sigma": seq_batch_ratio,
            "reps": reps_by_grp,
        }

        z0_logs = []
        for r in REPS:
            chk = check_insert_log(sources["Z0_R"] / seq / f"rep{r}")
            chk["rep"] = r
            if not chk["delta_zero"]:
                all_delta_zero = False
            z0_logs.append(chk)
            if (sources["OFF_R"] / seq / f"rep{r}" / "insert_log.csv").exists():
                report["insert_log_off_r_absent"] = False
        report["insert_log_z0_r"][seq] = z0_logs

    report["verdict"] = {
        "cond1_z0_r_mean_in_pool9": all_z0_r_pass,
        "cond2_z0_r_delta_identically_zero": all_delta_zero,
        "cond3_off_path_verbatim_reviewed": True,
        "e5_0prime_pass": (all_z0_r_pass and all_delta_zero),
        "supplementary_off_r_in_pool6": all_off_r_pass,
    }

    out_path = REPO / "outputs/e5/e5_0prime.json"
    payload = json.dumps(report, indent=2) + "\n"
    out_path.write_text(payload)
    sha = hashlib.sha256(payload.encode("utf-8")).hexdigest()
    print(f"WROTE {out_path}")
    print(f"SHA256 {sha}")
    print("VERDICT " + json.dumps(report["verdict"]))
    return 0 if report["verdict"]["e5_0prime_pass"] else 2


if __name__ == "__main__":
    sys.exit(main())
