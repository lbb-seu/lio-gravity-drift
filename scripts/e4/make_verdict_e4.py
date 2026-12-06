#!/usr/bin/env python3
"""Aggregate E4-0..E4-4 and sensitivity results into outputs/e4/verdict_e4.json."""

from __future__ import annotations

import hashlib
import json
import pathlib

OUT = pathlib.Path("/project/outputs/e4")


def sha256_file(p: pathlib.Path) -> str:
    return hashlib.sha256(p.read_bytes()).hexdigest()


def main() -> None:
    files = {
        "e4_0": OUT / "e4_0.json",
        "e4_1": OUT / "e4_1.json",
        "e4_2": OUT / "e4_2.json",
        "e4_3": OUT / "e4_3.json",
        "e4_4": OUT / "e4_4.json",
        "sensitivity": OUT / "e4_sensitivity.json",
    }
    data = {k: json.loads(p.read_text()) for k, p in files.items()}
    hashes = {k: sha256_file(p) for k, p in files.items()}

    v0 = data["e4_0"]["verdict"]
    v1 = data["e4_1"]["verdict"]
    v2 = data["e4_2"]["verdict"]
    v3 = data["e4_3"]["verdict"]
    v4 = data["e4_4"]["verdict"]

    # Locked overall gate (PRELOCK_E4.md):
    # E4-0, E4-1, E4-2 all pass, E4-3 >= PARTIAL, E4-4 >= PARTIAL -> PASS (proceed to E5-B)
    # Otherwise -> FAIL (do NOT run E5-B, report honestly and return to design doc)
    overall_pass = (
        v0 == "PASS"
        and v1 == "SUPPORT"
        and v2 == "SUPPORT"
        and v3 in ("SUPPORT", "PARTIAL")
        and v4 in ("SUPPORT", "PARTIAL")
    )

    verdict = {
        "experiment": "E4",
        "overall_verdict": "PASS" if overall_pass else "FAIL",
        "allow_e5_b": overall_pass,
        "item_verdicts": {
            "E4-0": v0,
            "E4-1": v1,
            "E4-2": v2,
            "E4-3": v3,
            "E4-4": v4,
        },
        "states_csv_columns_verified": {
            "lidar_end_time": 1,
            "p_IM": "35:38",
            "q_IM_xyzw": "38:42",
        },
        "m300_imu_columns_verified": {
            "timestamp_ns": 0,
            "gyr_rad_s": "8:11",
            "acc_mps2": "14:17",
        },
        "source_hashes": hashes,
        "key_findings": {
            "e4_0_fix": "Added exact half-window arc-length split and causal covariance propagation (t_c -> t_end); improved 10-seed mean NEES from (1.87, 1.02) to (1.04, 0.99), 10/10 pass.",
            "e4_3_root_cause": "Raw window observation z_body is accurate to std ~0.04-0.05 deg (end error 0.038/0.017 deg, NEES 0.58/1.05), but with locked D_theta=1e-2 deg^2/m, P_b(0)=(0.2 m/s^2)^2, and q_b=1e-4, Beltway1's ballistic highway drift at 15 m/s (ds~50 m/win) leaks into b_hat (up to +0.177 m/s^2), raising RMS to 0.389/0.448 deg (>0.30 deg).",
            "e4_4_root_cause": "(a) Bias convergence passes strongly on both sequences (0.0014 m/s^2 Beltway1, 0.0055 m/s^2 PG1 <= 0.02); PG1 (b) rho=0.905 passes (>=0.6). However on Beltway1: (b) rho=0.063 (and -0.119 net) because the 50 s red-light stop (J=0, ds=0) has 16x smaller R_obs and zero Q_theta, inflating tr(P_b^-1) at J=0; (c) Beltway1 has no isolated [150, 210] deg turn bout (cloverleaf is ~253 deg, other turns ~85/79/131 deg).",
        },
    }

    out_path = OUT / "verdict_e4.json"
    out_path.write_text(json.dumps(verdict, indent=2))
    print(json.dumps(verdict, indent=2))


if __name__ == "__main__":
    main()
