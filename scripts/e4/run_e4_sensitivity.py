#!/usr/bin/env python3
"""E4 Sensitivity Analysis (PRELOCK_E4.md & INTERFACE_E4E5.md §3).

Report only (does not alter locked design):
  - D_theta in {0.1 * 1e-2, 10 * 1e-2} deg^2/m  ({1e-3, 1e-1})
  - T_w in {2.5, 3.5} s
Evaluates E4-3 and E4-4 under each variant.
"""

from __future__ import annotations

import json
import sys

sys.path.insert(0, "/project/scripts/e4")
sys.path.insert(0, "/project/scripts/gauge")

from e4_common import OUT_E4_ROOT
from observer_core import ObserverConfig
from run_e4_3 import run_e4_3
from run_e4_4 import run_e4_4


def compact_e4_3(r: dict) -> dict:
    return {
        "Beltway1_roll": {
            "rms_deg": r["Beltway1"]["mean"]["roll"]["rms_err_deg_mean"],
            "end_deg": r["Beltway1"]["mean"]["roll"]["end_err_deg_mean"],
            "nees": r["Beltway1"]["mean"]["roll"]["nees_mean"],
        },
        "Beltway1_pitch": {
            "rms_deg": r["Beltway1"]["mean"]["pitch"]["rms_err_deg_mean"],
            "end_deg": r["Beltway1"]["mean"]["pitch"]["end_err_deg_mean"],
            "nees": r["Beltway1"]["mean"]["pitch"]["nees_mean"],
        },
        "PG1_roll_rms_deg": r["ParkingGarage1_report_only"]["mean"]["roll"]["rms_err_deg_mean"],
        "PG1_pitch_rms_deg": r["ParkingGarage1_report_only"]["mean"]["pitch"]["rms_err_deg_mean"],
        "verdict": r["verdict"],
    }


def compact_e4_4(r: dict) -> dict:
    return {
        "Beltway1_max_err_3turns": r["Beltway1"]["max_err_at_3turns"],
        "Beltway1_rho": r["Beltway1"]["spearman_rho_mean"],
        "PG1_max_err_3turns": r["ParkingGarage1"]["max_err_at_3turns"],
        "PG1_rho": r["ParkingGarage1"]["spearman_rho_mean"],
        "verdict": r["verdict"],
    }


def main() -> None:
    variants = [
        ("D_theta_0p1x", ObserverConfig(D_theta_deg2_per_m=1.0e-3)),
        ("D_theta_10x", ObserverConfig(D_theta_deg2_per_m=1.0e-1)),
        ("Tw_2p5s", ObserverConfig(window_s=2.5)),
        ("Tw_3p5s", ObserverConfig(window_s=3.5)),
    ]
    results = {}
    for name, cfg in variants:
        r3 = run_e4_3(cfg)
        r4 = run_e4_4(cfg)
        results[name] = {
            "config": {"D_theta_deg2_per_m": cfg.D_theta_deg2_per_m, "window_s": cfg.window_s},
            "e4_3": compact_e4_3(r3),
            "e4_4": compact_e4_4(r4),
        }
        print(f"=== {name} ===")
        print(json.dumps(results[name], indent=2))

    out_path = OUT_E4_ROOT / "e4_sensitivity.json"
    with open(out_path, "w") as f:
        json.dump(results, f, indent=2)


if __name__ == "__main__":
    main()
