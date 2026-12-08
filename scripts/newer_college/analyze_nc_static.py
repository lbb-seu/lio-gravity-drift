#!/usr/bin/env python3
"""Compute IMU-only static segments and sequence metadata for Newer College views (Host: 9950x).

Reuses detect_static_segments / estimate_quiet_white_noise / local_gravity from
scripts/paper/blind_inventory.py. Strictly read-only w.r.t. dataset and NEVER reads GT.
"""
import json
import math
import pathlib
import sys

import numpy as np

sys.path.insert(0, "/project/scripts/paper")
from blind_inventory import (  # noqa: E402
    classify_verdict,
    detect_static_segments,
    estimate_quiet_white_noise,
    load_odyssey_m300,
    local_gravity,
)

VIEW_ROOT = pathlib.Path("/mnt/nvme/newer_college_view")
OUT_JSON = pathlib.Path("/project/outputs/blind/prep/newer_college/sequences.json")

# TDK InvenSense ICM-20948 datasheet (DS-000189): Gyro Rate Noise Spectral Density = 0.015 dps/sqrt(Hz)
ICM20948_RND_DPS_SQRTHZ = 0.015
ICM20948_RND_RADS_SQRTHZ = ICM20948_RND_DPS_SQRTHZ * math.pi / 180.0
OXFORD_LAT_DEG = 51.75
OXFORD_ALT_M = 65.0


def main():
    g_local = local_gravity(OXFORD_LAT_DEG, OXFORD_ALT_M)
    seq_dirs = sorted(p for p in VIEW_ROOT.iterdir() if p.is_dir() and (p / "metadata/nc_bags.json").exists())
    results = []
    for sdir in seq_dirs:
        nc_meta = json.loads((sdir / "metadata/nc_bags.json").read_text())
        lid_ts = np.loadtxt(sdir / "metadata/lidar_timestamps.txt", dtype=np.int64)
        t_lid0_ns = int(lid_ts[0])
        t_lid1_ns = int(lid_ts[-1])
        lid_dur_s = (t_lid1_ns - t_lid0_ns) * 1e-9

        t_imu_ns, w, f = load_odyssey_m300(sdir / "m300/imu.txt")
        fs = round(1.0 / float(np.median(np.diff(t_imu_ns)) * 1e-9), 2)
        sigma_spec = ICM20948_RND_RADS_SQRTHZ * math.sqrt(fs / 2.0)

        t_rel_lid = (t_imu_ns - t_lid0_ns) * 1e-9
        t_rel_imu = (t_imu_ns - t_imu_ns[0]) * 1e-9

        emp_sig_max, emp_sig_xyz = estimate_quiet_white_noise(t_rel_lid, w, fs)
        stat_spec = detect_static_segments(t_rel_lid, w, f, fs, sigma_spec, g_local, t_end=lid_dur_s)
        stat_emp = detect_static_segments(t_rel_lid, w, f, fs, emp_sig_max, g_local, t_end=lid_dur_s)
        stat_spec_imu0 = detect_static_segments(t_rel_imu, w, f, fs, sigma_spec, g_local, t_end=lid_dur_s)

        results.append({
            "sequence": sdir.name,
            "view_dir": str(sdir),
            "source_dir": nc_meta["source"],
            "bag_count": len(nc_meta["bags"]),
            "bags": [b["name"] for b in nc_meta["bags"]],
            "lidar_topic": nc_meta["lidar_topic"],
            "imu_topic": nc_meta["imu_topic"],
            "duration_s": nc_meta["duration_s"],
            "frames": nc_meta["frames"],
            "dropped_frames_count": len(nc_meta["dropped_frames"]),
            "imu_samples": nc_meta["imu_samples"],
            "imu_rate_hz": nc_meta["imu_rate_hz"],
            "lidar_monotonic": nc_meta["lidar_monotonic"],
            "imu_monotonic": nc_meta["imu_monotonic"],
            "imu_nan_count": nc_meta["imu_nan_count"],
            "static_check": {
                "t0_reference": "first_kept_lidar_timestamp",
                "dt_lidar0_minus_imu0_s": round((t_lid0_ns - int(t_imu_ns[0])) * 1e-9, 4),
                "g_local_m_s2": round(g_local, 4),
                "datasheet_sigma_white_rad_s": round(sigma_spec, 6),
                "datasheet_3sigma_rad_s": round(3.0 * sigma_spec, 6),
                "initial_static_datasheet_s": stat_spec["initial_static_s"],
                "initial_static_from_imu0_datasheet_s": stat_spec_imu0["initial_static_s"],
                "static_segments_ge5s_datasheet": stat_spec["static_segments_ge5s"],
                "verdict_datasheet": classify_verdict(stat_spec["initial_static_s"], stat_spec["static_segments_ge5s"]),
                "empirical_quiet_sigma_xyz_rad_s": [round(x, 6) for x in emp_sig_xyz],
                "empirical_sigma_white_rad_s": round(emp_sig_max, 6),
                "empirical_3sigma_rad_s": round(3.0 * emp_sig_max, 6),
                "initial_static_empirical_s": stat_emp["initial_static_s"],
                "static_segments_ge5s_empirical": stat_emp["static_segments_ge5s"],
                "verdict_empirical": classify_verdict(stat_emp["initial_static_s"], stat_emp["static_segments_ge5s"]),
            },
        })

    payload = {
        "host": "9950x",
        "dataset": "newer_college_2021_multi_cam",
        "icm20948_datasheet_rnd_dps_sqrthz": ICM20948_RND_DPS_SQRTHZ,
        "icm20948_datasheet_rnd_rads_sqrthz": round(ICM20948_RND_RADS_SQRTHZ, 9),
        "conversion_formula": "sigma_white = RND_rad_s_sqrtHz * sqrt(fs_Hz / 2)",
        "gravity_model": f"WGS84/Somigliana(lat={OXFORD_LAT_DEG}, alt={OXFORD_ALT_M}m) = {g_local:.4f} m/s^2",
        "sequences": results,
    }
    OUT_JSON.parent.mkdir(parents=True, exist_ok=True)
    OUT_JSON.write_text(json.dumps(payload, ensure_ascii=False, indent=2) + "\n")
    print(f"Wrote {OUT_JSON} ({len(results)} sequences)")
    for r in results:
        sc = r["static_check"]
        print(
            f"{r['sequence']:12s} frames={r['frames']:5d} dur={r['duration_s']:7.2f}s fs={r['imu_rate_hz']:5.1f}Hz "
            f"spec_init={sc['initial_static_datasheet_s']:5.2f}s ge5s_spec={len(sc['static_segments_ge5s_datasheet'])} "
            f"emp_sig={sc['empirical_sigma_white_rad_s']:.6f} emp_init={sc['initial_static_empirical_s']:5.2f}s "
            f"ge5s_emp={len(sc['static_segments_ge5s_empirical'])}"
        )


if __name__ == "__main__":
    main()
