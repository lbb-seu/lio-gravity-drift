#!/usr/bin/env python3
"""Run RKO-LIO offline on an Odyssey sequence (Ouster LiDAR + m300 IMU, identity extrinsics)."""
import argparse
import csv
import importlib.metadata
import json
import pathlib
import resource
import sys
import time
import numpy as np

from rko_lio.config import LIOConfig
from rko_lio.lio import LIO
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1] / "common"))
from scan_io import load_scan  # noqa: E402  (Odyssey bins and Boreas-RT views)

RSS_ABORT_MIB = 8192.0


def current_rss_mib() -> float:
    """Return current process VmRSS in MiB (Linux /proc/self/status)."""
    try:
        with open("/proc/self/status", "r") as f:
            for line in f:
                if line.startswith("VmRSS:"):
                    return int(line.split()[1]) / 1024.0
    except OSError:
        pass
    return resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024.0


def peak_rss_mib() -> float:
    """Return peak process RSS (VmHWM / ru_maxrss) in MiB."""
    return resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024.0


def load_imu_txt(path: pathlib.Path):
    """Load Odyssey IMU txt preserving exact int64 nanosecond timestamps."""
    ts_list = []
    gyro_list = []
    acc_list = []
    with open(path, "r") as f:
        for line in f:
            s = line.strip()
            if not s:
                continue
            parts = s.split()
            ts_list.append(int(parts[0]))
            gyro_list.append((float(parts[8]), float(parts[9]), float(parts[10])))
            acc_list.append((float(parts[14]), float(parts[15]), float(parts[16])))
    return (
        np.array(ts_list, dtype=np.int64),
        np.array(gyro_list, dtype=np.float64),
        np.array(acc_list, dtype=np.float64),
    )


def main():
    p = argparse.ArgumentParser(description="Run RKO-LIO offline on an Odyssey sequence.")
    p.add_argument("--seq", required=True, help="Odyssey sequence name (e.g. ParkingGarage1, Beltway1)")
    p.add_argument("--out", type=pathlib.Path, required=True, help="Output directory")
    p.add_argument("--data-dir", type=pathlib.Path, default=pathlib.Path("/mnt/sata/datasets/odyssey"))
    p.add_argument("--imu", choices=["m300", "refsys"], default="m300")
    p.add_argument("--max-scans", type=int, default=0, help="0 means all scans")
    # Default parameters: RKO-LIO v0.4.3 official defaults, with max_range=160, min_range=3
    # aligned to Odyssey paper (arXiv:2512.14428v1, Section 4).
    p.add_argument("--max-range", type=float, default=160.0)
    p.add_argument("--min-range", type=float, default=3.0)
    p.add_argument("--voxel-size", type=float, default=1.0)
    p.add_argument("--max-iterations", type=int, default=100)
    p.add_argument("--convergence-criterion", type=float, default=1e-5)
    p.add_argument("--max-correspondence-distance", type=float, default=0.5)
    p.add_argument("--max-num-threads", type=int, default=1)
    p.add_argument("--max-expected-jerk", type=float, default=3.0)
    p.add_argument("--min-beta", type=float, default=200.0)
    p.add_argument("--initialization-phase", action="store_true", default=False)
    p.add_argument("--no-deskew", action="store_true", default=False)
    p.add_argument("--no-double-downsample", action="store_true", default=False)
    args = p.parse_args()

    out = args.out
    out.mkdir(parents=True, exist_ok=True)
    seq_dir = args.data_dir / args.seq

    lidar_ts = np.loadtxt(seq_dir / "metadata/lidar_timestamps.txt", dtype=np.int64)
    if args.max_scans > 0:
        lidar_ts = lidar_ts[: args.max_scans]
    imu_ts, imu_gyro, imu_acc = load_imu_txt(seq_dir / args.imu / "imu.txt")

    cfg = LIOConfig(
        deskew=not args.no_deskew,
        max_iterations=args.max_iterations,
        voxel_size=args.voxel_size,
        max_range=args.max_range,
        min_range=args.min_range,
        convergence_criterion=args.convergence_criterion,
        max_correspondence_distance=args.max_correspondence_distance,
        max_num_threads=args.max_num_threads,
        initialization_phase=args.initialization_phase,
        max_expected_jerk=args.max_expected_jerk,
        double_downsample=not args.no_double_downsample,
        min_beta=args.min_beta,
    )
    lio = LIO(cfg)

    # Boreas-RT view: base = IMU (LiDAR axes, DMU origin); LiDAR sits at fastlio_extrinsic_T in it.
    # Only lidar2base is passed, so RKO-LIO never differentiates the gyro for an IMU lever arm.
    lidar2base, extr_note = None, "identity (m300 already in Ouster frame)"
    view_meta = seq_dir / "metadata" / "boreas_view.json"
    if view_meta.exists():
        lidar2base = np.eye(4)
        lidar2base[:3, 3] = json.loads(view_meta.read_text())["fastlio_extrinsic_T"]
        extr_note = f"boreas view: lidar2base t={lidar2base[:3, 3].tolist()}, imu2base identity"
    n_scans = len(lidar_ts)
    n_imu = len(imu_ts)
    imu_idx = 0
    imu_fed = 0
    dropped_scans = 0

    stats_path = out / "interval_stats.csv"
    t0 = time.monotonic()

    with open(stats_path, "w", newline="") as sf:
        sw = csv.writer(sf)
        sw.writerow([
            "scan_idx",
            "header_ts_ns",
            "end_ts_ns",
            "n_points_valid",
            "imu_count",
            "accel_mag_mean",
            "accel_mag_var",
            "beta_eff",
        ])

        for k in range(n_scans):
            ts_ns = int(lidar_ts[k])
            pc = load_scan(seq_dir, ts_ns)
            valid = (
                np.all(np.isfinite(pc[:, :4]), axis=1)
                & (pc[:, 3] >= 0.0)
                & (pc[:, 3] <= 1.5e8)
            )
            pts = np.ascontiguousarray(pc[valid, :3], dtype=np.float64)
            t_rel_ns = np.rint(pc[valid, 3].astype(np.float64)).astype(np.int64)
            t_abs_ns = ts_ns + t_rel_ns
            start_ns = int(t_abs_ns.min())
            end_ns = int(t_abs_ns.max())

            # Match rko_lio.dataloaders.sequencer.LidarIMUSequencer:
            # feed all IMU samples strictly before scan end_time_ns.
            while imu_idx < n_imu and int(imu_ts[imu_idx]) < end_ns:
                lio.add_imu_measurement(
                    acceleration=imu_acc[imu_idx],
                    angular_velocity=imu_gyro[imu_idx],
                    time=int(imu_ts[imu_idx]),
                )
                imu_idx += 1
                imu_fed += 1

            st = lio.interval_stats()
            var = float(st.accel_mag_variance())
            beta_eff = cfg.min_beta * (1.0 + var) if (cfg.min_beta > 0 and st.imu_count > 1) else -1.0
            sw.writerow([
                k,
                ts_ns,
                end_ns,
                int(pts.shape[0]),
                int(st.imu_count),
                f"{float(st.imu_accel_mag_mean):.6f}",
                f"{var:.6f}",
                f"{beta_eff:.6f}",
            ])

            try:
                lio.register_scan(
                    pts,
                    t_abs_ns,
                    extrinsic_lidar2base=lidar2base,
                    start_time_ns=start_ns,
                    end_time_ns=end_ns,
                )
            except Exception as exc:
                dropped_scans += 1
                print(f"[rko-lio] WARN scan {k} failed: {exc}", file=sys.stderr, flush=True)

            if (k + 1) % 300 == 0 or k + 1 == n_scans:
                rss = current_rss_mib()
                wall = time.monotonic() - t0
                print(
                    f"[rko-lio] {args.seq} {k+1}/{n_scans} wall={wall:.1f}s "
                    f"fps={(k+1)/max(wall,1e-6):.2f} imu={imu_fed} rss={rss:.1f}MiB",
                    flush=True,
                )
                if rss > RSS_ABORT_MIB:
                    print(
                        f"[rko-lio] ABORT: RSS {rss:.1f} MiB exceeded {RSS_ABORT_MIB:.0f} MiB limit",
                        file=sys.stderr,
                        flush=True,
                    )
                    sys.exit(137)

    wall_s = time.monotonic() - t0
    timestamps_ns, poses = lio.poses_with_timestamps()
    tum_path = out / "trajectory.tum"
    with open(tum_path, "w") as f:
        for t_ns, pose in zip(timestamps_ns, poses, strict=True):
            t_sec = int(t_ns) * 1e-9
            f.write(
                f"{t_sec:.9f} {pose[0]:.6f} {pose[1]:.6f} {pose[2]:.6f} "
                f"{pose[3]:.6f} {pose[4]:.6f} {pose[5]:.6f} {pose[6]:.6f}\n"
            )

    try:
        rko_ver = importlib.metadata.version("rko_lio")
    except importlib.metadata.PackageNotFoundError:
        rko_ver = "unknown"

    meta = {
        "algo": "rko-lio",
        "rko_lio_version": rko_ver,
        "seq": args.seq,
        "imu": args.imu,
        "extrinsics": extr_note,
        "timestamp_convention": "scan_end_ns (timestamps.max, matches lidar_timestamps[k+1] within ~0.05 ms)",
        "config": cfg.to_dict(),
        "n_scans": n_scans,
        "poses": int(len(timestamps_ns)),
        "dropped_scans": dropped_scans,
        "n_imu_fed": imu_fed,
        "wall_s": round(wall_s, 3),
        "fps": round(n_scans / max(wall_s, 1e-6), 3),
        "peak_rss_mib": round(peak_rss_mib(), 2),
    }
    (out / "run_meta.json").write_text(json.dumps(meta, indent=2) + "\n")
    print(json.dumps(meta, indent=2), flush=True)


if __name__ == "__main__":
    main()
