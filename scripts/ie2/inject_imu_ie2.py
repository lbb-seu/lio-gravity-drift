#!/usr/bin/env python3
"""Generate 10 new automotive-grade IMU error-injected seeds for IE-2 (PRELOCK_IE2.md).

Exact same noise/bias specification as scripts/tr/inject_imu.py (PRELOCK_TR.md).
- Read-only source: /mnt/sata/datasets/odyssey/Beltway1/m300/imu.txt
- Seeds 11..55 are NOT touched (reused read-only from /project/outputs/tr/data/).
- New seeds [66, 77, 88, 99, 110, 121, 132, 143, 154, 165] written to:
  /project/outputs/ie2/data/seed_<seed>/Beltway1/m300/imu.txt
"""
import hashlib
import json
import math
import os
import pathlib
import numpy as np

os.environ.setdefault("OMP_NUM_THREADS", "4")

SRC_ROOT = pathlib.Path("/mnt/sata/datasets/odyssey")
SEQ = "Beltway1"
OUT_DATA = pathlib.Path("/project/outputs/ie2/data")
NEW_SEEDS = [66, 77, 88, 99, 110, 121, 132, 143, 154, 165]

G_ACC = 9.81
DEG2RAD = math.pi / 180.0
DPH2RADS = DEG2RAD / 3600.0
ARW_RAD_SQRTS = (0.2 * DEG2RAD) / 60.0  # 0.2 deg / sqrt(h)

ACC_CONST_MAG = 6.0e-3 * G_ACC     # 6 mg
ACC_OU_SIGMA = 3.0e-3 * G_ACC      # 3 mg
ACC_OU_TAU = 600.0                 # s

GYR_CONST_SIGMA = 5.0 * DPH2RADS   # 5 deg/h
GYR_OU_SIGMA = 3.0 * DPH2RADS      # 3 deg/h
GYR_OU_TAU = 300.0                 # s


def generate_ou(rng: np.random.Generator, dt: np.ndarray, sigma: float, tau: float, dim: int) -> np.ndarray:
    n = len(dt)
    b = np.zeros((n, dim), dtype=np.float64)
    b[0] = rng.normal(0.0, sigma, size=dim)
    phi = np.exp(-dt / tau)
    scale = sigma * np.sqrt(np.maximum(0.0, 1.0 - phi * phi))
    xi = rng.normal(0.0, 1.0, size=(n, dim))
    for k in range(1, n):
        b[k] = phi[k] * b[k - 1] + scale[k] * xi[k]
    return b


def sha256_file(p: pathlib.Path) -> str:
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def main():
    src_seq = SRC_ROOT / SEQ
    src_imu = src_seq / "m300/imu.txt"
    print(f"Loading read-only source: {src_imu}")

    ts_strs = []
    rows = []
    with open(src_imu, "r") as f:
        for line in f:
            s = line.strip()
            if not s:
                continue
            parts = s.split()
            ts_strs.append(parts[0])
            rows.append([float(x) for x in parts[1:]])

    ts_ns = np.array([int(s) for s in ts_strs], dtype=np.int64)
    base_data = np.array(rows, dtype=np.float64)
    n = len(ts_ns)
    dt = np.empty(n, dtype=np.float64)
    diffs = np.diff(ts_ns) * 1e-9
    med_dt = float(np.median(diffs[diffs > 0]))
    dt[0] = med_dt
    dt[1:] = np.where(diffs > 1e-6, diffs, med_dt)

    OUT_DATA.mkdir(parents=True, exist_ok=True)
    manifest = {
        "source_imu": str(src_imu),
        "n_samples": n,
        "median_dt_s": med_dt,
        "spec": {
            "acc_const_mg": 6.0,
            "acc_ou_sigma_mg": 3.0,
            "acc_ou_tau_s": ACC_OU_TAU,
            "gyr_const_dph": 5.0,
            "gyr_ou_sigma_dph": 3.0,
            "gyr_ou_tau_s": GYR_OU_TAU,
            "gyr_arw_deg_sqrt_h": 0.2,
        },
        "seeds": {},
    }

    for seed in NEW_SEEDS:
        rng = np.random.default_rng(seed)
        az = float(rng.uniform(0.0, 2.0 * math.pi))
        b_a_const = np.array([ACC_CONST_MAG * math.cos(az), ACC_CONST_MAG * math.sin(az)], dtype=np.float64)
        b_a_ou = generate_ou(rng, dt, ACC_OU_SIGMA, ACC_OU_TAU, 2)

        b_g_const = rng.normal(0.0, GYR_CONST_SIGMA, size=3)
        b_g_ou = generate_ou(rng, dt, GYR_OU_SIGMA, GYR_OU_TAU, 3)
        gyr_white = (ARW_RAD_SQRTS / np.sqrt(dt))[:, None] * rng.normal(0.0, 1.0, size=(n, 3))

        inj = base_data.copy()
        inj[:, 7:10] += b_g_const[None, :] + b_g_ou + gyr_white
        inj[:, 13:15] += b_a_const[None, :] + b_a_ou

        seed_seq_dir = OUT_DATA / f"seed_{seed}" / SEQ
        (seed_seq_dir / "m300").mkdir(parents=True, exist_ok=True)
        for sub in ["metadata", "ouster", "refsys"]:
            dst_link = seed_seq_dir / sub
            if not dst_link.exists() and not dst_link.is_symlink():
                dst_link.symlink_to(src_seq / sub)

        out_imu = seed_seq_dir / "m300/imu.txt"
        with open(out_imu, "w") as f:
            for i in range(n):
                vals = " ".join(f"{v:.18f}" for v in inj[i])
                f.write(f"{ts_strs[i]} {vals}\n")

        h = sha256_file(out_imu)
        manifest["seeds"][str(seed)] = {
            "data_dir": str(OUT_DATA / f"seed_{seed}"),
            "imu_txt": str(out_imu),
            "sha256": h,
            "acc_const_az_deg": round(math.degrees(az), 4),
            "acc_const_mps2": [round(float(x), 6) for x in b_a_const],
            "acc_total_mean_mps2": [round(float(x), 6) for x in (b_a_const + b_a_ou.mean(axis=0))],
            "gyr_const_dph": [round(float(x / DPH2RADS), 4) for x in b_g_const],
            "gyr_total_mean_dph": [round(float(x / DPH2RADS), 4) for x in ((b_g_const + b_g_ou.mean(axis=0)) / DPH2RADS)],
        }
        print(f"seed {seed}: wrote {out_imu} (sha256={h[:12]}...) b_a_const={b_a_const.round(4)} b_g_const_dph={(b_g_const/DPH2RADS).round(2)}")

    (OUT_DATA / "manifest.json").write_text(json.dumps(manifest, indent=2) + "\n")
    print(f"Wrote manifest: {OUT_DATA / 'manifest.json'}")


if __name__ == "__main__":
    main()
