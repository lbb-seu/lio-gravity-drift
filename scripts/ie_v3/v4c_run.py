#!/usr/bin/env python3
"""V4-C (Gemini 4 Carbon) closed-loop prototype runner (Host: 9950x, container: lio-lab, /project).

Runs ws_iev3 ONLY via /project/scripts/common/slot.sh (SLOT_MAX <= 4).
Strictly forbids holdout sequences HighwayTunnel2 and boreas-2024-12-04-14-28.
Supports sequences: Beltway1, ParkingGarage1, InnerCity1, Highway1, CountryRoad1, Boreas_skyway.
Supports variants: none, C2, F1, F2, F1F2, F4a, F4b, ATMM.
Outputs go strictly to /project/outputs/ie_v3/v4c/.
"""
import argparse
import concurrent.futures
import hashlib
import json
import os
import pathlib
import subprocess
import sys
import time
import yaml

ROOT = pathlib.Path("/project")
OUT_ROOT = ROOT / "outputs/ie_v3/v4c"
WS_ROOT = ROOT / "ws_iev3"
SETUP_BASH = WS_ROOT / "devel/setup.bash"
EXPECTED_PKG = WS_ROOT / "src/FAST_LIO"
BIN_PATH = WS_ROOT / "devel/lib/fast_lio/fastlio_mapping"
SLOT_SCRIPT = ROOT / "scripts/common/slot.sh"
OFFLINE_RUNNER = "/project/scripts/offline/run_odyssey_offline.py"
OFFLINE_PUMP = "/project/scripts/offline/bag_pump.py"
LAUNCH = "/project/configs/odyssey/fastlio2_odyssey.launch"

FORBIDDEN_SEQ = ("HighwayTunnel2", "boreas-2024-12-04-14-28")
ALLOWED_VARIANTS = ("none", "C2", "F1", "F2", "F1F2", "F4a", "F4b", "ATMM")

SEQ_SPECS = {
    "Beltway1": {
        "base_cfg": ROOT / "outputs/ie_v2/_configs/IEV2_M_rep1.yaml",
        "data_dir": "/mnt/sata/datasets/odyssey",
        "seq_arg": "Beltway1",
    },
    "ParkingGarage1": {
        "base_cfg": ROOT / "outputs/ie_v2/_configs/IEV2_PG_rep1.yaml",
        "data_dir": "/mnt/sata/datasets/odyssey",
        "seq_arg": "ParkingGarage1",
    },
    "InnerCity1": {
        "base_cfg": ROOT / "outputs/blind/_configs/InnerCity1_IEV2_rep1.yaml",
        "data_dir": "/mnt/sata/datasets/odyssey",
        "seq_arg": "InnerCity1",
    },
    "Highway1": {
        "base_cfg": ROOT / "outputs/blind/_configs/Highway1_IEV2_rep1.yaml",
        "data_dir": "/mnt/sata/datasets/odyssey",
        "seq_arg": "Highway1",
    },
    "CountryRoad1": {
        "base_cfg": ROOT / "outputs/blind/_configs/CountryRoad1_IEV2_rep1.yaml",
        "data_dir": "/mnt/sata/datasets/odyssey",
        "seq_arg": "CountryRoad1",
    },
    "Boreas_skyway": {
        "base_cfg": ROOT / "outputs/blind/_configs/Boreas_skyway_IEV2_rep1.yaml",
        "data_dir": "/mnt/sata/datasets/boreas-rt-view",
        "seq_arg": "boreas-2024-12-04-11-45",
    },
}


def sha256_file(path: pathlib.Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def run_one(seq: str, variant: str, tag: str, port: int, max_scans: int, slot_max: int, bin_sha: str) -> dict:
    if any(f in seq for f in FORBIDDEN_SEQ):
        raise ValueError(f"Holdout sequence forbidden: {seq}")
    if seq not in SEQ_SPECS:
        raise ValueError(f"Unsupported seq: {seq}")
    if variant not in ALLOWED_VARIANTS:
        raise ValueError(f"Unsupported variant: {variant}")
    if slot_max < 1 or slot_max > 4:
        raise ValueError("SLOT_MAX must be in [1, 4]")

    spec = SEQ_SPECS[seq]
    if any(f in spec["seq_arg"] for f in FORBIDDEN_SEQ):
        raise ValueError(f"Holdout sequence forbidden: {spec['seq_arg']}")

    base_cfg = spec["base_cfg"]
    cfg = yaml.safe_load(base_cfg.read_text())

    out_dir = OUT_ROOT / tag
    out_dir.mkdir(parents=True, exist_ok=True)
    if "ie" in cfg:
        cfg["ie"]["diag_log_file"] = str(out_dir / "ie_diag.csv")
        if variant != "none":
            cfg["ie"]["v3_variant"] = variant
        else:
            cfg["ie"].pop("v3_variant", None)

    cdir = OUT_ROOT / "_configs"
    cdir.mkdir(parents=True, exist_ok=True)
    cpath = cdir / f"{tag}.yaml"
    cpath.write_text(yaml.safe_dump(cfg, sort_keys=False))

    env = {
        k: v
        for k, v in os.environ.items()
        if not k.startswith("ROS_")
        and k not in ("CMAKE_PREFIX_PATH", "PYTHONPATH", "LD_LIBRARY_PATH",
                      "IEV2_TRACE", "IEV3_TRACE", "IEV3_TRACE_FILE", "IEV3_TRACE_TMIN", "IEV3_TRACE_TMAX")
    }
    env["SLOT_MAX"] = str(slot_max)
    env["SLOT_MAX_PROCS"] = str(max(4, slot_max + 2))
    env["SLOT_MIN_MEM_MIB"] = "6144"
    env["IEV3_TRACE"] = "0"

    max_scans_arg = f"--max-scans {max_scans}" if max_scans > 0 else ""
    inner = (
        f"source {SETUP_BASH} && pkg=$(rospack find fast_lio) && "
        f'[ "$pkg" = "{EXPECTED_PKG}" ] || {{ echo BAD rospack: $pkg >&2; exit 42; }} && '
        f"exec python3 {OFFLINE_RUNNER} --algo fastlio2 --seq {spec['seq_arg']} --imu m300 "
        f"--data-dir {spec['data_dir']} --port {port} --out {out_dir} --config {cpath} "
        f"--launch {LAUNCH} --offline --pump {OFFLINE_PUMP} {max_scans_arg}"
    )

    meta = {
        "host": "9950x",
        "seq": seq,
        "seq_arg": spec["seq_arg"],
        "variant": variant,
        "tag": tag,
        "port": port,
        "max_scans": max_scans,
        "ws": "ws_iev3",
        "bin_sha256": bin_sha,
        "config": str(cpath),
        "base_config": str(base_cfg),
        "start": time.strftime("%F %T"),
    }
    (out_dir / "v4c_meta.json").write_text(json.dumps(meta, indent=2, ensure_ascii=False) + "\n")

    t0 = time.monotonic()
    with open(out_dir / "slot_runner.log", "w") as lf:
        p = subprocess.run([str(SLOT_SCRIPT), "bash", "-lc", inner], stdout=lf, stderr=subprocess.STDOUT, env=env)
    tum = out_dir / "trajectory.tum"
    n_tum = len(tum.read_text().splitlines()) if tum.exists() else 0
    meta.update({
        "rc": p.returncode,
        "wall_s": round(time.monotonic() - t0, 1),
        "end": time.strftime("%F %T"),
        "n_tum": n_tum,
    })
    (out_dir / "v4c_meta.json").write_text(json.dumps(meta, indent=2, ensure_ascii=False) + "\n")
    print(json.dumps(meta, ensure_ascii=False), flush=True)
    return meta


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--jobs", required=True, help="Comma-separated seq:variant[:tag[:max_scans]]")
    ap.add_argument("--base-port", type=int, default=14801)
    ap.add_argument("--slot-max", type=int, default=4)
    ap.add_argument("--workers", type=int, default=4)
    args = ap.parse_args()

    if args.slot_max < 1 or args.slot_max > 4:
        sys.exit("SLOT_MAX must be in [1, 4]")
    workers = min(args.workers, args.slot_max)
    bin_sha = sha256_file(BIN_PATH)

    job_specs = []
    for idx, tok in enumerate(args.jobs.split(",")):
        tok = tok.strip()
        if not tok:
            continue
        parts = tok.split(":")
        seq = parts[0]
        var = parts[1]
        tag = parts[2] if len(parts) >= 3 and parts[2] else f"{seq}_{var}"
        ms = int(parts[3]) if len(parts) >= 4 and parts[3] else 0
        job_specs.append((seq, var, tag, args.base_port + idx, ms))

    results = []
    with concurrent.futures.ThreadPoolExecutor(max_workers=workers) as ex:
        futs = [
            ex.submit(run_one, seq, var, tag, port, ms, args.slot_max, bin_sha)
            for seq, var, tag, port, ms in job_specs
        ]
        for f in concurrent.futures.as_completed(futs):
            results.append(f.result())

    failed = [r for r in results if r["rc"] != 0]
    if failed:
        print(f"FAILED JOBS: {[r['tag'] for r in failed]}", file=sys.stderr)
        sys.exit(1)


if __name__ == "__main__":
    main()
