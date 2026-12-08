#!/usr/bin/env python3
"""IEV3-D2 diagnostic trace runner (Host: 9950x, container: lio-lab, /project).

Runs ws_iev3 (or optionally ws_iev2 for baseline comparison) via /project/scripts/common/slot.sh
(SLOT_MAX <= 4) and scripts/blind/run_blind_batch.py --single.
Copies outputs/blind/_configs/<seq>_IEV2_rep1.yaml, changing only ie/diag_log_file.
Outputs go strictly to outputs/ie_v3/d2/.
"""
import argparse
import hashlib
import json
import os
import pathlib
import subprocess
import sys
import time
import yaml

ROOT = pathlib.Path("/project")
MATRIX = ROOT / "configs/blind/matrix.yaml"
OUT_ROOT = ROOT / "outputs/ie_v3/d2"
BATCH = ROOT / "scripts/blind/run_blind_batch.py"
FORBIDDEN_SEQ = ("HighwayTunnel2", "boreas-2024-12-04-14-28")


def sha256_file(path: pathlib.Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--seq", required=True, help="e.g. InnerCity1 or Highway1")
    ap.add_argument("--tag", required=True, help="Output directory name under outputs/ie_v3/d2/")
    ap.add_argument("--port", type=int, required=True)
    ap.add_argument("--max-scans", type=int, default=0, help="0 = full sequence")
    ap.add_argument("--trace", type=int, default=1, choices=[0, 1])
    ap.add_argument("--tmin", type=float, default=-1e9)
    ap.add_argument("--tmax", type=float, default=1e9)
    ap.add_argument("--ws", default="ws_iev3", choices=["ws_iev3", "ws_iev2"])
    ap.add_argument("--slot-max", type=int, default=2)
    args = ap.parse_args()

    if any(f in args.seq for f in FORBIDDEN_SEQ):
        sys.exit("Holdout sequence forbidden")
    if args.slot_max < 1 or args.slot_max > 4:
        sys.exit("SLOT_MAX must be in [1, 4]")

    M = yaml.safe_load(MATRIX.read_text())
    seqs = {s["seq_id"]: s for s in M["sequences"]}
    if args.seq not in seqs:
        sys.exit(f"Unknown seq_id: {args.seq}")
    s = seqs[args.seq]
    if any(f in s["seq"] for f in FORBIDDEN_SEQ):
        sys.exit("Holdout sequence forbidden")

    base_cfg = ROOT / f"outputs/blind/_configs/{args.seq}_IEV2_rep1.yaml"
    cfg = yaml.safe_load(base_cfg.read_text())

    out_dir = OUT_ROOT / args.tag
    out_dir.mkdir(parents=True, exist_ok=True)
    if "ie" in cfg and cfg["ie"].get("diag_log_file"):
        cfg["ie"]["diag_log_file"] = str(out_dir / "ie_diag.csv")

    cdir = OUT_ROOT / "_configs"
    cdir.mkdir(parents=True, exist_ok=True)
    cpath = cdir / f"{args.tag}.yaml"
    cpath.write_text(yaml.safe_dump(cfg, sort_keys=False))

    ws_root = ROOT / args.ws
    setup_bash = ws_root / "devel/setup.bash"
    expected_pkg = ws_root / "src/FAST_LIO"
    bin_path = ws_root / "devel/lib/fast_lio/fastlio_mapping"
    bin_sha = sha256_file(bin_path)

    h = json.loads((ROOT / f"outputs/blind/{args.seq}/IEV2/rep1/health.json").read_text())
    ex = M["execution"]

    env = {
        k: v
        for k, v in os.environ.items()
        if not k.startswith("ROS_")
        and k not in ("CMAKE_PREFIX_PATH", "PYTHONPATH", "LD_LIBRARY_PATH", "IEV2_TRACE", "IEV3_TRACE", "IEV3_TRACE_FILE", "IEV3_TRACE_TMIN", "IEV3_TRACE_TMAX")
    }
    env["SLOT_MAX"] = str(args.slot_max)
    env["SLOT_MAX_PROCS"] = str(max(4, args.slot_max + 2))
    env["SLOT_MIN_MEM_MIB"] = "6144"

    trace_file = out_dir / "iev3_trace.jsonl"
    if args.trace == 1:
        env["IEV3_TRACE"] = "1"
        env["IEV3_TRACE_FILE"] = str(trace_file)
        env["IEV3_TRACE_TMIN"] = str(args.tmin)
        env["IEV3_TRACE_TMAX"] = str(args.tmax)
    else:
        env["IEV3_TRACE"] = "0"

    max_scans_arg = f"--max-scans {args.max_scans}" if args.max_scans > 0 else ""
    inner = (
        f"source {setup_bash} && pkg=$(rospack find fast_lio) && "
        f'[ "$pkg" = "{expected_pkg}" ] || {{ echo BAD rospack: $pkg >&2; exit 42; }} && '
        f"exec python3 {BATCH} --single --seq {h['seq']} --imu-arg {h['imu_arg']} --port {args.port} "
        f"--out {out_dir} --config {cpath} --data-dir {h['data_dir']} --launch {h['launch']} "
        f"--offline-runner {ex['offline_runner']} --offline-pump {ex['offline_pump']} "
        f"--expected-pkg {expected_pkg} --bin-path {bin_path} --expected-bin-sha {bin_sha} "
        f"{max_scans_arg}"
    )

    meta = {
        "host": "9950x",
        "seq": args.seq,
        "tag": args.tag,
        "ws": args.ws,
        "bin_sha256": bin_sha,
        "trace": args.trace,
        "trace_file": str(trace_file) if args.trace == 1 else None,
        "max_scans": args.max_scans,
        "tmin": args.tmin,
        "tmax": args.tmax,
        "config": str(cpath),
        "base_config": str(base_cfg),
        "start": time.strftime("%F %T"),
    }
    (out_dir / "d2_meta.json").write_text(json.dumps(meta, indent=2, ensure_ascii=False) + "\n")

    t0 = time.monotonic()
    with open(out_dir / "slot_runner.log", "w") as lf:
        p = subprocess.run([ex["slot_script"], "bash", "-lc", inner], stdout=lf, stderr=subprocess.STDOUT, env=env)
    meta.update({
        "rc": p.returncode,
        "wall_s": round(time.monotonic() - t0, 1),
        "end": time.strftime("%F %T"),
        "trace_bytes": trace_file.stat().st_size if (args.trace == 1 and trace_file.exists()) else 0,
    })
    (out_dir / "d2_meta.json").write_text(json.dumps(meta, indent=2, ensure_ascii=False) + "\n")
    print(json.dumps(meta, ensure_ascii=False), flush=True)
    if p.returncode != 0:
        sys.exit(p.returncode)


if __name__ == "__main__":
    main()
