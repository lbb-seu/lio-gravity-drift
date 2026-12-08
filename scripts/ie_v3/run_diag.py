#!/usr/bin/env python3
"""IEV3-D1 诊断性运行启动器（只改运行时 yaml 覆盖项，冻结二进制 ws_iev2，经 slot.sh 闸门）。

用法（容器内 /project）：
  python3 scripts/ie_v3/run_diag.py --seq Boreas_skyway --tag IEV2_warmstat --rep 1 --port 15601 \
      --set ie/warm_bg_rad_s=[-1.479e-4,-1.154e-5,5.900e-5]
基础配置取 outputs/blind/_configs/<seq>_IEV2_rep1.yaml（只读），覆盖后写到
outputs/ie_v3/diag/runs/_configs/，输出目录 outputs/ie_v3/diag/runs/<seq>/<tag>/rep<k>/。
运行逻辑与 scripts/blind/run_blind_batch.py::execute_once 相同（调用其 --single 模式）。
"""
import argparse, json, os, pathlib, subprocess, sys, time
import yaml

ROOT = pathlib.Path("/project")
MATRIX = ROOT / "configs/blind/matrix.yaml"
RUNS = ROOT / "outputs/ie_v3/diag/runs"
BATCH = ROOT / "scripts/blind/run_blind_batch.py"
FORBIDDEN_SEQ = ("HighwayTunnel2", "boreas-2024-12-04-14-28")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--seq", required=True)
    ap.add_argument("--tag", required=True)
    ap.add_argument("--rep", type=int, default=1)
    ap.add_argument("--port", type=int, required=True)
    ap.add_argument("--base-mode", default="IEV2")
    ap.add_argument("--set", action="append", default=[], help="key/path=yamlvalue，例如 ie/warm_bg_rad_s=[a,b,c]")
    ap.add_argument("--slot-max", type=int, default=4)
    a = ap.parse_args()
    if any(f in a.seq for f in FORBIDDEN_SEQ):
        sys.exit("留出序列禁止运行")
    assert a.slot_max <= 4

    M = yaml.safe_load(MATRIX.read_text())
    seqs = {s["seq_id"]: s for s in M["sequences"]}
    s = seqs[a.seq]
    if any(f in s["seq"] for f in FORBIDDEN_SEQ):
        sys.exit("留出序列禁止运行")
    ds = M["datasets"][s["dataset"]]
    base = ROOT / f"outputs/blind/_configs/{a.seq}_{a.base_mode}_rep1.yaml"
    cfg = yaml.safe_load(base.read_text())
    out_dir = RUNS / a.seq / a.tag / f"rep{a.rep}"
    out_dir.mkdir(parents=True, exist_ok=True)
    for kv in a.set:
        k, v = kv.split("=", 1)
        node = cfg
        parts = k.split("/")
        for p in parts[:-1]:
            node = node.setdefault(p, {})
        node[parts[-1]] = yaml.safe_load(v)
    if "ie" in cfg and cfg["ie"].get("diag_log_file"):
        cfg["ie"]["diag_log_file"] = str(out_dir / "ie_diag.csv")
    cdir = RUNS / "_configs"
    cdir.mkdir(parents=True, exist_ok=True)
    cpath = cdir / f"{a.seq}_{a.tag}_rep{a.rep}.yaml"
    cpath.write_text(yaml.safe_dump(cfg, sort_keys=False))

    b = M["binary"]; ex = M["execution"]
    # 从已有盲测 health.json 取 launch / imu_arg / data_dir，保证与盲测同一管线
    h = json.loads((ROOT / f"outputs/blind/{a.seq}/{a.base_mode}/rep1/health.json").read_text())
    env = {k: v for k, v in os.environ.items()
           if not k.startswith("ROS_") and k not in ("CMAKE_PREFIX_PATH", "PYTHONPATH", "LD_LIBRARY_PATH")}
    env["SLOT_MAX"] = str(a.slot_max)
    env["SLOT_MAX_PROCS"] = str(max(4, a.slot_max + 2))
    env["SLOT_MIN_MEM_MIB"] = "6144"
    inner = (
        f"source {b['setup_bash']} && pkg=$(rospack find fast_lio) && "
        f"[ \"$pkg\" = \"{b['expected_pkg']}\" ] || {{ echo BAD rospack >&2; exit 42; }} && "
        f"exec python3 {BATCH} --single --seq {h['seq']} --imu-arg {h['imu_arg']} --port {a.port} "
        f"--out {out_dir} --config {cpath} --data-dir {h['data_dir']} --launch {h['launch']} "
        f"--offline-runner {ex['offline_runner']} --offline-pump {ex['offline_pump']} "
        f"--expected-pkg {b['expected_pkg']} --bin-path {b['path']} --expected-bin-sha {b['expected_sha256']}"
    )
    meta = {"seq": a.seq, "tag": a.tag, "rep": a.rep, "config": str(cpath), "overrides": a.set,
            "base": str(base), "binary_sha256": b["expected_sha256"], "start": time.strftime("%F %T")}
    (out_dir / "diag_meta.json").write_text(json.dumps(meta, indent=1, ensure_ascii=False))
    t0 = time.monotonic()
    with open(out_dir / "slot_runner.log", "w") as lf:
        p = subprocess.run([ex["slot_script"], "bash", "-lc", inner], stdout=lf, stderr=subprocess.STDOUT, env=env)
    meta.update({"rc": p.returncode, "wall_s": round(time.monotonic() - t0, 1), "end": time.strftime("%F %T")})
    (out_dir / "diag_meta.json").write_text(json.dumps(meta, indent=1, ensure_ascii=False))
    print(json.dumps(meta, ensure_ascii=False))


if __name__ == "__main__":
    main()
