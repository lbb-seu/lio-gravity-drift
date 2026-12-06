#!/usr/bin/env python3
import argparse
import json
import pathlib
import sys
import traceback

sys.path.insert(0, "/project/scripts/odyssey")
sys.path.insert(0, "/project/scripts/step1")
sys.path.insert(0, "/project/scripts/rko")

import eval_odyssey as eo
import official_metrics_ref as om_ref
import official_metrics as om_rko

DEV_SEQS = {"Beltway1", "ParkingGarage1"}
OUT_ROOT = pathlib.Path("/project/outputs")
REEVAL_ROOT = OUT_ROOT / "eval_fix" / "reeval_final"
DATA_DIR = pathlib.Path("/mnt/sata/datasets/odyssey")


def discover_runs():
    runs = []
    for p in sorted(OUT_ROOT.rglob("eval.json")):
        rel = p.parent.relative_to(OUT_ROOT)
        if rel.parts[0] == "eval_fix":
            continue
        try:
            ev = json.loads(p.read_text())
        except Exception:
            continue
        meta_p = p.parent / "run_meta.json"
        meta = {}
        if meta_p.exists():
            try:
                meta = json.loads(meta_p.read_text())
            except Exception:
                pass
        seq = meta.get("sequence") or meta.get("seq") or ev.get("seq") or ev.get("sequence")
        if seq not in DEV_SEQS:
            continue
        if not (p.parent / "trajectory.tum").exists():
            continue
        algo = meta.get("algo") or ev.get("algo")
        if algo not in {"fastlio2", "dlio", "kiss-icp", "rko-lio"}:
            continue
        off_p = p.parent / "official_metrics.json"
        use_rko_off = (algo == "rko-lio")
        if off_p.exists():
            try:
                off = json.loads(off_p.read_text())
                if "ape_first_frame_m" in off:
                    use_rko_off = True
                elif "ape_t0_m" in off:
                    use_rko_off = False
            except Exception:
                pass
        runs.append({
            "rel": str(rel),
            "orig_dir": p.parent,
            "seq": seq,
            "algo": algo,
            "use_rko_off": use_rko_off,
        })
    return runs


def run_official(seq: str, traj: pathlib.Path, gt_cal: str, use_rko_off: bool, out_json: pathlib.Path):
    if use_rko_off:
        _, cal_sha = om_rko.load_gt_cal(gt_cal, seq=seq)
        E, G, n_matched, n_total = om_rko.load(seq, traj, DATA_DIR, eo.DEFAULT_GT_FALLBACK_DIR, gt_cal=gt_cal)
        res = {
            "seq": seq,
            "traj": str(traj),
            "n_matched": int(n_matched),
            "n_total": int(n_total),
            "dist_km": round(float(om_rko.dist(G)[-1] / 1000.0), 3),
            "ape_first_frame_m": round(om_rko.ape(E, G), 3),
            "rpe_100m_m": round(om_rko.rpe(E, G), 3),
            "kitti_pct": round(om_rko.kitti(E, G), 3),
            "gt_cal": gt_cal,
            "gt_cal_sha256": cal_sha,
        }
    else:
        _, cal_sha = om_ref.load_gt_cal(gt_cal, seq=seq)
        E, G = om_ref.load(seq, traj, gt_cal=gt_cal)
        res = {
            "seq": seq,
            "traj": str(traj),
            "ape_t0_m": round(om_ref.ape(E, G), 4),
            "rpe_100m_m": round(om_ref.rpe(E, G), 4),
            "kitti_pct": round(om_ref.kitti(E, G), 4),
            "dist_km": round(float(om_ref.dist(G)[-1] / 1000.0), 3),
            "gt_cal": gt_cal,
            "gt_cal_sha256": cal_sha,
        }
    out_json.parent.mkdir(parents=True, exist_ok=True)
    out_json.write_text(json.dumps(res, indent=2) + "\n")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--shard-idx", type=int, default=0)
    ap.add_argument("--num-shards", type=int, default=1)
    args = ap.parse_args()

    all_runs = discover_runs()
    shard = [r for i, r in enumerate(all_runs) if i % args.num_shards == args.shard_idx]
    print(f"[shard {args.shard_idx}/{args.num_shards}] total={len(all_runs)} shard={len(shard)}", flush=True)

    failures = []
    ok = 0
    for idx, r in enumerate(shard):
        out_dir = REEVAL_ROOT / r["rel"]
        out_dir.mkdir(parents=True, exist_ok=True)
        seq_dir = DATA_DIR / r["seq"]
        traj = r["orig_dir"] / "trajectory.tum"
        try:
            eo.eval_run(seq_dir, r["orig_dir"], r["algo"], gt_cal="odyssey", out_json=out_dir / "eval.json")
            eo.eval_run(seq_dir, r["orig_dir"], r["algo"], gt_cal="none", out_json=out_dir / "eval_none.json")
            run_official(r["seq"], traj, "odyssey", r["use_rko_off"], out_dir / "official_metrics.json")
            run_official(r["seq"], traj, "none", r["use_rko_off"], out_dir / "official_metrics_none.json")
            ok += 1
        except Exception as exc:
            failures.append({"rel": r["rel"], "error": str(exc), "tb": traceback.format_exc()})
        if (idx + 1) % 10 == 0 or (idx + 1) == len(shard):
            print(f"[shard {args.shard_idx}] {idx + 1}/{len(shard)} ok={ok} fail={len(failures)}", flush=True)

    status_p = OUT_ROOT / "eval_fix" / f"reeval_final_shard_{args.shard_idx}.json"
    status_p.write_text(json.dumps({"shard_idx": args.shard_idx, "ok": ok, "failures": failures}, indent=2) + "\n")
    if failures:
        sys.exit(1)


if __name__ == "__main__":
    main()
