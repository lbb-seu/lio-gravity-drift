"""E3+ DG: evaluate E3-D differential under:
  orig: GT-pose E2 beta + linear recursion (reference, matches e3d_diff.json)
  a:    LIO-pose E2 beta + linear recursion
  b:    GT-pose E2 beta + SO(3) nonlinear recursion
  c:    LIO-pose E2 beta + SO(3) nonlinear recursion
Usage: e3d_diff_dg_v2.py [--variants orig b] [--out /project/experiments/e3-drift-law/e3plus_dg.json]"""
import sys, json, time, argparse, pathlib, numpy as np
sys.path.insert(0, "/project/scripts/analysis"); sys.path.insert(0, "/project/scripts/odyssey")
import e3_predict_dg_v2 as E
from eval_odyssey import load_gt_leveled

VARIANTS = {
    "orig": ("gt", False),
    "a":    ("lio", False),
    "b":    ("gt", True),
    "c":    ("lio", True),
}

def e2_path(seq, pose_src, cfg):
    if pose_src == "gt":
        cond = "M_GT_step1_v6" if cfg == "C0" else f"E3D_{cfg}"
    else:
        cond = f"E3DG_LIO_{cfg}"
    return f"/project/outputs/e2/{seq}/{cond}/registrations.csv"

def eval_variant(name, pose_src, nonlinear):
    t0 = time.monotonic()
    out = {}
    for seq in ("Beltway1", "ParkingGarage1"):
        sd = pathlib.Path("/mnt/sata/datasets/odyssey") / seq
        gt_t, p_gt, *_ = load_gt_leveled(sd)
        s_of = np.concatenate([[0], np.cumsum(np.linalg.norm(np.diff(p_gt, axis=0), axis=1))])
        B = E.run(seq, e2_path(seq, pose_src, "C0"), pathlib.Path(f"/project/outputs/e3/C0/{seq}/rep1"), nonlinear=nonlinear)
        for c in ("CONE_p015", "CONE_m015"):
            P = E.run(seq, e2_path(seq, pose_src, c), pathlib.Path(f"/project/outputs/e3/{c}/{seq}/rep1"), nonlinear=nonlinear)
            fb = dict(zip(B["traj"]["f"], zip(B["traj"]["pred"], B["traj"]["meas"])))
            fp = dict(zip(P["traj"]["f"], zip(P["traj"]["pred"], P["traj"]["meas"])))
            fs = sorted(set(fb) & set(fp))
            dp = np.array([np.subtract(fp[f][0], fb[f][0]) for f in fs])
            dm = np.array([np.subtract(fp[f][1], fb[f][1]) for f in fs])
            s = s_of[np.array(fs)] - s_of[fs[0]]; nm = np.linalg.norm(dm, axis=1); m = (s > 20) & (nm > 1e-4)
            slope = float(np.polyfit(np.log(s[m]), np.log(nm[m]), 1)[0]) if m.sum() > 5 else None
            r = {}
            for j, ax in enumerate(("roll", "pitch")):
                pe, me = float(dp[-1, j]), float(dm[-1, j])
                r[ax] = dict(
                    pred_end=pe, meas_end=me,
                    ratio=float(pe / me) if abs(me) > 1e-6 else None,
                    sign_ok=bool(pe * me > 0),
                    corr=float(np.corrcoef(dp[:, j], dm[:, j])[0, 1]),
                )
            pn, mn = float(np.linalg.norm(dp[-1])), float(np.linalg.norm(dm[-1]))
            r.update(norm_pred=pn, norm_meas=mn, norm_ratio=float(pn / mn),
                     sign_ok_2d=bool(np.dot(dp[-1], dm[-1]) > 0), slope_s=slope)
            if nonlinear:
                r["yaw_pred_diff_deg"] = float(P["yaw_pred_end_deg"] - B["yaw_pred_end_deg"])
            out[f"{seq}/{c}"] = r
    # Locked DG criterion check:
    bw_pitch_ok = all(
        out[f"Beltway1/{c}"]["pitch"]["ratio"] is not None and (1/3 <= out[f"Beltway1/{c}"]["pitch"]["ratio"] <= 3)
        for c in ("CONE_p015", "CONE_m015")
    )
    pg_signs_ok = all(
        out[f"ParkingGarage1/{c}"][ax]["sign_ok"]
        for c in ("CONE_p015", "CONE_m015") for ax in ("roll", "pitch")
    )
    out["_summary"] = {
        "variant": name, "pose_src": pose_src, "nonlinear": nonlinear,
        "bw_pitch_ratio_in_1_3_to_3": bw_pitch_ok,
        "pg1_per_axis_signs_ok": pg_signs_ok,
        "dg_explained": bool(bw_pitch_ok and pg_signs_ok),
        "wall_s": round(time.monotonic() - t0, 3),
    }
    return out

if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--variants", nargs="+", default=["orig", "b"], choices=list(VARIANTS.keys()))
    ap.add_argument("--out", type=str, default=None)
    args = ap.parse_args()
    res = {}
    for v in args.variants:
        ps, nl = VARIANTS[v]
        res[v] = eval_variant(v, ps, nl)
        s = res[v]["_summary"]
        print(f"=== Variant {v} (pose={ps}, nonlinear={nl}, {s['wall_s']}s) | bw_pitch_ok={s['bw_pitch_ratio_in_1_3_to_3']} pg1_signs_ok={s['pg1_per_axis_signs_ok']} => explained={s['dg_explained']} ===")
        for k, r in res[v].items():
            if k.startswith("_"): continue
            rr, pr = r["roll"], r["pitch"]
            print(f"  {k:26s} | roll {rr['pred_end']:+.3f}/{rr['meas_end']:+.3f} (r={rr['ratio']:+.3f}, ok={rr['sign_ok']}) | pitch {pr['pred_end']:+.3f}/{pr['meas_end']:+.3f} (r={pr['ratio']:+.3f}, ok={pr['sign_ok']}) | |dTh| r={r['norm_ratio']:.3f}")
    if args.out:
        pathlib.Path(args.out).write_text(json.dumps(res, indent=1) + "\n")
        print("Saved", args.out)
