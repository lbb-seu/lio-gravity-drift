import sys, json, pathlib
import numpy as np
REPO = pathlib.Path("/project")
for p in ["scripts/odyssey", "scripts/step1", "scripts/vs1"]:
    sys.path.insert(0, str(REPO / p))
import eval_odyssey as eo
import judge_vs1 as j1

bands = {"1.0-1.5": (1.0, 1.5), "1.5-3.0": (1.5, 3.0), "1.0-3.0": (1.0, 3.0)}
out = {}
for seq, cfgs in [("Beltway1", ["C0", "V2", "V7"]), ("ParkingGarage1", ["C0_PG", "V7_PG"])]:
    seq_dir = pathlib.Path("/mnt/sata/datasets/odyssey") / seq
    gt_t, p_gt, *_ = eo.load_gt_leveled(seq_dir)
    p_lvl = eo.load_gt_leveled(seq_dir)[3]
    v_gt = np.linalg.norm(np.gradient(p_lvl, gt_t, axis=0), axis=1)
    for cfg in cfgs:
        rows = []
        for rep in (1, 2, 3):
            run = REPO / "outputs/vs4" / cfg / f"rep{rep}"
            st = j1.e1w.load_states_clean(run)
            t = st[:, 1]
            dt = float(np.median(np.diff(t)))
            v = np.interp(t, gt_t, v_gt)
            mov = (v >= j1.V_MOVING_THRESH_MPS) & (t >= gt_t[0] - 0.06) & (t <= gt_t[-1] + 0.06)
            segs = j1.contiguous_true_segments(mov)
            r = {}
            for ax, col in (("roll", 107), ("pitch", 108)):
                x = np.degrees(st[:, col])
                for b, (lo, hi) in bands.items():
                    r[f"{ax}_{b}"] = 100 * j1.welch_band_share_moving(x, segs, mov, dt, nperseg=j1.WELCH_NPERSEG, f_lo=lo, f_hi=hi)
            rows.append(r)
        out[f"{seq}/{cfg}"] = {k: [round(rr[k], 2) for rr in rows] + [round(float(np.mean([rr[k] for rr in rows])), 2)] for k in rows[0]}
for k, v in out.items():
    print(k)
    for kk, vv in v.items():
        print("   ", kk, vv)
pathlib.Path(REPO / "outputs/vs4/band_recalc_posthoc.json").write_text(json.dumps(out, indent=1))
