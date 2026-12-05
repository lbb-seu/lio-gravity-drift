"""E3-A2 (locked): formula version. Calibrate on first 30% of Beltway1 frames (300..899): mu (body mean of beta, 3D), sigma_beta & tau (frames)
of demeaned beta (roll/pitch), mean map age A (C0 rep1 map_stats). Predict on last 70% (900..end):
 ballistic dTheta/dk = R_lvl,k mu / A ; diffusion var per frame = sigma^2 * tau_frames / A^2 (per axis).
rms_dtilt(ds) over sliding windows of path length ds in {50,100,200,400} m; ratio pred/meas in [1/3,3] all -> SUPPORT, any >10x -> FALSIFIED."""
import sys, json, pathlib, numpy as np
sys.path.insert(0, "/project/scripts/analysis"); sys.path.insert(0, "/project/scripts/odyssey")
import e3_predict as E, e2_verdict as V; from eval_odyssey import load_gt_leveled, associate
E.associate = associate
seq = "Beltway1"; sd = pathlib.Path("/mnt/sata/datasets/odyssey") / seq; gt_t, p_gt, R_gt, p_lvl, R_lvl, *_ = load_gt_leveled(sd)
s_of = np.concatenate([[0], np.cumsum(np.linalg.norm(np.diff(p_gt, axis=0), axis=1))])
D = V.load("/project/outputs/e2/Beltway1/M_GT_step1_v6/registrations.csv", "real", keep_low_speed=True)[("FULL", "full")]
fs = np.array(sorted(D)); beta = np.array([[float(D[f][c]) for c in ("e_roll", "e_pitch", "e_yaw")] for f in fs])
cal = fs < 900; mu = beta[cal].mean(0); bc = beta[cal][:, :2] - beta[cal][:, :2].mean(0)
def tau(x, W=50):
    x = x - x.mean(); c0 = x @ x / len(x); return 1 + 2 * sum((1 - m / W) * (x[:-m] @ x[m:] / len(x)) / c0 for m in range(1, W))
sig2 = bc.var(0); taus = np.array([tau(bc[:, 0]), tau(bc[:, 1])])
r = E.run(seq, "/project/outputs/e2/Beltway1/M_GT_step1_v6/registrations.csv", pathlib.Path("/project/outputs/e3/C0/Beltway1/rep1"))
A_all = E.load_ages(pathlib.Path("/project/outputs/e3/C0/Beltway1/rep1")); ages = [ (a * c).sum() / c.sum() for a, c in A_all.values()]
A_rows30 = float(np.mean(ages[: int(0.3 * len(ages))]))   # first-pass choice (includes start-up frames 0-299)
# consistent with beta window: frames 300..899 (map ages matched to GT frame index via states end time)
st = E.load_states(pathlib.Path("/project/outputs/e3/C0/Beltway1/rep1")); ie, ig = E.associate(st[:, 1], gt_t, 0.05)
f_of = {round(st[i, 1], 4): int(ig[n] - 1) for n, i in enumerate(ie)}
A_win = float(np.mean([(a * c).sum() / c.sum() for t, (a, c) in A_all.items() if 300 <= f_of.get(round(t, 4), -1) < 900]))
A = A_win if "--rows30" not in sys.argv else A_rows30
tf = np.array(r["traj"]["f"]); meas = np.radians(np.array(r["traj"]["meas"]))   # every 10 frames
ev = tf >= 900; tf, meas = tf[ev], meas[ev]
# ballistic prediction on eval part (per frame), then sample every 10 frames
fr = np.arange(900, tf[-1] + 1); inc = np.array([(R_lvl[f] @ mu)[:2] / A for f in fr]); Th_b = np.cumsum(inc, 0)
Th_b = Th_b[np.searchsorted(fr, tf)]
out = dict(A_rows30=A_rows30, A_win=A_win, A_used=A, mu_deg=np.degrees(mu).tolist(), sigma_beta_deg=np.degrees(np.sqrt(sig2)).tolist(), tau_frames=taus.tolist(), mean_age_cal=A, cells={})
ok_all, bad_any = True, False
for ds in (50, 100, 200, 400):
    s = s_of[tf]; pm, pp = [], []
    for i in range(len(tf)):
        j = np.searchsorted(s, s[i] + ds)
        if j >= len(tf): break
        pm.append(np.sum((meas[j] - meas[i]) ** 2)); n = tf[j] - tf[i]
        pp.append(np.sum((Th_b[j] - Th_b[i]) ** 2) + np.sum(sig2 * taus * n / A ** 2))
    rm, rp = np.sqrt(np.mean(pm)), np.sqrt(np.mean(pp)); ratio = rp / rm
    ok_all &= (1 / 3 <= ratio <= 3); bad_any |= (ratio > 10 or ratio < 0.1)
    out["cells"][ds] = dict(rms_meas_deg=float(np.degrees(rm)), rms_pred_deg=float(np.degrees(rp)), ratio=float(ratio))
    print(f"ds {ds:3d} m: rms_dtilt meas {np.degrees(rm):.3f} pred {np.degrees(rp):.3f} deg ratio {ratio:.2f}")
out["verdict"] = "SUPPORT" if ok_all else "FALSIFIED" if bad_any else "PARTIAL"
print("mu", np.round(np.degrees(mu), 4), "sigma", np.round(np.degrees(np.sqrt(sig2)), 4), "tau", np.round(taus, 1), "A", round(A, 1), "->", out["verdict"])
json.dump(out, open("/project/experiments/e3-drift-law/e3a2_formula%s.json" % ("_rows30" if "--rows30" in sys.argv else ""), "w"), indent=1)
