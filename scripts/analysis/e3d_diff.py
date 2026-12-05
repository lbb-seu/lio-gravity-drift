"""E3-D (locked): cone-distortion differential. pred dTheta = recursion(beta_pert, w_pert) - recursion(beta_base, w_base);
meas dTheta = Theta_meas(pert run) - Theta_meas(base run) (GT error cancels). Terminal ratio & sign per axis (norm used for slope),
log-log slope of |dTheta| vs path length s: Beltway1 >= 0.75, PG1 <= 0.3 (spiral)."""
import sys, json, pathlib, numpy as np
sys.path.insert(0, "/project/scripts/analysis"); sys.path.insert(0, "/project/scripts/odyssey")
import e3_predict as E; from eval_odyssey import load_gt_leveled
base_e2 = {"Beltway1": "M_GT_step1_v6", "ParkingGarage1": "M_GT_step1_v6"}
out = {}
for seq in ("Beltway1", "ParkingGarage1"):
    sd = pathlib.Path("/mnt/sata/datasets/odyssey") / seq; gt_t, p_gt, *_ = load_gt_leveled(sd)
    s_of = np.concatenate([[0], np.cumsum(np.linalg.norm(np.diff(p_gt, axis=0), axis=1))])
    B = E.run(seq, f"/project/outputs/e2/{seq}/{base_e2[seq]}/registrations.csv", pathlib.Path(f"/project/outputs/e3/C0/{seq}/rep1"))
    for c, e2 in (("CONE_p015", "E3D_CONE_p015"), ("CONE_m015", "E3D_CONE_m015")):
        P = E.run(seq, f"/project/outputs/e2/{seq}/{e2}/registrations.csv", pathlib.Path(f"/project/outputs/e3/{c}/{seq}/rep1"))
        fb = dict(zip(B["traj"]["f"], zip(B["traj"]["pred"], B["traj"]["meas"]))); fp = dict(zip(P["traj"]["f"], zip(P["traj"]["pred"], P["traj"]["meas"])))
        fs = sorted(set(fb) & set(fp)); dp = np.array([np.subtract(fp[f][0], fb[f][0]) for f in fs]); dm = np.array([np.subtract(fp[f][1], fb[f][1]) for f in fs])
        s = s_of[np.array(fs)] - s_of[fs[0]]; nm = np.linalg.norm(dm, axis=1); m = (s > 20) & (nm > 1e-4)
        slope = float(np.polyfit(np.log(s[m]), np.log(nm[m]), 1)[0]) if m.sum() > 5 else None
        r = {}
        for j, ax in enumerate(("roll", "pitch")):
            r[ax] = dict(pred_end=float(dp[-1, j]), meas_end=float(dm[-1, j]), ratio=float(dp[-1, j] / dm[-1, j]) if abs(dm[-1, j]) > 1e-6 else None,
                         corr=float(np.corrcoef(dp[:, j], dm[:, j])[0, 1]))
        pn, mn = np.linalg.norm(dp[-1]), np.linalg.norm(dm[-1])
        r.update(norm_pred=float(pn), norm_meas=float(mn), norm_ratio=float(pn / mn), sign_ok=bool(np.dot(dp[-1], dm[-1]) > 0), slope_s=slope)
        out[f"{seq}/{c}"] = r
        print(f"{seq:15s} {c}: |dTh| pred {pn:.2f} meas {mn:.2f} ratio {pn/mn:.2f} sign_ok {r['sign_ok']} slope_s {slope} | roll {dp[-1,0]:.2f}/{dm[-1,0]:.2f} pitch {dp[-1,1]:.2f}/{dm[-1,1]:.2f} | corr {r['roll']['corr']:.2f} {r['pitch']['corr']:.2f}")
json.dump(out, open("/project/experiments/e3-drift-law/e3d_diff.json", "w"), indent=1)
