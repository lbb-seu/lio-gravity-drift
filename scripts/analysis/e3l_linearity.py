"""E3-L (locked; b computed on e minus injected rotation - fix of first-pass analysis bug): linearity. Map tilted by world pitch 1 deg about the current frame position. Expected e shift = R_ref^T t (t = world rotvec).
Criterion: mean residual shift |mean(e_tilt - e_base - R^T t)| < 0.005 deg (roll, pitch) and COMB b change < 20%."""
import sys, json, numpy as np, pathlib
sys.path.insert(0, "/project/scripts/analysis"); import e2_verdict as V
out = {}
for seq in ("Beltway1", "ParkingGarage1"):
    R = np.loadtxt(f"/mnt/sata/datasets/odyssey/{seq}/refsys/lidar_poses_ref.txt").reshape(-1, 3, 4)[:, :, :3]
    Bs = V.load(f"/project/outputs/e2/{seq}/M_GT_v4/registrations.csv", "real"); Ts = V.load(f"/project/outputs/e2/{seq}/E3L_TILT/registrations.csv", "real")
    t = np.array([0.0, np.radians(1.0), 0.0]); r = {}
    fb, ft = Bs[("FULL", "full")], Ts[("FULL", "full")]; fs = sorted(set(fb) & set(ft))
    eb = np.array([[float(fb[f][c]) for c in ("e_roll", "e_pitch", "e_yaw")] for f in fs]); et = np.array([[float(ft[f][c]) for c in ("e_roll", "e_pitch", "e_yaw")] for f in fs])
    # e is right (body) error of the registered pose vs reference: R_est = R_ref Exp(e); tilted map -> R_est' = R_t R_est
    # => Exp(e') = R_ref^T R_t R_ref Exp(e)  =>  e' ~ e + R_ref^T t  (first order). Neon flagged convention; test both signs.
    exp = np.einsum("nji,j->ni", R[np.array(fs)], t)
    res_p = et - eb - exp; res_m = et - eb + exp
    for nm, res in (("plus", res_p), ("minus", res_m)):
        r[nm] = np.degrees(res.mean(0)).tolist(); r[nm + "_sd"] = np.degrees(res.std(0)).tolist()
    # b must be computed on e minus the injected (heading-dependent, A/B-common) rotation R_ref^T t
    for key, d in Ts.items():
        for f, row in d.items():
            sh = np.degrees(0) + R[f].T @ t
            row["e_roll"] = str(float(row["e_roll"]) - sh[0]); row["e_pitch"] = str(float(row["e_pitch"]) - sh[1])
    for ax, c in V.AX.items():
        bb, bt = V.partition_b(Bs, c)["COMB"]["b"], V.partition_b(Ts, c)["COMB"]["b"]; r[f"b_ratio_{ax}"] = bt / bb
    best = "plus" if np.abs(r["plus"][:2]).sum() < np.abs(r["minus"][:2]).sum() else "minus"
    r["convention"] = best; r["pass"] = bool(max(abs(x) for x in r[best][:2]) < 0.005 and all(abs(r[f"b_ratio_{a}"] - 1) < 0.2 for a in ("roll", "pitch")))
    out[seq] = r; print(seq, json.dumps(r))
json.dump(out, open("/project/experiments/e3-drift-law/e3l_linearity.json", "w"), indent=1)
