"""G1 refinement (POST-LOCK, disclosed): remove deterministic gyro-side signatures from r_tau before bounding:
earth rate w (world-constant, 3), residual body-constant rate c (bias/static-earth-rate mismatch, 3), R_lg misalignment d (3).
Model (end-frame, first order): r = R_E^T w T - R_E^T (sum_i R_i dt) c + (I - dR^T) d ; LS over all (k,tau). Caution: a GT error
with the same signature would be absorbed -> refined bound is not strictly conservative."""
import sys, json, csv, numpy as np
sys.path.insert(0, "/project/scripts/analysis"); import e2_verdict as V
out = {}
for s in ("Beltway1", "ParkingGarage1"):
    b = "/project/outputs/e2/%s/" % s
    Rg = np.loadtxt("/mnt/sata/datasets/odyssey/%s/refsys/lidar_poses_ref.txt" % s).reshape(-1, 3, 4)[:, :, :3]
    S = np.concatenate([np.zeros((1, 3, 3)), np.cumsum(Rg * 0.1, 0)])
    R = [r for r in csv.DictReader(open(b + "gt_slow_bound_h.csv")) if not int(r["crosses_jump"])]
    k = np.array([int(r["frame_idx"]) for r in R]); t = np.array([int(r["tau_frames"]) for r in R]); E = k + t
    y = np.array([[float(r["r_x"]), float(r["r_y"]), float(r["r_z"])] for r in R]); ok = np.all(np.isfinite(y), 1) & (E < len(Rg))
    k, t, E, y = k[ok], t[ok], E[ok], y[ok]
    RE = Rg[E]; Aw = np.transpose(RE, (0, 2, 1)) * (t * 0.1)[:, None, None]
    Ac = -np.einsum("nji,njk->nik", RE, S[E] - S[k]); dR = np.einsum("nji,njk->nik", Rg[k], RE); Ad = np.eye(3)[None] - np.transpose(dR, (0, 2, 1))
    A = np.concatenate([Aw, Ac, Ad], 2).reshape(-1, 9); Y = y.reshape(-1)
    th, *_ = np.linalg.lstsq(A, Y, rcond=None); res = (Y - A @ th).reshape(-1, 3)
    D = V.load(b + "M_GT_v4/registrations.csv", "real"); P = {kk: V.partition_b(D, c)["COMB"]["b"] for kk, c in V.AX.items()}
    o = dict(w_deg_h=(np.degrees(th[:3]) * 3600).tolist(), w_norm_deg_h=float(np.degrees(np.linalg.norm(th[:3])) * 3600),
             c_deg_h=(np.degrees(th[3:6]) * 3600).tolist(), d_deg=np.degrees(th[6:]).tolist(), var_r_refined={}, b_hat=P)
    for tau in sorted(set(t)):
        m = (t == tau) & (k >= 300 - tau); o["var_r_refined"][int(tau)] = res[m, :2].var(0).tolist()
    for i, ax in enumerate(("roll", "pitch")):
        vmax = max(v[i] for v in o["var_r_refined"].values()); o[ax] = dict(B_GT_refined=vmax, ratio=vmax / P[ax])
    out[s] = o
    print(f"{s}: fitted earth-rate |w| {o['w_norm_deg_h']:.1f} deg/h (true 15.04*), c {np.round(o['c_deg_h'],1)} deg/h, R_lg corr {np.round(o['d_deg'],3)} deg")
    for tau, v in o["var_r_refined"].items(): print("   tau %3d: refined sd %.4f / %.4f deg" % (tau, *np.degrees(np.sqrt(v))))
    for ax in ("roll", "pitch"): print("   %s: B_GT_refined/b_hat = %.2f" % (ax, o[ax]["ratio"]))
json.dump(out, open("/project/experiments/e2-common-mode/g1_refined.json", "w"), indent=1)
