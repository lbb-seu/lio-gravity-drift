"""E3-C (locked): covariance collapse. sigma_g(k)=sqrt(mean P_post[21:23]); NEES_gb = angle(g_b_est, g_b_true)^2 / (P_g + P_rot_tilt)
g_b_est = R_imu^T g^M (post state), g_b_true = X R_lvl^T e_z (leveled GT, hand-eye X). Slopes on k in [100, 2000] via log-binned medians.
Also 4-DoF Z RMSE from eval.json. Usage: e3_nees_g.py <seq> <run_dir> [<run_dir> ...]"""
import sys, json, pathlib, numpy as np
sys.path.insert(0, "/project/scripts/analysis"); sys.path.insert(0, "/project/scripts/odyssey")
import e3_predict as E
from eval_odyssey import load_gt_leveled, associate, quat_xyzw_to_R
def slope(k, y):
    m = (k >= 100) & (k <= 2000) & np.isfinite(y) & (y > 0); k, y = k[m], y[m]
    edges = np.unique(np.logspace(2, np.log10(min(2000, k.max())), 15).astype(int)); xs, ys = [], []
    for lo, hi in zip(edges[:-1], edges[1:]):
        s = (k >= lo) & (k < hi)
        if s.sum() >= 3: xs.append(np.log(np.median(k[s]))); ys.append(np.log(np.median(y[s])))
    return float(np.polyfit(xs, ys, 1)[0]) if len(xs) >= 3 else None
seq = sys.argv[1]; sd = pathlib.Path("/mnt/sata/datasets/odyssey") / seq
gt_t, p_gt, R_gt, p_lvl, R_lvl, R_level, g_w = load_gt_leveled(sd); out = {}
for rd in sys.argv[2:]:
    rd = pathlib.Path(rd); st = E.load_states(rd); ie, ig = associate(st[:, 1], gt_t, 0.05); st, ig = st[ie], ig
    R_e = quat_xyzw_to_R(st[:, 38:42]); X = E.hand_eye(R_e, R_lvl[ig]); g = st[:, 51:54]
    gb = np.einsum("nji,nj->ni", R_e, -g / np.linalg.norm(g, axis=1, keepdims=True))      # body 'up' from filter
    gt_up = np.einsum("ij,nkj,k->ni", X, R_lvl[ig], np.array([0, 0, 1.0]))               # IMU frame true up
    ang = np.arccos(np.clip(np.sum(gb * gt_up, 1), -1, 1))
    Pg = st[:, 84 + 21:84 + 23].mean(1); Pr = st[:, 87:89].mean(1); k = np.arange(len(st)) + 1
    nees = ang ** 2 / (Pg + Pr); sg = np.sqrt(Pg)
    ev = json.load(open(rd / "eval.json")) if (rd / "eval.json").exists() else {}
    r = dict(sigma_g_slope=slope(k, sg), nees_slope=slope(k, nees), nees_median=float(np.median(nees[k >= 100])),
             sigma_g_end_deg=float(np.degrees(sg[-1])), ang_end_deg=float(np.degrees(ang[-1])),
             z4_rmse=ev.get("yaw4dof_z_rmse_m"), tilt_drift_end=ev.get("tilt_drift_end_deg"))
    out[str(rd)] = r; print(rd, json.dumps(r))
json.dump(out, open(f"/project/experiments/e3-drift-law/e3c_{seq}.json", "w"), indent=1)
