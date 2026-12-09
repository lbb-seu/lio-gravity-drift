"""Offline test: re-level a FAST-LIO2 trajectory increment-by-increment with its own online gravity estimate (map tilt),
instead of the initial gravity only. Usage: python3 relevel.py <seq_dir> <run_dir>..."""
import sys, pathlib, numpy as np
sys.path.insert(0, "/project/scripts/odyssey")
from eval_odyssey import load_gt_leveled, associate, quat_xyzw_to_R, align_yaw_xyz, align_vec_to_z
seq = pathlib.Path(sys.argv[1]); gt_t, p_gt, R_gt, p_lvl, R_lvl, R_level, g_w = load_gt_leveled(seq)
for rd in sys.argv[2:]:
    st = np.genfromtxt(rd + "/states.csv", delimiter=",", invalid_raise=False); st = st[np.isfinite(st[:, 109])]
    te = st[:, 1]; p = st[:, 35:38]; R = quat_xyzw_to_R(st[:, 38:42]); g = st[:, 51:54]
    ie, ig = associate(te, gt_t, 0.06); te, p, R, g = te[ie], p[ie], R[ie], g[ie]
    pg, Rg = p_lvl[ig], R_lvl[ig]
    Lk = np.array([align_vec_to_z(-gk if gk[2] < 0 else gk) for gk in g])     # per-scan leveling rotation
    L0 = Lk[0]
    def evalz(P, RR, tag):
        A, t, _ = align_yaw_xyz(P, pg); P2 = (A @ P.T).T + t; R2 = np.einsum("ij,njk->nik", A, RR)
        ez = P2[:, 2] - pg[:, 2]; exy = np.linalg.norm((P2 - pg)[:, :2], axis=1)
        up_e = R2[:, 2, :]; up_g = Rg[:, 2, :]          # world z expressed in body
        tilt = np.degrees(np.arccos(np.clip(np.sum(up_e * up_g, 1), -1, 1)))
        print(f"  {tag:22s} 4DoF Z rmse {np.sqrt(np.mean(ez**2)):6.2f} end {ez[-1]:+7.2f} | XY rmse {np.sqrt(np.mean(exy**2)):6.2f} | tilt rms {np.sqrt(np.mean(tilt**2)):.2f} end {tilt[-1]:.2f}")
    print(rd)
    evalz((L0 @ p.T).T, np.einsum("ij,njk->nik", L0, R), "fixed g0 (current)")
    dp = np.diff(p, axis=0); dP = np.einsum("nij,nj->ni", Lk[1:], dp)
    evalz(np.vstack([L0 @ p[0], L0 @ p[0] + np.cumsum(dP, 0)]), np.einsum("nij,njk->nik", Lk, R), "online g, incremental")
