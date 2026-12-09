"""Does FAST-LIO2's online gravity state (map frame, S2) track the true map tilt, and what would re-leveling the
output with it give? (diagnosis only; re-leveling the output is NOT the proposed method, see docs/design/map-gauge-drift.md)

True up in map frame: R_est * R_gt^T * e_z. Prints map tilt vs initial g, online-g error and its claimed sigma,
then 4-DoF Z / XY / tilt with fixed initial g vs per-scan incremental leveling by the online g.
Usage: python3 map_gravity_tracking.py <seq_dir> <run_dir> [<run_dir> ...]
"""
import sys
import pathlib
import numpy as np

sys.path.insert(0, str(pathlib.Path("/project/scripts/odyssey")))
from eval_odyssey import load_gt_leveled, associate, quat_xyzw_to_R, align_yaw_xyz, align_vec_to_z  # noqa: E402

seq = pathlib.Path(sys.argv[1])
gt_t, p_gt, R_gt, p_lvl, R_lvl, R_level, g_w = load_gt_leveled(seq)
ez = np.array([0, 0, 1.0])
for rd in sys.argv[2:]:
    st = np.genfromtxt(rd + "/states.csv", delimiter=",", invalid_raise=False)
    st = st[np.isfinite(st[:, 109])]
    ie, ig = associate(st[:, 1], gt_t, 0.06)
    st = st[ie]
    _DR_CAL = np.array([
    [0.999949778437848, -0.008477440277261, -0.005345428743046],
    [0.008466900377659,  0.999962172413206, -0.001991316313476],
    [0.005362107803497,  0.001945957093817,  0.999983730393096],
], dtype=np.float64)
    p, R, g = st[:, 35:38], np.einsum("nij,jk->nik", quat_xyzw_to_R(st[:, 38:42]), _DR_CAL), st[:, 51:54]
    pg, Rg = p_lvl[ig], R_lvl[ig]
    up_true = np.einsum("nij,nkj,k->ni", R, Rg, ez)
    up_g = -g / np.linalg.norm(g, axis=1, keepdims=True)
    ang = lambda u, v: np.degrees(np.arccos(np.clip(np.sum(u * v, 1), -1, 1)))  # noqa: E731
    e_online, e_fixed = ang(up_g, up_true), ang(np.repeat(up_g[:1], len(up_g), 0), up_true)
    sg = np.degrees(np.sqrt(st[:, 84 + 21]))
    t = st[:, 1] - st[0, 1]
    print(rd)
    for k in np.linspace(0, len(t) - 1, 8).astype(int):
        print(f"  t {t[k]:6.0f}s  map tilt {e_fixed[k]:.2f}  online-g err {e_online[k]:.2f}  sigma_g {sg[k]:.3f} deg"
              f"  NEES {(np.radians(e_online[k]) / np.radians(sg[k])) ** 2:9.1f}")
    Lk = np.array([align_vec_to_z(-gk if gk[2] < 0 else gk) for gk in g])

    def report(P, RR, tag):
        A, ta, _ = align_yaw_xyz(P, pg)
        P2, R2 = (A @ P.T).T + ta, np.einsum("ij,njk->nik", A, RR)
        ez_ = P2[:, 2] - pg[:, 2]
        exy = np.linalg.norm((P2 - pg)[:, :2], axis=1)
        tilt = np.degrees(np.arccos(np.clip(np.sum(R2[:, 2, :] * Rg[:, 2, :], 1), -1, 1)))
        print(f"  {tag:24s} 4DoF Z rmse {np.sqrt(np.mean(ez_ ** 2)):6.2f} end {ez_[-1]:+7.2f} | XY rmse "
              f"{np.sqrt(np.mean(exy ** 2)):6.2f} | tilt rms {np.sqrt(np.mean(tilt ** 2)):.2f} end {tilt[-1]:.2f}")

    report((Lk[0] @ p.T).T, np.einsum("ij,njk->nik", Lk[0], R), "fixed initial g")
    dP = np.einsum("nij,nj->ni", Lk[1:], np.diff(p, axis=0))
    report(np.vstack([Lk[0] @ p[0], Lk[0] @ p[0] + np.cumsum(dP, 0)]), np.einsum("nij,njk->nik", Lk, R),
           "online g, incremental")
