"""Does FAST-LIO2's online gravity (map frame) track the true map tilt? true up in map frame = R_est R_gt^T e_z."""
import sys, pathlib, numpy as np
sys.path.insert(0, "/project/scripts/odyssey")
from eval_odyssey import load_gt_leveled, associate, quat_xyzw_to_R
seq = pathlib.Path(sys.argv[1]); gt_t, p_gt, R_gt, p_lvl, R_lvl, R_level, g_w = load_gt_leveled(seq)
for rd in sys.argv[2:]:
    st = np.genfromtxt(rd + "/states.csv", delimiter=",", invalid_raise=False); st = st[np.isfinite(st[:, 109])]
    ie, ig = associate(st[:, 1], gt_t, 0.06); st = st[ie]
    Re = quat_xyzw_to_R(st[:, 38:42]); Rg = R_lvl[ig]
    up_true = np.einsum("nij,nkj,k->ni", Re, Rg, np.array([0, 0, 1.0]))
    g = -st[:, 51:54]; g /= np.linalg.norm(g, axis=1, keepdims=True)
    sg = np.degrees(np.sqrt(st[:, 105]))
    a = lambda u, v: np.degrees(np.arccos(np.clip(np.sum(u * v, 1), -1, 1)))
    e_online, e_fixed = a(g, up_true), a(np.repeat(g[:1], len(g), 0), up_true)
    t = st[:, 1] - st[0, 1]
    print(rd)
    for k in np.linspace(0, len(t) - 1, 8).astype(int):
        print(f"  t {t[k]:6.0f}s  map tilt (true up vs g0) {e_fixed[k]:.2f}  online-g err {e_online[k]:.2f}  sigma_g {sg[k]:.3f} deg")
