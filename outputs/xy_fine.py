"""1 s timeline of horizontal error, tilt error, GT motion and LiDAR feature count for two runs (base vs VAG).
Usage: python3 xy_fine.py <seq_dir> <base_run> <vag_run> <t_from> <t_to>"""
import sys, pathlib
import numpy as np
sys.path.insert(0, "/project/scripts/odyssey")
from eval_odyssey import load_gt_leveled, associate, quat_xyzw_to_R, umeyama_se3

seq = pathlib.Path(sys.argv[1]); t_from, t_to = float(sys.argv[4]), float(sys.argv[5])
gt_t, p_gt, R_gt, p_lvl, R_lvl, R_level, g_w = load_gt_leveled(seq)
T = gt_t - gt_t[0]
v = np.gradient(p_lvl, T, axis=0); a = np.gradient(v, T, axis=0)
spd = np.linalg.norm(v[:, :2], axis=1)
a_lon = np.sum(a[:, :2] * v[:, :2], 1) / np.maximum(spd, 0.5)
yaw = np.unwrap(np.arctan2(R_lvl[:, 1, 0], R_lvl[:, 0, 0])); yr = np.degrees(np.gradient(yaw, T))
gt_pitch = np.degrees(np.arcsin(np.clip(-R_lvl[:, 2, 0], -1, 1)))
res = {}
for name, rd in (("base", sys.argv[2]), ("vag", sys.argv[3])):
    rd = pathlib.Path(rd)
    tum = np.loadtxt(rd / "trajectory.tum")
    ie, ig = associate(tum[:, 0], gt_t, 0.06)
    pe, Re = tum[ie, 1:4], quat_xyzw_to_R(tum[ie, 4:8])
    m = T[ig] < 20
    Ra, ta = umeyama_se3(pe[m], p_lvl[ig][m])
    pe2 = (Ra @ pe.T).T + ta; Re2 = np.einsum("ij,njk->nik", Ra, Re)
    dz = np.einsum("nji,nj->ni", R_lvl[ig], Re2[:, :, 2])
    st = np.genfromtxt(rd / "states.csv", delimiter=",", invalid_raise=False)
    feats = np.interp(gt_t[ig], st[:, 1], st[:, 7])
    res[name] = dict(ig=ig, eh=np.linalg.norm((pe2 - p_lvl[ig])[:, :2], axis=1),
                     pe=np.degrees(np.arctan2(dz[:, 0], dz[:, 2])), re=np.degrees(np.arctan2(-dz[:, 1], dz[:, 2])), f=feats)
print("  t   spd  a_lon yawr gtPitch | base: eh  pitchE rollE feats | vag: eh  pitchE rollE feats")
for T0 in np.arange(t_from, t_to, 1.0):
    k = np.argmin(np.abs(T - T0))
    row = f"{T0:5.0f} {spd[k]:4.1f} {a_lon[k]:+5.2f} {yr[k]:+5.1f} {gt_pitch[k]:+5.2f} |"
    for n in ("base", "vag"):
        r = res[n]; j = np.argmin(np.abs(r["ig"] - k))
        row += f" {r['eh'][j]:6.2f} {r['pe'][j]:+5.2f} {r['re'][j]:+5.2f} {int(r['f'][j]):5d} |"
    print(row)
