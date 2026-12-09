"""Diagnose where/when horizontal error grows: along-/cross-track error, speed error, tilt error vs time.
Usage: python3 xy_timeline.py <seq_view_or_odyssey_dir> <run_dir>... (alignment: SE(3) on first 20 s)"""
import sys, pathlib
import numpy as np
sys.path.insert(0, "/project/scripts/odyssey")
from eval_odyssey import load_gt_leveled, associate, quat_xyzw_to_R, umeyama_se3

seq = pathlib.Path(sys.argv[1])
gt_t, p_gt, R_gt, p_lvl, R_lvl, R_level, g_w = load_gt_leveled(seq)
for rd in sys.argv[2:]:
    rd = pathlib.Path(rd)
    tum = np.loadtxt(rd / "trajectory.tum")
    ie, ig = associate(tum[:, 0], gt_t, 0.06)
    pe, Re = tum[ie, 1:4], quat_xyzw_to_R(tum[ie, 4:8])
    pg, Rg, t = p_lvl[ig], R_lvl[ig], gt_t[ig] - gt_t[ig][0]
    m = t < 20
    Ra, ta = umeyama_se3(pe[m], pg[m])
    pe2 = (Ra @ pe.T).T + ta
    Re2 = np.einsum("ij,njk->nik", Ra, Re)
    err = pe2 - pg
    # GT travel direction (horizontal) for along/cross decomposition
    v = np.gradient(pg, t, axis=0)
    hd = v[:, :2] / np.maximum(np.linalg.norm(v[:, :2], axis=1, keepdims=True), 1e-3)
    along = np.sum(err[:, :2] * hd, 1)
    cross = err[:, 0] * -hd[:, 1] + err[:, 1] * hd[:, 0]
    # speed error along track (est vs GT, 1 s central diff)
    ve = np.gradient(pe2, t, axis=0)
    sp_err = np.sum(ve[:, :2] * hd, 1) - np.linalg.norm(v[:, :2], axis=1)
    # tilt error: est body z-axis vs GT body z-axis in leveled world, split into pitch/roll in GT body frame
    dz = np.einsum("nji,nj->ni", Rg, Re2[:, :, 2])  # est body z expressed in GT body frame
    pitch_e = np.degrees(np.arctan2(dz[:, 0], dz[:, 2]))
    roll_e = np.degrees(np.arctan2(-dz[:, 1], dz[:, 2]))
    st = None
    if (rd / "states.csv").exists():
        st = np.genfromtxt(rd / "states.csv", delimiter=",", invalid_raise=False)
    print(f"== {rd.name}: XY rmse {np.sqrt(np.mean(err[:, 0]**2 + err[:, 1]**2)):.2f}  along rmse {np.sqrt(np.mean(along**2)):.2f}  cross rmse {np.sqrt(np.mean(cross**2)):.2f}  Z end {err[-1, 2]:+.2f}")
    print("   t[s]  dist[m] speed  along  cross   Zerr  spdErr pitchE rollE  feats")
    dist = np.r_[0, np.cumsum(np.linalg.norm(np.diff(pg, axis=0), axis=1))]
    for T0 in np.arange(0, t[-1], 15):
        k = np.where(t >= T0)[0][0]
        w = (t >= T0) & (t < T0 + 15)
        feats = ""
        if st is not None:
            j = np.argmin(np.abs(st[:, 1] - (gt_t[ig][k] + 0.1)))
            feats = f"{int(np.nanmedian(st[np.abs(st[:, 1] - gt_t[ig][k]) < 7.5, 7])):6d}" if np.any(np.abs(st[:, 1] - gt_t[ig][k]) < 7.5) else ""
        print(f"  {T0:5.0f} {dist[k]:7.0f} {np.linalg.norm(v[k, :2]):5.1f} {along[k]:+6.2f} {cross[k]:+6.2f} {err[k, 2]:+6.2f} {np.mean(sp_err[w]):+6.3f} {np.mean(pitch_e[w]):+6.2f} {np.mean(roll_e[w]):+6.2f} {feats}")
