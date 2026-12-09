"""Offline replay of VAG's gravity measurement (vag_gravity_anchor.hpp prepareScanFromSamples, vel_comp, no auto-bias)
from a run's posterior states, vs the same computation with GT velocity, vs the true gravity direction.
Usage: python3 gmeas_replay.py <view_dir> <run_dir> <t_from> <t_to>"""
import sys, pathlib
import numpy as np
sys.path.insert(0, "/project/scripts/odyssey")
from eval_odyssey import load_gt_leveled, quat_xyzw_to_R

V, rd = pathlib.Path(sys.argv[1]), pathlib.Path(sys.argv[2]); t_from, t_to = float(sys.argv[3]), float(sys.argv[4])
gt_t, p_gt, R_gt, p_lvl, R_lvl, R_level, g_w = load_gt_leveled(V)
st = np.genfromtxt(rd / "states.csv", delimiter=",", invalid_raise=False)
st = st[np.isfinite(st[:, 60])]
te = st[:, 1]; pos = st[:, 35:38]; Rp = quat_xyzw_to_R(st[:, 38:42]); feats = st[:, 7]
rows = [l.split() for l in open(V / "m300/imu.txt")]
ti = np.array([int(r[0]) for r in rows]) * 1e-9
imu = np.array([[float(r[c]) for c in (8, 9, 10, 14, 15, 16)] for r in rows])
tb = st[:, 0]
# GT at scan end (interp position, nearest rotation) in the leveled frame; up in body = R^T e_z
def gt_at(t):
    j = np.clip(np.searchsorted(gt_t, t), 1, len(gt_t) - 1)
    u = (t - gt_t[j - 1]) / (gt_t[j] - gt_t[j - 1])
    return (1 - u) * p_lvl[j - 1] + u * p_lvl[j], R_lvl[j if u > 0.5 else j - 1]
G = [gt_at(t) for t in te]
pg = np.array([g[0] for g in G]); Rg = np.array([g[1] for g in G])
f_b, w_b = [], []
for a, b in zip(tb, te):
    m = (ti >= a) & (ti <= b)
    f_b.append(imu[m, 3:6].mean(0)); w_b.append(imu[m, :3].mean(0))
f_b, w_b = np.array(f_b), np.array(w_b)
def vb(P, R):
    v = np.zeros_like(P)
    v[1:] = np.einsum("nji,nj->ni", R[1:], np.diff(P, axis=0) / np.diff(te)[:, None])
    return v
v_post, v_gt = vb(pos, Rp), vb(pg, Rg)
def gdir(v):
    out = np.full((len(te), 3), np.nan)
    for N in range(6, len(te)):
        idx = np.arange(N - 5, N); mid = N - 3
        tt = te[idx] - te[idx].mean(); vm = v[idx].mean(0)
        dv = (tt[:, None] * (v[idx] - vm)).sum(0) / (tt ** 2).sum()
        g = f_b[mid] - (dv + np.cross(w_b[mid], vm))
        out[mid] = g / np.linalg.norm(g)
    return out
up_true = np.einsum("nji,j->ni", Rg, np.array([0, 0, 1.0]))
up_est = np.einsum("nji,j->ni", Rp, Rp[0] @ up_true[0])  # estimate's own up (its world frame tied to first-scan GT tilt)
def ang(a, b): return np.degrees(np.arccos(np.clip(np.sum(a * b, 1), -1, 1)))
g_post, g_gtv = gdir(v_post), gdir(v_gt)
e_post, e_gtv, e_state = ang(g_post, up_true), ang(g_gtv, up_true), ang(up_est, up_true)
spd_err = np.linalg.norm(v_post, axis=1) - np.linalg.norm(v_gt, axis=1)
T = te - gt_t[0]
print(f"{rd.name}: median angle err of g_meas  posterior-vel {np.nanmedian(e_post):.2f}  GT-vel {np.nanmedian(e_gtv):.2f} deg;  p95 {np.nanpercentile(e_post,95):.2f} / {np.nanpercentile(e_gtv,95):.2f}")
print("   t   feats  |v_post|-|v_gt|  gmeasErr(post-vel)  gmeasErr(GT-vel)  stateTiltErr")
for T0 in np.arange(t_from, t_to, 1.0):
    w = (T >= T0) & (T < T0 + 1)
    if w.any():
        print(f" {T0:5.0f} {int(np.median(feats[w])):6d}   {np.nanmean(spd_err[w]):+7.3f}        {np.nanmean(e_post[w]):6.2f}             {np.nanmean(e_gtv[w]):6.2f}          {np.nanmean(e_state[w]):6.2f}")
