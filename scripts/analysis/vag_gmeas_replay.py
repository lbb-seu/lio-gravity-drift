"""Offline replay of VAG's per-scan gravity measurement (vag_gravity_anchor.hpp, velocity compensation, 5-scan
centred slope) using (a) the run's own posterior poses and (b) ground-truth poses, compared with the true up vector.
Shows whether the measurement error leads the state tilt error (closed-loop endogeneity).
Usage: python3 vag_gmeas_replay.py [--gt-cal {none,odyssey}] <seq_dir> <run_dir> <t_from> <t_to>   (t relative to first GT stamp, 1 s rows)
"""
import argparse
import sys
import pathlib
import numpy as np

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1] / "odyssey"))
from eval_odyssey import load_gt_leveled, load_gt_cal, quat_xyzw_to_R  # noqa: E402

ODYSSEY_SEQS = {
    "beltway1", "parkinggarage1", "countryroad1", "forestroad1",
    "highway1", "highwaytunnel2", "innercity1", "suburb1",
}


def _is_odyssey(seq_dir: pathlib.Path) -> bool:
    low = f"{seq_dir} {seq_dir.resolve()}".lower()
    if "boreas" in low:
        return False
    return ("odyssey" in low) or (seq_dir / "ouster").is_dir() or (seq_dir.name.lower() in ODYSSEY_SEQS)


def _resolve_gt_cal(seq_dir: pathlib.Path, gt_cal) -> str:
    is_ody = _is_odyssey(seq_dir)
    if gt_cal is None:
        return "odyssey" if is_ody else "none"
    if gt_cal == "odyssey" and not is_ody:
        raise SystemExit(f"Error: --gt-cal odyssey cannot be applied to non-Odyssey dataset: {seq_dir}")
    return gt_cal


parser = argparse.ArgumentParser()
parser.add_argument("seq_dir", type=pathlib.Path)
parser.add_argument("run_dir", type=pathlib.Path)
parser.add_argument("t_from", type=float)
parser.add_argument("t_to", type=float)
parser.add_argument("--gt-cal", choices=["none", "odyssey"], default=None)
args = parser.parse_args()

V, rd = args.seq_dir, args.run_dir
t_from, t_to = args.t_from, args.t_to
gt_cal = _resolve_gt_cal(V, args.gt_cal)
dR_cal, _ = load_gt_cal(gt_cal, seq=V.name)

gt_t, p_gt, R_gt, p_lvl, R_lvl, R_level, g_w = load_gt_leveled(V)
st = np.genfromtxt(rd / "states.csv", delimiter=",", invalid_raise=False)
st = st[np.isfinite(st[:, 60])]
tb, te = st[:, 0], st[:, 1]
pos, Rp, feats = st[:, 35:38], quat_xyzw_to_R(st[:, 38:42]), st[:, 7]
rows = [l.split() for l in open(V / "m300/imu.txt")]
ti = np.array([int(r[0]) for r in rows]) * 1e-9
imu = np.array([[float(r[c]) for c in (8, 9, 10, 14, 15, 16)] for r in rows])  # gyro xyz, acc xyz


def gt_at(t):
    j = np.clip(np.searchsorted(gt_t, t), 1, len(gt_t) - 1)
    u = (t - gt_t[j - 1]) / (gt_t[j] - gt_t[j - 1])
    return (1 - u) * p_lvl[j - 1] + u * p_lvl[j], R_lvl[j if u > 0.5 else j - 1]


G = [gt_at(t) for t in te]
pg, Rg = np.array([g[0] for g in G]), np.array([g[1] for g in G])
if dR_cal is not None:
    Rg = Rg @ dR_cal.T
f_b, w_b = [], []
for a, b in zip(tb, te):
    m = (ti >= a) & (ti <= b)
    f_b.append(imu[m, 3:6].mean(0))
    w_b.append(imu[m, :3].mean(0))
f_b, w_b = np.array(f_b), np.array(w_b)


def body_vel(P, R):
    v = np.zeros_like(P)
    v[1:] = np.einsum("nji,nj->ni", R[1:], np.diff(P, axis=0) / np.diff(te)[:, None])
    return v


def gdir(v):
    out = np.full((len(te), 3), np.nan)
    for N in range(6, len(te)):
        idx, mid = np.arange(N - 5, N), N - 3
        tt, vm = te[idx] - te[idx].mean(), v[idx].mean(0)
        dv = (tt[:, None] * (v[idx] - vm)).sum(0) / (tt ** 2).sum()
        g = f_b[mid] - (dv + np.cross(w_b[mid], vm))
        out[mid] = g / np.linalg.norm(g)
    return out


def ang(a, b):
    return np.degrees(np.arccos(np.clip(np.sum(a * b, 1), -1, 1)))


v_post, v_gt = body_vel(pos, Rp), body_vel(pg, Rg)
up_true = np.einsum("nji,j->ni", Rg, np.array([0, 0, 1.0]))
up_est = np.einsum("nji,j->ni", Rp, Rp[0] @ up_true[0])
e_post, e_gtv, e_state = ang(gdir(v_post), up_true), ang(gdir(v_gt), up_true), ang(up_est, up_true)
spd_err = np.linalg.norm(v_post, axis=1) - np.linalg.norm(v_gt, axis=1)
T = te - gt_t[0]
print(f"{rd}: g_meas angle error median posterior-vel {np.nanmedian(e_post):.2f} / GT-vel {np.nanmedian(e_gtv):.2f} deg; "
      f"p95 {np.nanpercentile(e_post, 95):.2f} / {np.nanpercentile(e_gtv, 95):.2f}")
print("   t  feats  |v_post|-|v_gt|  gErr(post-vel)  gErr(GT-vel)  stateTiltErr")
for T0 in np.arange(t_from, t_to, 1.0):
    w = (T >= T0) & (T < T0 + 1)
    if w.any():
        print(f" {T0:5.0f} {int(np.median(feats[w])):6d} {np.nanmean(spd_err[w]):+8.3f} {np.nanmean(e_post[w]):14.2f}"
              f" {np.nanmean(e_gtv[w]):13.2f} {np.nanmean(e_state[w]):13.2f}")
