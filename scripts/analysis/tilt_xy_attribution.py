"""Attribute horizontal error of a run: tilt excursions (>3 deg tilt_drift), yaw error, and the NoYaw counterfactual
(remove the yaw error from every displacement, re-integrate, 4-DoF align).
Usage: python3 tilt_xy_attribution.py [--gt-cal {none,odyssey}] <seq_dir> <run_dir> [<run_dir> ...]
"""
import argparse
import sys
import pathlib
import numpy as np

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1] / "odyssey"))
from eval_odyssey import load_gt_leveled, load_gt_cal, associate, quat_xyzw_to_R, align_yaw_xyz  # noqa: E402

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
parser.add_argument("run_dirs", nargs="+")
parser.add_argument("--gt-cal", choices=["none", "odyssey"], default=None)
args = parser.parse_args()

seq = args.seq_dir
gt_cal = _resolve_gt_cal(seq, args.gt_cal)
dR_cal, _ = load_gt_cal(gt_cal, seq=seq.name)

gt_t, p_gt, R_gt, p_lvl, R_lvl, R_level, g_w = load_gt_leveled(seq)
for rd in args.run_dirs:
    tum = np.loadtxt(pathlib.Path(rd) / "trajectory.tum")
    ie, ig = associate(tum[:, 0], gt_t, 0.06)
    pe, Re, pg, Rg = tum[ie, 1:4], quat_xyzw_to_R(tum[ie, 4:8]), p_lvl[ig], R_lvl[ig]
    if dR_cal is not None:
        Re = Re @ dR_cal
    t = gt_t[ig] - gt_t[ig][0]
    # tilt_drift: relative attitude change of estimate vs GT applied to the initial GT up vector
    up0 = Rg[0].T @ np.array([0, 0, 1.0])
    ue = np.einsum("nji,j->ni", np.einsum("ji,njk->nik", Re[0], Re), up0)
    ug = np.einsum("nji,j->ni", np.einsum("ji,njk->nik", Rg[0], Rg), up0)
    tilt = np.degrees(np.arccos(np.clip(np.sum(ue * ug, 1), -1, 1)))
    A, ta, _ = align_yaw_xyz(pe, pg)
    pe2, Re2 = (A @ pe.T).T + ta, np.einsum("ij,njk->nik", A, Re)
    yaw = lambda R: np.unwrap(np.arctan2(R[:, 1, 0], R[:, 0, 0]))  # noqa: E731
    dpsi = np.degrees(yaw(Re2) - yaw(Rg))
    dpsi -= dpsi[0]
    dP, a = np.diff(pe2, axis=0), -np.radians(dpsi[:-1])
    c, s = np.cos(a), np.sin(a)
    pn = np.vstack([pe2[0], pe2[0] + np.cumsum(np.c_[c * dP[:, 0] - s * dP[:, 1], s * dP[:, 0] + c * dP[:, 1], dP[:, 2]], 0)])
    B, tb, _ = align_yaw_xyz(pn, pg)
    pn = (B @ pn.T).T + tb
    xy = lambda P: np.sqrt(np.mean(np.sum((P - pg)[:, :2] ** 2, 1)))  # noqa: E731
    exc = tilt > 3.0
    edges = np.flatnonzero(np.diff(np.r_[0, exc.astype(int), 0]))
    segs = list(zip(edges[::2], edges[1::2]))
    print(f"{rd}: 4DoF XY {xy(pe2):.2f} | NoYaw XY {xy(pn):.2f} | yaw err rms {np.sqrt(np.mean(dpsi ** 2)):.2f} "
          f"end {dpsi[-1]:+.2f} deg | tilt_drift p50/p95/max {np.percentile(tilt, 50):.2f}/{np.percentile(tilt, 95):.2f}/"
          f"{tilt.max():.2f} | >3deg {exc.mean() * 100:.1f}% in {len(segs)} excursions")
    for s0, e0 in segs[:12]:
        print(f"   excursion t {t[s0]:7.1f}-{t[e0 - 1]:7.1f} s, max tilt {tilt[s0:e0].max():5.1f} deg")
