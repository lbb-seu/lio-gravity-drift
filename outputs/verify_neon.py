"""Verify key Neon claims: (1) 2 Hz peak in per-scan rotation update (covariance_delta) vs lambda;
(2) yaw error contribution to XY (NoYaw counterfactual: replace est yaw by GT yaw, keep tilt+translation increments).
Usage: python3 verify_neon.py spec <run_dir>...   |  python3 verify_neon.py yaw <seq_dir> <run_dir>..."""
import sys, pathlib
import numpy as np
sys.path.insert(0, "/project/scripts/odyssey")
from eval_odyssey import load_gt_leveled, associate, quat_xyzw_to_R, align_yaw_xyz

def load(rd):
    st = np.genfromtxt(pathlib.Path(rd) / "states.csv", delimiter=",", invalid_raise=False)
    return st[np.isfinite(st[:, 109])]

if sys.argv[1] == "spec":
    for rd in sys.argv[2:]:
        st = load(rd); d = np.degrees(np.linalg.norm(st[:, 107:110], axis=1))
        dt = np.median(np.diff(st[:, 1])); x = d - d.mean()
        F = np.abs(np.fft.rfft(x * np.hanning(len(x)))) ** 2; f = np.fft.rfftfreq(len(x), dt)
        band = (f >= 1.5) & (f <= 3.0); tot = f > 0.05
        pk = f[tot][np.argmax(F[tot])]
        dp = np.linalg.norm(st[:, 35:38] - st[:, 9:12], axis=1)
        print(f"{rd}: mean|drot| {d.mean():.4f} deg  max {d.max():.3f}  band1.5-3Hz {F[band].sum()/F[tot].sum()*100:.1f}%  peak {pk:.2f} Hz  mean|dp_upd| {dp.mean():.4f} m  eff {st[:,7].mean():.0f}")
else:
    seq = pathlib.Path(sys.argv[2])
    gt_t, p_gt, R_gt, p_lvl, R_lvl, R_level, g_w = load_gt_leveled(seq)
    for rd in sys.argv[3:]:
        tum = np.loadtxt(pathlib.Path(rd) / "trajectory.tum")
        ie, ig = associate(tum[:, 0], gt_t, 0.06)
        pe, Re, pg, Rg = tum[ie, 1:4], quat_xyzw_to_R(tum[ie, 4:8]), p_lvl[ig], R_lvl[ig]
        Ra, ta, _ = align_yaw_xyz(pe, pg); pe2 = (Ra @ pe.T).T + ta; Re2 = np.einsum("ij,njk->nik", Ra, Re)
        yaw = lambda R: np.unwrap(np.arctan2(R[:, 1, 0], R[:, 0, 0]))
        dpsi = np.degrees(yaw(Re2) - yaw(Rg)); dpsi -= dpsi[0]
        # NoYaw: rotate each est displacement by -dpsi (heading correction about world z), re-integrate
        dP = np.diff(pe2, axis=0); a = -np.radians(dpsi[:-1])
        c, s = np.cos(a), np.sin(a)
        dPn = np.c_[c * dP[:, 0] - s * dP[:, 1], s * dP[:, 0] + c * dP[:, 1], dP[:, 2]]
        pn = np.vstack([pe2[0], pe2[0] + np.cumsum(dPn, 0)])
        Rb, tb, _ = align_yaw_xyz(pn, pg); pn = (Rb @ pn.T).T + tb
        xy = lambda P: np.sqrt(np.mean(np.sum((P - pg)[:, :2] ** 2, 1)))
        print(f"{rd}: 4DoF XY {xy(pe2):.2f}  NoYaw XY {xy(pn):.2f}  yaw_err rms {np.sqrt(np.mean(dpsi**2)):.2f} end {dpsi[-1]:+.2f} deg")
