"""G2 (v6, locked 21:30:10): FAST-LIO2 self-reported posterior tilt covariance vs actual tilt error (dev set, C0_base rep1-3).
Error: body-frame relative-to-start rotation error, IMU frame; HP = minus 20 s rolling median. NEES per axis = e^2/P_post."""
import sys, json, pathlib, numpy as np
sys.path.insert(0, "/project/scripts/odyssey")
from eval_odyssey import associate, quat_xyzw_to_R
def logR(R):
    c = np.clip((np.trace(R, axis1=1, axis2=2) - 1) / 2, -1, 1); th = np.arccos(c)
    v = np.stack([R[:, 2, 1] - R[:, 1, 2], R[:, 0, 2] - R[:, 2, 0], R[:, 1, 0] - R[:, 0, 1]], 1)
    s = np.where(th < 1e-9, 0.5, th / (2 * np.sin(np.maximum(th, 1e-12)))); return v * s[:, None]
def rollmed(x, w):
    h = w // 2; return np.array([np.median(x[max(0, i - h):i + h + 1]) for i in range(len(x))])
out = {}
for seq in ("Beltway1", "ParkingGarage1"):
    sd = pathlib.Path("/mnt/sata/datasets/odyssey") / seq
    if not sd.exists():
        sd = next(p for p in pathlib.Path("/project").glob(f"**/{seq}") if (p / "refsys/lidar_poses_ref.txt").exists())
    gt = np.loadtxt(sd / "refsys/lidar_poses_ref.txt").reshape(-1, 3, 4)[:, :, :3]
    gt_t = np.loadtxt(sd / "metadata/lidar_timestamps.txt", dtype=np.int64) * 1e-9
    for rep in (1, 2, 3):
        rd = pathlib.Path(f"/project/outputs/step1/C0_base/{seq}/rep{rep}")
        if not (rd / "states.csv").exists(): continue
        st = np.genfromtxt(rd / "states.csv", delimiter=",", invalid_raise=False); st = st[np.isfinite(st[:, 109])]
        ie, ig = associate(st[:, 1], gt_t, 0.05); st, Rg = st[ie], gt[ig]  # FAST-LIO state is at scan END
        R = quat_xyzw_to_R(st[:, 38:42])
        # hand-eye: X maps GT-lidar frame to IMU body; axes of 1 s increments: a_imu = X a_gt (Kabsch)
        j = np.arange(0, len(R) - 10, 2)
        aI = logR(np.einsum("nji,njk->nik", R[j], R[j + 10])); aG = logR(np.einsum("nji,njk->nik", Rg[j], Rg[j + 10]))
        m = np.linalg.norm(aG, axis=1) > np.radians(2)
        U, S_, Vt = np.linalg.svd(aI[m].T @ aG[m]); D = np.diag([1, 1, np.linalg.det(U @ Vt)]); X = U @ D @ Vt
        res_he = np.degrees(np.median(np.linalg.norm(aI[m] - aG[m] @ X.T, axis=1)))
        dG = np.einsum("ij,nkj->nik", X @ Rg[0].T, Rg)  # placeholder (overwritten below)
        dG = np.einsum("ij,njk,lk->nil", X, np.einsum("ji,njk->nik", Rg[0], Rg), X)
        dE = np.einsum("ji,njk->nik", R[0], R)
        e = logR(np.einsum("nji,njk->nik", dG, dE))                 # IMU body frame, right error
        print(f"  [{seq} rep{rep}] hand-eye X rpy-ish diag {np.round(np.diag(X),3)} residual median {res_he:.3f} deg/1s, n={m.sum()}")
        P = st[:, 87:90]; t = st[:, 0] - st[0, 0]
        keep = t > 30                                                # skip init transient
        res = {}
        for ax, k in (("roll", 0), ("pitch", 1)):
            hp = e[:, k] - rollmed(e[:, k], 200)
            nr, nh = e[keep, k] ** 2 / P[keep, k], hp[keep] ** 2 / P[keep, k]
            res[ax] = dict(nees_raw_med=float(np.median(nr)), nees_hp_med=float(np.median(nh)),
                           nees_hp_mean=float(np.mean(nh)), sigma_P_deg_med=float(np.degrees(np.sqrt(np.median(P[keep, k])))),
                           rms_err_raw_deg=float(np.degrees(np.sqrt(np.mean(e[keep, k] ** 2)))),
                           rms_err_hp_deg=float(np.degrees(np.sqrt(np.mean(hp[keep] ** 2)))))
        out[f"{seq}/rep{rep}"] = res
        for ax in ("roll", "pitch"):
            r = res[ax]
            print(f"{seq:15s} rep{rep} {ax:5s} sigma_P {r['sigma_P_deg_med']:.4f}deg | rms err raw {r['rms_err_raw_deg']:.3f} hp {r['rms_err_hp_deg']:.4f}deg"
                  f" | NEES med raw {r['nees_raw_med']:.3g} hp {r['nees_hp_med']:.3g} (hp mean {r['nees_hp_mean']:.3g})")
json.dump(out, open("/project/experiments/e2-common-mode/g2_nees.json", "w"), indent=1)
