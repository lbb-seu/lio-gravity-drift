"""Post-hoc (E1-v2): source of the W-independent ~2.2 Hz open-loop component. Author: Claude.
Identity: g_raw_mid = f_b_mid - a_dyn  =>  meas error (g_raw - g*u_true) = -(a_dyn - a_true), a_true = f_b - g*u_true.
Compare a_true from IMU (f_b - g u_true) with a_true from GT positions (R^T d2p/dt2), and with VAG's a_dyn."""
import argparse, sys, json, pathlib, numpy as np
sys.path.insert(0, "/project/scripts/analysis"); import roll_mode_check as R
sys.path.insert(0, "/project/scripts/odyssey"); from eval_odyssey import load_gt_cal

def welch(x, n=256, fs=10.0):
    h = n // 2; w = np.hanning(n); s = [x[i:i+n] - x[i:i+n].mean() for i in range(0, len(x) - n + 1, h)]
    return np.fft.rfftfreq(n, 1 / fs), np.mean([np.abs(np.fft.rfft(q * w))**2 for q in s], 0)
def cpsd(x, y, n=256, fs=10.0):
    h = n // 2; w = np.hanning(n); X = []; Y = []
    for i in range(0, len(x) - n + 1, h):
        X.append(np.fft.rfft((x[i:i+n] - x[i:i+n].mean()) * w)); Y.append(np.fft.rfft((y[i:i+n] - y[i:i+n].mean()) * w))
    X = np.array(X); Y = np.array(Y); Sxy = np.mean(X.conj() * Y, 0)
    return np.abs(Sxy)**2 / (np.mean(np.abs(X)**2, 0) * np.mean(np.abs(Y)**2, 0))
B = (1.95, 2.35)
def prom(f, P):
    m = (f >= B[0]) & (f <= B[1]); s = ((f >= B[0]-.5) & (f <= B[0]-.2)) | ((f >= B[1]+.2) & (f <= B[1]+.5))
    return float(P[m].max() / np.median(P[s])), float(f[m][np.argmax(P[m])])
def bandmean(f, P): m = (f >= B[0]) & (f <= B[1]); return float(P[m].mean())

def main():
    ap = argparse.ArgumentParser(description="Post-hoc (E1-v2): source of ~2.2 Hz open-loop component.")
    ap.add_argument("--gt-cal", choices=["none", "odyssey"], default="odyssey")
    ap.add_argument("--out", type=pathlib.Path, default=pathlib.Path("/project/experiments/e1-v2/src22_numbers.json"))
    args = ap.parse_args()
    OUT = {}
    for seq, runs in (("Beltway1", ["O_W5_a", "O_W7", "O_W9", "W5_reg"]), ("ParkingGarage1", ["PG_O_W5", "PG_O_W9"])):
        dR_cal, _ = load_gt_cal(args.gt_cal, seq=seq)
        sd = pathlib.Path("/mnt/sata/datasets/odyssey") / seq
        ref = R.load_imu_txt(sd / "refsys/imu.txt"); gt = R.load_gt_leveled(sd, ref)
        a_w = np.gradient(np.gradient(gt["p_lvl"], gt["ts"], axis=0), gt["ts"], axis=0)
        for run in runs:
            rd = pathlib.Path("/project/outputs/e1-v2") / run
            d = np.genfromtxt(rd / "vag_diag.csv", delimiter=",", skip_header=1); d = d[np.isfinite(d).all(1)]
            st = np.genfromtxt(rd / "states.csv", delimiter=",", invalid_raise=False); st = st[np.isfinite(st[:, 109])]
            ok = d[:, 1] > 0; t = d[:, 0]; gm = d[:, 15:18]; ad = d[:, 9:12]; g = 9.81
            fb = gm + ad   # f_b_mid - b_auto (b_auto slow)
            # find the scan lag of the 'mid' sample by best match of g_meas tilt to GT tilt
            best = None
            for lag in range(0, 7):
                tq = np.r_[np.full(lag, t[0]), t[:len(t) - lag]]
                _, Rq = R.interp_gt_poses(gt, tq)
                Rq_L = Rq @ dR_cal.T if dR_cal is not None else Rq
                u = Rq_L[:, 2, :]
                c = np.corrcoef(gm[ok, 1] / np.linalg.norm(gm[ok], axis=1), u[ok, 1])[0, 1]
                if best is None or c > best[0]: best = (c, lag, tq, Rq_L)
            _, lag, tq, Rq_L = best; u = Rq_L[:, 2, :]
            aw = np.stack([np.interp(tq, gt["ts"], a_w[:, j]) for j in range(3)], 1)
            a_gt = np.einsum("nji,nj->ni", Rq_L, aw)            # GT body accel (from GT positions)
            a_imu = fb - g * u                                  # 'true' accel implied by IMU + GT attitude
            m = ok.copy(); m[:30] = False; m &= np.r_[np.abs(np.diff(t)) < 0.2, True]
            res = {"mid_lag_scans": lag}
            for ax, j in (("roll(y)", 1), ("pitch(x)", 0)):
                sig = {"a_imu": a_imu[m, j], "a_gt_pos": a_gt[m, j], "a_dyn_vag": ad[m, j], "meas_err": (ad - a_imu)[m, j]}
                row = {}
                for k, x in sig.items():
                    f, P = welch(x); pr, pk = prom(f, P); row[k] = dict(prom=round(pr, 2), pk=round(pk, 2), band_psd=bandmean(f, P))
                f, _ = welch(a_imu[m, j]); bm = (f >= B[0]) & (f <= B[1])
                row["coh_aimu_agt"] = round(float(cpsd(a_imu[m, j], a_gt[m, j])[bm].mean()), 2)
                row["coh_aimu_adyn"] = round(float(cpsd(a_imu[m, j], ad[m, j])[bm].mean()), 2)
                # coherence of measurement error with the attitude update drot (same rows; states aligned by t_end)
                ix = np.searchsorted(st[:, 1], t[m]); ix = np.clip(ix, 0, len(st) - 1)
                dr = st[ix, 107 + (0 if j == 1 else 1)]
                row["coh_err_drot"] = round(float(cpsd((ad - a_imu)[m, j], dr)[bm].mean()), 2)
                row["gain_adyn_over_aimu"] = round(float(np.sqrt(row["a_dyn_vag"]["band_psd"] / row["a_imu"]["band_psd"])), 3)
                res[ax] = row
            OUT[f"{seq}/{run}"] = res
            print(seq, run, "lag", lag)
            for ax in ("roll(y)", "pitch(x)"):
                r = res[ax]; print(f"  {ax}: prom/pk a_imu {r['a_imu']['prom']}/{r['a_imu']['pk']} a_gt {r['a_gt_pos']['prom']}/{r['a_gt_pos']['pk']} meas_err {r['meas_err']['prom']}/{r['meas_err']['pk']} | coh imu~gt {r['coh_aimu_agt']} imu~adyn {r['coh_aimu_adyn']} err~drot {r['coh_err_drot']} | |a_dyn|/|a_imu| {r['gain_adyn_over_aimu']}")
    args.out.parent.mkdir(parents=True, exist_ok=True)
    json.dump(OUT, open(args.out, "w"), indent=1)

if __name__ == "__main__":
    main()
