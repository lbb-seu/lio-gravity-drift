#!/usr/bin/env python3
"""HT2 burst details (exact PSD peaks, 100m RPE in bursts) + Beltway1 VS-4 V7 consistency check."""
import json
import os
import pathlib
import sys

os.environ.setdefault("OMP_NUM_THREADS", "4")
import numpy as np

REPO = pathlib.Path("/project")
sys.path.insert(0, str(REPO / "scripts/odyssey"))
sys.path.insert(0, str(REPO / "scripts/step1"))
sys.path.insert(0, str(REPO / "scripts/vsm"))

import eval_odyssey as eo
import official_metrics_ref as omr
import eval_matched_kernel as emk

GT_FALLBACK_DIR = pathlib.Path("/workspace/work/paper-odyssey/gt_reconstructed")


def H_mat(R, p):
    M = np.eye(4)
    M[:3, :3] = R
    M[:3, 3] = p
    return M


def check_ht2_burst_details():
    seq_dir = pathlib.Path("/mnt/sata/datasets/odyssey/HighwayTunnel2")
    ht2_cal = json.loads((REPO / "outputs/final/ht2_eval_cal.json").read_text())
    dR_cal = np.array(ht2_cal["dR_cal"], dtype=np.float64)
    gt_t, p_gt, R_gt, p_lvl, R_lvl, _, _ = eo.load_gt_leveled(seq_dir, gt_fallback_dir=GT_FALLBACK_DIR)

    # 100m RPE by time window (burst vs non-burst) for C0 vs VAG_final (3 reps)
    lt = np.loadtxt(seq_dir / "metadata/lidar_timestamps.txt", dtype=np.int64) * 1e-9
    gf = seq_dir / "refsys/lidar_poses_ref.txt"
    if not gf.exists():
        gf = GT_FALLBACK_DIR / "HighwayTunnel2_lidar_poses_ref.txt"
    P_ref = np.loadtxt(gf).reshape(-1, 3, 4)
    n_ref = min(len(lt), len(P_ref))
    lt, P_ref = lt[:n_ref], P_ref[:n_ref]

    print("=== HT2 100m RPE: BURST WINDOWS (510-540s, 720-840s) vs NON-BURST ===")
    for cfg in ["C0", "VAG_final"]:
        rpe_all, rpe_b1, rpe_b2, rpe_non = [], [], [], []
        for rep in [1, 2, 3]:
            tum = np.loadtxt(REPO / f"outputs/final/HT2/{cfg}/rep{rep}/trajectory.tum")
            idx = np.clip(np.searchsorted(lt, tum[:, 0]), 1, n_ref - 1)
            idx = np.where(np.abs(lt[idx - 1] - tum[:, 0]) < np.abs(lt[idx] - tum[:, 0]), idx - 1, idx)
            ok = np.abs(lt[idx] - tum[:, 0]) < 0.02
            T_o, idx_o = tum[ok], idx[ok]
            E = np.array([H_mat(omr.q2R(t[4:8]) @ dR_cal, t[1:4]) for t in T_o])
            G = np.array([H_mat(P_ref[i, :, :3], P_ref[i, :, 3]) for i in idx_o])
            E = np.linalg.inv(E[0]) @ E
            G = np.linalg.inv(G[0]) @ G
            t_o = lt[idx_o] - lt[0]
            d = omr.dist(G)
            i = 0
            e_all, e_b1, e_b2, e_non = [], [], [], []
            while True:
                j = int(np.searchsorted(d, d[i] + 100.0))
                if j >= len(d):
                    break
                dE = np.linalg.inv(E[i]) @ E[j]
                dG = np.linalg.inv(G[i]) @ G[j]
                err = float(np.linalg.norm((np.linalg.inv(dG) @ dE)[:3, 3]))
                tm = 0.5 * (t_o[i] + t_o[j])
                e_all.append(err)
                if 510.0 <= tm <= 540.0:
                    e_b1.append(err)
                elif 720.0 <= tm <= 840.0:
                    e_b2.append(err)
                else:
                    e_non.append(err)
                i = j
            rpe_all.append(np.sqrt(np.mean(np.square(e_all))))
            rpe_b1.append(np.sqrt(np.mean(np.square(e_b1))))
            rpe_b2.append(np.sqrt(np.mean(np.square(e_b2))))
            rpe_non.append(np.sqrt(np.mean(np.square(e_non))))
        print(
            f"  {cfg:9s}: overall={np.mean(rpe_all):.4f} m | non-burst={np.mean(rpe_non):.4f} m | "
            f"burst1(510-540s)={np.mean(rpe_b1):.4f} m | burst2(720-840s)={np.mean(rpe_b2):.4f} m"
        )

    # Check fine-grained frequency peak of drot_roll in burst 1 and burst 2
    st = emk.load_states_clean(REPO / "outputs/final/HT2/VAG_final/rep1/states.csv")
    t_st = st[:, 1] - gt_t[0]
    fs = 1.0 / float(np.median(np.diff(st[:, 1])))
    dr = np.degrees(st[:, 107])
    dp = np.degrees(st[:, 108])
    print("\n=== HT2 VAG_final rep1 ROLL PSD PEAK BY SUB-WINDOW (0.5-4.0 Hz) ===")
    for name, t0, t1 in [("Burst1", 510, 540), ("Burst2a", 720, 750), ("Burst2b", 750, 780),
                         ("Burst2c", 780, 810), ("Burst2d", 810, 840), ("NonBurst", 180, 480)]:
        m = (t_st >= t0) & (t_st < t1)
        f, P = emk.welch_psd_onesided(dr[m], nperseg=128, fs=fs)
        tot = f > 0.05
        b_10_15 = (f >= 1.0) & (f < 1.5)
        b_15_30 = (f >= 1.5) & (f <= 3.0)
        b_20_25 = (f >= 2.0) & (f <= 2.5)
        pk_f = float(f[tot][np.argmax(P[tot])])
        print(
            f"  {name:8s} ({t0:3d}-{t1:3d}s): pk={pk_f:.2f}Hz | "
            f"[1.0-1.5)={100*P[b_10_15].sum()/P[tot].sum():4.1f}% | "
            f"[1.5-3.0]={100*P[b_15_30].sum()/P[tot].sum():4.1f}% | "
            f"[2.0-2.5]={100*P[b_20_25].sum()/P[tot].sum():4.1f}% | tot_P={P[tot].sum():.5f}"
        )


def check_beltway1_vs4():
    seq_dir = pathlib.Path("/mnt/sata/datasets/odyssey/Beltway1")
    dR_cal, _ = eo.load_gt_cal("odyssey", seq="Beltway1")
    gt_data = eo.load_gt_leveled(seq_dir, gt_fallback_dir=GT_FALLBACK_DIR)
    gt_t, p_gt, R_gt, p_lvl, R_lvl, _, _ = gt_data
    ti, gyr, acc = emk.load_m300_imu(seq_dir / "m300/imu.txt")

    print("\n=== BELTWAY1 VS-4 CONSISTENCY CHECK (C0 vs V7, 3 reps) ===")
    for cfg in ["C0", "V7"]:
        metrics = []
        for rep in [1, 2, 3]:
            rd = REPO / f"outputs/vs4/{cfg}/rep{rep}"
            st = emk.load_states_clean(rd / "states.csv")
            rec = emk.reconstruct_scan_records(st, ti, gyr, acc)
            t_st = rec["t_end"] - gt_t[0]
            fs = 1.0 / float(np.median(np.diff(rec["t_end"])))
            u_true, v_gt_b, v_gt_clean, has_vel_gt, in_gt, speed_gt, _ = emk.interp_gt_at_scans(
                rec["t_end"], gt_t, p_lvl, R_lvl, dR_cal
            )
            _, g_mat_post, _, valid_post = emk.compute_observations(
                rec["t_end"], rec["f_b"], rec["w_b"], rec["dR_gyro"], rec["v_b"], rec["has_vel"], W=7
            )
            _, g_mat_gt, _, valid_gt = emk.compute_observations(
                rec["t_end"], rec["f_b"], rec["w_b"], rec["dR_gyro"], v_gt_clean, has_vel_gt, W=7
            )
            m_both = valid_post & valid_gt & in_gt
            mov = speed_gt >= 0.5
            m_psd = m_both & mov

            dr_p, dp_p, th_p = emk.horizontal_dir_error_deg(g_mat_post, u_true, m_psd)
            dr_g, dp_g, th_g = emk.horizontal_dir_error_deg(g_mat_gt, u_true, m_psd)

            def wb(x):
                f, P = emk.welch_psd_onesided(x, nperseg=256, fs=fs)
                tot, band = f > 0.05, (f >= 1.5) & (f <= 3.0)
                return float(100.0 * P[band].sum() / P[tot].sum()), float(P[band].sum()), float(f[tot][np.argmax(P[tot])])

            drot_r = np.degrees(st[:, 107])
            drot_p = np.degrees(st[:, 108])
            drot_norm = np.degrees(np.linalg.norm(st[:, 107:110], axis=1))
            v_diff = np.linalg.norm(rec["v_b"] - v_gt_clean, axis=1)

            # Max 30s window roll 1.5-3Hz share & power
            max_w_pct, max_w_pow, max_w_t0 = 0.0, 0.0, 0
            for t0 in range(0, int(t_st[-1]) - 30, 30):
                mw = (t_st >= t0) & (t_st < t0 + 30)
                if mw.sum() >= 200:
                    fw, Pw = emk.welch_psd_onesided(drot_r[mw], nperseg=128, fs=fs)
                    tot, band = fw > 0.05, (fw >= 1.5) & (fw <= 3.0)
                    pct_w = float(100.0 * Pw[band].sum() / Pw[tot].sum())
                    pow_w = float(Pw[band].sum())
                    if pow_w > max_w_pow:
                        max_w_pow = pow_w
                        max_w_pct = pct_w
                        max_w_t0 = t0

            ev = json.loads((rd / "eval.json").read_text())
            off = json.loads((rd / "official_metrics.json").read_text())
            metrics.append({
                "xy": ev["yaw4dof_xy_rmse_m"], "rpe": off["rpe_100m_m"],
                "tilt_max": ev["tilt_drift_max_deg"], "tilt_rms": ev["tilt_drift_rms_deg"],
                "drot_r": wb(drot_r[mov]), "drot_p": wb(drot_p[mov]),
                "gerr_p_r": wb(dr_p), "gerr_p_p": wb(dp_p),
                "gerr_g_r": wb(dr_g), "gerr_g_p": wb(dp_g),
                "gerr_p_med": float(np.median(th_p)), "gerr_p_p95": float(np.percentile(th_p, 95)),
                "gerr_g_med": float(np.median(th_g)), "gerr_g_p95": float(np.percentile(th_g, 95)),
                "v_diff_mean": float(np.nanmean(v_diff[m_psd])), "v_diff_p95": float(np.nanpercentile(v_diff[m_psd], 95)),
                "feats_med": float(np.median(st[mov, 7])),
                "max_w_pct": max_w_pct, "max_w_pow": max_w_pow, "max_w_t0": max_w_t0,
            })

        print(f"--- Beltway1 {cfg} (3-rep mean) ---")
        print(f"  XY={np.mean([m['xy'] for m in metrics]):.4f} m | RPE={np.mean([m['rpe'] for m in metrics]):.4f} m | "
              f"tilt_max={np.max([m['tilt_max'] for m in metrics]):.3f} deg | tilt_rms={np.mean([m['tilt_rms'] for m in metrics]):.3f} deg")
        for k in ["drot_r", "drot_p", "gerr_p_r", "gerr_p_p", "gerr_g_r", "gerr_g_p"]:
            pct = np.mean([m[k][0] for m in metrics])
            bp = np.mean([m[k][1] for m in metrics])
            pk = np.mean([m[k][2] for m in metrics])
            print(f"  {k:10s}: 1.5-3Hz={pct:5.2f}% | band_P={bp:.5f} | pk={pk:.2f}Hz")
        print(f"  gErr_post med/p95={np.mean([m['gerr_p_med'] for m in metrics]):.2f}/{np.mean([m['gerr_p_p95'] for m in metrics]):.2f} deg | "
              f"gErr_gt med/p95={np.mean([m['gerr_g_med'] for m in metrics]):.2f}/{np.mean([m['gerr_g_p95'] for m in metrics]):.2f} deg")
        print(f"  v_diff mean/p95={np.mean([m['v_diff_mean'] for m in metrics]):.3f}/{np.mean([m['v_diff_p95'] for m in metrics]):.3f} m/s | "
              f"feats_med={np.mean([m['feats_med'] for m in metrics]):.0f}")
        print(f"  worst 30s roll window: t={metrics[0]['max_w_t0']}-{metrics[0]['max_w_t0']+30}s, "
              f"roll%={np.mean([m['max_w_pct'] for m in metrics]):.1f}%, band_P={np.mean([m['max_w_pow'] for m in metrics]):.5f}")


if __name__ == "__main__":
    check_ht2_burst_details()
    check_beltway1_vs4()
