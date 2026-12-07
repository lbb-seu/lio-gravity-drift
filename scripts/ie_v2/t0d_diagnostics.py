#!/usr/bin/env python3
"""IE-v2 T0d root-cause diagnostics (non-verdict): isolates yaw-to-tilt K_L[0:2,2] leverage vs cold-start convergence slowdown."""
import json
import math
import os
import pathlib
import sys
import numpy as np

os.environ["OMP_NUM_THREADS"] = "8"
sys.path.insert(0, "/project/scripts/ie_v2")
from t0d_narrow_replay import (
    load_sequence_bundle, evaluate_run, exp_so3, log_so3, hat, R_theta, matched_kernel_weights,
    DPH, RAD2DEG, DEG2RAD, G_MAG, GYR_COV, B_GYR_COV_XY, B_GYR_COV_Z, B_ACC_COV, Q_THETA_RAD2_M,
    SIGMA_VSM_RAD, SIGMA_GZ, W_GRAV, OMEGA_E_VERT, SIGMA_W_E, REAL_IE3S_PG1_RPE_T5, REAL_IE3S_BW1_RPE
)

OUT_JSON = pathlib.Path("/project/outputs/ie_v2/t0d/t0d_results.json")


def run_n2_variant(b, zero_bgz=False, sigma_lidar_deg=0.015):
    d_diag = b["d_diag"]; R_M_seq = b["R_M_seq"]; t_M_seq = b["t_M_seq"]; chunks = b["chunks"]
    dim = 13; n = len(d_diag["t_end"])
    v_norm_arr = np.linalg.norm(np.column_stack([d_diag["v_x"], d_diag["v_y"], d_diag["v_z"]]), axis=1)
    ds_arr = d_diag["ds"]
    s_lidar2 = (sigma_lidar_deg * DEG2RAD) ** 2; R_lidar = s_lidar2 * np.eye(3)
    R0 = R_M_seq[0].copy(); R_W = R0.copy()
    bg = np.zeros(3); ba = np.zeros(3); theta = np.zeros(2); w_E = np.zeros(2)
    P = np.zeros((dim, dim))
    s_c, s_rot, s_bg, s_ba = 3.0 * DEG2RAD, 0.1 * DEG2RAD, 300.0 / DPH, 0.51 * 9.81e-3
    P[0:3, 0:3] = R0.T @ np.diag([s_rot ** 2, s_rot ** 2, 1e-4]) @ R0
    P[3:6, 3:6] = (s_bg ** 2) * np.eye(3); P[6:9, 6:9] = (s_ba ** 2) * np.eye(3); P[9:11, 9:11] = 1e-10 * np.eye(2)
    B = np.zeros((dim, 2)); B[0:3, :] = R0.T[:, :2]; B[9:11, :] = np.eye(2)
    P += (s_c ** 2) * (B @ B.T)
    P[11:13, 11:13] = (SIGMA_W_E ** 2) * np.eye(2)
    Pi = np.eye(dim); Pi[3, 3] = 0.0; Pi[4, 4] = 0.0; Pi[11, 11] = 0.0; Pi[12, 12] = 0.0
    if zero_bgz:
        Pi[5, 5] = 0.0
    buf = []; last_t_end = -1.0; has_last_imu = False
    last_imu_t = -1.0; last_imu_acc = np.zeros(3); last_imu_gyr = np.zeros(3)
    RW_h = np.zeros((n, 3, 3)); th_h = np.zeros((n, 2)); bg_h = np.zeros((n, 3)); ba_h = np.zeros((n, 3))
    wE_h = np.zeros((n, 2)); sbg_h = np.zeros((n, 3)); swE_h = np.zeros((n, 2)); srot_h = np.zeros((n, 2))

    for k in range(n):
        t_beg, t_end, ts, gyrs, accs = chunks[k]
        dt = (t_end - last_t_end) if (last_t_end > 0 and t_end > last_t_end) else max(0.01, t_end - t_beg)
        t_start = last_t_end if (last_t_end > 0 and t_end > last_t_end) else t_beg
        t_mid = 0.5 * (t_start + t_end)
        w_E_W = np.array([w_E[0], w_E[1], OMEGA_E_VERT])
        R_W_start = R_W.copy()
        if k > 0 and len(ts) > 0:
            R_cur = R_W.copy(); F_rr = np.eye(3); F_rbg = np.zeros((3, 3)); F_rwE = np.zeros((3, 2))
            def prop_sub(wm, dti):
                nonlocal R_cur, F_rr, F_rbg, F_rwE
                wn = wm - bg; we = wn - R_cur.T @ w_E_W
                dRe = exp_so3(we * dti); dRn = exp_so3(wn * dti)
                F_rr = dRn.T @ F_rr; F_rbg = dRn.T @ F_rbg - np.eye(3) * dti; F_rwE = dRn.T @ F_rwE - R_cur.T[:, :2] * dti
                R_cur = R_cur @ dRe
            if has_last_imu and last_imu_t < ts[0] and (ts[0] - last_imu_t) < 0.05:
                dt0 = ts[0] - max(last_imu_t, t_start)
                if dt0 > 0:
                    prop_sub(0.5 * (last_imu_gyr + gyrs[0]), dt0)
            for j in range(len(ts) - 1):
                dti = ts[j + 1] - ts[j]
                if 0 < dti < 0.05:
                    prop_sub(0.5 * (gyrs[j] + gyrs[j + 1]), dti)
            if t_end > ts[-1]:
                prop_sub(gyrs[-1], t_end - ts[-1])
            R_W = R_cur
            F = np.eye(dim); F[0:3, 0:3] = F_rr; F[0:3, 3:6] = F_rbg; F[0:3, 11:13] = F_rwE
            Q = np.zeros((dim, dim))
            Q[0:3, 0:3] = (GYR_COV * dt) * np.eye(3)
            Q[3:6, 3:6] = np.diag([B_GYR_COV_XY, B_GYR_COV_XY, B_GYR_COV_Z]) * dt
            Q[6:9, 6:9] = (B_ACC_COV * dt) * np.eye(3)
            if v_norm_arr[k] >= 0.05:
                Q[9:11, 9:11] = (Q_THETA_RAD2_M * ds_arr[k]) * np.eye(2)
            P = 0.5 * (F @ P @ F.T + Q + (F @ P @ F.T + Q).T)

        f_int = np.zeros(3); dt_int = 0.0; dR_head = np.eye(3); dR_tail = np.eye(3); Rs = R_W_start.copy()
        def integrate_trap(ta, fa, war, tb, fb, wbr):
            nonlocal f_int, dt_int, dR_head, dR_tail, Rs
            if tb <= ta:
                return
            s0, s1 = max(ta, t_start), min(tb, t_end)
            if s1 <= s0 or (s1 - s0) > 0.05:
                return
            inv = 1.0 / (tb - ta); u0, u1 = (s0 - ta) * inv, (s1 - ta) * inv
            f0, f1 = fa + u0 * (fb - fa), fa + u1 * (fb - fa)
            wEb = Rs.T @ w_E_W
            w0 = war + u0 * (wbr - war) - bg - wEb; w1 = war + u1 * (wbr - war) - bg - wEb
            ds = s1 - s0; f_int += 0.5 * (f0 + f1) * ds; dt_int += ds
            if s1 <= t_mid:
                dRs = exp_so3(0.5 * (w0 + w1) * ds); dR_head = dR_head @ dRs
            elif s0 >= t_mid:
                dRs = exp_so3(0.5 * (w0 + w1) * ds); dR_tail = dR_tail @ dRs
            else:
                wm = w0 + ((t_mid - s0) / ds) * (w1 - w0)
                dh = exp_so3(0.5 * (w0 + wm) * (t_mid - s0)); dt_ = exp_so3(0.5 * (wm + w1) * (s1 - t_mid))
                dR_head = dR_head @ dh; dR_tail = dR_tail @ dt_; dRs = dh @ dt_
            Rs = Rs @ dRs
        if len(ts) > 0:
            if has_last_imu and last_imu_t < ts[0] and (ts[0] - last_imu_t) < 0.05:
                integrate_trap(last_imu_t, last_imu_acc, last_imu_gyr, ts[0], accs[0], gyrs[0])
            elif t_start < ts[0]:
                integrate_trap(t_start, accs[0], gyrs[0], ts[0], accs[0], gyrs[0])
            for j in range(len(ts) - 1):
                if 0 < ts[j + 1] - ts[j] < 0.05:
                    integrate_trap(ts[j], accs[j], gyrs[j], ts[j + 1], accs[j + 1], gyrs[j + 1])
            if t_end > ts[-1]:
                integrate_trap(ts[-1], accs[-1], gyrs[-1], t_end, accs[-1], gyrs[-1])
            f_b = f_int / dt_int if dt_int > 1e-6 else np.mean(accs, axis=0)
            dR = dR_head @ dR_tail
            has_last_imu = True; last_imu_t = ts[-1]; last_imu_acc = accs[-1].copy(); last_imu_gyr = gyrs[-1].copy()
        else:
            f_b = np.array([0.0, 0.0, G_MAG]); dR = dR_head = dR_tail = np.eye(3)

        pending = {
            "t_end": t_end, "t_mid": t_mid, "f_b": f_b, "dR_gyro": dR,
            "dR_head_half": dR_head, "dR_tail_half": dR_tail,
            "R_map_body": R_M_seq[k], "t_M": t_M_seq[k], "v_b": np.zeros(3), "has_vel": False,
        }
        z_k = None; H_ba_k = np.eye(3); gate = 0.0
        N_buf = len(buf)
        if N_buf >= W_GRAV and all(buf[i]["has_vel"] for i in range(N_buf - W_GRAV, N_buf)):
            wb = N_buf - W_GRAV; mid = N_buf - (W_GRAV + 1) // 2; half = W_GRAV // 2
            t_win = np.array([buf[wb + j]["t_mid"] for j in range(W_GRAV)])
            w_k = matched_kernel_weights(t_win)
            dR_mid = [np.eye(3) for _ in range(W_GRAV)]
            Rr = np.eye(3)
            for st in range(1, half + 1):
                kk = half + st; Rr = Rr @ (buf[wb + kk - 1]["dR_tail_half"] @ buf[wb + kk]["dR_head_half"]); dR_mid[kk] = Rr.copy()
            Rr = np.eye(3)
            for st in range(1, half + 1):
                kk = half - st; Rr = (buf[wb + kk]["dR_tail_half"] @ buf[wb + kk + 1]["dR_head_half"]) @ Rr; dR_mid[kk] = Rr.T.copy()
            tau = t_win - np.mean(t_win); denom = float(np.dot(tau, tau))
            vim = np.array([dR_mid[j] @ buf[wb + j]["v_b"] for j in range(W_GRAV)])
            a_dyn = np.sum(tau[:, None] * (vim - np.mean(vim, axis=0)[None, :]), axis=0) / denom
            fm = sum(w_k[j] * (dR_mid[j] @ buf[wb + j]["f_b"]) for j in range(W_GRAV))
            Hba = sum(w_k[j] * dR_mid[j] for j in range(W_GRAV))
            gr = fm - a_dyn
            dRf = buf[mid]["dR_tail_half"].copy()
            for i in range(mid + 1, N_buf):
                dRf = dRf @ buf[i]["dR_gyro"]
            dRf = dRf @ pending["dR_gyro"]
            z_k = dRf.T @ gr; H_ba_k = dRf.T @ Hba
            gn = float(np.linalg.norm(gr)); gate = math.exp(-0.5 * (abs(gn - G_MAG) / 0.6) ** 2)

        if k > 0:
            R_M_pred = R_theta(theta).T @ R_W
            r_M = log_so3(R_M_pred.T @ R_M_seq[k])
            H_M = np.zeros((3, dim)); H_M[:, 0:3] = np.eye(3); H_M[:, 9:11] = -R_W.T[:, :2]
            K_L = P @ H_M.T @ np.linalg.inv(H_M @ P @ H_M.T + R_lidar)
            Kt = Pi @ K_L; dxL = Kt @ r_M
            R_W = R_W @ exp_so3(dxL[0:3]); bg += dxL[3:6]; ba += dxL[6:9]; theta += dxL[9:11]; w_E += dxL[11:13]
            IKH = np.eye(dim) - Kt @ H_M
            P = 0.5 * (IKH @ P @ IKH.T + Kt @ R_lidar @ Kt.T + (IKH @ P @ IKH.T + Kt @ R_lidar @ Kt.T).T)
            if gate > 1e-4 and z_k is not None:
                g_b = R_W.T @ np.array([0.0, 0.0, G_MAG])
                r_g = z_k - (g_b + H_ba_k @ ba)
                H_g = np.zeros((3, dim)); H_g[:, 0:3] = hat(g_b); H_g[:, 6:9] = H_ba_k
                r_xy = (G_MAG ** 2 * SIGMA_VSM_RAD ** 2 * W_GRAV) / gate; r_z = (SIGMA_GZ ** 2) / gate
                R_g = np.diag([r_xy, r_xy, r_z])
                Kg = P @ H_g.T @ np.linalg.inv(H_g @ P @ H_g.T + R_g)
                dxg = Kg @ r_g
                R_W = R_W @ exp_so3(dxg[0:3]); bg += dxg[3:6]; ba += dxg[6:9]; theta += dxg[9:11]; w_E += dxg[11:13]
                IKH = np.eye(dim) - Kg @ H_g
                P = 0.5 * (IKH @ P @ IKH.T + Kg @ R_g @ Kg.T + (IKH @ P @ IKH.T + Kg @ R_g @ Kg.T).T)

        if len(buf) > 0:
            dt_v = t_end - buf[-1]["t_end"]
            if 1e-3 < dt_v < 1.0:
                Rp = buf[-1]["R_map_body"]; Rm = Rp @ exp_so3(0.5 * log_so3(Rp.T @ R_M_seq[k]))
                pending["v_b"] = Rm.T @ ((t_M_seq[k] - buf[-1]["t_M"]) / dt_v); pending["has_vel"] = True
        buf.append(pending)
        if len(buf) > W_GRAV + 4:
            buf.pop(0)
        last_t_end = t_end
        RW_h[k] = R_W; th_h[k] = theta; bg_h[k] = bg; ba_h[k] = ba; wE_h[k] = w_E
        sbg_h[k] = np.sqrt(np.maximum(0.0, np.diag(P[3:6, 3:6])))
        swE_h[k] = np.sqrt(np.maximum(0.0, np.diag(P[11:13, 11:13])))
        srot_h[k] = np.sqrt(np.maximum(0.0, np.diag(P[0:2, 0:2])))
    return {"R_W": RW_h, "theta": th_h, "bg": bg_h, "ba": ba_h, "w_E": wE_h, "sbg": sbg_h, "swE": swE_h, "srot": srot_h, "invariants": {}}


def run_2d_toy():
    def R2(psi):
        c, s = math.cos(psi), math.sin(psi)
        return np.array([[c, -s], [s, c]])
    dt = 0.1
    bg_true = np.array([60.0, 215.0]) / DPH
    R_L = (0.015 * DEG2RAD) ** 2 * np.eye(2)
    R_g = (0.3182 * DEG2RAD) ** 2 * 7 * np.eye(2)
    Q_gyr = 1.9039e-9 * dt * np.eye(2)
    Q_bg = 1.4e-12 * dt * np.eye(2)
    Q_th = 0.0025 * (DEG2RAD ** 2) * 0.4 * np.eye(2)
    out = {}
    for mode in ["PURE_GRAV", "NARROW_SCHMIDT", "FULL_EKF"]:
        x = np.zeros(6); P = np.zeros((6, 6))
        P[0:2, 0:2] = (0.1 * DEG2RAD) ** 2 * np.eye(2)
        P[2:4, 2:4] = (300.0 / DPH) ** 2 * np.eye(2)
        P[4:6, 4:6] = 1e-10 * np.eye(2)
        B = np.vstack([np.eye(2), np.zeros((2, 2)), np.eye(2)])
        P += (3.0 * DEG2RAD) ** 2 * (B @ B.T)
        Pi = np.diag([1., 1., 0., 0., 1., 1.]) if mode == "NARROW_SCHMIDT" else np.eye(6)
        psi = 0.0; max_err = 0.0; err10 = 0.0
        for k in range(1, 501):
            t = k * dt
            dpsi = (20.0 * DEG2RAD * dt) if t >= 7.0 else 0.0
            psi += dpsi; dR = R2(dpsi)
            x[0:2] = dR.T @ x[0:2] + (bg_true - x[2:4]) * dt
            F = np.eye(6); F[0:2, 0:2] = dR.T; F[0:2, 2:4] = -np.eye(2) * dt
            Q = np.zeros((6, 6)); Q[0:2, 0:2] = Q_gyr; Q[2:4, 2:4] = Q_bg; Q[4:6, 4:6] = Q_th
            P = F @ P @ F.T + Q
            if mode != "PURE_GRAV":
                H_L = np.zeros((2, 6)); H_L[:, 0:2] = np.eye(2); H_L[:, 4:6] = -R2(psi).T
                r_L = -(H_L @ x); Kt = Pi @ (P @ H_L.T @ np.linalg.inv(H_L @ P @ H_L.T + R_L))
                x = x + Kt @ r_L; IKH = np.eye(6) - Kt @ H_L; P = IKH @ P @ IKH.T + Kt @ R_L @ Kt.T
            if t >= 1.0:
                H_g = np.zeros((2, 6)); H_g[:, 0:2] = np.eye(2)
                r_g = -(H_g @ x); Kg = P @ H_g.T @ np.linalg.inv(H_g @ P @ H_g.T + R_g)
                x = x + Kg @ r_g; IKH = np.eye(6) - Kg @ H_g; P = IKH @ P @ IKH.T + Kg @ R_g @ Kg.T
            err = float(np.linalg.norm(x[2:4] * DPH - bg_true * DPH))
            if t >= 7.0 and err > max_err:
                max_err = err
            if k == 100:
                err10 = err
        out[mode] = {"bg_err_t7_max_dph": round(max_err, 2), "bg_err_t10_dph": round(err10, 2)}
    return out


def main():
    res = json.loads(OUT_JSON.read_text())
    b_pg = load_sequence_bundle("ParkingGarage1", src_tag="IE2")
    b_bw = load_sequence_bundle("Beltway1", src_tag="IE2")
    pg_cal = res["baseline_checks"]["pg1_cal_ratio"]
    bw_cal = res["baseline_checks"]["bw1_cal_ratio"]

    diag = {"toy_2d_noiseless_spiral": run_2d_toy()}
    for lbl, b, t_cut, cal_r, zbgz, sig in [
        ("PG1_N2_zero_bgz", b_pg, 5.0, pg_cal, True, 0.015),
        ("PG1_N2_pure_grav", b_pg, 5.0, pg_cal, False, 100.0),
        ("BW1_N2_zero_bgz", b_bw, 0.0, bw_cal, True, 0.015),
    ]:
        ro = run_n2_variant(b, zero_bgz=zbgz, sigma_lidar_deg=sig)
        ev = evaluate_run(b["seq"], "N2", ro, b["d_diag"], b["R_M_seq"], b["t_M_seq"], b["gt"], b["rlg"], b["R_rlg_exact"], b["w_E_gtW"], b["b_sens_true_dph"], t_cut_s=t_cut)
        w90 = min(ev["wE_timeline"], key=lambda x: abs(x["t_s"] - 90.0))
        w130 = min(ev["wE_timeline"], key=lambda x: abs(x["t_s"] - 130.0))
        w180 = min(ev["wE_timeline"], key=lambda x: abs(x["t_s"] - 180.0))
        diag[lbl] = {
            "rpe_100m_m": ev["rpe_100m_m"],
            "cal_rpe_100m_m": round(ev["rpe_100m_m"] * cal_r, 4),
            "z_rmse_m": ev["z_rmse_m"],
            "tilt_p90_rlg_deg": ev["tilt_rlg_exact_mov_p90_deg"],
            "seg2_bend_z_m": ev["seg_details"][2]["bend_z_m"] if len(ev["seg_details"]) > 2 else None,
            "bg_err_eff_t7": ev["bg_err_eff_t7"],
            "wE_t90": w90,
            "wE_t130": w130,
            "wE_t180": w180,
        }
    res["diagnostics"] = diag
    OUT_JSON.write_text(json.dumps(res, indent=2, ensure_ascii=False) + "\n")
    print(json.dumps(diag, indent=2, ensure_ascii=False))


if __name__ == "__main__":
    main()
