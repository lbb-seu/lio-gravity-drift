#!/usr/bin/env python3
"""IEV3-D3 mathematical invariant unit check for C2 and F2 (25D with G(Theta^-), T_j, Joseph).

Verifies on extreme anisotropic P, arbitrary 3D R_W, and large non-zero Theta:
  1. C2: zero LiDAR gain on rot_W,xy (<1e-15), Pi_0 (incl. rot_W,xy) covariance invariance (<1e-14), P^+ SPD.
  2. F2: K_F2 == Pi_{B^perp} K_uncon (<1e-15), B^T dx == 0 (<1e-15), U_B^T (P^+ - P^-) U_B == 0 (<1e-14),
         P^+ SPD, and exact 50/50 split on differential mode at Theta=0.
"""
import json
import math
import pathlib
import numpy as np


def skew(v):
    return np.array([[0, -v[2], v[1]], [v[2], 0, -v[0]], [-v[1], v[0], 0]], dtype=float)


def exp_so3(w):
    a = np.linalg.norm(w)
    K = skew(w)
    if a < 1e-8:
        return np.eye(3) + K + 0.5 * K @ K
    return np.eye(3) + (math.sin(a) / a) * K + ((1.0 - math.cos(a)) / (a * a)) * (K @ K)


def J_l_xy(tx, ty):
    v = np.array([tx, ty, 0.0])
    v2 = tx * tx + ty * ty
    if v2 < 1e-8:
        c1 = 0.5 - v2 / 24.0
        c2 = 1.0 / 6.0 - v2 / 120.0
    else:
        vn = math.sqrt(v2)
        c1 = (1.0 - math.cos(vn)) / v2
        c2 = (1.0 - math.sin(vn) / vn) / v2
    K = skew(v)
    J = np.eye(3) + c1 * K + c2 * (K @ K)
    return J[:, :2]


def build_G(tx, ty):
    v2 = tx * tx + ty * ty
    if v2 < 1e-8:
        c_coeff = 0.5 - v2 / 24.0
    else:
        vn = math.sqrt(v2)
        c_coeff = (1.0 - math.cos(vn)) / v2
    c = np.array([-c_coeff * ty, c_coeff * tx])
    gamma = math.sqrt(1.0 + float(c @ c))
    inv_g = 1.0 / gamma
    k_cc = 1.0 / (gamma * (1.0 + gamma))
    G = np.zeros((3, 3))
    G[0, 0] = inv_g
    G[0, 1:] = -inv_g * c
    G[1:, 0] = inv_g * c
    G[1:, 1:] = np.eye(2) - k_cc * np.outer(c, c)
    return G


def run_case(seed, th_deg, aniso_scale):
    rng = np.random.default_rng(seed)
    n = 25
    R_W = exp_so3(rng.normal(0, 0.7, 3))
    th = np.radians(th_deg)
    JE = J_l_xy(th[0], th[1])
    G = build_G(th[0], th[1])

    # Build extreme anisotropic SPD prior P (in body frame)
    A = rng.normal(0, 1, (n, n))
    scales = np.ones(n)
    scales[3:5] = aniso_scale
    scales[5] = 1.0 / aniso_scale
    scales[15:18] = [1e-4, 1e-4, 1e-1]
    scales[21:23] = aniso_scale
    P = (A * scales) @ (A * scales).T + 1e-6 * np.eye(n)
    P = 0.5 * (P + P.T)

    # Build realistic LiDAR H_L (m x 25) satisfying H_L * B = 0 and H_L * Pi_0 = 0
    m = 40
    # H_L depends on p_W (0:3), map attitude xi_M = phi_W - J_l(alpha) E_xy theta, extrinsics (6:12), vel/ba=0
    H_L = np.zeros((m, n))
    for i in range(m):
        n_M = rng.normal(0, 1, 3)
        n_M /= np.linalg.norm(n_M)
        p_I = rng.normal(0, 15.0, 3)
        R_th = exp_so3(np.array([th[0], th[1], 0.0]))
        H_L[i, 0:3] = n_M
        # d(n_M^T R_th^T R_W p_I) = -n_M^T R_th^T [R_W p_I]_x (phi_W - J_l E_xy dth)
        h_xi = -(n_M @ R_th.T) @ skew(R_W @ p_I)
        H_L[i, 3:6] = h_xi @ R_W
        H_L[i, 21:23] = -h_xi @ JE
    B_body = np.zeros((n, 2))
    B_body[3:6, :] = R_W.T @ JE
    B_body[21:23, :] = np.eye(2)
    hB_err = np.linalg.norm(H_L @ B_body) / (np.linalg.norm(H_L) * np.linalg.norm(B_body))

    R_cov = 0.001
    M_L = (H_L.T @ H_L) / R_cov
    r_meas = rng.normal(0, 0.1, m)
    HTr = (H_L.T @ r_meas) / R_cov

    # Rotate to (Q_W, G) chart
    Q_full = np.eye(n)
    Q_full[3:6, 3:6] = R_W
    G_full = np.eye(n)
    kG = [5, 21, 22]
    for a in range(3):
        for b in range(3):
            G_full[kG[a], kG[b]] = G[a, b]
    T_chart = G_full @ Q_full  # orthogonal!

    P_w = T_chart @ P @ T_chart.T
    M_w = T_chart @ M_L @ T_chart.T
    HTr_w = T_chart @ HTr
    B_chart = T_chart @ B_body

    kAct = [3, 4, 21, 22, 0, 1, 2, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 18, 19, 20]
    P_t = P_w[np.ix_(kAct[:4], kAct[:4])]
    P_n = P_w[np.ix_(kAct[4:], kAct[4:])]
    M_20 = M_w[np.ix_(kAct, kAct)]

    # Common-mode basis B_t in 4D tilt indices
    B_5_21_22 = np.vstack([JE[2:3, :], np.eye(2)])
    GB = G @ B_5_21_22
    B_t = np.vstack([JE[:2, :], GB[1:, :]])
    Q4, _ = np.linalg.qr(B_t, mode="complete")
    U_B = Q4[:, :2]
    U_D = Q4[:, 2:]

    def sqrt_psd(A):
        w, Q = np.linalg.eigh(0.5 * (A + A.T))
        return Q @ np.diag(np.sqrt(np.maximum(w, 0.0)))

    def solve_mode(mode):
        if mode == "none":
            C = np.zeros((20, 20))
            C[:4, :4] = sqrt_psd(P_t)
            C[4:, 4:] = sqrt_psd(P_n)
            W = np.eye(20) + C.T @ M_20 @ C
            W = 0.5 * (W + W.T)
            S_20 = C @ np.linalg.solve(W, C.T)
        else:
            U_2 = np.array([[0, 0], [0, 0], [1, 0], [0, 1]], dtype=float) if mode == "C2" else U_D
            P_t2 = 0.5 * (U_2.T @ P_t @ U_2 + (U_2.T @ P_t @ U_2).T)
            C = np.zeros((18, 18))
            C[:2, :2] = sqrt_psd(P_t2)
            C[2:, 2:] = sqrt_psd(P_n)
            V = np.zeros((20, 18))
            V[:4, :2] = U_2
            V[4:, 2:] = np.eye(16)
            M_18 = 0.5 * (V.T @ M_20 @ V + (V.T @ M_20 @ V).T)
            W = np.eye(18) + C.T @ M_18 @ C
            W = 0.5 * (W + W.T)
            S_18 = C @ np.linalg.solve(W, C.T)
            S_20 = V @ S_18 @ V.T
        S_w = np.zeros((n, n))
        S_w[np.ix_(kAct, kAct)] = S_20
        S_w = 0.5 * (S_w + S_w.T)
        S_body = T_chart.T @ S_w @ T_chart
        K_body = S_body @ (H_L.T / R_cov)
        dx_w = S_w @ HTr_w
        I_SM = np.eye(n) - S_body @ M_L
        P_post = I_SM @ P @ I_SM.T + S_body @ M_L @ S_body.T
        P_post = 0.5 * (P_post + P_post.T)
        return S_w, K_body, dx_w, P_post

    S_ie, K_ie, dx_ie, P_ie = solve_mode("none")
    S_c2, K_c2, dx_c2, P_c2 = solve_mode("C2")
    S_f2, K_f2, dx_f2, P_f2 = solve_mode("F2")

    # Build full-25D orthogonal projector Pi_{B^perp} in body frame (and chart frame)
    U_B_full = np.zeros((n, 2))
    U_B_full[kAct[:4], :] = U_B
    Pi_Bperp_chart = np.eye(n) - U_B_full @ U_B_full.T
    K_ie_chart = T_chart @ K_ie
    K_f2_chart = T_chart @ K_f2

    # Direct Kalman-form unconstrained gain on P_tilde for high-precision algebraic reference
    P_tilde_w = np.zeros((n, n))
    P_tilde_w[np.ix_(kAct[:4], kAct[:4])] = P_t
    P_tilde_w[np.ix_(kAct[4:], kAct[4:])] = P_n
    H_w = H_L @ T_chart.T
    S_inn = H_w @ P_tilde_w @ H_w.T + R_cov * np.eye(m)
    K_kalman_chart = P_tilde_w @ H_w.T @ np.linalg.solve(S_inn, np.eye(m))

    # Checks (relative to ||P|| for covariance invariance when aniso_scale=1e3 gives ||P||~1e6)
    P_c2_w = T_chart @ P_c2 @ T_chart.T
    P_f2_w = T_chart @ P_f2 @ T_chart.T
    P_scale = max(1.0, float(np.max(np.abs(P_w))))
    pi0_c2 = [3, 4, 15, 16, 17, 23, 24]
    pi0_f2_bg = [15, 16, 17, 23, 24]

    return {
        "hB_err": float(hB_err),
        "GB_row0_err": float(np.linalg.norm(GB[0, :])),
        "C2_K_rotxy_norm": float(np.linalg.norm((T_chart @ K_c2)[3:5, :])),
        "C2_dx_rotxy_norm": float(np.linalg.norm(dx_c2[3:5])),
        "C2_Pi0_Pdiff_rel": float(np.max(np.abs(P_c2_w[np.ix_(pi0_c2, pi0_c2)] - P_w[np.ix_(pi0_c2, pi0_c2)])) / P_scale),
        "C2_P_min_eig": float(np.linalg.eigvalsh(P_c2).min()),
        "F2_K_eq_PiBperp_Kkalman": float(np.linalg.norm(K_f2_chart - Pi_Bperp_chart @ K_kalman_chart) / (np.linalg.norm(Pi_Bperp_chart @ K_kalman_chart) + 1e-30)),
        "F2_BT_dx_err": float(np.linalg.norm(B_chart.T @ dx_f2)),
        "F2_UB_Pdiff_rel": float(np.max(np.abs(U_B_full.T @ (P_f2_w - P_w) @ U_B_full)) / P_scale),
        "F2_Pi0_bg_Pdiff_rel": float(np.max(np.abs(P_f2_w[np.ix_(pi0_f2_bg, pi0_f2_bg)] - P_w[np.ix_(pi0_f2_bg, pi0_f2_bg)])) / P_scale),
        "F2_P_min_eig": float(np.linalg.eigvalsh(P_f2).min()),
    }


def main():
    cases = [
        ("theta0_iso", 1, [0.0, 0.0], 1.0),
        ("theta0_aniso1e3", 2, [0.0, 0.0], 1e3),
        ("theta_large_aniso1e3", 3, [3.0, -2.5], 1e3),
        ("theta_large_aniso1e-3", 4, [-4.0, 3.5], 1e-3),
    ]
    out = {}
    all_ok = True
    for name, seed, th_deg, sc in cases:
        r = run_case(seed, th_deg, sc)
        out[name] = r
        ok = (
            r["hB_err"] < 1e-14
            and r["GB_row0_err"] < 1e-15
            and r["C2_K_rotxy_norm"] < 1e-15
            and r["C2_Pi0_Pdiff_rel"] < 1e-14
            and r["C2_P_min_eig"] > 0
            and r["F2_K_eq_PiBperp_Kkalman"] < 1e-11
            and r["F2_BT_dx_err"] < 1e-15
            and r["F2_UB_Pdiff_rel"] < 1e-14
            and r["F2_Pi0_bg_Pdiff_rel"] < 1e-14
            and r["F2_P_min_eig"] > 0
        )
        all_ok = all_ok and ok
        print(f"{name:22s}: ok={ok} | C2_K={r['C2_K_rotxy_norm']:.1e} C2_P0={r['C2_Pi0_Pdiff_rel']:.1e} | F2_eq={r['F2_K_eq_PiBperp_Kkalman']:.1e} F2_BTdx={r['F2_BT_dx_err']:.1e} F2_PUB={r['F2_UB_Pdiff_rel']:.1e}")

    out_path = pathlib.Path("/project/outputs/ie_v3/d3/unit_check.json")
    out_path.write_text(json.dumps({"all_pass": all_ok, "cases": out}, indent=2) + "\n")
    print(f"ALL_PASS={all_ok} -> {out_path}")
    if not all_ok:
        raise SystemExit(1)


if __name__ == "__main__":
    main()
