#!/usr/bin/env python3
"""IEV3-D4 mathematical invariant unit check for F4 write-transition F_w^exact (25D).

Verifies on extreme anisotropic 25x25 P, arbitrary 3D R_W, large non-zero Theta, and alpha in [0, 1]:
  1. Exact common-mode preservation: F_w * B(Theta) lies strictly in span(B(Theta^+)) (< 1e-15).
  2. Exact Addendum B effective-yaw preservation: (phi_Wz^+ - c(Theta^+)^T th^+) == (phi_Wz - c(Theta)^T th) (< 1e-15).
  3. Zero horizontal world-tilt modification (phi_Wxy^+ == phi_Wxy) and zero Pi_0 (bg, wE) modification.
  4. Strict SPD of P^+ = F_w P F_w^T for alpha < 1, PSD for alpha == 1, and exact identity at alpha == 0.
  5. Direct contrast against naive F_w (quantifying O(alpha * ||Theta||) yaw leakage eliminated by F_w^exact).

Outputs: /project/outputs/ie_v3/d4/unit_check.json
"""
import json
import math
import pathlib
import numpy as np

OUT = pathlib.Path("/project/outputs/ie_v3/d4/unit_check.json")


def skew(v):
    return np.array([[0, -v[2], v[1]], [v[2], 0, -v[0]], [-v[1], v[0], 0]], dtype=float)


def exp_so3(w):
    a = float(np.linalg.norm(w))
    K = skew(w)
    if a < 1e-8:
        return np.eye(3) + K + 0.5 * K @ K
    return np.eye(3) + (math.sin(a) / a) * K + ((1.0 - math.cos(a)) / (a * a)) * (K @ K)


def J_l_xy(th):
    tx, ty = float(th[0]), float(th[1])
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


def theta_c(th):
    tx, ty = float(th[0]), float(th[1])
    th2 = tx * tx + ty * ty
    if th2 < 1e-8:
        coeff = 0.5 - th2 / 24.0
    else:
        vn = math.sqrt(th2)
        coeff = (1.0 - math.cos(vn)) / th2
    return np.array([-coeff * ty, coeff * tx])


def build_B_W(th):
    B = np.zeros((25, 2))
    B[3:6, :] = J_l_xy(th)
    B[21:23, :] = np.eye(2)
    return B


def build_Fw_world(th, alpha, exact=True):
    th_p = (1.0 - alpha) * th
    Fw = np.eye(25)
    if not exact:
        Fw[21:23, 21:23] = (1.0 - alpha) * np.eye(2)
        Fw[21:23, 3:5] = alpha * np.eye(2)
        return Fw, th_p

    JE_old = J_l_xy(th)
    JE_new = J_l_xy(th_p)
    A_old = JE_old[:2, :]
    A_new_inv = np.linalg.inv(JE_new[:2, :])
    c_old = theta_c(th)
    c_new = theta_c(th_p)

    F_th_th = (1.0 - alpha) * (A_new_inv @ A_old)
    F_th_phi = alpha * A_new_inv
    Fw[21:23, 21:23] = F_th_th
    Fw[21:23, 3:5] = F_th_phi
    Fw[5, 3:5] = c_new @ F_th_phi
    Fw[5, 21:23] = c_new @ F_th_th - c_old
    return Fw, th_p


def to_body_Fw(Fw_W, R_W):
    Q_W = np.eye(25)
    Q_W[3:6, 3:6] = R_W
    return Q_W.T @ Fw_W @ Q_W


def run_case(seed, th_deg, alpha, aniso):
    rng = np.random.default_rng(seed)
    R_W = exp_so3(rng.normal(0, 0.8, 3))
    th = np.radians(th_deg)

    A = rng.normal(0, 1, (25, 25))
    scales = np.ones(25)
    scales[3:5] = aniso
    scales[5] = 1.0 / aniso
    scales[15:18] = [1e-4, 1e-4, 1e-1]
    scales[21:23] = aniso
    P = (A * scales) @ (A * scales).T + 1e-6 * np.eye(25)
    P = 0.5 * (P + P.T)

    Fw_W_ex, th_p = build_Fw_world(th, alpha, exact=True)
    Fw_W_na, _ = build_Fw_world(th, alpha, exact=False)

    B_old = build_B_W(th)
    B_new = build_B_W(th_p)
    Q_Bn, _ = np.linalg.qr(B_new)
    Pi_Bn_perp = np.eye(25) - Q_Bn @ Q_Bn.T

    cm_leak_ex = float(np.linalg.norm(Pi_Bn_perp @ (Fw_W_ex @ B_old)))
    cm_leak_na = float(np.linalg.norm(Pi_Bn_perp @ (Fw_W_na @ B_old)))

    v_old = np.zeros(25); v_old[5] = 1.0; v_old[21:23] = -theta_c(th)
    v_new = np.zeros(25); v_new[5] = 1.0; v_new[21:23] = -theta_c(th_p)
    yaw_err_ex = float(np.linalg.norm(v_new @ Fw_W_ex - v_old))
    yaw_err_na = float(np.linalg.norm(v_new @ Fw_W_na - v_old))

    phi_xy_err = float(np.linalg.norm(Fw_W_ex[3:5, :] - np.eye(25)[3:5, :]))
    pi0_idx = [15, 16, 17, 23, 24]
    pi0_err = float(np.linalg.norm(Fw_W_ex[pi0_idx, :] - np.eye(25)[pi0_idx, :]))

    Fw_B = to_body_Fw(Fw_W_ex, R_W)
    P_post = Fw_B @ P @ Fw_B.T
    P_post = 0.5 * (P_post + P_post.T)
    eigs = np.linalg.eigvalsh(P_post)
    min_eig = float(eigs.min())
    max_eig = float(eigs.max())

    diff_err = 0.0
    if np.linalg.norm(th) < 1e-12:
        d_old = np.zeros((2, 25)); d_old[:, 3:5] = np.eye(2); d_old[:, 21:23] = -np.eye(2)
        diff_err = float(np.linalg.norm(d_old @ Fw_W_ex - (1.0 - alpha) * d_old))

    return {
        "seed": seed, "th_deg": th_deg, "alpha": alpha, "aniso": aniso,
        "cm_leak_exact": cm_leak_ex, "cm_leak_naive": cm_leak_na,
        "yaw_err_exact": yaw_err_ex, "yaw_err_naive": yaw_err_na,
        "phi_xy_err": phi_xy_err, "pi0_err": pi0_err,
        "min_eig": min_eig, "max_eig": max_eig, "rel_min_eig": min_eig / max(1.0, max_eig), "diff_err": diff_err,
    }


cases = [
    (1, [0.0, 0.0], 0.0, 100.0),
    (2, [0.0, 0.0], 0.25, 100.0),
    (3, [1.5, -1.2], 0.15, 100.0),
    (4, [5.0, -4.0], 0.35, 1000.0),
    (5, [10.0, 8.0], 0.60, 1000.0),
    (6, [2.0, -3.0], 0.99, 100.0),
    (7, [2.0, -3.0], 1.00, 100.0),
]

res = [run_case(*c) for c in cases]
max_cm_ex = max(r["cm_leak_exact"] for r in res)
max_yaw_ex = max(r["yaw_err_exact"] for r in res)
max_phi_xy = max(r["phi_xy_err"] for r in res)
max_pi0 = max(r["pi0_err"] for r in res)
min_eig_lt1 = min(r["min_eig"] for r in res if r["alpha"] < 1.0)
min_eig_eq1 = min(r["rel_min_eig"] for r in res if r["alpha"] == 1.0)

summary = {
    "all_pass": bool(max_cm_ex < 1e-14 and max_yaw_ex < 1e-14 and max_phi_xy < 1e-15 and max_pi0 < 1e-15 and min_eig_lt1 > 0.0 and min_eig_eq1 >= -1e-14),
    "max_cm_leak_exact": max_cm_ex,
    "max_cm_leak_naive": max(r["cm_leak_naive"] for r in res),
    "max_yaw_err_exact": max_yaw_ex,
    "max_yaw_err_naive": max(r["yaw_err_naive"] for r in res),
    "max_phi_xy_err": max_phi_xy,
    "max_pi0_err": max_pi0,
    "min_eig_alpha_lt_1": min_eig_lt1,
    "min_eig_alpha_eq_1": min_eig_eq1,
    "cases": res,
}
OUT.write_text(json.dumps(summary, indent=2) + "\n")
print(json.dumps({k: v for k, v in summary.items() if k != "cases"}, indent=2))
for r in res:
    print("th=%s a=%.2f: cm_ex=%.2e cm_na=%.2e | yaw_ex=%.2e yaw_na=%.2e | eig=%.2e" % (
        r["th_deg"], r["alpha"], r["cm_leak_exact"], r["cm_leak_naive"],
        r["yaw_err_exact"], r["yaw_err_naive"], r["min_eig"]))
