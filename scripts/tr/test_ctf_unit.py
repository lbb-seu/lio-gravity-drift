#!/usr/bin/env python3
"""Offline unit tests for CTF (PRELOCK_TR.md):
1. Off-path equivalence check against HEAD (git diff inspection + default switches).
2. Numerical verification of C++ CtfTiltFilter::ekfCoreStep vs independent Python reference (< 1e-9).
"""
import json
import math
import pathlib
import subprocess
import sys
import numpy as np

REPO = pathlib.Path("/project")
WT = REPO / "wt_tr"
OUT = REPO / "outputs/tr"
OUT.mkdir(parents=True, exist_ok=True)

CPP_DRIVER = r"""
#define CTF_NO_ROS
#include <iostream>
#include <iomanip>
#include <vector>
#include "ctf_tilt_filter.hpp"

void run_suite(const std::string &name, bool no_theta, bool e3c_mode) {
  CtfTiltFilter f;
  f.cfg.enable = true;
  f.cfg.no_theta = no_theta;
  f.cfg.e3c_mode = e3c_mode;
  // Use E-scenario parameters so all process noise terms are active
  f.cfg.arw_deg_sqrt_h = 0.20;
  f.cfg.sigma_ba_const_mg = 6.0 / std::sqrt(2.0);
  f.cfg.sigma_ba_m_mg = 3.0;
  f.cfg.tau_a = 600.0;
  f.cfg.sigma_bg_const_dph = 5.0;
  f.cfg.sigma_bg_m_dph = 3.0;
  f.cfg.tau_g = 300.0;
  f.cfg.q_theta_deg2_per_m = 2.5e-3;
  f.reset();

  std::cout << std::setprecision(17);
  std::cout << "SUITE " << name << "\n";
  for (int k = 0; k < 10; ++k) {
    double dt = 0.1 + 0.005 * (k % 3);
    double ds = (k == 3) ? 0.0005 : (1.2 + 0.3 * k);  // k==3 tests static Q_Theta=0
    double psi_ctf = 0.35 * k - 0.1;
    double psi_reg = psi_ctf + 0.002 * (k - 4);
    Eigen::Matrix3d R_ctf_in = CtfTiltFilter::Rz3(psi_ctf) *
                               CtfTiltFilter::expSO3(Eigen::Vector3d(0.01 * std::sin(k), -0.008 * std::cos(k), 0.0));
    Eigen::Matrix3d R_reg_L = CtfTiltFilter::Rz3(psi_reg) *
                              CtfTiltFilter::expSO3(Eigen::Vector3d(0.01 * std::sin(k) - 0.004 * (k + 1),
                                                                    -0.008 * std::cos(k) + 0.003 * (k + 1), 0.0));
    bool has_grav = (k != 1);  // k==1 tests no-grav
    Eigen::Vector3d g_raw_mid(0.12 * std::sin(0.5 * k), -0.09 * std::cos(0.5 * k), 9.81);
    if (k == 5) {
      g_raw_mid = Eigen::Vector3d(3.0, -2.0, 15.0);  // k==5 tests norm gate rejection
    }
    Eigen::Matrix3d dR_mid = CtfTiltFilter::expSO3(Eigen::Vector3d(0.002, -0.003, 0.04 * (k % 4)));

    Eigen::Matrix3d R_ctf_out, R_corr_out;
    CtfTiltFilter::StepDiag diag;
    f.ekfCoreStep(dt, ds, R_ctf_in, R_reg_L, has_grav, g_raw_mid, dR_mid, R_ctf_out, R_corr_out, diag);

    std::cout << "STEP " << k << " " << diag.gate;
    for (int i = 0; i < 8; ++i) std::cout << " " << f.state()(i);
    for (int i = 0; i < 8; ++i)
      for (int j = 0; j < 8; ++j)
        std::cout << " " << f.cov()(i, j);
    for (int i = 0; i < 3; ++i)
      for (int j = 0; j < 3; ++j)
        std::cout << " " << R_ctf_out(i, j);
    for (int i = 0; i < 3; ++i)
      for (int j = 0; j < 3; ++j)
        std::cout << " " << R_corr_out(i, j);
    std::cout << " " << diag.innov_l(0) << " " << diag.innov_l(1)
              << " " << diag.innov_g(0) << " " << diag.innov_g(1)
              << " " << diag.step(0) << " " << diag.step(1)
              << " " << diag.dtheta(0) << " " << diag.dtheta(1) << "\n";
  }
}

int main() {
  run_suite("CTF", false, false);
  run_suite("ABL_noTheta", true, false);
  run_suite("ABL_E3C", false, true);
  return 0;
}
"""

def exp_so3(w):
    ang = float(np.linalg.norm(w))
    K = np.array([[0.0, -w[2], w[1]], [w[2], 0.0, -w[0]], [-w[1], w[0], 0.0]], dtype=np.float64)
    if ang < 1e-10:
        return np.eye(3) + K + 0.5 * (K @ K)
    return np.eye(3) + (math.sin(ang) / ang) * K + ((1.0 - math.cos(ang)) / (ang * ang)) * (K @ K)

def log_so3(R):
    tr = max(-1.0, min(1.0, 0.5 * (np.trace(R) - 1.0)))
    ang = math.acos(tr)
    v = np.array([R[2, 1] - R[1, 2], R[0, 2] - R[2, 0], R[1, 0] - R[0, 1]], dtype=np.float64)
    if ang < 1e-8:
        return 0.5 * v
    return (0.5 * ang / math.sin(ang)) * v

def Rz3(psi):
    c, s = math.cos(psi), math.sin(psi)
    return np.array([[c, -s, 0.0], [s, c, 0.0], [0.0, 0.0, 1.0]], dtype=np.float64)

def wrap(a):
    while a > math.pi: a -= 2.0 * math.pi
    while a < -math.pi: a += 2.0 * math.pi
    return a

def py_run_suite(no_theta, e3c_mode):
    d2r = math.pi / 180.0
    g_mag = 9.81
    mg = 1e-3 * g_mag
    dph = d2r / 3600.0
    arw_deg_sqrt_h = 0.20
    s_ba_c = (6.0 / math.sqrt(2.0)) * mg
    s_ba_m = 3.0 * mg
    tau_a = 600.0
    s_bg_c = 5.0 * dph
    s_bg_m = 3.0 * dph
    tau_g = 300.0
    q_th_deg2 = 2.5e-3
    L0 = 4.0
    max_step_dpm = 0.05

    x = np.zeros(8, dtype=np.float64)
    P = np.zeros((8, 8), dtype=np.float64)
    P[0, 0] = P[1, 1] = (0.10 * d2r) ** 2
    P[2, 2] = P[3, 3] = 0.0 if no_theta else (0.05 * d2r) ** 2
    if e3c_mode:
        P[4, 4] = P[5, 5] = 1e-8
        P[6, 6] = P[7, 7] = 1e-14
    else:
        P[4, 4] = P[5, 5] = s_ba_c ** 2 + s_ba_m ** 2
        P[6, 6] = P[7, 7] = s_bg_c ** 2 + s_bg_m ** 2

    out = []
    I8 = np.eye(8)
    J_T = np.array([[0.0, 1.0], [-1.0, 0.0]], dtype=np.float64)
    for k in range(10):
        dt = 0.1 + 0.005 * (k % 3)
        ds = 0.0005 if k == 3 else (1.2 + 0.3 * k)
        psi_ctf = 0.35 * k - 0.1
        psi_reg = psi_ctf + 0.002 * (k - 4)
        R_ctf_in = Rz3(psi_ctf) @ exp_so3(np.array([0.01 * math.sin(k), -0.008 * math.cos(k), 0.0]))
        R_reg_L = Rz3(psi_reg) @ exp_so3(np.array([0.01 * math.sin(k) - 0.004 * (k + 1),
                                                   -0.008 * math.cos(k) + 0.003 * (k + 1), 0.0]))
        has_grav = (k != 1)
        g_raw_mid = np.array([0.12 * math.sin(0.5 * k), -0.09 * math.cos(0.5 * k), 9.81])
        if k == 5:
            g_raw_mid = np.array([3.0, -2.0, 15.0])
        dR_mid = exp_so3(np.array([0.002, -0.003, 0.04 * (k % 4)]))

        dpsi = wrap(math.atan2(R_reg_L[1, 0], R_reg_L[0, 0]) - math.atan2(R_ctf_in[1, 0], R_ctf_in[0, 0]))
        R_ctf_L = Rz3(dpsi) @ R_ctf_in

        F = np.eye(8)
        F[0:2, 6:8] = -R_ctf_L[0:2, 0:2] * dt
        arw = (arw_deg_sqrt_h * d2r) / 60.0
        q_dth = arw ** 2 * dt
        ds_eff = 0.0 if ds < 1e-3 else ds
        q_th = 0.0 if no_theta else (q_th_deg2 * d2r * d2r * ds_eff)
        q_ba = 0.0 if e3c_mode else (2.0 * s_ba_m ** 2 / tau_a) * dt
        q_bg = 0.0 if e3c_mode else (2.0 * s_bg_m ** 2 / tau_g) * dt
        Q = np.diag([q_dth, q_dth, q_th, q_th, q_ba, q_ba, q_bg, q_bg])

        x[0:2] = 0.0
        if no_theta:
            x[2:4] = 0.0
        P = F @ P @ F.T + Q
        P = 0.5 * (P + P.T)
        if no_theta:
            P[2:4, :] = 0.0
            P[:, 2:4] = 0.0

        x_prior = x.copy()
        z_l = log_so3(R_reg_L @ R_ctf_L.T)[:2]
        H_l = np.zeros((2, 8))
        H_l[0, 0] = H_l[1, 1] = 1.0
        if not no_theta:
            H_l[0, 2] = H_l[1, 3] = -1.0
        R_l = ((0.02 * d2r) ** 2 * 30.0) * np.eye(2)
        y_l = z_l - H_l @ x
        S_l = H_l @ P @ H_l.T + R_l
        K_l = P @ H_l.T @ np.linalg.inv(S_l)
        x = x + K_l @ y_l
        IKH = I8 - K_l @ H_l
        P = 0.5 * ((IKH @ P @ IKH.T + K_l @ R_l @ K_l.T) + (IKH @ P @ IKH.T + K_l @ R_l @ K_l.T).T)

        gate = 0.0
        y_g = np.zeros(2)
        if has_grav:
            g_corr = g_raw_mid - np.array([x_prior[4], x_prior[5], 0.0])
            gn = float(np.linalg.norm(g_corr))
            en = abs(gn - g_mag)
            gate = math.exp(-0.5 * (en / 0.6) ** 2)
            if gn < 0.5 * g_mag or gn > 1.5 * g_mag:
                gate = 0.0
            if gate > 1e-3:
                g_k = dR_mid.T @ g_corr
                u_L = R_ctf_L @ (g_k / np.linalg.norm(g_k))
                horiz = math.hypot(u_L[0], u_L[1])
                y_g_raw = np.zeros(2) if horiz < 1e-12 else (math.atan2(horiz, u_L[2]) / horiz) * np.array([u_L[1], -u_L[0]])
                R_mid_L = R_ctf_L @ dR_mid.T
                H_g = np.zeros((2, 8))
                H_g[0, 0] = H_g[1, 1] = 1.0
                H_g[:, 4:6] = (1.0 / g_mag) * (J_T @ R_mid_L[0:2, 0:2])
                y_g = y_g_raw - H_g @ (x - x_prior)
                R_g = (((0.50 * d2r) ** 2 * 3.5) / gate) * np.eye(2)
                S_g = H_g @ P @ H_g.T + R_g
                K_g = P @ H_g.T @ np.linalg.inv(S_g)
                x = x + K_g @ y_g
                IKH = I8 - K_g @ H_g
                P = IKH @ P @ IKH.T + K_g @ R_g @ K_g.T
                P = 0.5 * (P + P.T)

        if no_theta:
            x[2:4] = 0.0
            P[2:4, :] = 0.0
            P[:, 2:4] = 0.0

        dth_upd = x[0:2].copy()
        R_ctf_out = exp_so3(np.array([dth_upd[0], dth_upd[1], 0.0])) @ R_ctf_L
        x[0:2] = 0.0

        full_err = x[2:4].copy() if e3c_mode else log_so3(R_ctf_out @ R_reg_L.T)[:2]
        alpha = min(1.0, ds / L0)
        step = alpha * full_err
        max_step = (max_step_dpm * d2r) * ds
        sn = float(np.linalg.norm(step))
        if sn > max_step and sn > 1e-12:
            step = step * (max_step / sn)
        R_corr_out = exp_so3(np.array([step[0], step[1], 0.0])) @ R_reg_L

        vec = np.concatenate([[gate], x, P.ravel(), R_ctf_out.ravel(), R_corr_out.ravel(), y_l, y_g, step, dth_upd])
        out.append(vec)
    return out

def check_off_path_diff():
    diff_lm = subprocess.check_output(
        ["git", "-C", str(WT), "diff", "HEAD", "--", "algorithms/vag-fast-lio2/FAST_LIO/src/laserMapping.cpp"],
        text=True
    )
    # Check defaults
    assert 'nh.param<bool>("ctf/enable", ctf_filter.cfg.enable, false);' in diff_lm
    assert 'nh.param<bool>("vag/matched_kernel", vag_anchor.cfg.matched_kernel, false);' in diff_lm
    assert 'nh.param<bool>("vag/init_from_meas", vag_anchor.cfg.init_from_meas, false);' in diff_lm
    # Check all CTF runtime blocks are guarded by ctf_filter.cfg.enable
    assert "if (ctf_filter.cfg.enable && p_imu->is_imu_inited())" in diff_lm
    assert "if (ctf_filter.cfg.enable && ctf_filter.isInitialized())" in diff_lm
    return {"pass": True, "laserMapping_diff_lines": len(diff_lm.splitlines())}

def main():
    off_res = check_off_path_diff()

    cpp_src = OUT / "test_ctf_ekf.cpp"
    cpp_bin = OUT / "test_ctf_ekf"
    cpp_src.write_text(CPP_DRIVER)
    subprocess.run([
        "g++", "-std=c++14", "-O2",
        f"-I{WT}/algorithms/vag-fast-lio2/FAST_LIO/include",
        "-I/usr/include/eigen3",
        str(cpp_src), "-o", str(cpp_bin)
    ], check=True)
    raw = subprocess.check_output([str(cpp_bin)], text=True)

    cpp_suites = {}
    cur = None
    for line in raw.splitlines():
        if line.startswith("SUITE "):
            cur = line.split()[1]
            cpp_suites[cur] = []
        elif line.startswith("STEP "):
            vals = [float(v) for v in line.split()[2:]]
            cpp_suites[cur].append(np.array(vals, dtype=np.float64))

    suite_results = {}
    overall_max = 0.0
    for name, nt, e3c in [("CTF", False, False), ("ABL_noTheta", True, False), ("ABL_E3C", False, True)]:
        py_vecs = py_run_suite(nt, e3c)
        cpp_vecs = cpp_suites[name]
        assert len(py_vecs) == len(cpp_vecs) == 10
        max_d = max(float(np.max(np.abs(a - b))) for a, b in zip(py_vecs, cpp_vecs))
        overall_max = max(overall_max, max_d)
        # Verify ABL_noTheta invariant: Theta == 0 and P[2:4, :] == 0
        if nt:
            for v in cpp_vecs:
                assert abs(v[3]) == 0.0 and abs(v[4]) == 0.0
                P_mat = v[9:73].reshape(8, 8)
                assert np.max(np.abs(P_mat[2:4, :])) == 0.0
        suite_results[name] = {"max_abs_diff": max_d, "pass": max_d < 1e-9}

    res = {
        "off_path_diff_check": off_res,
        "ekf_numerical_check": {
            "suites": suite_results,
            "overall_max_abs_diff": overall_max,
            "threshold": 1e-9,
            "pass": overall_max < 1e-9,
        },
        "all_pass": off_res["pass"] and (overall_max < 1e-9),
    }
    (OUT / "unit_test_results.json").write_text(json.dumps(res, indent=2) + "\n")
    print(json.dumps(res, indent=2))
    assert res["all_pass"], "Unit test failed!"

if __name__ == "__main__":
    main()
