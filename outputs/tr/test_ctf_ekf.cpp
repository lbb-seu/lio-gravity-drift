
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
