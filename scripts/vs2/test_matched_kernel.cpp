#include <cmath>
#include <iomanip>
#include <iostream>
#include <sstream>
#include <string>
#include <vector>
#include <Eigen/Core>
#include <Eigen/Geometry>
#include "vag_gravity_anchor.hpp"

int main() {
  std::cout << std::setprecision(17);

  // Mode 1: Read test cases from stdin:
  // Header: N_CASES
  // Each case: W
  // Then W lines: t_i  fx fy fz  wx wy wz  (where dR_gyro[i] = expSO3(w_i))
  int n_cases = 0;
  if (!(std::cin >> n_cases)) {
    std::cerr << "Failed to read n_cases\n";
    return 1;
  }

  for (int c = 0; c < n_cases; ++c) {
    int W = 0;
    std::cin >> W;
    std::vector<double> t_win(W);
    std::vector<Eigen::Vector3d> f_win(W);
    std::vector<Eigen::Matrix3d> dR_win(W);
    for (int i = 0; i < W; ++i) {
      double wx, wy, wz;
      std::cin >> t_win[i]
               >> f_win[i](0) >> f_win[i](1) >> f_win[i](2)
               >> wx >> wy >> wz;
      dR_win[i] = VagGravityAnchor::expSO3(Eigen::Vector3d(wx, wy, wz));
    }
    auto w = VagGravityAnchor::matchedKernelWeights(t_win);
    auto f_mat = VagGravityAnchor::computeMatchedSpecificForce(t_win, f_win, dR_win);

    std::cout << "CASE " << c << " " << W;
    for (int i = 0; i < W; ++i) std::cout << " " << w[i];
    std::cout << " " << f_mat(0) << " " << f_mat(1) << " " << f_mat(2) << "\n";
  }

  // Mode 2: Verify init_from_meas behavior
  {
    VagGravityAnchor vag;
    vag.cfg.enable = true;
    vag.cfg.matched_kernel = true;
    vag.cfg.init_from_meas = true;
    vag.cfg.init_meas_T = 5.0;
    vag.cfg.vel_window = 5;
    vag.cfg.g_mag = 9.81;
    vag.reset();

    // Intentionally biased static gravity (tilted ~5 deg)
    Eigen::Vector3d g0(0.85, -0.40, -9.76);
    g0 = g0.normalized() * 9.81;
    vag.initFromStaticGravity(g0, 9.81);

    // True world up is (0, 0, 1); robot moves at constant velocity with fixed roll/pitch
    Eigen::Matrix3d R_true =
        (Eigen::AngleAxisd(0.05, Eigen::Vector3d::UnitY()) *
         Eigen::AngleAxisd(-0.03, Eigen::Vector3d::UnitX())).toRotationMatrix();
    Eigen::Vector3d f_body = R_true.transpose() * Eigen::Vector3d(0.0, 0.0, 9.81);
    Eigen::Vector3d vel_w(3.0, -1.0, 0.0);

    bool ready_during_init = false;
    bool ready_after_init = false;
    bool lock_during_init = vag.shouldLockGravity();
    bool lock_after_init = false;
    for (int k = 0; k < 60; ++k) {
      double t_beg = 100.0 + k * 0.1;
      double t_end = t_beg + 0.1;
      std::vector<VagGravityAnchor::ImuSample> imus(10);
      for (int j = 0; j < 10; ++j) {
        imus[j].stamp = t_beg + j * 0.01;
        imus[j].acc = f_body;
        imus[j].gyr = Eigen::Vector3d::Zero();
      }
      vag.prepareScanFromSamples(imus, t_beg, t_end);
      if (t_end - 100.1 < 5.0 - 1e-9) {
        if (vag.isReady()) ready_during_init = true;
        if (vag.shouldLockGravity()) lock_during_init = true;
      } else {
        if (vag.isReady()) ready_after_init = true;
        if (vag.shouldLockGravity()) lock_after_init = true;
      }
      Eigen::Vector3d p_post = vel_w * (t_end - 100.0);
      vag.pushPosterior(R_true, p_post, t_end);
    }

    double err_u_ref = (vag.uWRef() - Eigen::Vector3d(0.0, 0.0, 1.0)).norm();
    double err_g_init = (vag.gInit() - Eigen::Vector3d(0.0, 0.0, -9.81)).norm();
    std::cout << "INIT_TEST "
              << (ready_during_init ? 1 : 0) << " "
              << (ready_after_init ? 1 : 0) << " "
              << (lock_during_init ? 1 : 0) << " "
              << (lock_after_init ? 1 : 0) << " "
              << vag.initMeasCount() << " "
              << err_u_ref << " "
              << err_g_init << "\n";
  }

  return 0;
}
