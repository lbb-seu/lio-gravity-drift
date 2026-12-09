#ifndef CTF_TILT_FILTER_HPP
#define CTF_TILT_FILTER_HPP

#include <Eigen/Core>
#include <Eigen/Dense>
#include <Eigen/Geometry>
#include <Eigen/SVD>
#include <algorithm>
#include <cmath>
#include <deque>
#include <fstream>
#include <iomanip>
#include <limits>
#include <string>
#include <vector>

#ifndef CTF_NO_ROS
#include <sensor_msgs/Imu.h>
#include "vag_gravity_anchor.hpp"
#endif

/**
 * Consistent Tilt Filter (CTF) — T-RO Prototype (PRELOCK_TR.md)
 *
 * 8-state Error-State EKF in gravity-leveled world frame L:
 *   x = [ dtheta (2), Theta (2), b_xy (2), b_g (2) ]
 *     - dtheta : horizontal tilt error of nominal R_ctf (R_true_L = Exp([dtheta, 0]) * R_ctf_L), rad
 *     - Theta  : map tilt relative to gravity (R_reg_L = Exp(-Theta) * R_true_L), rad
 *     - b_xy   : horizontal accelerometer bias in body frame, m/s^2
 *     - b_g    : horizontal gyro bias in body frame, rad/s
 */
class CtfTiltFilter {
 public:
  struct Config {
    bool enable = false;
    bool no_theta = false;      // ABL_noTheta: lock Theta = 0
    bool e3c_mode = false;      // ABL_E3C: tight bias prior + correct by Theta_hat

    // Dynamic startup (reuses VS-2)
    double g_mag = 9.81;
    double init_meas_T = 5.0;
    double init_meas_skip_T = 1.0;

    // Gravity matched kernel (W = 5) & norm gate
    int vel_window = 5;
    double norm_gate_sigma = 0.6;
    double min_gate = 1e-3;

    // Pose correction & map insertion (unified, no E5 hook)
    double L0 = 4.0;                  // m
    double max_step_deg_per_m = 0.05; // deg/m

    // Process noise (M scenario defaults: m300 specs; E scenario overrides via YAML)
    double arw_deg_sqrt_h = 0.15;       // deg / sqrt(h)
    double sigma_ba_const_mg = 0.5;     // mg (constant bias per-axis std)
    double sigma_ba_m_mg = 0.1;         // mg (OU std)
    double tau_a = 600.0;               // s
    double sigma_bg_const_dph = 0.5;    // deg / h (constant bias per-axis std)
    double sigma_bg_m_dph = 0.5;        // deg / h (OU std)
    double tau_g = 300.0;               // s
    double q_theta_deg2_per_m = 2.5e-3; // deg^2 / m (PRELOCK_TR locked)
    double static_ds_thresh = 1e-3;     // m (Q_Theta = 0 when ds < 1e-3)

    // Initial state uncertainties (dtheta, Theta)
    double sigma_dtheta0_deg = 0.10;
    double sigma_theta0_deg = 0.05;

    // Observation noise (PRELOCK_TR locked)
    double sigma_lidar_deg = 0.02;      // deg
    double lidar_corr_frames = 30.0;    // f_s * tau_int = 30
    double sigma_grav_1axis_deg = 0.50; // deg (W=5 matched kernel single-axis std)
    double grav_overlap_frames = 3.5;   // window overlap equivalent frames

    std::string diag_log_file = "";
  };

  struct ImuSample {
    double stamp = 0.0;
    Eigen::Vector3d acc = Eigen::Vector3d::Zero();
    Eigen::Vector3d gyr = Eigen::Vector3d::Zero();
  };

  struct ScanRecord {
    double t_beg = 0.0;
    double t_end = 0.0;
    double dt = 0.1;
    Eigen::Vector3d f_b = Eigen::Vector3d::Zero();
    Eigen::Vector3d omega_b = Eigen::Vector3d::Zero();
    std::vector<ImuSample> samples;
    Eigen::Matrix3d R_post = Eigen::Matrix3d::Identity();
    Eigen::Vector3d p_post = Eigen::Vector3d::Zero();
    Eigen::Vector3d v_b = Eigen::Vector3d::Zero();
    bool has_post = false;
    bool has_vel = false;
  };

  struct StepDiag {
    double t_end = 0.0;
    bool ready = false;
    double ds = 0.0;
    double dt = 0.0;
    double gate = 0.0;
    Eigen::Vector2d dtheta = Eigen::Vector2d::Zero();
    Eigen::Vector2d Theta = Eigen::Vector2d::Zero();
    Eigen::Vector2d b_xy = Eigen::Vector2d::Zero();
    Eigen::Vector2d b_g = Eigen::Vector2d::Zero();
    Eigen::Matrix<double, 8, 1> P_diag = Eigen::Matrix<double, 8, 1>::Zero();
    double P01 = 0.0;
    Eigen::Vector2d innov_l = Eigen::Vector2d::Zero();
    Eigen::Vector2d innov_g = Eigen::Vector2d::Zero();
    Eigen::Vector2d step = Eigen::Vector2d::Zero();
    double drot_deg = 0.0;
    double full_err_deg = 0.0;
    Eigen::Quaterniond q_ctf = Eigen::Quaterniond::Identity();
    Eigen::Vector2d omega_xy = Eigen::Vector2d::Zero();
  };

  Config cfg;

  CtfTiltFilter() { reset(); }
  ~CtfTiltFilter() { closeDiagLog(); }

  void reset() {
    initialized_ = false;
    init_meas_done_ = false;
    init_meas_t0_ = -1.0;
    init_meas_sum_.setZero();
    init_meas_R_sum_.setZero();
    init_meas_wsum_ = 0.0;
    init_meas_cnt_ = 0;

    g_w_init_ = Eigen::Vector3d(0.0, 0.0, cfg.g_mag);
    R_init_ = Eigen::Matrix3d::Identity();
    u_w_ref_ = Eigen::Vector3d(0.0, 0.0, 1.0);
    g_lock_ = Eigen::Vector3d(0.0, 0.0, -cfg.g_mag);

    R_ctf_ = Eigen::Matrix3d::Identity();
    has_prev_pos_ = false;
    prev_pos_.setZero();
    last_t_end_ = -1.0;

    x_.setZero();
    initCovariance();

    buf_.clear();
    has_pending_ = false;
    pending_ = ScanRecord();
    has_cur_grav_ = false;
    cur_g_raw_mid_.setZero();
    cur_mid_idx_ = -1;
    last_diag_ = StepDiag();
  }

  void initCovariance() {
    const double d2r = M_PI / 180.0;
    const double mg = 1e-3 * cfg.g_mag;
    const double dph = (M_PI / 180.0) / 3600.0;

    P_.setZero();
    double s_dth = cfg.sigma_dtheta0_deg * d2r;
    double s_th = cfg.no_theta ? 0.0 : (cfg.sigma_theta0_deg * d2r);

    double var_ba = 0.0;
    double var_bg = 0.0;
    if (cfg.e3c_mode) {
      // ABL_E3C: tight bias prior
      var_ba = 1e-8;   // (1e-4 m/s^2)^2
      var_bg = 1e-14;  // (1e-7 rad/s)^2
    } else {
      double s_ba_c = cfg.sigma_ba_const_mg * mg;
      double s_ba_m = cfg.sigma_ba_m_mg * mg;
      var_ba = s_ba_c * s_ba_c + s_ba_m * s_ba_m;

      double s_bg_c = cfg.sigma_bg_const_dph * dph;
      double s_bg_m = cfg.sigma_bg_m_dph * dph;
      var_bg = s_bg_c * s_bg_c + s_bg_m * s_bg_m;
    }

    P_(0, 0) = s_dth * s_dth;
    P_(1, 1) = s_dth * s_dth;
    P_(2, 2) = s_th * s_th;
    P_(3, 3) = s_th * s_th;
    P_(4, 4) = var_ba;
    P_(5, 5) = var_ba;
    P_(6, 6) = var_bg;
    P_(7, 7) = var_bg;
  }

  void initFromStaticGravity(const Eigen::Vector3d &g_init_world, double g_mag) {
    cfg.g_mag = g_mag;
    if (g_init_world.norm() > 1e-3) {
      u_w_ref_ = (-g_init_world).normalized();
    } else {
      u_w_ref_ = Eigen::Vector3d(0.0, 0.0, 1.0);
    }
    g_w_init_ = cfg.g_mag * u_w_ref_;
    g_lock_ = -cfg.g_mag * u_w_ref_;
    R_init_ = Eigen::Matrix3d::Identity();
    initialized_ = true;
    init_meas_done_ = false;
    init_meas_t0_ = -1.0;
    init_meas_sum_.setZero();
    init_meas_R_sum_.setZero();
    init_meas_wsum_ = 0.0;
    init_meas_cnt_ = 0;
    x_.setZero();
    initCovariance();
  }

  bool isInitialized() const { return initialized_; }
  bool isInitMeasDone() const { return init_meas_done_; }
  const Eigen::Vector3d &uWorldRef() const { return u_w_ref_; }
  const Eigen::Vector3d &gLock() const { return g_lock_; }
  const Eigen::Matrix3d &Rctf() const { return R_ctf_; }
  const Eigen::Matrix<double, 8, 1> &state() const { return x_; }
  const Eigen::Matrix<double, 8, 8> &cov() const { return P_; }
  const StepDiag &lastDiag() const { return last_diag_; }

  // ---- SO(3) helpers ----
  static Eigen::Matrix3d expSO3(const Eigen::Vector3d &w) {
    double ang = w.norm();
    if (ang < 1e-10) {
      Eigen::Matrix3d K;
      K << 0.0, -w.z(), w.y(),
           w.z(), 0.0, -w.x(),
          -w.y(), w.x(), 0.0;
      return Eigen::Matrix3d::Identity() + K + 0.5 * K * K;
    }
    Eigen::AngleAxisd aa(ang, w / ang);
    return aa.toRotationMatrix();
  }

  static Eigen::Vector3d logSO3(const Eigen::Matrix3d &R) {
    double tr = std::max(-1.0, std::min(1.0, 0.5 * (R.trace() - 1.0)));
    double ang = std::acos(tr);
    Eigen::Vector3d v(R(2, 1) - R(1, 2), R(0, 2) - R(2, 0), R(1, 0) - R(0, 1));
    if (ang < 1e-8) {
      return 0.5 * v;
    }
    double s = std::sin(ang);
    if (std::fabs(s) < 1e-9) {
      Eigen::AngleAxisd aa(R);
      return aa.angle() * aa.axis();
    }
    return (0.5 * ang / s) * v;
  }

  static Eigen::Matrix3d projectSO3(const Eigen::Matrix3d &M) {
    Eigen::JacobiSVD<Eigen::Matrix3d> svd(M, Eigen::ComputeFullU | Eigen::ComputeFullV);
    Eigen::Matrix3d U = svd.matrixU();
    Eigen::Matrix3d V = svd.matrixV();
    Eigen::Matrix3d D = Eigen::Matrix3d::Identity();
    if ((U * V.transpose()).determinant() < 0.0) {
      D(2, 2) = -1.0;
    }
    return U * D * V.transpose();
  }

  // Minimal rotation R_level such that R_level * u_w_ref = [0, 0, 1]^T
  static Eigen::Matrix3d minimalLevelRotation(const Eigen::Vector3d &u_w_ref) {
    Eigen::Vector3d u = u_w_ref.normalized();
    Eigen::Vector3d e3(0.0, 0.0, 1.0);
    Eigen::Vector3d axis = u.cross(e3);
    double s = axis.norm();
    double c = std::max(-1.0, std::min(1.0, u.dot(e3)));
    if (s < 1e-12) {
      return (c >= 0.0) ? Eigen::Matrix3d::Identity()
                        : Eigen::AngleAxisd(M_PI, Eigen::Vector3d::UnitX()).toRotationMatrix();
    }
    double ang = std::atan2(s, c);
    return Eigen::AngleAxisd(ang, axis / s).toRotationMatrix();
  }

  static double extractYaw(const Eigen::Matrix3d &R) {
    return std::atan2(R(1, 0), R(0, 0));
  }

  static double wrapAngle(double a) {
    while (a > M_PI) a -= 2.0 * M_PI;
    while (a < -M_PI) a += 2.0 * M_PI;
    return a;
  }

  static Eigen::Matrix3d Rz3(double psi) {
    double c = std::cos(psi), s = std::sin(psi);
    Eigen::Matrix3d R;
    R << c, -s, 0.0,
         s,  c, 0.0,
         0.0, 0.0, 1.0;
    return R;
  }

  // Tilt error y_g in leveled frame L from measured up-vector u_meas_L = R_ctf_L * u_b_meas
  // u_meas_L = Exp(-dtheta) * e3 => u_meas_L x e3 = [u_y, -u_x, 0]^T ~ [dtheta_x, dtheta_y, 0]^T
  static Eigen::Vector2d tiltErrorFromUp(const Eigen::Vector3d &u_meas_L) {
    Eigen::Vector3d u = u_meas_L.normalized();
    double horiz = std::hypot(u.x(), u.y());
    if (horiz < 1e-12) {
      return Eigen::Vector2d::Zero();
    }
    double ang = std::atan2(horiz, u.z());
    double scale = ang / horiz;
    return Eigen::Vector2d(u.y() * scale, -u.x() * scale);
  }

  static Eigen::Matrix3d integrateGyroSamples(const std::vector<ImuSample> &samples,
                                              const Eigen::Vector2d &b_g_xy) {
    Eigen::Matrix3d dR = Eigen::Matrix3d::Identity();
    Eigen::Vector3d bg3(b_g_xy.x(), b_g_xy.y(), 0.0);
    for (size_t i = 0; i + 1 < samples.size(); ++i) {
      double dt_i = samples[i + 1].stamp - samples[i].stamp;
      if (dt_i > 0.0 && dt_i < 0.05) {
        Eigen::Vector3d w_mid = 0.5 * (samples[i].gyr + samples[i + 1].gyr) - bg3;
        dR = dR * expSO3(w_mid * dt_i);
      }
    }
    return dR;
  }

  static Eigen::Vector3d computeMatchedSpecificForce(
      const std::vector<double> &t_win,
      const std::vector<Eigen::Vector3d> &f_win,
      const std::vector<Eigen::Matrix3d> &dR_win) {
#ifndef CTF_NO_ROS
    return VagGravityAnchor::computeMatchedSpecificForce(t_win, f_win, dR_win);
#else
    const int W = static_cast<int>(t_win.size());
    if (W <= 0) return Eigen::Vector3d::Zero();
    const double t0 = t_win[0];
    double s_mean = 0.0;
    for (int i = 0; i < W; ++i) s_mean += (t_win[i] - t0);
    s_mean /= static_cast<double>(W);
    std::vector<double> tau(W, 0.0);
    double D = 0.0;
    for (int i = 0; i < W; ++i) {
      tau[i] = (t_win[i] - t0) - s_mean;
      D += tau[i] * tau[i];
    }
    std::vector<double> w_k(W, 0.0);
    if (D <= 1e-12) {
      w_k[W / 2] = 1.0;
    } else {
      std::vector<double> w_tilde(W + 1, 0.0);
      for (int j = 1; j < W; ++j) {
        double dt_j = t_win[j] - t_win[j - 1];
        double tail_sum = 0.0;
        for (int m = j; m < W; ++m) tail_sum += tau[m];
        w_tilde[j] = (dt_j / D) * tail_sum;
      }
      double w_sum = 0.0;
      for (int i = 0; i < W; ++i) {
        w_k[i] = 0.5 * (w_tilde[i] + w_tilde[i + 1]);
        w_sum += w_k[i];
      }
      if (w_sum > 1e-12) {
        for (int i = 0; i < W; ++i) w_k[i] /= w_sum;
      }
    }
    const int half = W / 2;
    Eigen::Vector3d f_rot_sum = w_k[half] * f_win[half];
    Eigen::Matrix3d R_rel = Eigen::Matrix3d::Identity();
    for (int step = 1; step <= half; ++step) {
      int k = half + step;
      R_rel = R_rel * dR_win[k];
      f_rot_sum += w_k[k] * (R_rel * f_win[k]);
    }
    R_rel = Eigen::Matrix3d::Identity();
    for (int step = 1; step <= half; ++step) {
      int k = half - step;
      R_rel = dR_win[k + 1] * R_rel;
      f_rot_sum += w_k[k] * (R_rel.transpose() * f_win[k]);
    }
    return f_rot_sum;
#endif
  }

  // ---- Pure EKF core (unit-testable against Python to < 1e-9) ----
  void ekfCoreStep(double dt,
                   double ds,
                   const Eigen::Matrix3d &R_ctf_L_in,
                   const Eigen::Matrix3d &R_reg_L,
                   bool has_grav,
                   const Eigen::Vector3d &g_raw_mid,
                   const Eigen::Matrix3d &dR_mid_to_k,
                   Eigen::Matrix3d &R_ctf_L_out,
                   Eigen::Matrix3d &R_corr_L_out,
                   StepDiag &diag) {
    const double d2r = M_PI / 180.0;
    const double r2d = 180.0 / M_PI;
    const double mg = 1e-3 * cfg.g_mag;
    const double dph = (M_PI / 180.0) / 3600.0;

    // 1. Sync heading of R_ctf_L to R_reg_L (leaves tilt invariant)
    double dpsi = wrapAngle(extractYaw(R_reg_L) - extractYaw(R_ctf_L_in));
    Eigen::Matrix3d R_ctf_L = Rz3(dpsi) * R_ctf_L_in;

    // 2. EKF Predict
    // F = I_8 except F[0:2, 6:8] = -R_ctf_L[0:2, 0:2] * dt
    Eigen::Matrix<double, 8, 8> F = Eigen::Matrix<double, 8, 8>::Identity();
    F.block<2, 2>(0, 6) = -R_ctf_L.block<2, 2>(0, 0) * dt;

    double arw_rad_sqrt_s = (cfg.arw_deg_sqrt_h * d2r) / 60.0;
    double q_dth = arw_rad_sqrt_s * arw_rad_sqrt_s * dt;
    double ds_eff = (ds < cfg.static_ds_thresh) ? 0.0 : ds;
    double q_th = cfg.no_theta ? 0.0 : (cfg.q_theta_deg2_per_m * d2r * d2r * ds_eff);

    double q_ba = 0.0;
    double q_bg = 0.0;
    if (!cfg.e3c_mode) {
      double s_ba_m = cfg.sigma_ba_m_mg * mg;
      double s_bg_m = cfg.sigma_bg_m_dph * dph;
      q_ba = (cfg.tau_a > 1e-6) ? ((2.0 * s_ba_m * s_ba_m / cfg.tau_a) * dt) : 0.0;
      q_bg = (cfg.tau_g > 1e-6) ? ((2.0 * s_bg_m * s_bg_m / cfg.tau_g) * dt) : 0.0;
    }

    Eigen::Matrix<double, 8, 8> Q = Eigen::Matrix<double, 8, 8>::Zero();
    Q(0, 0) = q_dth; Q(1, 1) = q_dth;
    Q(2, 2) = q_th;  Q(3, 3) = q_th;
    Q(4, 4) = q_ba;  Q(5, 5) = q_ba;
    Q(6, 6) = q_bg;  Q(7, 7) = q_bg;

    x_(0) = 0.0;
    x_(1) = 0.0;
    if (cfg.no_theta) {
      x_(2) = 0.0;
      x_(3) = 0.0;
    }
    P_ = F * P_ * F.transpose() + Q;
    P_ = 0.5 * (P_ + P_.transpose());
    if (cfg.no_theta) {
      P_.block<2, 8>(2, 0).setZero();
      P_.block<8, 2>(0, 2).setZero();
    }

    const Eigen::Matrix<double, 8, 1> x_prior = x_;
    const Eigen::Matrix<double, 8, 8> I8 = Eigen::Matrix<double, 8, 8>::Identity();

    // 3. EKF Update (ii): LiDAR observation z_lidar = log(R_reg_L * R_ctf_L^T)[0:2] = dtheta - Theta
    Eigen::Vector3d rot_diff = logSO3(R_reg_L * R_ctf_L.transpose());
    Eigen::Vector2d z_lidar = rot_diff.head<2>();

    Eigen::Matrix<double, 2, 8> H_l = Eigen::Matrix<double, 2, 8>::Zero();
    H_l(0, 0) = 1.0; H_l(1, 1) = 1.0;
    if (!cfg.no_theta) {
      H_l(0, 2) = -1.0; H_l(1, 3) = -1.0;
    }
    double r_lidar = (cfg.sigma_lidar_deg * d2r) * (cfg.sigma_lidar_deg * d2r) * cfg.lidar_corr_frames;
    Eigen::Matrix2d R_l = r_lidar * Eigen::Matrix2d::Identity();

    Eigen::Vector2d y_l = z_lidar - H_l * x_;
    Eigen::Matrix2d S_l = H_l * P_ * H_l.transpose() + R_l;
    Eigen::Matrix<double, 8, 2> K_l = P_ * H_l.transpose() * S_l.inverse();
    x_ = x_ + K_l * y_l;
    Eigen::Matrix<double, 8, 8> IKH_l = I8 - K_l * H_l;
    P_ = IKH_l * P_ * IKH_l.transpose() + K_l * R_l * K_l.transpose();
    P_ = 0.5 * (P_ + P_.transpose());

    diag.innov_l = y_l;

    // 4. EKF Update (i): Gravity observation (W=5 matched kernel, bias-corrected at t_mid, propagated to t_k)
    diag.gate = 0.0;
    diag.innov_g.setZero();
    if (has_grav) {
      Eigen::Vector3d b_prior3(x_prior(4), x_prior(5), 0.0);
      Eigen::Vector3d g_corr_mid = g_raw_mid - b_prior3;
      double g_norm = g_corr_mid.norm();
      double e_norm = std::fabs(g_norm - cfg.g_mag);
      double sig = std::max(0.05, cfg.norm_gate_sigma);
      double gate = std::exp(-0.5 * (e_norm * e_norm) / (sig * sig));
      if (g_norm < 0.5 * cfg.g_mag || g_norm > 1.5 * cfg.g_mag) {
        gate = 0.0;
      }
      diag.gate = gate;

      if (gate > cfg.min_gate) {
        Eigen::Vector3d g_meas_k = dR_mid_to_k.transpose() * g_corr_mid;
        Eigen::Vector3d u_meas_L = R_ctf_L * g_meas_k.normalized();
        Eigen::Vector2d y_g_raw = tiltErrorFromUp(u_meas_L);

        // H_g = [ I_2, 0, (1/g) * J_ccw^T * R_ctf_L_mid[0:2, 0:2], 0 ]
        // where J_ccw^T = [[0, 1], [-1, 0]]
        Eigen::Matrix3d R_ctf_L_mid = R_ctf_L * dR_mid_to_k.transpose();
        Eigen::Matrix2d J_T;
        J_T << 0.0, 1.0,
              -1.0, 0.0;
        Eigen::Matrix<double, 2, 8> H_g = Eigen::Matrix<double, 2, 8>::Zero();
        H_g(0, 0) = 1.0; H_g(1, 1) = 1.0;
        H_g.block<2, 2>(0, 4) = (1.0 / cfg.g_mag) * J_T * R_ctf_L_mid.block<2, 2>(0, 0);

        // Account for sequential update delta from x_prior
        Eigen::Vector2d y_g = y_g_raw - H_g * (x_ - x_prior);
        double r_grav = (cfg.sigma_grav_1axis_deg * d2r) * (cfg.sigma_grav_1axis_deg * d2r) * cfg.grav_overlap_frames;
        Eigen::Matrix2d R_g = (r_grav / gate) * Eigen::Matrix2d::Identity();

        Eigen::Matrix2d S_g = H_g * P_ * H_g.transpose() + R_g;
        Eigen::Matrix<double, 8, 2> K_g = P_ * H_g.transpose() * S_g.inverse();
        x_ = x_ + K_g * y_g;
        Eigen::Matrix<double, 8, 8> IKH_g = I8 - K_g * H_g;
        P_ = IKH_g * P_ * IKH_g.transpose() + K_g * R_g * K_g.transpose();
        P_ = 0.5 * (P_ + P_.transpose());

        diag.innov_g = y_g;
      }
    }

    if (cfg.no_theta) {
      x_(2) = 0.0; x_(3) = 0.0;
      P_.block<2, 8>(2, 0).setZero();
      P_.block<8, 2>(0, 2).setZero();
    }

    // 5. Inject dtheta into R_ctf_L and reset dtheta = 0
    Eigen::Vector2d dtheta_upd = x_.head<2>();
    R_ctf_L_out = expSO3(Eigen::Vector3d(dtheta_upd.x(), dtheta_upd.y(), 0.0)) * R_ctf_L;
    x_(0) = 0.0;
    x_(1) = 0.0;

    // 6. Compute pose correction step (unified with map_incremental)
    Eigen::Vector2d full_err;
    if (cfg.e3c_mode) {
      full_err = x_.segment<2>(2);
    } else {
      full_err = logSO3(R_ctf_L_out * R_reg_L.transpose()).head<2>();
    }
    double alpha = (cfg.L0 > 1e-6) ? std::min(1.0, ds / cfg.L0) : 1.0;
    Eigen::Vector2d step = alpha * full_err;
    double max_step = (cfg.max_step_deg_per_m * d2r) * ds;
    double step_norm = step.norm();
    if (step_norm > max_step && step_norm > 1e-12) {
      step *= (max_step / step_norm);
    }
    R_corr_L_out = expSO3(Eigen::Vector3d(step.x(), step.y(), 0.0)) * R_reg_L;

    // Fill diag
    diag.ready = true;
    diag.ds = ds;
    diag.dt = dt;
    diag.dtheta = dtheta_upd;
    diag.Theta = x_.segment<2>(2);
    diag.b_xy = x_.segment<2>(4);
    diag.b_g = x_.segment<2>(6);
    for (int i = 0; i < 8; ++i) diag.P_diag(i) = P_(i, i);
    diag.P01 = P_(0, 1);
    diag.step = step;
    diag.drot_deg = step.norm() * r2d;
    diag.full_err_deg = full_err.norm() * r2d;
  }

#ifndef CTF_NO_ROS
  void prepareScan(const std::deque<sensor_msgs::Imu::ConstPtr> &imus,
                   double acc_scale,
                   double t_beg,
                   double t_end) {
    std::vector<ImuSample> samples;
    samples.reserve(imus.size());
    for (const auto &m : imus) {
      ImuSample s;
      s.stamp = m->header.stamp.toSec();
      s.acc = Eigen::Vector3d(m->linear_acceleration.x,
                              m->linear_acceleration.y,
                              m->linear_acceleration.z) * acc_scale;
      s.gyr = Eigen::Vector3d(m->angular_velocity.x,
                              m->angular_velocity.y,
                              m->angular_velocity.z);
      samples.push_back(s);
    }
    prepareScanSamples(samples, t_beg, t_end);
  }
#endif

  void prepareScanSamples(const std::vector<ImuSample> &samples,
                          double t_beg,
                          double t_end) {
    has_cur_grav_ = false;
    cur_g_raw_mid_.setZero();
    cur_mid_idx_ = -1;
    if (!initialized_ || samples.empty()) {
      has_pending_ = false;
      return;
    }

    Eigen::Vector3d f_sum = Eigen::Vector3d::Zero();
    Eigen::Vector3d w_sum = Eigen::Vector3d::Zero();
    for (const auto &s : samples) {
      f_sum += s.acc;
      w_sum += s.gyr;
    }
    double inv_n = 1.0 / static_cast<double>(samples.size());

    pending_ = ScanRecord();
    pending_.t_beg = t_beg;
    pending_.t_end = t_end;
    pending_.dt = (last_t_end_ > 0.0 && t_end > last_t_end_)
                      ? (t_end - last_t_end_)
                      : std::max(0.01, t_end - t_beg);
    pending_.f_b = f_sum * inv_n;
    pending_.omega_b = w_sum * inv_n;
    pending_.samples = samples;
    pending_.has_post = false;
    pending_.has_vel = false;
    has_pending_ = true;

    if (init_meas_t0_ < 0.0) {
      init_meas_t0_ = t_end;
    }

    const int W = (cfg.vel_window >= 3 && (cfg.vel_window % 2 == 1)) ? cfg.vel_window : 5;
    if (static_cast<int>(buf_.size()) < W) {
      return;
    }

    const int N = static_cast<int>(buf_.size());
    const int win_beg = N - W;
    for (int i = win_beg; i < N; ++i) {
      if (!buf_[i].has_vel) {
        return;
      }
    }

    const int mid = N - (W + 1) / 2;
    double t_mean = 0.0;
    Eigen::Vector3d v_mean = Eigen::Vector3d::Zero();
    for (int i = win_beg; i < N; ++i) {
      t_mean += buf_[i].t_end;
      v_mean += buf_[i].v_b;
    }
    t_mean /= W;
    v_mean /= W;

    double denom = 0.0;
    Eigen::Vector3d numer = Eigen::Vector3d::Zero();
    for (int i = win_beg; i < N; ++i) {
      double tau = buf_[i].t_end - t_mean;
      denom += tau * tau;
      numer += tau * (buf_[i].v_b - v_mean);
    }
    Eigen::Vector3d dv_b = Eigen::Vector3d::Zero();
    if (denom > 1e-6) {
      dv_b = numer / denom;
    }

    Eigen::Vector2d bg_cur = x_.segment<2>(6);
    Eigen::Vector3d bg3(bg_cur.x(), bg_cur.y(), 0.0);
    Eigen::Vector3d a_dyn = dv_b + (buf_[mid].omega_b - bg3).cross(v_mean);

    std::vector<double> t_win(W);
    std::vector<Eigen::Vector3d> f_win(W);
    std::vector<Eigen::Matrix3d> dR_win(W);
    for (int i = 0; i < W; ++i) {
      t_win[i] = buf_[win_beg + i].t_end;
      f_win[i] = buf_[win_beg + i].f_b;
      dR_win[i] = integrateGyroSamples(buf_[win_beg + i].samples, bg_cur);
    }
    cur_g_raw_mid_ = computeMatchedSpecificForce(t_win, f_win, dR_win) - a_dyn;
    cur_mid_idx_ = mid;
    has_cur_grav_ = true;
  }

  // Call right after kf.update_iterated_dyn_share_modified, BEFORE any correction.
  void updateAndCorrect(const Eigen::Matrix3d &R_reg,
                        const Eigen::Vector3d &p_reg,
                        double t_end,
                        Eigen::Matrix3d &R_corr_out,
                        Eigen::Vector3d &g_lock_out,
                        bool &should_lock_grav) {
    R_corr_out = R_reg;
    g_lock_out = g_lock_;
    should_lock_grav = false;

    if (!initialized_ || !has_pending_) {
      return;
    }

    double ds = 0.0;
    if (has_prev_pos_) {
      ds = (p_reg - prev_pos_).norm();
    }
    double dt = pending_.dt;

    StepDiag diag;
    diag.t_end = t_end;
    diag.ds = ds;
    diag.dt = dt;
    diag.omega_xy = pending_.omega_b.head<2>();

    // Phase 1: Dynamic startup t < init_meas_T (accumulate in [init_meas_skip_T, init_meas_T])
    const double elapsed = t_end - init_meas_t0_;
    if (!init_meas_done_) {
      if (elapsed < cfg.init_meas_T) {
        if (elapsed >= cfg.init_meas_skip_T && has_cur_grav_ && cur_mid_idx_ >= 0 &&
            buf_[cur_mid_idx_].has_post) {
          double g_norm = cur_g_raw_mid_.norm();
          double e_norm = std::fabs(g_norm - cfg.g_mag);
          double sig = std::max(0.05, cfg.norm_gate_sigma);
          double gate = std::exp(-0.5 * (e_norm * e_norm) / (sig * sig));
          if (g_norm < 0.5 * cfg.g_mag || g_norm > 1.5 * cfg.g_mag) gate = 0.0;
          diag.gate = gate;
          if (gate > 0.0 && g_norm > 1e-3) {
            init_meas_sum_ += gate * (buf_[cur_mid_idx_].R_post * cur_g_raw_mid_);
            init_meas_R_sum_ += gate * buf_[cur_mid_idx_].R_post;
            init_meas_wsum_ += gate;
            init_meas_cnt_++;
          }
        }
        R_ctf_ = R_reg;
        diag.q_ctf = Eigen::Quaterniond(R_ctf_).normalized();
        last_diag_ = diag;
        writeDiagLogRow(diag);
        pushPosteriorInternal(R_reg, p_reg, t_end);
        return;
      } else {
        if (init_meas_wsum_ >= 1e-3 && init_meas_sum_.norm() > 1e-6) {
          g_w_init_ = init_meas_sum_ / init_meas_wsum_;
          R_init_ = projectSO3(init_meas_R_sum_ / init_meas_wsum_);
          u_w_ref_ = g_w_init_.normalized();
          g_lock_ = -cfg.g_mag * u_w_ref_;
        }
        R_ctf_ = R_reg;
        x_.setZero();
        initCovariance();
        init_meas_done_ = true;
      }
    }

    // Phase 2: t >= 5 s — recompute u_w_ref with current b_xy estimate
    Eigen::Vector3d b_cur3(x_(4), x_(5), 0.0);
    Eigen::Vector3d g_ref_vec = g_w_init_ - R_init_ * b_cur3;
    if (g_ref_vec.norm() > 1e-3) {
      u_w_ref_ = g_ref_vec.normalized();
    }
    g_lock_ = -cfg.g_mag * u_w_ref_;
    g_lock_out = g_lock_;
    should_lock_grav = true;

    Eigen::Matrix3d R_level = minimalLevelRotation(u_w_ref_);

    // Propagate nominal R_ctf using raw gyro minus b_g_hat
    Eigen::Vector2d bg_cur = x_.segment<2>(6);
    Eigen::Matrix3d dR_scan = integrateGyroSamples(pending_.samples, bg_cur);
    Eigen::Matrix3d R_ctf_pred_W = R_ctf_ * dR_scan;

    Eigen::Matrix3d R_ctf_L_in = R_level * R_ctf_pred_W;
    Eigen::Matrix3d R_reg_L = R_level * R_reg;

    // Build dR_mid_to_k = (prod_{j = mid+1}^{N-1} dR_j) * dR_scan
    Eigen::Matrix3d dR_mid_to_k = Eigen::Matrix3d::Identity();
    if (has_cur_grav_ && cur_mid_idx_ >= 0) {
      for (int j = cur_mid_idx_ + 1; j < static_cast<int>(buf_.size()); ++j) {
        dR_mid_to_k = dR_mid_to_k * integrateGyroSamples(buf_[j].samples, bg_cur);
      }
      dR_mid_to_k = dR_mid_to_k * dR_scan;
    }

    Eigen::Matrix3d R_ctf_L_out = R_ctf_L_in;
    Eigen::Matrix3d R_corr_L_out = R_reg_L;
    ekfCoreStep(dt, ds, R_ctf_L_in, R_reg_L, has_cur_grav_, cur_g_raw_mid_, dR_mid_to_k,
                R_ctf_L_out, R_corr_L_out, diag);

    R_ctf_ = R_level.transpose() * R_ctf_L_out;
    R_corr_out = R_level.transpose() * R_corr_L_out;

    // Refresh u_w_ref & g_lock with updated b_xy
    Eigen::Vector3d b_upd3(x_(4), x_(5), 0.0);
    Eigen::Vector3d g_ref_upd = g_w_init_ - R_init_ * b_upd3;
    if (g_ref_upd.norm() > 1e-3) {
      u_w_ref_ = g_ref_upd.normalized();
      g_lock_ = -cfg.g_mag * u_w_ref_;
      g_lock_out = g_lock_;
    }

    diag.q_ctf = Eigen::Quaterniond(R_ctf_).normalized();
    last_diag_ = diag;
    writeDiagLogRow(diag);
    pushPosteriorInternal(R_corr_out, p_reg, t_end);
  }

  bool openDiagLog() {
    if (cfg.diag_log_file.empty()) return false;
    if (diag_log_.is_open()) return true;
    diag_log_.open(cfg.diag_log_file, std::ios::out | std::ios::trunc);
    if (!diag_log_.is_open()) {
      diag_log_open_failed_ = true;
      return false;
    }
    diag_log_ << "t_end,ready,ds,dt,gate,"
              << "dtheta_x,dtheta_y,Theta_x,Theta_y,b_ax,b_ay,b_gx,b_gy,"
              << "P00,P11,P22,P33,P44,P55,P66,P77,P01,"
              << "innov_lx,innov_ly,innov_gx,innov_gy,"
              << "step_x,step_y,drot_deg,full_err_deg,"
              << "q_ctf_x,q_ctf_y,q_ctf_z,q_ctf_w,omega_x,omega_y\n";
    diag_log_ << std::setprecision(12);
    return true;
  }

  void closeDiagLog() {
    if (diag_log_.is_open()) {
      diag_log_.flush();
      diag_log_.close();
    }
  }

 private:
  void pushPosteriorInternal(const Eigen::Matrix3d &R_post,
                             const Eigen::Vector3d &p_post,
                             double t_end) {
    pending_.R_post = R_post;
    pending_.p_post = p_post;
    pending_.has_post = true;
    if (has_prev_pos_ && last_t_end_ > 0.0) {
      double dt_p = t_end - last_t_end_;
      if (dt_p > 1e-3 && dt_p < 1.0) {
        Eigen::Vector3d v_w = (p_post - prev_pos_) / dt_p;
        pending_.v_b = R_post.transpose() * v_w;
        pending_.has_vel = true;
      }
    }
    buf_.push_back(pending_);
    const size_t max_buf = 20;
    while (buf_.size() > max_buf) {
      buf_.pop_front();
    }
    prev_pos_ = p_post;
    has_prev_pos_ = true;
    last_t_end_ = t_end;
    has_pending_ = false;
  }

  void writeDiagLogRow(const StepDiag &d) {
    if (cfg.diag_log_file.empty()) return;
    if (!diag_log_.is_open()) {
      if (diag_log_open_failed_) return;
      if (!openDiagLog()) return;
    }
    diag_log_ << d.t_end << "," << (d.ready ? 1 : 0) << "," << d.ds << "," << d.dt << "," << d.gate
              << "," << d.dtheta.x() << "," << d.dtheta.y()
              << "," << d.Theta.x() << "," << d.Theta.y()
              << "," << d.b_xy.x() << "," << d.b_xy.y()
              << "," << d.b_g.x() << "," << d.b_g.y()
              << "," << d.P_diag(0) << "," << d.P_diag(1) << "," << d.P_diag(2) << "," << d.P_diag(3)
              << "," << d.P_diag(4) << "," << d.P_diag(5) << "," << d.P_diag(6) << "," << d.P_diag(7)
              << "," << d.P01
              << "," << d.innov_l.x() << "," << d.innov_l.y()
              << "," << d.innov_g.x() << "," << d.innov_g.y()
              << "," << d.step.x() << "," << d.step.y()
              << "," << d.drot_deg << "," << d.full_err_deg
              << "," << d.q_ctf.x() << "," << d.q_ctf.y() << "," << d.q_ctf.z() << "," << d.q_ctf.w()
              << "," << d.omega_xy.x() << "," << d.omega_xy.y() << "\n";
    diag_log_.flush();
  }

  bool initialized_ = false;
  bool init_meas_done_ = false;
  double init_meas_t0_ = -1.0;
  Eigen::Vector3d init_meas_sum_ = Eigen::Vector3d::Zero();
  Eigen::Matrix3d init_meas_R_sum_ = Eigen::Matrix3d::Zero();
  double init_meas_wsum_ = 0.0;
  int init_meas_cnt_ = 0;

  Eigen::Vector3d g_w_init_ = Eigen::Vector3d(0.0, 0.0, 9.81);
  Eigen::Matrix3d R_init_ = Eigen::Matrix3d::Identity();
  Eigen::Vector3d u_w_ref_ = Eigen::Vector3d(0.0, 0.0, 1.0);
  Eigen::Vector3d g_lock_ = Eigen::Vector3d(0.0, 0.0, -9.81);

  Eigen::Matrix3d R_ctf_ = Eigen::Matrix3d::Identity();
  bool has_prev_pos_ = false;
  Eigen::Vector3d prev_pos_ = Eigen::Vector3d::Zero();
  double last_t_end_ = -1.0;

  Eigen::Matrix<double, 8, 1> x_ = Eigen::Matrix<double, 8, 1>::Zero();
  Eigen::Matrix<double, 8, 8> P_ = Eigen::Matrix<double, 8, 8>::Zero();

  std::deque<ScanRecord> buf_;
  bool has_pending_ = false;
  ScanRecord pending_;
  bool has_cur_grav_ = false;
  Eigen::Vector3d cur_g_raw_mid_ = Eigen::Vector3d::Zero();
  int cur_mid_idx_ = -1;
  StepDiag last_diag_;

  std::ofstream diag_log_;
  bool diag_log_open_failed_ = false;
};

#endif  // CTF_TILT_FILTER_HPP
