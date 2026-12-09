#ifndef IE_GRAVITY_OBS_HPP
#define IE_GRAVITY_OBS_HPP

#include <algorithm>
#include <cmath>
#include <deque>
#include <fstream>
#include <iomanip>
#include <string>
#include <vector>
#include <Eigen/Core>
#include <Eigen/Geometry>
#include <sensor_msgs/Imu.h>
#include "vag_gravity_anchor.hpp"

struct IeConfig {
  bool enable = false;
  bool no_theta = false;
  bool map_level = false;
  double map_level_L0 = 50.0;
  int vel_window = 7;
  double norm_gate_sigma = 0.6;
  double sigma_vsm_deg = 0.3182;      // Beltway1 W=7 matched 1-axis RMS = 0.45005 / sqrt(2)
  double sigma_gz = 0.30;             // m/s^2 vertical gravity obs std
  double grav_start_T = 1.0;          // s: start gravity obs at t >= 1.0 s
  double ba_freeze_T = 5.0;           // s: freeze b_a on [0, 5.0] s
  bool init_relevel = true;           // IE-2: dynamic-start re-leveling at t = init_relevel_T
  double init_relevel_T = 5.0;        // s: accumulation end & re-leveling trigger time
  double init_static_disp_m = 0.05;   // m: [0, 1]s LiDAR displacement ||p_M(1)-p_M(0)|| < 0.05
  double init_static_vel_mps = 0.10;  // m/s: [0, 1]s max ||v|| < 0.10
  double init_static_gyr_deg_s = 0.5; // deg/s: [0, 1]s window ||mean_gyr|| < 0.5
  double q_theta_deg2_per_m = 0.0025; // deg^2/m -> 7.6154e-7 rad^2/m
  double v_static_thresh = 0.05;      // m/s: Q_theta = 0 when ||v|| < v_static_thresh
  double gyr_cov = 1.9039e-9;         // continuous PSD (rad^2/s)
  double acc_cov = 0.25;              // continuous PSD (m^2/s^3), sigma_a = 0.5 m/s^{3/2}
  double b_gyr_cov_xy = 1.4e-12;      // continuous PSD (rad^2/s^3), horizontal
  double b_gyr_cov_z = 3.92e-14;      // continuous PSD (rad^2/s^3), vertical
  double b_acc_cov = 3.208e-9;        // continuous PSD (m^2/s^5)
  double init_sigma_rot_xy_deg = 2.0;
  double init_sigma_theta_deg = 2.0;
  double init_sigma_ba_mg = 0.51;
  double init_sigma_bg_static_dph = 30.0;
  double init_sigma_bg_dynamic_dph = 300.0;
  double g_mag = 9.81;
  double output_smooth_L = 50.0;      // IE-3: output-only Theta LPF length scale (m)
  std::string raw_traj_file = "";     // IE-3: optional unsmoothed trajectory_raw.tum path
  std::string diag_log_file = "";
};

class IeGravityObs {
public:
  struct ScanRecord {
    double t_end = 0.0;
    double t_mid = 0.0;
    double dt = 0.1;
    Eigen::Vector3d f_b = Eigen::Vector3d(0.0, 0.0, 9.81);
    Eigen::Vector3d omega_b = Eigen::Vector3d::Zero();
    Eigen::Matrix3d dR_gyro = Eigen::Matrix3d::Identity();
    Eigen::Matrix3d R_map_body = Eigen::Matrix3d::Identity();
    Eigen::Matrix3d R_map_body_mid = Eigen::Matrix3d::Identity();
    Eigen::Vector3d t_M = Eigen::Vector3d::Zero();
    Eigen::Vector3d v_b = Eigen::Vector3d::Zero();
    bool has_post = false;
    bool has_vel = false;
  };

  static Eigen::Vector3d logSO3(const Eigen::Matrix3d &R) {
    const double tr = std::max(-1.0, std::min(3.0, R.trace()));
    const double cos_ang = std::max(-1.0, std::min(1.0, 0.5 * (tr - 1.0)));
    const double ang = std::acos(cos_ang);
    if (ang < 1e-7) {
      const Eigen::Vector3d v(R(2, 1) - R(1, 2),
                              R(0, 2) - R(2, 0),
                              R(1, 0) - R(0, 1));
      return 0.5 * v * (1.0 + ang * ang / 6.0);
    }
    if (M_PI - ang < 1e-6) {
      Eigen::AngleAxisd aa(R);
      return aa.axis() * aa.angle();
    }
    const double factor = ang / (2.0 * std::sin(ang));
    return factor * Eigen::Vector3d(R(2, 1) - R(1, 2),
                                    R(0, 2) - R(2, 0),
                                    R(1, 0) - R(0, 1));
  }

  IeConfig cfg;

  void reset() {
    buf_.clear();
    has_pending_ = false;
    ready_ = false;
    last_t_end_ = -1.0;
    t0_ = -1.0;
    cur_gate_ = 0.0;
    z_k_ = Eigen::Vector3d(0.0, 0.0, cfg.g_mag);
    H_ba_k_ = Eigen::Matrix3d::Identity();
    last_omega_b_.setZero();
    last_a_dyn_.setZero();
    init_static_decided_ = false;
    init_is_static_ = false;
    init_static_n_samples_ = 0;
    init_static_gyr_sum_.setZero();
    last_init_imu_stamp_ = -1e18;
    init_has_pM0_ = false;
    init_pM0_.setZero();
    init_pM_last_.setZero();
    init_max_vel_ = 0.0;
    init_static_event_pending_ = false;
    init_relevel_done_ = !cfg.init_relevel;
    init_relevel_trigger_ = false;
    init_meas_sum_.setZero();
    init_meas_wsum_ = 0.0;
    init_meas_cnt_ = 0;
  }

  void setStartTime(double t0) {
    if (t0_ < 0.0) t0_ = t0;
  }

  int effectiveVelWindow() const {
    int w = cfg.vel_window;
    if (w < 3) return 3;
    if (w > 9) return 9;
    if (w % 2 == 0) return w + 1;
    return w;
  }

  bool isReady() const { return ready_; }
  double currentGate() const { return cur_gate_; }
  const Eigen::Vector3d &zK() const { return z_k_; }
  const Eigen::Matrix3d &HBaK() const { return H_ba_k_; }
  const Eigen::Vector3d &lastOmegaB() const { return last_omega_b_; }
  const Eigen::Vector3d &lastAdyn() const { return last_a_dyn_; }
  bool isInitStaticDecided() const { return init_static_decided_; }
  Eigen::Vector3d initStaticMeanGyr() const {
    return (init_static_n_samples_ > 0)
        ? Eigen::Vector3d(init_static_gyr_sum_ / static_cast<double>(init_static_n_samples_))
        : Eigen::Vector3d(Eigen::Vector3d::Zero());
  }
  double elapsedAt(double t_end) const { return (t0_ > 0.0) ? (t_end - t0_) : 0.0; }

  void observeInitImu(const std::deque<sensor_msgs::Imu::ConstPtr> &imus, double t0) {
    if (init_static_decided_ || imus.empty()) return;
    if (t0_ < 0.0 && t0 > 0.0) t0_ = t0;
    if (t0_ < 0.0) return;
    for (const auto &imu : imus) {
      const double ts = imu->header.stamp.toSec();
      if (ts <= last_init_imu_stamp_) continue;
      const double dt0 = ts - t0_;
      if (dt0 < -0.05 || dt0 > cfg.grav_start_T) continue;
      init_static_gyr_sum_ += Eigen::Vector3d(imu->angular_velocity.x,
                                              imu->angular_velocity.y,
                                              imu->angular_velocity.z);
      init_static_n_samples_++;
      last_init_imu_stamp_ = ts;
    }
  }

  void observeInitKinematics(const Eigen::Vector3d &p_M, const Eigen::Vector3d &vel, double elapsed_s) {
    if (init_static_decided_) return;
    if (elapsed_s > cfg.grav_start_T + 0.05) return;
    if (!init_has_pM0_) {
      init_pM0_ = p_M;
      init_has_pM0_ = true;
    }
    init_pM_last_ = p_M;
    const double vn = vel.norm();
    if (vn > init_max_vel_) init_max_vel_ = vn;
  }

  bool isThetaFrozen() const {
    return cfg.init_relevel && init_static_decided_ && !init_is_static_ && !init_relevel_done_;
  }

  bool consumeStaticDecisionEvent(bool &is_static_out, double &disp_m_out, double &max_vel_out, double &mean_gyr_dps_out, int &n_samp_out) {
    if (!init_static_event_pending_) return false;
    init_static_event_pending_ = false;
    is_static_out = init_is_static_;
    disp_m_out = init_has_pM0_ ? (init_pM_last_ - init_pM0_).norm() : 0.0;
    max_vel_out = init_max_vel_;
    const Eigen::Vector3d mg = (init_static_n_samples_ > 0)
        ? Eigen::Vector3d(init_static_gyr_sum_ / static_cast<double>(init_static_n_samples_))
        : Eigen::Vector3d(Eigen::Vector3d::Zero());
    mean_gyr_dps_out = mg.norm() * (180.0 / M_PI);
    n_samp_out = init_static_n_samples_;
    return true;
  }

  bool consumeInitRelevelTrigger() {
    if (!init_relevel_trigger_) return false;
    init_relevel_trigger_ = false;
    return true;
  }

  bool hasValidInitMeas() const {
    return (init_meas_wsum_ >= 1e-3) && (init_meas_sum_.norm() > 1e-6);
  }

  Eigen::Vector3d initMeasUp() const {
    return (init_meas_wsum_ >= 1e-3 && init_meas_sum_.norm() > 1e-6)
        ? Eigen::Vector3d(init_meas_sum_.normalized())
        : Eigen::Vector3d(0.0, 0.0, 1.0);
  }

  double initRelevelSigma2() const {
    const double deg2rad = M_PI / 180.0;
    const double dph2rads = deg2rad / 3600.0;
    const double sigma_vsm_rad = cfg.sigma_vsm_deg * deg2rad;
    const double sigma_ba_0 = cfg.init_sigma_ba_mg * 9.81e-3;
    const double sigma_bg_0 = cfg.init_sigma_bg_dynamic_dph * dph2rads;
    const double term_obs = (static_cast<double>(effectiveVelWindow()) * sigma_vsm_rad * sigma_vsm_rad)
                            / std::max(init_meas_wsum_, 1.0);
    const double ba_rad = sigma_ba_0 / std::max(cfg.g_mag, 1e-3);
    const double bg_rad = sigma_bg_0 * std::max(0.0, (cfg.init_relevel_T - 1.0) * 0.5);
    return term_obs + ba_rad * ba_rad + bg_rad * bg_rad;
  }

  int initMeasCount() const { return init_meas_cnt_; }
  double initMeasWsum() const { return init_meas_wsum_; }
  bool initIsStatic() const { return init_is_static_; }
  bool initRelevelDone() const { return init_relevel_done_; }

  void prepareScan(const std::deque<sensor_msgs::Imu::ConstPtr> &imus,
                   const Eigen::Vector3d &bg,
                   double t_beg,
                   double t_end) {
    ready_ = false;
    cur_gate_ = 0.0;
    if (imus.empty()) return;
    if (t0_ < 0.0) t0_ = t_beg;

    Eigen::Vector3d f_sum = Eigen::Vector3d::Zero();
    Eigen::Vector3d w_sum = Eigen::Vector3d::Zero();
    Eigen::Matrix3d dR = Eigen::Matrix3d::Identity();
    const size_t n_imu = imus.size();

    for (size_t i = 0; i < n_imu; ++i) {
      Eigen::Vector3d acc_i(imus[i]->linear_acceleration.x,
                            imus[i]->linear_acceleration.y,
                            imus[i]->linear_acceleration.z);
      Eigen::Vector3d gyr_i(imus[i]->angular_velocity.x - bg(0),
                            imus[i]->angular_velocity.y - bg(1),
                            imus[i]->angular_velocity.z - bg(2));
      f_sum += acc_i;  // acc_scale = 1.0 fixed (Carbon #6)
      w_sum += gyr_i;
      if (i + 1 < n_imu) {
        double dt_i = imus[i + 1]->header.stamp.toSec() - imus[i]->header.stamp.toSec();
        if (dt_i > 0.0 && dt_i < 0.05) {
          Eigen::Vector3d gyr_next(imus[i + 1]->angular_velocity.x - bg(0),
                                   imus[i + 1]->angular_velocity.y - bg(1),
                                   imus[i + 1]->angular_velocity.z - bg(2));
          Eigen::Vector3d w_mid = 0.5 * (gyr_i + gyr_next);
          dR = dR * VagGravityAnchor::expSO3(w_mid * dt_i);
        }
      }
    }

    pending_ = ScanRecord();
    pending_.t_end = t_end;
    pending_.dt = (last_t_end_ > 0.0 && t_end > last_t_end_)
                      ? (t_end - last_t_end_)
                      : std::max(0.01, t_end - t_beg);
    pending_.f_b = f_sum / static_cast<double>(n_imu);
    pending_.omega_b = w_sum / static_cast<double>(n_imu);
    pending_.dR_gyro = dR;
    pending_.has_post = false;
    pending_.has_vel = false;
    has_pending_ = true;
    last_omega_b_ = pending_.omega_b;

    const double elapsed = t_end - t0_;
    if (!init_static_decided_ && elapsed >= cfg.grav_start_T) {
      init_static_decided_ = true;
      init_static_event_pending_ = true;
      const double disp_m = init_has_pM0_ ? (init_pM_last_ - init_pM0_).norm() : 0.0;
      const Eigen::Vector3d mean_gyr = initStaticMeanGyr();
      const double gyr_thresh_rad = cfg.init_static_gyr_deg_s * (M_PI / 180.0);
      init_is_static_ = (init_static_n_samples_ > 0) &&
                        (disp_m < cfg.init_static_disp_m) &&
                        (init_max_vel_ < cfg.init_static_vel_mps) &&
                        (mean_gyr.norm() < gyr_thresh_rad);
      if (init_is_static_ || !cfg.init_relevel) {
        init_relevel_done_ = true;
      }
    }

    const int W = effectiveVelWindow();
    if (static_cast<int>(buf_.size()) < W) return;

    const int N = static_cast<int>(buf_.size());
    const int win_beg = N - W;
    const int win_end = N;
    for (int i = win_beg; i < win_end; ++i) {
      if (!buf_[i].has_vel) return;
    }

    const int mid = N - (W + 1) / 2;
    const int half = W / 2;

    double t_mean = 0.0;
    Eigen::Vector3d v_mean = Eigen::Vector3d::Zero();
    for (int i = win_beg; i < win_end; ++i) {
      t_mean += buf_[i].t_mid;
      v_mean += buf_[i].v_b;
    }
    t_mean /= W;
    v_mean /= W;

    double denom = 0.0;
    Eigen::Vector3d numer = Eigen::Vector3d::Zero();
    for (int i = win_beg; i < win_end; ++i) {
      double tau = buf_[i].t_mid - t_mean;
      denom += tau * tau;
      numer += tau * (buf_[i].v_b - v_mean);
    }
    Eigen::Vector3d dv_b = (denom > 1e-6) ? Eigen::Vector3d(numer / denom) : Eigen::Vector3d(Eigen::Vector3d::Zero());
    Eigen::Vector3d a_dyn = dv_b + buf_[mid].omega_b.cross(v_mean);
    last_a_dyn_ = a_dyn;

    std::vector<double> t_win(W);
    std::vector<Eigen::Vector3d> f_win(W);
    std::vector<Eigen::Matrix3d> dR_win(W);
    std::vector<Eigen::Matrix3d> dR_half(W);
    for (int i = 0; i < W; ++i) {
      t_win[i] = buf_[win_beg + i].t_mid;
      f_win[i] = buf_[win_beg + i].f_b;
      dR_win[i] = buf_[win_beg + i].dR_gyro;
      dR_half[i] = VagGravityAnchor::expSO3(0.5 * logSO3(dR_win[i]));
    }
    const std::vector<double> w_k = VagGravityAnchor::matchedKernelWeights(t_win);

    // dR_mid[j] rotates a vector from midpoint body frame B(t_j^mid) into B(t_mid^mid)
    std::vector<Eigen::Matrix3d> dR_mid(W, Eigen::Matrix3d::Identity());
    {
      Eigen::Matrix3d R_rel = dR_half[half];
      for (int step = 1; step <= half; ++step) {
        int k = half + step;
        dR_mid[k] = R_rel * dR_half[k];
        R_rel = R_rel * dR_win[k];
      }
      R_rel = dR_half[half];
      for (int step = 1; step <= half; ++step) {
        int k = half - step;
        dR_mid[k] = (dR_half[k] * R_rel).transpose();
        R_rel = dR_win[k] * R_rel;
      }
    }

    Eigen::Vector3d f_matched_mid = Eigen::Vector3d::Zero();
    Eigen::Matrix3d H_ba_mid = Eigen::Matrix3d::Zero();
    for (int j = 0; j < W; ++j) {
      f_matched_mid += w_k[j] * (dR_mid[j] * f_win[j]);
      H_ba_mid += w_k[j] * dR_mid[j];
    }
    Eigen::Vector3d g_raw_mid = f_matched_mid - a_dyn;

    // Forward gyro propagation from midpoint of buf_[mid] to current scan end t_k (PRELOCK_IE3 B2)
    Eigen::Matrix3d dR_fwd = dR_half[half];
    for (int i = mid + 1; i < N; ++i) {
      dR_fwd = dR_fwd * buf_[i].dR_gyro;
    }
    dR_fwd = dR_fwd * pending_.dR_gyro;

    z_k_ = dR_fwd.transpose() * g_raw_mid;
    H_ba_k_ = dR_fwd.transpose() * H_ba_mid;

    double g_norm = g_raw_mid.norm();
    double e_norm = std::fabs(g_norm - cfg.g_mag);
    double sig = std::max(0.05, cfg.norm_gate_sigma);
    double gate = std::exp(-0.5 * (e_norm * e_norm) / (sig * sig));
    if (g_norm < 0.5 * cfg.g_mag || g_norm > 1.5 * cfg.g_mag) {
      gate = 0.0;
    }
    cur_gate_ = gate;
    if (cfg.init_relevel && !init_relevel_done_) {
      if (elapsed < cfg.init_relevel_T) {
        if (elapsed >= cfg.grav_start_T && gate > 1e-4 && g_norm > 1e-3 && buf_[mid].has_post) {
          // Theta is strictly frozen to 0 on t < T_init, so R_map_body_mid == R(t_mid^mid)
          init_meas_sum_ += gate * (buf_[mid].R_map_body_mid * g_raw_mid);
          init_meas_wsum_ += gate;
          init_meas_cnt_++;
        }
        ready_ = false;
        return;
      } else {
        init_relevel_trigger_ = true;
        init_relevel_done_ = true;
      }
    }
    ready_ = (elapsed >= cfg.grav_start_T) && (gate > 1e-4);
  }

  void pushPosterior(const Eigen::Matrix3d &R_map_body,
                     const Eigen::Vector3d &t_M,
                     double t_end) {
    if (!has_pending_) return;
    pending_.R_map_body = R_map_body;
    pending_.R_map_body_mid = R_map_body;
    pending_.t_M = t_M;
    pending_.t_end = t_end;
    pending_.t_mid = t_end - 0.5 * pending_.dt;
    pending_.has_post = true;

    if (!buf_.empty() && buf_.back().has_post) {
      double dt = t_end - buf_.back().t_end;
      if (dt > 1e-3 && dt < 1.0) {
        // PRELOCK_IE3 B2: project dp_m/dt into midpoint body frame R_mid = R_prev * Exp(0.5 * log(R_prev^T * R_end))
        const Eigen::Matrix3d &R_prev = buf_.back().R_map_body;
        const Eigen::Matrix3d R_mid = R_prev * VagGravityAnchor::expSO3(0.5 * logSO3(R_prev.transpose() * R_map_body));
        pending_.R_map_body_mid = R_mid;
        pending_.t_mid = 0.5 * (buf_.back().t_end + t_end);
        Eigen::Vector3d dp_m = t_M - buf_.back().t_M;
        pending_.v_b = R_mid.transpose() * (dp_m / dt);
        pending_.has_vel = true;
      }
    }

    buf_.push_back(pending_);
    const size_t max_buf = static_cast<size_t>(effectiveVelWindow() + 1);
    while (buf_.size() > max_buf) {
      buf_.pop_front();
    }
    last_t_end_ = t_end;
    has_pending_ = false;
  }

  bool openDiagLog() {
    if (diag_log_.is_open()) diag_log_.close();
    diag_open_failed_ = false;
    if (cfg.diag_log_file.empty()) return true;
    diag_log_.open(cfg.diag_log_file, std::ios::out | std::ios::trunc);
    if (!diag_log_.is_open()) {
      diag_open_failed_ = true;
      return false;
    }
    diag_log_ << "t_end,elapsed_s,ready,ba_frozen,gate,effct_feat_num,"
              << "theta_x,theta_y,"
              << "p_W_x,p_W_y,p_W_z,"
              << "t_M_x,t_M_y,t_M_z,"
              << "q_x,q_y,q_z,q_w,"
              << "v_x,v_y,v_z,"
              << "b_gx,b_gy,b_gz,"
              << "b_ax,b_ay,b_az";
    for (int i = 0; i < 23; ++i) diag_log_ << ",P_" << i;
    diag_log_ << ",P_rot_34,P_rot_35,P_rot_45,"
              << "omega_x,omega_y,omega_z,"
              << "innov_pre_x,innov_pre_y,innov_pre_z,"
              << "innov_post_x,innov_post_y,innov_post_z,"
              << "z_gx,z_gy,z_gz,ds,theta_out_x,theta_out_y,p_W_raw_x,p_W_raw_y,p_W_raw_z\n";
    diag_log_ << std::setprecision(17);
    diag_log_.flush();
    return true;
  }

  void closeDiagLog() {
    if (diag_log_.is_open()) {
      diag_log_.flush();
      diag_log_.close();
    }
  }

  void writeDiagRow(double t_end,
                    double elapsed_s,
                    bool ba_frozen,
                    int effct_feat_num,
                    const Eigen::Vector2d &theta,
                    const Eigen::Vector3d &p_W,
                    const Eigen::Vector3d &t_M,
                    const Eigen::Quaterniond &q_rot,
                    const Eigen::Vector3d &vel,
                    const Eigen::Vector3d &bg,
                    const Eigen::Vector3d &ba,
                    const Eigen::Matrix<double, 23, 23> &P,
                    const Eigen::Vector3d &innov_pre,
                    const Eigen::Vector3d &innov_post,
                    double ds,
                    const Eigen::Vector2d &theta_out = Eigen::Vector2d::Zero(),
                    const Eigen::Vector3d &p_W_raw = Eigen::Vector3d::Zero()) {
    if (cfg.diag_log_file.empty()) return;
    if (!diag_log_.is_open()) {
      if (diag_open_failed_ || !openDiagLog()) return;
    }
    diag_log_ << t_end << "," << elapsed_s << "," << (ready_ ? 1 : 0) << ","
              << (ba_frozen ? 1 : 0) << "," << cur_gate_ << "," << effct_feat_num << ","
              << theta(0) << "," << theta(1) << ","
              << p_W(0) << "," << p_W(1) << "," << p_W(2) << ","
              << t_M(0) << "," << t_M(1) << "," << t_M(2) << ","
              << q_rot.x() << "," << q_rot.y() << "," << q_rot.z() << "," << q_rot.w() << ","
              << vel(0) << "," << vel(1) << "," << vel(2) << ","
              << bg(0) << "," << bg(1) << "," << bg(2) << ","
              << ba(0) << "," << ba(1) << "," << ba(2);
    for (int i = 0; i < 23; ++i) diag_log_ << "," << P(i, i);
    diag_log_ << "," << P(3, 4) << "," << P(3, 5) << "," << P(4, 5) << ","
              << last_omega_b_(0) << "," << last_omega_b_(1) << "," << last_omega_b_(2) << ","
              << innov_pre(0) << "," << innov_pre(1) << "," << innov_pre(2) << ","
              << innov_post(0) << "," << innov_post(1) << "," << innov_post(2) << ","
              << z_k_(0) << "," << z_k_(1) << "," << z_k_(2) << "," << ds << ","
              << theta_out(0) << "," << theta_out(1) << ","
              << p_W_raw(0) << "," << p_W_raw(1) << "," << p_W_raw(2) << "\n";
    diag_log_.flush();
  }

private:
  std::deque<ScanRecord> buf_;
  ScanRecord pending_;
  bool has_pending_ = false;
  bool ready_ = false;
  double last_t_end_ = -1.0;
  double t0_ = -1.0;
  double cur_gate_ = 0.0;
  Eigen::Vector3d z_k_ = Eigen::Vector3d(0.0, 0.0, 9.81);
  Eigen::Matrix3d H_ba_k_ = Eigen::Matrix3d::Identity();
  Eigen::Vector3d last_omega_b_ = Eigen::Vector3d::Zero();
  Eigen::Vector3d last_a_dyn_ = Eigen::Vector3d::Zero();
  bool init_static_decided_ = false;
  bool init_is_static_ = false;
  int init_static_n_samples_ = 0;
  Eigen::Vector3d init_static_gyr_sum_ = Eigen::Vector3d::Zero();
  double last_init_imu_stamp_ = -1e18;
  bool init_has_pM0_ = false;
  Eigen::Vector3d init_pM0_ = Eigen::Vector3d::Zero();
  Eigen::Vector3d init_pM_last_ = Eigen::Vector3d::Zero();
  double init_max_vel_ = 0.0;
  bool init_static_event_pending_ = false;
  bool init_relevel_done_ = true;
  bool init_relevel_trigger_ = false;
  Eigen::Vector3d init_meas_sum_ = Eigen::Vector3d::Zero();
  double init_meas_wsum_ = 0.0;
  int init_meas_cnt_ = 0;
  std::ofstream diag_log_;
  bool diag_open_failed_ = false;
};

#endif  // IE_GRAVITY_OBS_HPP
