#ifndef IE_GRAVITY_OBS_HPP
#define IE_GRAVITY_OBS_HPP

#include <algorithm>
#include <cmath>
#include <deque>
#include <fstream>
#include <iomanip>
#include <limits>
#include <string>
#include <vector>
#include <Eigen/Core>
#include <Eigen/Eigenvalues>
#include <Eigen/Geometry>
#include <sensor_msgs/Imu.h>
#include "vag_gravity_anchor.hpp"

struct IeConfig {
  bool enable = false;
  bool no_theta = false;
  double latitude_deg = std::numeric_limits<double>::quiet_NaN();  // REQUIRED when enable=true
  bool has_warm_bg = false;
  Eigen::Vector3d warm_bg_rad_s = Eigen::Vector3d::Zero();
  double warm_sigma_dph = 15.0;       // total warm-start bg std (deg/h), kappa=0
  bool cold_start = false;            // stress-test option: 300 dph prior, static detector off
  int vel_window = 7;
  double norm_gate_sigma = 0.6;
  double sigma_vsm_deg = 0.3182;      // Beltway1 W=7 matched 1-axis RMS = 0.45005 / sqrt(2)
  double sigma_gz = 0.30;             // m/s^2 vertical gravity obs std
  double q_theta_deg2_per_m = 0.0025; // deg^2/m -> 7.6154e-7 rad^2/m
  double v_static_thresh = 0.05;      // m/s: Q_theta = 0 when ||v|| < v_static_thresh
  double gyr_cov = 1.9039e-9;         // continuous PSD (rad^2/s)
  double acc_cov = 0.25;              // continuous PSD (m^2/s^3), sigma_a = 0.5 m/s^{3/2}
  double b_gyr_cov_xy = 1.4e-12;      // continuous PSD (rad^2/s^3), horizontal
  double b_gyr_cov_z = 3.92e-14;      // continuous PSD (rad^2/s^3), vertical
  double b_acc_cov = 3.208e-9;        // continuous PSD (m^2/s^5)
  double init_sigma_common_deg = 3.0; // common-mode tilt prior sigma_c (deg)
  double init_sigma_rot_xy_deg = 0.1; // independent horizontal rot prior (deg)
  double init_sigma_ba_mg = 0.51;     // initial ba prior (mg): 0.51 (M), 5.196 (E)
  double g_mag = 9.81;
  std::string diag_log_file = "";
  // Experimental IEV3-D3/D4/V4C runtime switch (default "none" = bit-exact IE-v2):
  //   none | C2 | F1 | F2 | F1F2 | F4a | F4b | ATMM
  std::string v3_variant = "none";
  int v3_tilt_mode = 0;               // 0=none(IE-v2), 1=C2, 2=F2, 3=ATMM(C1+Schur-cond+provenance)
  bool v3_map_frame_insert = false;   // true for F1 and F1F2
  bool v3_write_trans = false;        // true for F4a and F4b (map-write transition of Theta)
  bool v3_no_q_theta = false;         // true for F4b and ATMM (delete Q_theta and v_static gate)
  bool v3_atmm = false;               // true for ATMM (Anchored Tilt-Manifold Map Management)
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
    Eigen::Matrix3d dR_head_half = Eigen::Matrix3d::Identity();
    Eigen::Matrix3d dR_tail_half = Eigen::Matrix3d::Identity();
    Eigen::Matrix3d R_map_body = Eigen::Matrix3d::Identity();
    Eigen::Matrix3d R_mid = Eigen::Matrix3d::Identity();
    Eigen::Vector3d t_M = Eigen::Vector3d::Zero();
    Eigen::Vector3d v_b = Eigen::Vector3d::Zero();
    bool has_post = false;
    bool has_vel = false;
  };

  IeConfig cfg;

  static Eigen::Vector3d logSO3(const Eigen::Matrix3d &R) {
    const double c = std::max(-1.0, std::min(1.0, 0.5 * (R.trace() - 1.0)));
    const double ang = std::acos(c);
    if (ang < 1e-8) {
      return 0.5 * Eigen::Vector3d(R(2, 1) - R(1, 2),
                                   R(0, 2) - R(2, 0),
                                   R(1, 0) - R(0, 1));
    }
    Eigen::AngleAxisd aa(R);
    return aa.angle() * aa.axis();
  }

  void reset() {
    buf_.clear();
    has_pending_ = false;
    ready_ = false;
    last_t_end_ = -1.0;
    t0_ = -1.0;
    has_last_imu_ = false;
    last_imu_t_ = -1.0;
    last_imu_acc_.setZero();
    last_imu_gyr_.setZero();
    cur_gate_ = 0.0;
    z_k_ = Eigen::Vector3d(0.0, 0.0, cfg.g_mag);
    H_ba_k_ = Eigen::Matrix3d::Identity();
    last_omega_b_.setZero();
    last_a_dyn_.setZero();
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
  const Eigen::Vector3d &lastADyn() const { return last_a_dyn_; }
  double elapsedAt(double t_end) const { return (t0_ > 0.0) ? (t_end - t0_) : 0.0; }

  // IE-v2 (T3): B2 window rotation integration subtracts R_W^T * omega_E,W
  void prepareScan(const std::deque<sensor_msgs::Imu::ConstPtr> &imus,
                   const Eigen::Vector3d &bg,
                   const Eigen::Matrix3d &R_W_start,
                   const Eigen::Vector3d &omega_E_W,
                   double t_beg,
                   double t_end) {
    ready_ = false;
    cur_gate_ = 0.0;
    if (imus.empty()) return;
    if (t0_ < 0.0) t0_ = t_beg;

    const double t_start = (last_t_end_ > 0.0 && t_end > last_t_end_) ? last_t_end_ : t_beg;
    const double t_mid = 0.5 * (t_start + t_end);

    Eigen::Vector3d f_int = Eigen::Vector3d::Zero();
    Eigen::Vector3d w_int = Eigen::Vector3d::Zero();
    double dt_int = 0.0;
    Eigen::Matrix3d dR_head = Eigen::Matrix3d::Identity();
    Eigen::Matrix3d dR_tail = Eigen::Matrix3d::Identity();
    Eigen::Matrix3d R_scan_cur = R_W_start;

    auto integrate_trap = [&](double t_a, const Eigen::Vector3d &f_a, const Eigen::Vector3d &w_a_raw,
                              double t_b, const Eigen::Vector3d &f_b_v, const Eigen::Vector3d &w_b_raw) {
      if (t_b <= t_a) return;
      const double s0 = std::max(t_a, t_start);
      const double s1 = std::min(t_b, t_end);
      if (s1 <= s0 || (s1 - s0) > 0.05) return;
      const double inv_span = 1.0 / (t_b - t_a);
      const double u0 = (s0 - t_a) * inv_span;
      const double u1 = (s1 - t_a) * inv_span;
      const Eigen::Vector3d f0 = f_a + u0 * (f_b_v - f_a);
      const Eigen::Vector3d f1 = f_a + u1 * (f_b_v - f_a);
      const Eigen::Vector3d w0_raw = w_a_raw + u0 * (w_b_raw - w_a_raw);
      const Eigen::Vector3d w1_raw = w_a_raw + u1 * (w_b_raw - w_a_raw);

      const Eigen::Vector3d wE_b = R_scan_cur.transpose() * omega_E_W;
      const Eigen::Vector3d w0 = w0_raw - bg - wE_b;
      const Eigen::Vector3d w1 = w1_raw - bg - wE_b;

      const double ds = s1 - s0;
      f_int += 0.5 * (f0 + f1) * ds;
      w_int += 0.5 * (w0 + w1) * ds;
      dt_int += ds;

      Eigen::Matrix3d dR_step;
      if (s1 <= t_mid) {
        dR_step = VagGravityAnchor::expSO3(0.5 * (w0 + w1) * ds);
        dR_head = dR_head * dR_step;
      } else if (s0 >= t_mid) {
        dR_step = VagGravityAnchor::expSO3(0.5 * (w0 + w1) * ds);
        dR_tail = dR_tail * dR_step;
      } else {
        const double frac = (t_mid - s0) / ds;
        const Eigen::Vector3d wm = w0 + frac * (w1 - w0);
        const Eigen::Matrix3d dR_h = VagGravityAnchor::expSO3(0.5 * (w0 + wm) * (t_mid - s0));
        const Eigen::Matrix3d dR_t = VagGravityAnchor::expSO3(0.5 * (wm + w1) * (s1 - t_mid));
        dR_head = dR_head * dR_h;
        dR_tail = dR_tail * dR_t;
        dR_step = dR_h * dR_t;
      }
      R_scan_cur = R_scan_cur * dR_step;
    };

    const size_t n_imu = imus.size();
    Eigen::Vector3d f_sum = Eigen::Vector3d::Zero();
    Eigen::Vector3d w_raw_sum = Eigen::Vector3d::Zero();

    const double t_first = imus.front()->header.stamp.toSec();
    const Eigen::Vector3d f_first(imus.front()->linear_acceleration.x,
                                  imus.front()->linear_acceleration.y,
                                  imus.front()->linear_acceleration.z);
    const Eigen::Vector3d w_first_raw(imus.front()->angular_velocity.x,
                                      imus.front()->angular_velocity.y,
                                      imus.front()->angular_velocity.z);
    if (has_last_imu_ && last_imu_t_ < t_first && (t_first - last_imu_t_) < 0.05) {
      integrate_trap(last_imu_t_, last_imu_acc_, last_imu_gyr_, t_first, f_first, w_first_raw);
    } else if (t_start < t_first) {
      integrate_trap(t_start, f_first, w_first_raw, t_first, f_first, w_first_raw);
    }

    for (size_t i = 0; i < n_imu; ++i) {
      const Eigen::Vector3d acc_i(imus[i]->linear_acceleration.x,
                                  imus[i]->linear_acceleration.y,
                                  imus[i]->linear_acceleration.z);
      const Eigen::Vector3d gyr_i_raw(imus[i]->angular_velocity.x,
                                      imus[i]->angular_velocity.y,
                                      imus[i]->angular_velocity.z);
      f_sum += acc_i;
      w_raw_sum += gyr_i_raw;
      if (i + 1 < n_imu) {
        const double ti = imus[i]->header.stamp.toSec();
        const double tn = imus[i + 1]->header.stamp.toSec();
        if (tn > ti && (tn - ti) < 0.05) {
          const Eigen::Vector3d acc_next(imus[i + 1]->linear_acceleration.x,
                                         imus[i + 1]->linear_acceleration.y,
                                         imus[i + 1]->linear_acceleration.z);
          const Eigen::Vector3d gyr_next_raw(imus[i + 1]->angular_velocity.x,
                                             imus[i + 1]->angular_velocity.y,
                                             imus[i + 1]->angular_velocity.z);
          integrate_trap(ti, acc_i, gyr_i_raw, tn, acc_next, gyr_next_raw);
        }
      }
    }

    const double t_last = imus.back()->header.stamp.toSec();
    const Eigen::Vector3d raw_acc_last(imus.back()->linear_acceleration.x,
                                       imus.back()->linear_acceleration.y,
                                       imus.back()->linear_acceleration.z);
    const Eigen::Vector3d raw_gyr_last(imus.back()->angular_velocity.x,
                                       imus.back()->angular_velocity.y,
                                       imus.back()->angular_velocity.z);
    if (t_end > t_last) {
      integrate_trap(t_last, raw_acc_last, raw_gyr_last, t_end, raw_acc_last, raw_gyr_last);
    }
    has_last_imu_ = true;
    last_imu_t_ = t_last;
    last_imu_acc_ = raw_acc_last;
    last_imu_gyr_ = raw_gyr_last;

    pending_ = ScanRecord();
    pending_.t_end = t_end;
    pending_.t_mid = t_mid;
    pending_.dt = std::max(0.01, t_end - t_start);
    if (dt_int > 1e-6) {
      pending_.f_b = f_int / dt_int;
      pending_.omega_b = w_int / dt_int;
    } else {
      pending_.f_b = f_sum / static_cast<double>(n_imu);
      pending_.omega_b = (w_raw_sum / static_cast<double>(n_imu)) - bg - R_W_start.transpose() * omega_E_W;
    }
    pending_.dR_head_half = dR_head;
    pending_.dR_tail_half = dR_tail;
    pending_.dR_gyro = dR_head * dR_tail;
    pending_.has_post = false;
    pending_.has_vel = false;
    has_pending_ = true;
    last_omega_b_ = pending_.omega_b;

    const int W = effectiveVelWindow();
    if (static_cast<int>(buf_.size()) < W) return;

    const int N = static_cast<int>(buf_.size());
    const int win_beg = N - W;
    for (int i = win_beg; i < N; ++i) {
      if (!buf_[i].has_vel) return;
    }

    const int mid = N - (W + 1) / 2;
    const int half = W / 2;

    std::vector<double> t_win(W);
    for (int j = 0; j < W; ++j) {
      t_win[j] = buf_[win_beg + j].t_mid;
    }
    const std::vector<double> w_k = VagGravityAnchor::matchedKernelWeights(t_win);

    // Midpoint-stepped relative rotation: dR_step[k] = tail_half[k-1] * head_half[k]
    std::vector<Eigen::Matrix3d> dR_mid(W, Eigen::Matrix3d::Identity());
    {
      Eigen::Matrix3d R_rel = Eigen::Matrix3d::Identity();
      for (int step = 1; step <= half; ++step) {
        const int k = half + step;
        const Eigen::Matrix3d dR_step =
            buf_[win_beg + k - 1].dR_tail_half * buf_[win_beg + k].dR_head_half;
        R_rel = R_rel * dR_step;
        dR_mid[k] = R_rel;
      }
      R_rel = Eigen::Matrix3d::Identity();
      for (int step = 1; step <= half; ++step) {
        const int k = half - step;
        const Eigen::Matrix3d dR_step =
            buf_[win_beg + k].dR_tail_half * buf_[win_beg + k + 1].dR_head_half;
        R_rel = dR_step * R_rel;
        dR_mid[k] = R_rel.transpose();
      }
    }

    // Dynamic acceleration in fixed frame B(t_mid[mid]) matching f_matched_mid
    double t_mean = 0.0;
    std::vector<Eigen::Vector3d> v_in_mid(W);
    Eigen::Vector3d v_mean = Eigen::Vector3d::Zero();
    for (int j = 0; j < W; ++j) {
      t_mean += t_win[j];
      v_in_mid[j] = dR_mid[j] * buf_[win_beg + j].v_b;
      v_mean += v_in_mid[j];
    }
    t_mean /= W;
    v_mean /= W;

    double denom = 0.0;
    Eigen::Vector3d numer = Eigen::Vector3d::Zero();
    for (int j = 0; j < W; ++j) {
      const double tau = t_win[j] - t_mean;
      denom += tau * tau;
      numer += tau * (v_in_mid[j] - v_mean);
    }
    const Eigen::Vector3d a_dyn =
        (denom > 1e-6) ? Eigen::Vector3d(numer / denom) : Eigen::Vector3d(Eigen::Vector3d::Zero());
    last_a_dyn_ = a_dyn;

    Eigen::Vector3d f_matched_mid = Eigen::Vector3d::Zero();
    Eigen::Matrix3d H_ba_mid = Eigen::Matrix3d::Zero();
    for (int j = 0; j < W; ++j) {
      f_matched_mid += w_k[j] * (dR_mid[j] * buf_[win_beg + j].f_b);
      H_ba_mid += w_k[j] * dR_mid[j];
    }
    const Eigen::Vector3d g_raw_mid = f_matched_mid - a_dyn;

    // Forward gyro propagation from t_mid[mid] to current scan end t_k (B2 fix)
    Eigen::Matrix3d dR_fwd = buf_[mid].dR_tail_half;
    for (int i = mid + 1; i < N; ++i) {
      dR_fwd = dR_fwd * buf_[i].dR_gyro;
    }
    dR_fwd = dR_fwd * pending_.dR_gyro;

    z_k_ = dR_fwd.transpose() * g_raw_mid;
    H_ba_k_ = dR_fwd.transpose() * H_ba_mid;

    const double g_norm = g_raw_mid.norm();
    const double e_norm = std::fabs(g_norm - cfg.g_mag);
    const double sig = std::max(0.05, cfg.norm_gate_sigma);
    double gate = std::exp(-0.5 * (e_norm * e_norm) / (sig * sig));
    if (g_norm < 0.5 * cfg.g_mag || g_norm > 1.5 * cfg.g_mag) {
      gate = 0.0;
    }
    cur_gate_ = gate;
    ready_ = (gate > 1e-4);
  }

  void pushPosterior(const Eigen::Matrix3d &R_map_body,
                     const Eigen::Vector3d &t_M,
                     double t_end) {
    if (!has_pending_) return;
    pending_.R_map_body = R_map_body;
    pending_.t_M = t_M;
    pending_.t_end = t_end;
    pending_.has_post = true;

    if (!buf_.empty() && buf_.back().has_post) {
      const double dt = t_end - buf_.back().t_end;
      if (dt > 1e-3 && dt < 1.0) {
        const Eigen::Vector3d dp_m = t_M - buf_.back().t_M;
        const Eigen::Matrix3d &R_prev = buf_.back().R_map_body;
        const Eigen::Matrix3d R_mid =
            R_prev * VagGravityAnchor::expSO3(0.5 * logSO3(R_prev.transpose() * R_map_body));
        pending_.R_mid = R_mid;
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

  // V4-C ATMM: Chart-covariant single-step body velocity measured strictly within fixed chart M^(k-1)
  // (zero multi-step matrix accumulation, exact SO(3) unit-quaternion projection on every step).
  void pushChartConsistentStep(const Eigen::Matrix3d &R_prev_raw,
                               const Eigen::Vector3d &p_prev,
                               const Eigen::Matrix3d &R_cur_raw,
                               const Eigen::Vector3d &p_cur,
                               double t_end,
                               bool has_prev_step) {
    if (!has_pending_) return;
    const Eigen::Matrix3d R_cur = Eigen::Quaterniond(R_cur_raw).normalized().toRotationMatrix();
    pending_.R_map_body = R_cur;
    pending_.t_M = p_cur;
    pending_.t_end = t_end;
    pending_.has_post = true;

    if (has_prev_step && !buf_.empty() && buf_.back().has_post) {
      const double dt = t_end - buf_.back().t_end;
      if (dt > 1e-3 && dt < 1.0) {
        const Eigen::Matrix3d R_prev = Eigen::Quaterniond(R_prev_raw).normalized().toRotationMatrix();
        const Eigen::Vector3d dp_m = p_cur - p_prev;
        const Eigen::Matrix3d dR_rel = Eigen::Quaterniond(R_prev.transpose() * R_cur).normalized().toRotationMatrix();
        const Eigen::Matrix3d R_mid = R_prev * VagGravityAnchor::expSO3(0.5 * logSO3(dR_rel));
        pending_.R_mid = R_mid;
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
              << "z_gx,z_gy,z_gz,ds,P_min_eig,"
              << "P_23,P_24,w_E_x,w_E_y,sigma_w_E_x,sigma_w_E_y\n";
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
                    int effct_feat_num,
                    const Eigen::Vector2d &theta,
                    const Eigen::Vector3d &p_W,
                    const Eigen::Vector3d &t_M,
                    const Eigen::Quaterniond &q_rot,
                    const Eigen::Vector3d &vel,
                    const Eigen::Vector3d &bg,
                    const Eigen::Vector3d &ba,
                    const Eigen::Vector2d &w_E,
                    const Eigen::Matrix<double, 25, 25> &P,
                    const Eigen::Vector3d &innov_pre,
                    const Eigen::Vector3d &innov_post,
                    double ds) {
    if (cfg.diag_log_file.empty()) return;
    if (!diag_log_.is_open()) {
      if (diag_open_failed_ || !openDiagLog()) return;
    }
    const Eigen::Matrix<double, 25, 25> P_sym = 0.5 * (P + P.transpose());
    Eigen::SelfAdjointEigenSolver<Eigen::Matrix<double, 25, 25>> es(P_sym, Eigen::EigenvaluesOnly);
    const double p_min_eig = (es.info() == Eigen::Success) ? es.eigenvalues().minCoeff() : -1.0;
    const double sigma_wE_x = std::sqrt(std::max(0.0, P(23, 23)));
    const double sigma_wE_y = std::sqrt(std::max(0.0, P(24, 24)));

    diag_log_ << t_end << "," << elapsed_s << "," << (ready_ ? 1 : 0) << ",0,"
              << cur_gate_ << "," << effct_feat_num << ","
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
              << z_k_(0) << "," << z_k_(1) << "," << z_k_(2) << "," << ds << "," << p_min_eig << ","
              << P(23, 23) << "," << P(24, 24) << ","
              << w_E(0) << "," << w_E(1) << ","
              << sigma_wE_x << "," << sigma_wE_y << "\n";
    diag_log_.flush();
  }

private:
  std::deque<ScanRecord> buf_;
  ScanRecord pending_;
  bool has_pending_ = false;
  bool ready_ = false;
  double last_t_end_ = -1.0;
  double t0_ = -1.0;
  bool has_last_imu_ = false;
  double last_imu_t_ = -1.0;
  Eigen::Vector3d last_imu_acc_ = Eigen::Vector3d::Zero();
  Eigen::Vector3d last_imu_gyr_ = Eigen::Vector3d::Zero();
  double cur_gate_ = 0.0;
  Eigen::Vector3d z_k_ = Eigen::Vector3d(0.0, 0.0, 9.81);
  Eigen::Matrix3d H_ba_k_ = Eigen::Matrix3d::Identity();
  Eigen::Vector3d last_omega_b_ = Eigen::Vector3d::Zero();
  Eigen::Vector3d last_a_dyn_ = Eigen::Vector3d::Zero();
  std::ofstream diag_log_;
  bool diag_open_failed_ = false;
};

#endif  // IE_GRAVITY_OBS_HPP
