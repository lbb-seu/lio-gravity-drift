#ifndef VAG_GRAVITY_ANCHOR_HPP
#define VAG_GRAVITY_ANCHOR_HPP

#include <algorithm>
#include <cmath>
#include <deque>
#include <fstream>
#include <iomanip>
#include <sstream>
#include <string>
#include <vector>
#include <Eigen/Core>
#include <Eigen/Geometry>
#include <sensor_msgs/Imu.h>

/**
 * Velocity-Compensated Gravity Anchor (VAG) with Online Turn-Pair Self-Calibration.
 *
 * Architecture-agnostic header-only module shared by VAG-FAST-LIO2 (IESKF) and VAG-DLIO (Geometric Observer):
 *  1. Configurable odd W-scan (default W=5, valid odd in [3, 9]) ring buffer of scan-averaged IMU (f_b, omega_b),
 *     gyro delta-rotation dR_gyro, and LiDAR-anchored posterior poses (R_post, p_post, t).
 *  2. Zero-phase central least-squares dynamic acceleration (dv_b/dt + omega_b x v_b) at window midpoint t_c.
 *  3. Optional online turn-pair constant pitch/roll bias self-identification (ZERO GNSS / ZERO GT):
 *     Across quasi-straight endpoints spanning a turn (|dyaw| >= 40 deg, dt in [4s, 14s]),
 *     true world gravity cancels identically:
 *         (dR_gyro - I)_{xy} * b_xy = (dR_gyro * g_raw(t2) - g_raw(t1))_{xy}
 *     Solved online via Huber-weighted recursive least squares.
 *  4. Norm-gated complementary filter on S^2 at t_c, gyro-propagated forward (W+1)/2 scans to current scan end t_k.
 */
class VagGravityAnchor {
public:
  struct ImuSample {
    double stamp = 0.0;
    Eigen::Vector3d acc = Eigen::Vector3d::Zero();  // raw specific force (m/s^2)
    Eigen::Vector3d gyr = Eigen::Vector3d::Zero();  // bias-corrected angular velocity (rad/s)
  };

  struct Config {
    bool enable = false;
    bool lock_gravity = true;
    bool grav_factor_enable = true;
    bool vel_comp_enable = true;
    bool lock_ba = false;
    bool auto_bias_enable = false;     // online turn-pair self-identification of constant body b_xy
    double auto_bias_prior = 4.0;      // ridge prior on H_b (zero perturbation before turns)
    double auto_bias_max_norm = 0.45;  // m/s^2 (~2.6 deg) physical safety clamp
    double ba_max_norm = 0.05;         // m/s^2 clamp on filter b_a
    double gyro_comp_alpha = 0.15;     // complementary filter blend gain per 10Hz scan
    double norm_gate_sigma = 0.6;      // m/s^2 Gaussian gate width on | ||g_comp|| - G |
    double grav_weight_ratio = 0.50;   // dimensionless ratio lambda = I_grav / I_lidar (FAST-LIO2)
    double tilt_gain = 0.25;           // per-scan minimal-arc tilt blend gain (DLIO)
    double const_pitch_deg = 0.0;      // optional manual pitch offset (deg), 0 when auto_bias_enable=true
    double const_roll_deg = 0.0;       // optional manual roll offset (deg)
    double g_mag = 9.81;
    int vel_window = 5;                // odd sliding window length W in [3, 9] for central velocity slope
    std::string vel_source = "posterior"; // "posterior" (default) or "exog_csv"
    std::string vel_exog_file = "";       // CSV path: t,vbx,vby,vbz (used when vel_source == "exog_csv")
    int extra_delay_scans = 0;            // integer d in [0, 3], shifts central window back by d scans
    std::string diag_log_file = "";       // default empty = disabled; append-only per-scan CSV
    bool matched_kernel = false;          // use matched-kernel weighted specific force over W-scan window
    bool init_from_meas = false;          // initialize u_w_ref from first init_meas_T seconds of valid obs
    double init_meas_T = 5.0;             // accumulation duration (s) when init_from_meas=true
    double init_meas_skip_T = 1.0;        // initial transient skip duration (s) before accumulating
  };

  struct ExogVelSample {
    double t = 0.0;
    Eigen::Vector3d v_b = Eigen::Vector3d::Zero();
  };

  struct ScanRecord {
    double t_end = 0.0;
    double dt = 0.1;
    Eigen::Vector3d f_b = Eigen::Vector3d(0.0, 0.0, 9.81);
    Eigen::Vector3d omega_b = Eigen::Vector3d::Zero();
    Eigen::Matrix3d dR_gyro = Eigen::Matrix3d::Identity();
    Eigen::Matrix3d R_post = Eigen::Matrix3d::Identity();
    Eigen::Vector3d p_post = Eigen::Vector3d::Zero();
    Eigen::Vector3d v_b = Eigen::Vector3d::Zero();
    bool has_post = false;
    bool has_vel = false;
  };

  struct TurnAnchor {
    double t = 0.0;
    Eigen::Matrix3d R_gyro = Eigen::Matrix3d::Identity();
    Eigen::Vector3d g_raw = Eigen::Vector3d(0.0, 0.0, 9.81);
    bool quasi_straight = false;
  };

  Config cfg;

  void reset() {
    initialized_ = false;
    mid_inited_ = false;
    ready_ = false;
    buf_.clear();
    turn_buf_.clear();
    g_smooth_buf_.clear();
    g_init_ = Eigen::Vector3d(0.0, 0.0, -cfg.g_mag);
    u_w_ref_ = Eigen::Vector3d(0.0, 0.0, 1.0);
    u_b_mid_ = Eigen::Vector3d(0.0, 0.0, 1.0);
    u_b_cur_ = Eigen::Vector3d(0.0, 0.0, 1.0);
    last_a_dyn_.setZero();
    last_v_b_mid_.setZero();
    last_g_meas_mid_.setZero();
    cur_gate_ = 0.0;
    has_pending_ = false;
    last_t_end_ = -1.0;
    R_const_comp_ = buildConstCompR(cfg.const_roll_deg, cfg.const_pitch_deg);
    R_gyro_cum_ = Eigen::Matrix3d::Identity();
    H_b_.setZero();
    rhs_b_.setZero();
    b_auto_xy_.setZero();
    b_auto_.setZero();
    auto_pairs_ = 0;
    turn_stride_cnt_ = 0;
    init_meas_done_ = !cfg.init_from_meas;
    init_meas_t0_ = -1.0;
    init_meas_sum_.setZero();
    init_meas_wsum_ = 0.0;
    init_meas_cnt_ = 0;
  }

  void initFromStaticGravity(const Eigen::Vector3d &g_init_world, double g_mag) {
    cfg.g_mag = g_mag;
    g_init_ = g_init_world;
    R_const_comp_ = buildConstCompR(cfg.const_roll_deg, cfg.const_pitch_deg);
    u_w_ref_ = (R_const_comp_ * (-g_init_world) - b_auto_).normalized();
    u_b_mid_ = u_w_ref_;
    u_b_cur_ = u_w_ref_;
    last_a_dyn_.setZero();
    last_v_b_mid_.setZero();
    last_g_meas_mid_.setZero();
    R_gyro_cum_ = Eigen::Matrix3d::Identity();
    initialized_ = true;
    mid_inited_ = false;
    ready_ = false;
    init_meas_done_ = !cfg.init_from_meas;
    init_meas_t0_ = -1.0;
    init_meas_sum_.setZero();
    init_meas_wsum_ = 0.0;
    init_meas_cnt_ = 0;
  }

  bool isInitialized() const { return initialized_; }
  bool isReady() const { return initialized_ && ready_; }
  const Eigen::Vector3d &gInit() const { return g_init_; }
  const Eigen::Vector3d &uWRef() const { return u_w_ref_; }
  const Eigen::Vector3d &uBMeas() const { return u_b_cur_; }
  const Eigen::Vector3d &uBMid() const { return u_b_mid_; }
  const Eigen::Vector3d &lastADyn() const { return last_a_dyn_; }
  const Eigen::Vector3d &lastVBMid() const { return last_v_b_mid_; }
  const Eigen::Vector3d &lastGMeasMid() const { return last_g_meas_mid_; }
  const Eigen::Vector3d &autoBias() const { return b_auto_; }
  int autoPairs() const { return auto_pairs_; }
  double currentGate() const { return cur_gate_; }
  bool isInitMeasDone() const { return init_meas_done_; }
  int initMeasCount() const { return init_meas_cnt_; }
  double initMeasWeightSum() const { return init_meas_wsum_; }
  bool shouldLockGravity() const { return cfg.lock_gravity && (!cfg.init_from_meas || init_meas_done_); }

  static std::vector<double> matchedKernelWeights(const std::vector<double> &t_win) {
    const int W = static_cast<int>(t_win.size());
    std::vector<double> w(W, 0.0);
    if (W <= 0) return w;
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
    if (D <= 1e-12) {
      w[W / 2] = 1.0;
      return w;
    }
    std::vector<double> w_tilde(W + 1, 0.0);
    for (int j = 1; j < W; ++j) {
      double dt_j = t_win[j] - t_win[j - 1];
      double tail_sum = 0.0;
      for (int m = j; m < W; ++m) tail_sum += tau[m];
      w_tilde[j] = (dt_j / D) * tail_sum;
    }
    double w_sum = 0.0;
    for (int i = 0; i < W; ++i) {
      w[i] = 0.5 * (w_tilde[i] + w_tilde[i + 1]);
      w_sum += w[i];
    }
    if (w_sum > 1e-12) {
      for (int i = 0; i < W; ++i) w[i] /= w_sum;
    }
    return w;
  }

  static Eigen::Vector3d computeMatchedSpecificForce(
      const std::vector<double> &t_win,
      const std::vector<Eigen::Vector3d> &f_win,
      const std::vector<Eigen::Matrix3d> &dR_win) {
    const int W = static_cast<int>(t_win.size());
    const int half = W / 2;
    const std::vector<double> w_k = matchedKernelWeights(t_win);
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
  }

  int effectiveVelWindow() const {
    int w = cfg.vel_window;
    if (w < 3) return 3;
    if (w > 9) return 9;
    if (w % 2 == 0) return w + 1;
    return w;
  }

  int effectiveExtraDelayScans() const {
    int d = cfg.extra_delay_scans;
    if (d < 0) return 0;
    if (d > 3) return 3;
    return d;
  }

  bool isExogVelSource() const {
    return cfg.vel_source == "exog_csv";
  }

  size_t exogVelocitySize() const {
    return exog_vel_.size();
  }

  void clearExogVelocity() {
    exog_vel_.clear();
  }

  void setExogVelocitySamples(const std::vector<ExogVelSample> &samples) {
    exog_vel_.clear();
    exog_vel_.reserve(samples.size());
    for (const auto &s : samples) {
      if (std::isfinite(s.t) && s.v_b.allFinite()) {
        exog_vel_.push_back(s);
      }
    }
    std::stable_sort(exog_vel_.begin(), exog_vel_.end(),
                     [](const ExogVelSample &a, const ExogVelSample &b) { return a.t < b.t; });
  }

  bool loadExogVelocityCsv(const std::string &path) {
    exog_vel_.clear();
    if (path.empty()) return false;
    std::ifstream ifs(path);
    if (!ifs.is_open()) return false;
    std::string line;
    std::vector<ExogVelSample> tmp;
    while (std::getline(ifs, line)) {
      size_t pos = line.find_first_not_of(" \t\r\n");
      if (pos == std::string::npos || line[pos] == '#') continue;
      std::stringstream ss(line.substr(pos));
      std::string tok[4];
      bool ok = true;
      for (int i = 0; i < 4; ++i) {
        if (!std::getline(ss, tok[i], ',')) {
          ok = false;
          break;
        }
      }
      if (!ok) continue;
      try {
        size_t idx0 = 0, idx1 = 0, idx2 = 0, idx3 = 0;
        double t = std::stod(tok[0], &idx0);
        double vx = std::stod(tok[1], &idx1);
        double vy = std::stod(tok[2], &idx2);
        double vz = std::stod(tok[3], &idx3);
        auto trailing_ok = [](const std::string &s, size_t idx) {
          return s.find_first_not_of(" \t\r\n", idx) == std::string::npos;
        };
        if (!trailing_ok(tok[0], idx0) || !trailing_ok(tok[1], idx1) ||
            !trailing_ok(tok[2], idx2) || !trailing_ok(tok[3], idx3)) {
          continue;
        }
        if (std::isfinite(t) && std::isfinite(vx) && std::isfinite(vy) && std::isfinite(vz)) {
          tmp.push_back({t, Eigen::Vector3d(vx, vy, vz)});
        }
      } catch (...) {
        continue;
      }
    }
    setExogVelocitySamples(tmp);
    return !exog_vel_.empty();
  }

  bool interpolateExogVelocity(double t_query, Eigen::Vector3d &v_out) const {
    if (exog_vel_.empty() || !std::isfinite(t_query)) return false;
    if (t_query < exog_vel_.front().t || t_query > exog_vel_.back().t) return false;
    if (exog_vel_.size() == 1) {
      v_out = exog_vel_[0].v_b;
      return true;
    }
    auto it = std::lower_bound(
        exog_vel_.begin(), exog_vel_.end(), t_query,
        [](const ExogVelSample &s, double t) { return s.t < t; });
    if (it == exog_vel_.end()) {
      v_out = exog_vel_.back().v_b;
      return true;
    }
    if (it->t == t_query || it == exog_vel_.begin()) {
      v_out = it->v_b;
      return true;
    }
    const ExogVelSample &s1 = *it;
    const ExogVelSample &s0 = *(it - 1);
    double dt = s1.t - s0.t;
    if (dt <= 0.0) {
      v_out = s1.v_b;
      return true;
    }
    double alpha = (t_query - s0.t) / dt;
    v_out = (1.0 - alpha) * s0.v_b + alpha * s1.v_b;
    return v_out.allFinite();
  }

  bool openDiagLog() {
    if (diag_log_.is_open()) {
      diag_log_.close();
    }
    diag_log_open_failed_ = false;
    if (cfg.diag_log_file.empty()) {
      return true;
    }
    diag_log_.open(cfg.diag_log_file, std::ios::out | std::ios::app);
    if (!diag_log_.is_open()) {
      diag_log_open_failed_ = true;
      return false;
    }
    diag_log_.seekp(0, std::ios::end);
    if (diag_log_.tellp() == std::streampos(0)) {
      diag_log_ << "# t_end,ready,gate,"
                << "u_b_cur_x,u_b_cur_y,u_b_cur_z,"
                << "u_b_mid_x,u_b_mid_y,u_b_mid_z,"
                << "a_dyn_x,a_dyn_y,a_dyn_z,"
                << "v_b_mid_x,v_b_mid_y,v_b_mid_z,"
                << "g_meas_x,g_meas_y,g_meas_z,"
                << "w_roll,w_pitch\n";
    }
    diag_log_ << std::setprecision(17);
    return true;
  }

  void closeDiagLog() {
    if (diag_log_.is_open()) {
      diag_log_.flush();
      diag_log_.close();
    }
  }

  void writeDiagLogRow(double t_end, double w_roll, double w_pitch) {
    if (cfg.diag_log_file.empty()) return;
    if (!diag_log_.is_open()) {
      if (diag_log_open_failed_) return;
      if (!openDiagLog()) return;
    }
    diag_log_ << t_end << "," << (isReady() ? 1 : 0) << "," << cur_gate_
              << "," << u_b_cur_[0] << "," << u_b_cur_[1] << "," << u_b_cur_[2]
              << "," << u_b_mid_[0] << "," << u_b_mid_[1] << "," << u_b_mid_[2]
              << "," << last_a_dyn_[0] << "," << last_a_dyn_[1] << "," << last_a_dyn_[2]
              << "," << last_v_b_mid_[0] << "," << last_v_b_mid_[1] << "," << last_v_b_mid_[2]
              << "," << last_g_meas_mid_[0] << "," << last_g_meas_mid_[1] << "," << last_g_meas_mid_[2]
              << "," << w_roll << "," << w_pitch << "\n";
    diag_log_.flush();
  }

  static Eigen::Matrix3d expSO3(const Eigen::Vector3d &w) {
    double ang = w.norm();
    if (ang < 1e-9) {
      Eigen::Matrix3d K;
      K << 0.0, -w.z(), w.y(),
           w.z(), 0.0, -w.x(),
          -w.y(), w.x(), 0.0;
      return Eigen::Matrix3d::Identity() + K;
    }
    Eigen::AngleAxisd aa(ang, w / ang);
    return aa.toRotationMatrix();
  }

  /**
   * Convenience overload for FAST-LIO2 (ROS sensor_msgs::Imu deque).
   */
  void prepareScan(const std::deque<sensor_msgs::Imu::ConstPtr> &imus,
                   const Eigen::Vector3d &bg,
                   double acc_scale,
                   double t_beg,
                   double t_end) {
    std::vector<ImuSample> samples;
    samples.reserve(imus.size());
    for (const auto &im : imus) {
      ImuSample s;
      s.stamp = im->header.stamp.toSec();
      s.acc = Eigen::Vector3d(im->linear_acceleration.x,
                              im->linear_acceleration.y,
                              im->linear_acceleration.z) * acc_scale;
      s.gyr = Eigen::Vector3d(im->angular_velocity.x,
                              im->angular_velocity.y,
                              im->angular_velocity.z) - bg;
      samples.push_back(s);
    }
    prepareScanFromSamples(samples, t_beg, t_end);
  }

  /**
   * Generic architecture-agnostic entry point (used by both FAST-LIO2 and DLIO).
   */
  void prepareScanFromSamples(const std::vector<ImuSample> &samples,
                              double t_beg,
                              double t_end) {
    last_a_dyn_.setZero();
    last_v_b_mid_.setZero();
    last_g_meas_mid_.setZero();
    if (!initialized_ || samples.empty()) {
      ready_ = false;
      return;
    }

    Eigen::Vector3d f_sum = Eigen::Vector3d::Zero();
    Eigen::Vector3d w_sum = Eigen::Vector3d::Zero();
    Eigen::Matrix3d dR = Eigen::Matrix3d::Identity();
    int cnt = 0;

    for (size_t i = 0; i < samples.size(); ++i) {
      f_sum += samples[i].acc;
      w_sum += samples[i].gyr;
      ++cnt;
      if (i + 1 < samples.size()) {
        double dt_i = samples[i + 1].stamp - samples[i].stamp;
        if (dt_i > 0.0 && dt_i < 0.05) {
          Eigen::Vector3d w_mid = 0.5 * (samples[i].gyr + samples[i + 1].gyr);
          dR = dR * expSO3(w_mid * dt_i);
        }
      }
    }

    if (cnt == 0) {
      ready_ = false;
      return;
    }

    pending_ = ScanRecord();
    pending_.t_end = t_end;
    pending_.dt = (last_t_end_ > 0.0 && t_end > last_t_end_) ? (t_end - last_t_end_) : std::max(0.01, t_end - t_beg);
    pending_.f_b = R_const_comp_ * (f_sum / static_cast<double>(cnt));
    pending_.omega_b = w_sum / static_cast<double>(cnt);
    pending_.dR_gyro = dR;
    pending_.has_post = false;
    pending_.has_vel = false;
    has_pending_ = true;
    if (cfg.init_from_meas && init_meas_t0_ < 0.0) {
      init_meas_t0_ = t_end;
    }

    const int W = effectiveVelWindow();
    const int d = effectiveExtraDelayScans();
    if (static_cast<int>(buf_.size()) < W + d) {
      u_b_cur_ = (pending_.dR_gyro.transpose() * u_b_cur_).normalized();
      cur_gate_ = 0.0;
      ready_ = false;
      return;
    }

    int N = static_cast<int>(buf_.size());
    const int win_beg = N - W - d;
    const int win_end = N - d;
    for (int i = win_beg; i < win_end; ++i) {
      if (!buf_[i].has_vel) {
        u_b_cur_ = (pending_.dR_gyro.transpose() * u_b_cur_).normalized();
        cur_gate_ = 0.0;
        ready_ = false;
        return;
      }
    }

    // Centered W-scan window [N-W-d .. N-1-d], midpoint mid = N-(W+1)/2-d
    const int mid = N - (W + 1) / 2 - d;
    double t_mean = 0.0;
    Eigen::Vector3d v_mean = Eigen::Vector3d::Zero();
    for (int i = win_beg; i < win_end; ++i) {
      t_mean += buf_[i].t_end;
      v_mean += buf_[i].v_b;
    }
    t_mean /= W;
    v_mean /= W;

    double denom = 0.0;
    Eigen::Vector3d numer = Eigen::Vector3d::Zero();
    for (int i = win_beg; i < win_end; ++i) {
      double tau = buf_[i].t_end - t_mean;
      denom += tau * tau;
      numer += tau * (buf_[i].v_b - v_mean);
    }
    Eigen::Vector3d dv_b = Eigen::Vector3d::Zero();
    if (denom > 1e-6) {
      dv_b = numer / denom;
    }

    Eigen::Vector3d a_dyn = Eigen::Vector3d::Zero();
    if (cfg.vel_comp_enable) {
      a_dyn = dv_b + buf_[mid].omega_b.cross(v_mean);
    }

    Eigen::Vector3d g_raw_mid;
    if (cfg.matched_kernel) {
      std::vector<double> t_win(W);
      std::vector<Eigen::Vector3d> f_win(W);
      std::vector<Eigen::Matrix3d> dR_win(W);
      for (int i = 0; i < W; ++i) {
        t_win[i] = buf_[win_beg + i].t_end;
        f_win[i] = buf_[win_beg + i].f_b;
        dR_win[i] = buf_[win_beg + i].dR_gyro;
      }
      g_raw_mid = computeMatchedSpecificForce(t_win, f_win, dR_win) - a_dyn;
    } else {
      g_raw_mid = buf_[mid].f_b - a_dyn;
    }

    // Step A: Online turn-pair self-calibration of constant horizontal bias b_xy (ZERO GT!)
    R_gyro_cum_ = R_gyro_cum_ * buf_[mid].dR_gyro;
    if (cfg.auto_bias_enable) {
      updateAutoBias(buf_[mid].t_end, g_raw_mid, dv_b, buf_[mid].omega_b);
    }

    // Step B: Subtract online-identified constant body bias b_auto_
    Eigen::Vector3d g_meas_mid = g_raw_mid - b_auto_;
    double g_norm = g_meas_mid.norm();
    double e_norm = std::fabs(g_norm - cfg.g_mag);
    double sig = std::max(0.05, cfg.norm_gate_sigma);
    double gate = std::exp(-0.5 * (e_norm * e_norm) / (sig * sig));
    if (g_norm < 0.5 * cfg.g_mag || g_norm > 1.5 * cfg.g_mag) {
      gate = 0.0;
    }

    if (cfg.init_from_meas && !init_meas_done_) {
      const double elapsed = t_end - init_meas_t0_;
      if (elapsed < cfg.init_meas_T) {
        if (elapsed >= cfg.init_meas_skip_T && gate > 0.0 && g_norm > 1e-3 && buf_[mid].has_post) {
          init_meas_sum_ += gate * (buf_[mid].R_post * g_raw_mid);
          init_meas_wsum_ += gate;
          init_meas_cnt_++;
        }
        u_b_cur_ = (pending_.dR_gyro.transpose() * u_b_cur_).normalized();
        cur_gate_ = 0.0;
        last_a_dyn_ = a_dyn;
        last_v_b_mid_ = buf_[mid].v_b;
        last_g_meas_mid_ = g_meas_mid;
        ready_ = false;
        return;
      } else {
        if (init_meas_wsum_ >= 1e-3 && init_meas_sum_.norm() > 1e-6) {
          u_w_ref_ = (init_meas_sum_ / init_meas_wsum_).normalized();
          g_init_ = -cfg.g_mag * u_w_ref_;
        }
        init_meas_done_ = true;
        mid_inited_ = false;
      }
    }

    // Step C: Gyro-propagated complementary filter on S^2 at midpoint t_mid
    Eigen::Vector3d u_pred_mid;
    if (!mid_inited_) {
      u_pred_mid = (buf_[mid].R_post.transpose() * u_w_ref_).normalized();
      mid_inited_ = true;
    } else {
      u_pred_mid = (buf_[mid].dR_gyro.transpose() * u_b_mid_).normalized();
    }
    double alpha = cfg.gyro_comp_alpha * gate;
    if (g_norm > 1e-3 && alpha > 1e-6) {
      Eigen::Vector3d u_meas_mid = g_meas_mid / g_norm;
      u_b_mid_ = ((1.0 - alpha) * u_pred_mid + alpha * u_meas_mid).normalized();
    } else {
      u_b_mid_ = u_pred_mid;
    }

    // Step D: Forward gyro-propagate (W+1)/2 + d scans from t_{mid} to current scan end t_k
    Eigen::Matrix3d dR_fwd = buf_[mid + 1].dR_gyro;
    for (int i = mid + 2; i < N; ++i) {
      dR_fwd = dR_fwd * buf_[i].dR_gyro;
    }
    dR_fwd = dR_fwd * pending_.dR_gyro;
    u_b_cur_ = (dR_fwd.transpose() * u_b_mid_).normalized();
    cur_gate_ = gate;
    last_a_dyn_ = a_dyn;
    last_v_b_mid_ = buf_[mid].v_b;
    last_g_meas_mid_ = g_meas_mid;
    ready_ = true;
  }

  void pushPosterior(const Eigen::Matrix3d &R_post, const Eigen::Vector3d &p_post, double t_end) {
    if (!initialized_ || !has_pending_) return;
    pending_.R_post = R_post;
    pending_.p_post = p_post;
    pending_.t_end = t_end;
    pending_.has_post = true;

    if (!buf_.empty() && buf_.back().has_post) {
      double dt = t_end - buf_.back().t_end;
      if (dt > 1e-3 && dt < 1.0) {
        if (isExogVelSource()) {
          Eigen::Vector3d v_exog = Eigen::Vector3d::Zero();
          if (interpolateExogVelocity(t_end, v_exog)) {
            pending_.v_b = v_exog;
            pending_.has_vel = true;
          } else {
            pending_.v_b.setZero();
            pending_.has_vel = false;
          }
        } else {
          Eigen::Vector3d dp_w = p_post - buf_.back().p_post;
          pending_.v_b = R_post.transpose() * (dp_w / dt);
          pending_.has_vel = true;
        }
      }
    }

    buf_.push_back(pending_);
    const size_t max_buf = static_cast<size_t>(effectiveVelWindow() + 1 + effectiveExtraDelayScans());
    while (buf_.size() > max_buf) {
      buf_.pop_front();
    }
    last_t_end_ = t_end;
    has_pending_ = false;
  }

private:
  void updateAutoBias(double t_mid,
                      const Eigen::Vector3d &g_raw_mid,
                      const Eigen::Vector3d &dv_b,
                      const Eigen::Vector3d &omega_b) {
    // 5-scan (~0.5s) causal smoothing of g_raw_mid before turn-pair regression
    g_smooth_buf_.push_back(g_raw_mid);
    while (g_smooth_buf_.size() > 5) g_smooth_buf_.pop_front();
    Eigen::Vector3d g_sm = Eigen::Vector3d::Zero();
    for (const auto &v : g_smooth_buf_) g_sm += v;
    g_sm /= static_cast<double>(g_smooth_buf_.size());

    // Quasi-straight low-dynamic endpoint gate (eliminates centripetal/jerk lag!)
    bool qs = (g_smooth_buf_.size() >= 3) &&
              (std::fabs(g_sm.norm() - cfg.g_mag) < 0.35) &&
              (dv_b.norm() < 0.6) &&
              (omega_b.norm() < 0.08);

    TurnAnchor cur;
    cur.t = t_mid;
    cur.R_gyro = R_gyro_cum_;
    cur.g_raw = g_sm;
    cur.quasi_straight = qs;
    turn_buf_.push_back(cur);
    while (turn_buf_.size() > 160) {
      turn_buf_.pop_front();
    }

    turn_stride_cnt_++;
    if (!qs || (turn_stride_cnt_ % 3 != 0)) return;

    const int sz = static_cast<int>(turn_buf_.size());
    const int lags[5] = {40, 60, 80, 100, 140};
    bool updated = false;

    for (int li = 0; li < 5; ++li) {
      int idx1 = sz - 1 - lags[li];
      if (idx1 < 0) continue;
      const TurnAnchor &a1 = turn_buf_[idx1];
      if (!a1.quasi_straight) continue;
      double dt_pair = cur.t - a1.t;
      if (dt_pair < 3.0 || dt_pair > 16.0) continue;

      Eigen::Matrix3d dR = a1.R_gyro.transpose() * cur.R_gyro;
      double dyaw_deg = std::fabs(std::atan2(dR(1, 0), dR(0, 0))) * (180.0 / M_PI);
      if (dyaw_deg < 35.0) continue;

      Eigen::Matrix2d M = (dR - Eigen::Matrix3d::Identity()).block<2, 2>(0, 0);
      Eigen::Vector2d y = (dR * cur.g_raw - a1.g_raw).head<2>();

      double delta = (auto_pairs_ < 10) ? 0.30 : 0.12;
      double rn = (M * b_auto_xy_ - y).norm();
      double w = (rn <= delta) ? 1.0 : (delta / std::max(rn, 1e-6));

      H_b_ += w * (M.transpose() * M);
      rhs_b_ += w * (M.transpose() * y);
      auto_pairs_++;
      updated = true;
    }

    if (updated && auto_pairs_ >= 5) {
      Eigen::Matrix2d H_reg = H_b_ + cfg.auto_bias_prior * Eigen::Matrix2d::Identity();
      Eigen::Vector2d b_sol = H_reg.ldlt().solve(rhs_b_);
      double bn = b_sol.norm();
      if (cfg.auto_bias_max_norm > 0.0 && bn > cfg.auto_bias_max_norm) {
        b_sol *= (cfg.auto_bias_max_norm / bn);
      }
      b_auto_xy_ = b_sol;
      b_auto_ = Eigen::Vector3d(b_auto_xy_(0), b_auto_xy_(1), 0.0);
      u_w_ref_ = (R_const_comp_ * (-g_init_) - b_auto_).normalized();
    }
  }

  static Eigen::Matrix3d buildConstCompR(double roll_deg, double pitch_deg) {
    double r = roll_deg * M_PI / 180.0;
    double p = pitch_deg * M_PI / 180.0;
    return (Eigen::AngleAxisd(p, Eigen::Vector3d::UnitY()) *
            Eigen::AngleAxisd(r, Eigen::Vector3d::UnitX())).toRotationMatrix();
  }

  bool initialized_ = false;
  bool mid_inited_ = false;
  bool ready_ = false;
  bool has_pending_ = false;
  double last_t_end_ = -1.0;
  double cur_gate_ = 0.0;

  Eigen::Vector3d g_init_ = Eigen::Vector3d(0.0, 0.0, -9.81);
  Eigen::Vector3d u_w_ref_ = Eigen::Vector3d(0.0, 0.0, 1.0);
  Eigen::Vector3d u_b_mid_ = Eigen::Vector3d(0.0, 0.0, 1.0);
  Eigen::Vector3d u_b_cur_ = Eigen::Vector3d(0.0, 0.0, 1.0);
  Eigen::Vector3d last_a_dyn_ = Eigen::Vector3d::Zero();
  Eigen::Vector3d last_v_b_mid_ = Eigen::Vector3d::Zero();
  Eigen::Vector3d last_g_meas_mid_ = Eigen::Vector3d::Zero();
  Eigen::Matrix3d R_const_comp_ = Eigen::Matrix3d::Identity();
  Eigen::Matrix3d R_gyro_cum_ = Eigen::Matrix3d::Identity();

  Eigen::Matrix2d H_b_ = Eigen::Matrix2d::Zero();
  Eigen::Vector2d rhs_b_ = Eigen::Vector2d::Zero();
  Eigen::Vector2d b_auto_xy_ = Eigen::Vector2d::Zero();
  Eigen::Vector3d b_auto_ = Eigen::Vector3d::Zero();
  int auto_pairs_ = 0;
  int turn_stride_cnt_ = 0;

  std::deque<ScanRecord> buf_;
  std::deque<TurnAnchor> turn_buf_;
  std::deque<Eigen::Vector3d> g_smooth_buf_;
  ScanRecord pending_;
  std::vector<ExogVelSample> exog_vel_;
  std::ofstream diag_log_;
  bool diag_log_open_failed_ = false;
  bool init_meas_done_ = true;
  double init_meas_t0_ = -1.0;
  Eigen::Vector3d init_meas_sum_ = Eigen::Vector3d::Zero();
  double init_meas_wsum_ = 0.0;
  int init_meas_cnt_ = 0;
};

#endif  // VAG_GRAVITY_ANCHOR_HPP
