#ifndef IE_IMU_PROCESSING_HPP
#define IE_IMU_PROCESSING_HPP

#include <algorithm>
#include <cmath>
#include <deque>
#include <utility>
#include <vector>
#include <ros/ros.h>
#include <Eigen/Core>
#include <Eigen/Geometry>
#include <so3_math.h>
#include <common_lib.h>
#include <sensor_msgs/Imu.h>
#include "use-ikfom.hpp"
#include "ie_gravity_obs.hpp"

class ImuProcessIE
{
 public:
  EIGEN_MAKE_ALIGNED_OPERATOR_NEW

  ImuProcessIE()
      : b_first_frame_(true), imu_need_init_(true),
        start_timestamp_(-1.0), last_lidar_end_time_(0.0), first_lidar_time(0.0),
        lidar_type(0), init_iter_num_(1),
        static_possible_(true), static_locked_off_(false), static_confirmed_(false),
        static_gyr_sum_(Zero3d), static_gyr_count_(0),
        static_t0_(-1.0), static_t_end_last_(-1.0), static_T_dur_(0.0),
        init_sigma_common_used_deg_(3.0)
  {
    Q_.setZero();
    mean_acc_ = V3D(0.0, 0.0, G_m_s2);
    angvel_last_ = Zero3d;
    acc_s_last_ = Zero3d;
    Lidar_T_wrt_IMU_ = Zero3d;
    Lidar_R_wrt_IMU_ = Eye3d;
    last_imu_.reset(new sensor_msgs::Imu());
  }

  void set_config(const IeConfig &cfg)
  {
    cfg_ = cfg;
    if (std::isfinite(cfg_.latitude_deg)) {
      ie_set_latitude_deg(cfg_.latitude_deg);
    }
    resetStaticDetector();
  }

  void set_extrinsic(const V3D &transl, const M3D &rot)
  {
    Lidar_T_wrt_IMU_ = transl;
    Lidar_R_wrt_IMU_ = rot;
  }

  bool is_imu_inited() const { return !imu_need_init_; }
  bool is_static_confirmed() const { return static_confirmed_; }
  bool is_static_locked_off() const { return static_locked_off_; }
  double static_duration_s() const { return static_T_dur_; }
  double static_var_sens_used() const { return static_var_sens_used_; }
  double init_sigma_common_used_deg() const { return init_sigma_common_used_deg_; }
  sensor_msgs::ImuConstPtr last_imu() const { return last_imu_; }
  double last_lidar_end_time() const { return last_lidar_end_time_; }

  // Read-only exact IMU state/covariance repropagation from (x_start, P_start) across meas.imu
  // (used by IEV3-D4 F4a/F4b after applying write transition at t_k^+; never mutates ImuProcessIE state).
  void repropagate_ie(const MeasureGroup &meas,
                      const sensor_msgs::ImuConstPtr &prev_last_imu,
                      double prev_last_lidar_end_time,
                      const state_ie &x_start,
                      const Eigen::Matrix<double, 25, 25> &P_start,
                      esekfom::esekf<state_ie, 14, input_ikfom> &kf_state)
  {
    if (meas.imu.empty() || !prev_last_imu) return;
    auto v_imu = meas.imu;
    v_imu.push_front(prev_last_imu);
    const double imu_end_time = v_imu.back()->header.stamp.toSec();
    const double pcl_end_time = meas.lidar_end_time;

    state_ie imu_state = x_start;
    Eigen::Matrix<double, 25, 25> P_tmp = P_start;
    kf_state.change_x(imu_state);
    kf_state.change_P(P_tmp);
    input_ikfom in;
    double dt = 0.0;

    for (auto it_imu = v_imu.begin(); it_imu < (v_imu.end() - 1); it_imu++) {
      auto &&head = *(it_imu);
      auto &&tail = *(it_imu + 1);
      if (tail->header.stamp.toSec() < prev_last_lidar_end_time) continue;

      V3D angvel_avr, acc_avr;
      angvel_avr << 0.5 * (head->angular_velocity.x + tail->angular_velocity.x),
                    0.5 * (head->angular_velocity.y + tail->angular_velocity.y),
                    0.5 * (head->angular_velocity.z + tail->angular_velocity.z);
      acc_avr << 0.5 * (head->linear_acceleration.x + tail->linear_acceleration.x),
                 0.5 * (head->linear_acceleration.y + tail->linear_acceleration.y),
                 0.5 * (head->linear_acceleration.z + tail->linear_acceleration.z);

      if (head->header.stamp.toSec() < prev_last_lidar_end_time) {
        dt = tail->header.stamp.toSec() - prev_last_lidar_end_time;
      } else {
        dt = tail->header.stamp.toSec() - head->header.stamp.toSec();
      }

      in.acc = acc_avr;
      in.gyro = angvel_avr;
      const double v_norm = V3D(imu_state.vel[0], imu_state.vel[1], imu_state.vel[2]).norm();
      fill_Q(std::fabs(dt), v_norm);
      kf_state.predict_ie(dt, Q_, in);
      imu_state = kf_state.get_x();
    }

    const double note = pcl_end_time > imu_end_time ? 1.0 : -1.0;
    dt = note * (pcl_end_time - imu_end_time);
    const double v_norm_end = V3D(imu_state.vel[0], imu_state.vel[1], imu_state.vel[2]).norm();
    fill_Q(std::fabs(dt), v_norm_end);
    kf_state.predict_ie(dt, Q_, in);
  }

  double first_lidar_time;
  int lidar_type;

  void resetStaticDetector()
  {
    static_possible_ = !cfg_.cold_start;
    static_locked_off_ = cfg_.cold_start;
    static_confirmed_ = false;
    static_gyr_sum_.setZero();
    static_gyr_count_ = 0;
    static_t0_ = -1.0;
    static_t_end_last_ = -1.0;
    static_T_dur_ = 0.0;
    static_var_sens_used_ = 1e-8;
    static_frame_means_.clear();
    init_sigma_common_used_deg_ = cfg_.init_sigma_common_deg;
  }

  void Reset()
  {
    mean_acc_ = V3D(0.0, 0.0, G_m_s2);
    angvel_last_ = Zero3d;
    imu_need_init_ = true;
    start_timestamp_ = -1.0;
    init_iter_num_ = 1;
    IMUpose_.clear();
    last_imu_.reset(new sensor_msgs::Imu());
    resetStaticDetector();
  }

  struct PureImuStaticCheck {
    bool ok = false;
    bool gyr_std_ok = false;
    bool gyr_norm_ok = false;
    bool acc_norm_ok = false;
    double max_gyr_std = 0.0;
    double gyr_std_thr = 0.0;
    double gyr_norm = 0.0;
    double gyr_norm_thr = 0.0;
    double acc_norm_err = 0.0;
    double acc_norm_thr = 0.0;
  };

  double computeRgc() const
  {
    const double sig_vsm_rad = cfg_.sigma_vsm_deg * (M_PI / 180.0);
    int w_eff = cfg_.vel_window;
    if (w_eff < 3) w_eff = 3;
    if (w_eff > 9) w_eff = 9;
    if (w_eff % 2 == 0) w_eff += 1;
    return sig_vsm_rad * sig_vsm_rad * static_cast<double>(w_eff) * 0.1;
  }

  // Pure-IMU static check (PRELOCK_IEV2.md Addendum A):
  //   1) max_axis std(omega) <= 3 * sqrt(Q_gyr * f_s)
  //   2) ||mean(omega)||     <= 3 * sigma_{bg,cold} + Omega_E
  //   3) | ||mean(f)|| - g | <= 3 * sqrt(sigma_{ba,0}^2 + g^2 * R_{g,c} / dt)
  // Uses locked config values; never uses inflated acc_cov=0.25.
  PureImuStaticCheck checkImuStaticDetail(const std::deque<sensor_msgs::Imu::ConstPtr> &imus) const
  {
    PureImuStaticCheck res;
    const size_t n = imus.size();
    if (n == 0) return res;

    double fs = 250.0;
    if (n >= 2) {
      const double span = imus.back()->header.stamp.toSec() - imus.front()->header.stamp.toSec();
      if (span > 1e-4) {
        fs = std::max(50.0, std::min(1000.0, static_cast<double>(n - 1) / span));
      }
    }
    const double dt_win = std::max(1e-3, static_cast<double>(n) / fs);

    V3D w_mean = Zero3d;
    V3D f_mean = Zero3d;
    for (const auto &m : imus) {
      w_mean += V3D(m->angular_velocity.x, m->angular_velocity.y, m->angular_velocity.z);
      f_mean += V3D(m->linear_acceleration.x, m->linear_acceleration.y, m->linear_acceleration.z);
    }
    w_mean /= static_cast<double>(n);
    f_mean /= static_cast<double>(n);

    V3D w_var = Zero3d;
    for (const auto &m : imus) {
      const V3D dw(m->angular_velocity.x - w_mean(0),
                   m->angular_velocity.y - w_mean(1),
                   m->angular_velocity.z - w_mean(2));
      w_var(0) += dw(0) * dw(0);
      w_var(1) += dw(1) * dw(1);
      w_var(2) += dw(2) * dw(2);
    }
    w_var /= static_cast<double>(n);

    const double dph2rads = (M_PI / 180.0) / 3600.0;
    const double s_cold = 300.0 * dph2rads;
    const double s_ba0 = cfg_.init_sigma_ba_mg * 9.81e-3;
    const double R_g_c = computeRgc();

    res.max_gyr_std = std::sqrt(std::max({w_var(0), w_var(1), w_var(2)}));
    res.gyr_std_thr = 3.0 * std::sqrt(std::max(1e-18, cfg_.gyr_cov) * fs);
    res.gyr_std_ok = (n < 2) ? true : (res.max_gyr_std <= res.gyr_std_thr);

    res.gyr_norm = w_mean.norm();
    res.gyr_norm_thr = 3.0 * s_cold + IE_OMEGA_E;
    res.gyr_norm_ok = (res.gyr_norm <= res.gyr_norm_thr);

    res.acc_norm_err = std::fabs(f_mean.norm() - cfg_.g_mag);
    res.acc_norm_thr = 3.0 * std::sqrt(s_ba0 * s_ba0 + cfg_.g_mag * cfg_.g_mag * R_g_c / dt_win);
    res.acc_norm_ok = (res.acc_norm_err <= res.acc_norm_thr);

    // C3a (when v3_atmm enabled): drop vibration-sensitive gyr_std gate; keep norm & specific-force gates
    res.ok = ((cfg_.v3_atmm ? true : res.gyr_std_ok) && res.gyr_norm_ok && res.acc_norm_ok);
    return res;
  }

  bool checkImuStatic(const std::deque<sensor_msgs::Imu::ConstPtr> &imus) const
  {
    return checkImuStaticDetail(imus).ok;
  }

  // Online static startup detector & unified kappa=1 prior anchor (PRELOCK_IEV2.md Addendum A):
  //   Pure-IMU 3-gate check continuous from t=0 for >= 1.0 s -> kappa=1.
  //   Locks off permanently on first violation (replaces LIO displacement velocity gate).
  void updateStaticStartup(const std::deque<sensor_msgs::Imu::ConstPtr> &imus,
                           esekfom::esekf<state_ie, 14, input_ikfom> &kf_state,
                           double /*t_end*/)
  {
    if (!static_possible_ || static_locked_off_) return;

    const PureImuStaticCheck chk = checkImuStaticDetail(imus);

    if (chk.ok) {
      if (!imus.empty()) {
        if (static_t0_ < 0.0) {
          static_t0_ = imus.front()->header.stamp.toSec();
        }
        V3D frame_gyr_sum = Zero3d;
        for (const auto &m : imus) {
          const V3D wm(m->angular_velocity.x,
                       m->angular_velocity.y,
                       m->angular_velocity.z);
          static_gyr_sum_ += wm;
          frame_gyr_sum += wm;
          ++static_gyr_count_;
        }
        static_frame_means_.push_back(frame_gyr_sum / static_cast<double>(imus.size()));
        static_t_end_last_ = imus.back()->header.stamp.toSec();
        const double t_dur = static_t_end_last_ - static_t0_;
        if (t_dur >= 1.0 && static_gyr_count_ > 0) {
          const bool newly_confirmed = !static_confirmed_;
          static_confirmed_ = true;
          static_T_dur_ = t_dur;

          state_ie x = kf_state.get_x();
          Eigen::Matrix<double, 25, 25> P = kf_state.get_P();
          const M3D R_W = x.rot.toRotationMatrix();
          const V3D w_mean = static_gyr_sum_ / static_cast<double>(static_gyr_count_);
          const V3D b_cal = w_mean - R_W.transpose() * V3D(0.0, 0.0, ie_get_omega_e_z());
          x.bg = vect3(b_cal);
          x.w_E = vect2(Eigen::Vector2d::Zero());

          const double R_g_c = computeRgc();
          const double p22_inf = ie_care_p22_inf(cfg_.gyr_cov, cfg_.b_gyr_cov_xy, R_g_c);
          double noise_mean_var = cfg_.gyr_cov / std::max(1.0, static_T_dur_);
          if (cfg_.v3_atmm && static_frame_means_.size() >= 3) {
            const size_t nf = static_frame_means_.size();
            V3D fm_avg = Zero3d;
            for (const auto &fm : static_frame_means_) fm_avg += fm;
            fm_avg /= static_cast<double>(nf);
            V3D fm_var = Zero3d;
            for (const auto &fm : static_frame_means_) {
              const V3D d = fm - fm_avg;
              fm_var += d.cwiseProduct(d);
            }
            fm_var /= static_cast<double>((nf - 1) * nf);
            noise_mean_var = std::max(noise_mean_var, std::max({fm_var(0), fm_var(1), fm_var(2)}));
          }
          const double var_sens = p22_inf + noise_mean_var;
          static_var_sens_used_ = var_sens;
          const double sigma_w = ie_sigma_w_e(cfg_.latitude_deg);

          ie_apply_unified_bg_wE_block(P, R_W, var_sens, var_sens, sigma_w, 1.0);
          kf_state.change_x(x);
          kf_state.change_P(P);

          if (newly_confirmed) {
            const double rads2dph = (180.0 / M_PI) * 3600.0;
            ROS_INFO("[IE-v2] Online static startup confirmed (kappa=1, T_stat=%.2fs, N=%zu): bg=[%.2f, %.2f, %.2f] dph, sigma_sens=%.2f dph",
                     static_T_dur_, static_gyr_count_,
                     b_cal(0) * rads2dph, b_cal(1) * rads2dph, b_cal(2) * rads2dph,
                     std::sqrt(var_sens) * rads2dph);
          }
        }
      }
    } else {
      static_possible_ = false;
      static_locked_off_ = true;
      ROS_INFO("[IE-v2] Static startup locked off (confirmed=%d, T_stat=%.2fs, gyr_std_ok=%d[%.2e/%.2e], gyr_norm_ok=%d[%.2e/%.2e], acc_norm_ok=%d[%.3f/%.3f])",
               static_confirmed_ ? 1 : 0, static_T_dur_,
               chk.gyr_std_ok ? 1 : 0, chk.max_gyr_std, chk.gyr_std_thr,
               chk.gyr_norm_ok ? 1 : 0, chk.gyr_norm, chk.gyr_norm_thr,
               chk.acc_norm_ok ? 1 : 0, chk.acc_norm_err, chk.acc_norm_thr);
    }
  }

  void Process(const MeasureGroup &meas,
               esekfom::esekf<state_ie, 14, input_ikfom> &kf_state,
               PointCloudXYZI::Ptr cur_pcl_un_)
  {
    if (meas.imu.empty()) return;
    ROS_ASSERT(meas.lidar != nullptr);

    if (imu_need_init_) {
      IMU_init_ie(meas, kf_state, init_iter_num_);
      last_imu_ = meas.imu.back();
      if (init_iter_num_ > MAX_INI_COUNT) {
        imu_need_init_ = false;
        const auto s = kf_state.get_x();
        const auto euler_deg = SO3ToEuler(s.rot);
        const double rads2dph = (180.0 / M_PI) * 3600.0;
        ROS_INFO("[IE-v2] IMU Init Done: rot_rpy=[%.3f, %.3f, %.3f] deg, mean_acc=%.4f, lat=%.3f deg, mode=%s, sigma_c=%.3f deg, bg0=[%.2f, %.2f, %.2f] dph, sigma_w=%.2f dph",
                 euler_deg[0], euler_deg[1], euler_deg[2], mean_acc_.norm(),
                 cfg_.latitude_deg,
                 cfg_.cold_start ? "cold(300dph)" : (cfg_.has_warm_bg ? "warm(kappa=0)" : "static_wait"),
                 init_sigma_common_used_deg_,
                 s.bg[0] * rads2dph, s.bg[1] * rads2dph, s.bg[2] * rads2dph,
                 ie_sigma_w_e(cfg_.latitude_deg) * rads2dph);
      }
      return;
    }

    UndistortPcl_ie(meas, kf_state, *cur_pcl_un_);
  }

 private:
  void fill_Q(double dt_abs, double v_norm)
  {
    Q_.setZero();
    if (dt_abs <= 1e-6) return;
    const double inv_dt = 1.0 / dt_abs;
    Q_.block<3, 3>(0, 0).diagonal() = V3D(cfg_.gyr_cov, cfg_.gyr_cov, cfg_.gyr_cov) * inv_dt;
    Q_.block<3, 3>(3, 3).diagonal() = V3D(cfg_.acc_cov, cfg_.acc_cov, cfg_.acc_cov) * inv_dt;
    Q_.block<3, 3>(6, 6).diagonal() = V3D(cfg_.b_gyr_cov_xy, cfg_.b_gyr_cov_xy, cfg_.b_gyr_cov_z) * inv_dt;
    Q_.block<3, 3>(9, 9).diagonal() = V3D(cfg_.b_acc_cov, cfg_.b_acc_cov, cfg_.b_acc_cov) * inv_dt;
    if (!cfg_.no_theta && !cfg_.v3_no_q_theta && v_norm >= cfg_.v_static_thresh) {
      const double deg2rad = M_PI / 180.0;
      const double q_th_rad2_per_m = cfg_.q_theta_deg2_per_m * deg2rad * deg2rad;
      const double q_th = q_th_rad2_per_m * v_norm * inv_dt;
      Q_(12, 12) = q_th;
      Q_(13, 13) = q_th;
    }
  }

  void IMU_init_ie(const MeasureGroup &meas,
                   esekfom::esekf<state_ie, 14, input_ikfom> &kf_state,
                   int &N)
  {
    V3D cur_acc;
    if (b_first_frame_) {
      Reset();
      N = 1;
      b_first_frame_ = false;
      const auto &imu_acc = meas.imu.front()->linear_acceleration;
      mean_acc_ << imu_acc.x, imu_acc.y, imu_acc.z;
      first_lidar_time = meas.lidar_beg_time;
    }

    for (const auto &imu : meas.imu) {
      const auto &imu_acc = imu->linear_acceleration;
      cur_acc << imu_acc.x, imu_acc.y, imu_acc.z;
      mean_acc_ += (cur_acc - mean_acc_) / N;
      N++;
    }

    // Track continuous static IMU samples starting from t=0 (unless cold_start)
    if (static_possible_ && !static_locked_off_) {
      if (checkImuStatic(meas.imu)) {
        if (static_t0_ < 0.0) {
          static_t0_ = meas.imu.front()->header.stamp.toSec();
        }
        V3D frame_gyr_sum = Zero3d;
        for (const auto &imu : meas.imu) {
          const V3D wm(imu->angular_velocity.x,
                       imu->angular_velocity.y,
                       imu->angular_velocity.z);
          static_gyr_sum_ += wm;
          frame_gyr_sum += wm;
          ++static_gyr_count_;
        }
        if (!meas.imu.empty()) {
          static_frame_means_.push_back(frame_gyr_sum / static_cast<double>(meas.imu.size()));
        }
        static_t_end_last_ = meas.imu.back()->header.stamp.toSec();
      } else {
        static_possible_ = false;
        static_locked_off_ = true;
      }
    }

    state_ie init_state = kf_state.get_x();
    V3D u_acc = (mean_acc_.norm() > 1e-3) ? V3D(mean_acc_.normalized()) : V3D(0.0, 0.0, 1.0);
    Eigen::Quaterniond q_init = Eigen::Quaterniond::FromTwoVectors(u_acc, V3D(0.0, 0.0, 1.0));
    q_init.normalize();
    const M3D R0 = q_init.toRotationMatrix();

    init_state.pos = vect3(Zero3d);
    init_state.rot = SO3(q_init);
    init_state.vel = vect3(Zero3d);
    init_state.ba = vect3(Zero3d);
    init_state.theta = vect2(Eigen::Vector2d::Zero());
    init_state.w_E = vect2(Eigen::Vector2d::Zero());
    init_state.offset_T_L_I = Lidar_T_wrt_IMU_;
    init_state.offset_R_L_I = Lidar_R_wrt_IMU_;

    const double dph2rads = (M_PI / 180.0) / 3600.0;
    const double sigma_w = ie_sigma_w_e(cfg_.latitude_deg);
    double var_sens_xy = 0.0;
    double var_sens_z = 0.0;

    if (cfg_.cold_start) {
      init_state.bg = vect3(Zero3d);
      const double s_cold = 300.0 * dph2rads;
      var_sens_xy = std::max(1e-18, s_cold * s_cold - sigma_w * sigma_w);
      var_sens_z = s_cold * s_cold;
    } else if (cfg_.has_warm_bg) {
      // Horizontal calibration: b_cal = bar{omega}_cal - e_z * Omega_E * sin(phi)
      const V3D b_cal = cfg_.warm_bg_rad_s - V3D(0.0, 0.0, ie_get_omega_e_z());
      init_state.bg = vect3(b_cal);
      const double s_warm = cfg_.warm_sigma_dph * dph2rads;
      var_sens_xy = std::max(1e-18, s_warm * s_warm - sigma_w * sigma_w);
      var_sens_z = s_warm * s_warm;
    } else if (static_possible_ && !static_locked_off_ && static_gyr_count_ > 0) {
      // Preliminary static gyro mean during t < 1.0 s (kappa stays 0 until continuous static >= 1.0 s confirms kappa=1)
      const V3D w_mean = static_gyr_sum_ / static_cast<double>(static_gyr_count_);
      const V3D b_prelim = w_mean - R0.transpose() * V3D(0.0, 0.0, ie_get_omega_e_z());
      init_state.bg = vect3(b_prelim);
      const double s_warm = cfg_.warm_sigma_dph * dph2rads;
      var_sens_xy = std::max(1e-18, s_warm * s_warm - sigma_w * sigma_w);
      var_sens_z = s_warm * s_warm;
    } else {
      // Uncalibrated dynamic start fallback (not cold_start, not warm_bg, gyro not static)
      init_state.bg = vect3(Zero3d);
      const double s_cold = 300.0 * dph2rads;
      var_sens_xy = std::max(1e-18, s_cold * s_cold - sigma_w * sigma_w);
      var_sens_z = s_cold * s_cold;
    }

    kf_state.change_x(init_state);

    // PRELOCK_IEV2.md Addendum B: revert Addendum A item 1; sigma_c is always 3 deg (cfg_.init_sigma_common_deg).
    const double sigma_c_deg = cfg_.init_sigma_common_deg;
    init_sigma_common_used_deg_ = sigma_c_deg;

    auto init_P = ie_build_init_P(
        R0, cfg_.no_theta,
        sigma_c_deg, cfg_.init_sigma_rot_xy_deg,
        var_sens_xy, var_sens_z, sigma_w,
        0.0,  // kappa = 0 at t=0; upgraded to kappa = 1 once static >= 1.0 s
        cfg_.init_sigma_ba_mg);
    kf_state.change_P(init_P);
  }

  void UndistortPcl_ie(const MeasureGroup &meas,
                       esekfom::esekf<state_ie, 14, input_ikfom> &kf_state,
                       PointCloudXYZI &pcl_out)
  {
    auto v_imu = meas.imu;
    v_imu.push_front(last_imu_);
    const double &imu_end_time = v_imu.back()->header.stamp.toSec();
    const double &pcl_beg_time = meas.lidar_beg_time;
    const double &pcl_end_time = meas.lidar_end_time;

    pcl_out = *(meas.lidar);
    sort(pcl_out.points.begin(), pcl_out.points.end(), time_list);

    state_ie imu_state = kf_state.get_x();
    IMUpose_.clear();
    IMUpose_.push_back(set_pose6d(0.0, acc_s_last_, angvel_last_,
                                  imu_state.vel, imu_state.pos,
                                  imu_state.rot.toRotationMatrix()));

    V3D angvel_avr, acc_avr, acc_imu, vel_imu, pos_imu;
    M3D R_imu;
    double dt = 0.0;
    input_ikfom in;

    for (auto it_imu = v_imu.begin(); it_imu < (v_imu.end() - 1); it_imu++) {
      auto &&head = *(it_imu);
      auto &&tail = *(it_imu + 1);
      if (tail->header.stamp.toSec() < last_lidar_end_time_) continue;

      angvel_avr << 0.5 * (head->angular_velocity.x + tail->angular_velocity.x),
                    0.5 * (head->angular_velocity.y + tail->angular_velocity.y),
                    0.5 * (head->angular_velocity.z + tail->angular_velocity.z);
      acc_avr << 0.5 * (head->linear_acceleration.x + tail->linear_acceleration.x),
                 0.5 * (head->linear_acceleration.y + tail->linear_acceleration.y),
                 0.5 * (head->linear_acceleration.z + tail->linear_acceleration.z);

      if (head->header.stamp.toSec() < last_lidar_end_time_) {
        dt = tail->header.stamp.toSec() - last_lidar_end_time_;
      } else {
        dt = tail->header.stamp.toSec() - head->header.stamp.toSec();
      }

      in.acc = acc_avr;
      in.gyro = angvel_avr;
      const double v_norm = V3D(imu_state.vel[0], imu_state.vel[1], imu_state.vel[2]).norm();
      fill_Q(std::fabs(dt), v_norm);
      kf_state.predict_ie(dt, Q_, in);

      imu_state = kf_state.get_x();
      const M3D R_cur = imu_state.rot.toRotationMatrix();
      angvel_last_ = angvel_avr - V3D(imu_state.bg[0], imu_state.bg[1], imu_state.bg[2])
                     - R_cur.transpose() * ie_omega_e_w(imu_state);
      acc_s_last_ = R_cur *
                        (acc_avr - V3D(imu_state.ba[0], imu_state.ba[1], imu_state.ba[2])) +
                    V3D(0.0, 0.0, -cfg_.g_mag);

      double offs_t = tail->header.stamp.toSec() - pcl_beg_time;
      IMUpose_.push_back(set_pose6d(offs_t, acc_s_last_, angvel_last_,
                                    imu_state.vel, imu_state.pos,
                                    R_cur));
    }

    double note = pcl_end_time > imu_end_time ? 1.0 : -1.0;
    dt = note * (pcl_end_time - imu_end_time);
    const double v_norm_end = V3D(imu_state.vel[0], imu_state.vel[1], imu_state.vel[2]).norm();
    fill_Q(std::fabs(dt), v_norm_end);
    kf_state.predict_ie(dt, Q_, in);

    imu_state = kf_state.get_x();
    last_imu_ = meas.imu.back();
    last_lidar_end_time_ = pcl_end_time;

    if (pcl_out.points.begin() == pcl_out.points.end()) return;

    if (lidar_type != MARSIM) {
      const M3D R_th_e = ie_R_theta(imu_state.theta);
      const V3D pos_e(imu_state.pos[0], imu_state.pos[1], imu_state.pos[2]);
      auto it_pcl = pcl_out.points.end() - 1;
      for (auto it_kp = IMUpose_.end() - 1; it_kp != IMUpose_.begin(); it_kp--) {
        auto head = it_kp - 1;
        auto tail = it_kp;
        R_imu << MAT_FROM_ARRAY(head->rot);
        vel_imu << VEC_FROM_ARRAY(head->vel);
        pos_imu << VEC_FROM_ARRAY(head->pos);
        acc_imu << VEC_FROM_ARRAY(tail->acc);
        angvel_avr << VEC_FROM_ARRAY(tail->gyr);

        for (; it_pcl->curvature / double(1000) > head->offset_time; it_pcl--) {
          dt = it_pcl->curvature / double(1000) - head->offset_time;
          M3D R_i(R_imu * Exp(angvel_avr, dt));
          V3D P_i(it_pcl->x, it_pcl->y, it_pcl->z);
          V3D T_ei = R_th_e * (pos_imu - pos_e) + vel_imu * dt + 0.5 * acc_imu * dt * dt;
          V3D P_compensate = imu_state.offset_R_L_I.conjugate() *
                             (imu_state.rot.conjugate() *
                                  (R_i * (imu_state.offset_R_L_I * P_i + imu_state.offset_T_L_I) + T_ei) -
                              imu_state.offset_T_L_I);

          it_pcl->x = P_compensate(0);
          it_pcl->y = P_compensate(1);
          it_pcl->z = P_compensate(2);
          if (it_pcl == pcl_out.points.begin()) break;
        }
      }
    }
  }

  IeConfig cfg_;
  Eigen::Matrix<double, 14, 14> Q_;
  sensor_msgs::ImuConstPtr last_imu_;
  std::vector<Pose6D> IMUpose_;
  M3D Lidar_R_wrt_IMU_;
  V3D Lidar_T_wrt_IMU_;
  V3D mean_acc_;
  V3D angvel_last_;
  V3D acc_s_last_;
  double start_timestamp_;
  double last_lidar_end_time_;
  int init_iter_num_;
  bool b_first_frame_;
  bool imu_need_init_;

  // Online static startup detector state
  bool static_possible_;
  bool static_locked_off_;
  bool static_confirmed_;
  V3D static_gyr_sum_;
  size_t static_gyr_count_;
  double static_t0_;
  double static_t_end_last_;
  double static_T_dur_;
  double static_var_sens_used_ = 1e-8;
  std::vector<V3D> static_frame_means_;
  double init_sigma_common_used_deg_;
};

#endif  // IE_IMU_PROCESSING_HPP
