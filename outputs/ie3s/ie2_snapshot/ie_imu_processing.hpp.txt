#ifndef IE_IMU_PROCESSING_HPP
#define IE_IMU_PROCESSING_HPP

#include <cmath>
#include <deque>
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
      : b_first_frame_(true), imu_need_init_(true), is_static_init_(true),
        start_timestamp_(-1.0), last_lidar_end_time_(0.0), first_lidar_time(0.0),
        lidar_type(0), init_iter_num_(1)
  {
    Q_.setZero();
    cov_acc_ = V3D(0.1, 0.1, 0.1);
    cov_gyr_ = V3D(0.1, 0.1, 0.1);
    mean_acc_ = V3D(0.0, 0.0, G_m_s2);
    mean_gyr_ = Zero3d;
    bg_init_ = Zero3d;
    angvel_last_ = Zero3d;
    acc_s_last_ = Zero3d;
    Lidar_T_wrt_IMU_ = Zero3d;
    Lidar_R_wrt_IMU_ = Eye3d;
    last_imu_.reset(new sensor_msgs::Imu());
  }

  void set_config(const IeConfig &cfg) { cfg_ = cfg; }
  void set_extrinsic(const V3D &transl, const M3D &rot) {
    Lidar_T_wrt_IMU_ = transl;
    Lidar_R_wrt_IMU_ = rot;
  }
  bool is_imu_inited() const { return !imu_need_init_; }
  bool is_static_init() const { return is_static_init_; }
  const V3D &bg_init() const { return bg_init_; }

  double first_lidar_time;
  int lidar_type;

  void Reset()
  {
    mean_acc_ = V3D(0.0, 0.0, G_m_s2);
    mean_gyr_ = Zero3d;
    cov_acc_ = Zero3d;
    cov_gyr_ = Zero3d;
    angvel_last_ = Zero3d;
    imu_need_init_ = true;
    start_timestamp_ = -1.0;
    init_iter_num_ = 1;
    IMUpose_.clear();
    last_imu_.reset(new sensor_msgs::Imu());
  }

  void Process(const MeasureGroup &meas,
               esekfom::esekf<state_ie, 14, input_ikfom> &kf_state,
               PointCloudXYZI::Ptr cur_pcl_un_,
               bool ba_frozen,
               bool theta_frozen = false)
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
        ROS_INFO("[IE] IMU Initial Done: static=%d rot_rpy=[%.3f, %.3f, %.3f] deg, bg_init=[%.2f, %.2f, %.2f] dph, mean_acc_norm=%.4f (acc_scale=1.0 fixed)",
                 is_static_init_ ? 1 : 0,
                 euler_deg[0], euler_deg[1], euler_deg[2],
                 bg_init_[0] * (180.0 / M_PI) * 3600.0,
                 bg_init_[1] * (180.0 / M_PI) * 3600.0,
                 bg_init_[2] * (180.0 / M_PI) * 3600.0,
                 mean_acc_.norm());
      }
      return;
    }

    UndistortPcl_ie(meas, kf_state, *cur_pcl_un_, ba_frozen, theta_frozen);
  }

 private:
  void fill_Q(double dt_abs, double v_norm, bool ba_frozen, bool theta_frozen)
  {
    Q_.setZero();
    if (dt_abs <= 1e-6) return;
    const double inv_dt = 1.0 / dt_abs;
    Q_.block<3, 3>(0, 0).diagonal() = V3D(cfg_.gyr_cov, cfg_.gyr_cov, cfg_.gyr_cov) * inv_dt;
    Q_.block<3, 3>(3, 3).diagonal() = V3D(cfg_.acc_cov, cfg_.acc_cov, cfg_.acc_cov) * inv_dt;
    Q_.block<3, 3>(6, 6).diagonal() = V3D(cfg_.b_gyr_cov_xy, cfg_.b_gyr_cov_xy, cfg_.b_gyr_cov_z) * inv_dt;
    if (!ba_frozen) {
      Q_.block<3, 3>(9, 9).diagonal() = V3D(cfg_.b_acc_cov, cfg_.b_acc_cov, cfg_.b_acc_cov) * inv_dt;
    }
    if (!cfg_.no_theta && !theta_frozen && v_norm >= cfg_.v_static_thresh) {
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
    V3D cur_acc, cur_gyr;
    if (b_first_frame_) {
      Reset();
      N = 1;
      b_first_frame_ = false;
      const auto &imu_acc = meas.imu.front()->linear_acceleration;
      const auto &gyr_acc = meas.imu.front()->angular_velocity;
      mean_acc_ << imu_acc.x, imu_acc.y, imu_acc.z;
      mean_gyr_ << gyr_acc.x, gyr_acc.y, gyr_acc.z;
      first_lidar_time = meas.lidar_beg_time;
    }

    for (const auto &imu : meas.imu) {
      const auto &imu_acc = imu->linear_acceleration;
      const auto &gyr_acc = imu->angular_velocity;
      cur_acc << imu_acc.x, imu_acc.y, imu_acc.z;
      cur_gyr << gyr_acc.x, gyr_acc.y, gyr_acc.z;

      mean_acc_ += (cur_acc - mean_acc_) / N;
      mean_gyr_ += (cur_gyr - mean_gyr_) / N;

      cov_acc_ = cov_acc_ * (N - 1.0) / N + (cur_acc - mean_acc_).cwiseProduct(cur_acc - mean_acc_) * (N - 1.0) / (N * N);
      cov_gyr_ = cov_gyr_ * (N - 1.0) / N + (cur_gyr - mean_gyr_).cwiseProduct(cur_gyr - mean_gyr_) * (N - 1.0) / (N * N);
      N++;
    }

    // Detect static vs dynamic start (Carbon #6: never pollute bg with turning angular velocity)
    // Note: original FAST-LIO2 recursion cov = cov*(N-1)/N + diff^2*(N-1)/N^2 accumulates ~var/N;
    // compute exact std directly from the batch of samples instead for clarity.
    V3D var_acc = Zero3d;
    for (const auto &imu : meas.imu) {
      V3D a(imu->linear_acceleration.x, imu->linear_acceleration.y, imu->linear_acceleration.z);
      V3D d = a - mean_acc_;
      var_acc += d.cwiseProduct(d);
    }
    const double n_samp = std::max(1.0, static_cast<double>(meas.imu.size()));
    const double std_a = std::sqrt(var_acc.sum() / n_samp);
    const double acc_norm_err = std::fabs(mean_acc_.norm() - cfg_.g_mag);
    is_static_init_ = (mean_gyr_.norm() < 0.005) && (std_a < 0.05) && (acc_norm_err < 0.10);

    state_ie init_state = kf_state.get_x();
    // Align -mean_acc with g_w = (0, 0, -g), equivalently align mean_acc with (0, 0, +1)
    V3D u_acc = (mean_acc_.norm() > 1e-3) ? V3D(mean_acc_.normalized()) : V3D(0.0, 0.0, 1.0);
    Eigen::Quaterniond q_init = Eigen::Quaterniond::FromTwoVectors(u_acc, V3D(0.0, 0.0, 1.0));
    q_init.normalize();
    init_state.pos = vect3(Zero3d);
    init_state.rot = SO3(q_init);
    init_state.vel = vect3(Zero3d);
    init_state.bg = is_static_init_ ? vect3(mean_gyr_) : vect3(Zero3d);
    bg_init_ = V3D(init_state.bg[0], init_state.bg[1], init_state.bg[2]);
    init_state.ba = vect3(Zero3d);
    init_state.theta = vect2(Eigen::Vector2d::Zero());
    init_state.offset_T_L_I = Lidar_T_wrt_IMU_;
    init_state.offset_R_L_I = Lidar_R_wrt_IMU_;
    kf_state.change_x(init_state);

    esekfom::esekf<state_ie, 14, input_ikfom>::cov init_P;
    init_P.setZero();
    const double deg2rad = M_PI / 180.0;
    const double dph2rads = deg2rad / 3600.0;
    const double s_rot_xy = cfg_.init_sigma_rot_xy_deg * deg2rad;
    const double s_theta = cfg_.no_theta ? 1e-5 : (cfg_.init_sigma_theta_deg * deg2rad);
    const double s_bg = (is_static_init_ ? cfg_.init_sigma_bg_static_dph : cfg_.init_sigma_bg_dynamic_dph) * dph2rads;

    init_P.block<3, 3>(0, 0) = 1e-4 * Eigen::Matrix3d::Identity();
    init_P(3, 3) = init_P(4, 4) = s_rot_xy * s_rot_xy;
    init_P(5, 5) = 1e-4;
    init_P.block<3, 3>(6, 6) = 1e-5 * Eigen::Matrix3d::Identity();
    init_P.block<3, 3>(9, 9) = 1e-5 * Eigen::Matrix3d::Identity();
    init_P.block<3, 3>(12, 12) = 4.0 * Eigen::Matrix3d::Identity();
    init_P.block<3, 3>(15, 15) = (s_bg * s_bg) * Eigen::Matrix3d::Identity();
    init_P.block<3, 3>(18, 18) = 1e-10 * Eigen::Matrix3d::Identity();  // frozen on [0, ba_freeze_T]
    init_P(21, 21) = init_P(22, 22) = s_theta * s_theta;
    kf_state.change_P(init_P);
  }

  void UndistortPcl_ie(const MeasureGroup &meas,
                       esekfom::esekf<state_ie, 14, input_ikfom> &kf_state,
                       PointCloudXYZI &pcl_out,
                       bool ba_frozen,
                       bool theta_frozen)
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
      // acc_scale = 1.0 fixed (Carbon #6)

      if (head->header.stamp.toSec() < last_lidar_end_time_) {
        dt = tail->header.stamp.toSec() - last_lidar_end_time_;
      } else {
        dt = tail->header.stamp.toSec() - head->header.stamp.toSec();
      }

      in.acc = acc_avr;
      in.gyro = angvel_avr;
      const double v_norm = V3D(imu_state.vel[0], imu_state.vel[1], imu_state.vel[2]).norm();
      fill_Q(std::fabs(dt), v_norm, ba_frozen, theta_frozen);
      kf_state.predict_ie(dt, Q_, in);

      imu_state = kf_state.get_x();
      angvel_last_ = angvel_avr - V3D(imu_state.bg[0], imu_state.bg[1], imu_state.bg[2]);
      acc_s_last_ = imu_state.rot.toRotationMatrix() *
                        (acc_avr - V3D(imu_state.ba[0], imu_state.ba[1], imu_state.ba[2])) +
                    V3D(0.0, 0.0, -cfg_.g_mag);

      double offs_t = tail->header.stamp.toSec() - pcl_beg_time;
      IMUpose_.push_back(set_pose6d(offs_t, acc_s_last_, angvel_last_,
                                    imu_state.vel, imu_state.pos,
                                    imu_state.rot.toRotationMatrix()));
    }

    double note = pcl_end_time > imu_end_time ? 1.0 : -1.0;
    dt = note * (pcl_end_time - imu_end_time);
    const double v_norm_end = V3D(imu_state.vel[0], imu_state.vel[1], imu_state.vel[2]).norm();
    fill_Q(std::fabs(dt), v_norm_end, ba_frozen, theta_frozen);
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
          // Carbon #4c: map-frame pos difference rotated by R(theta) into gravity frame W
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
  V3D mean_gyr_;
  V3D cov_acc_;
  V3D cov_gyr_;
  V3D bg_init_;
  V3D angvel_last_;
  V3D acc_s_last_;
  double start_timestamp_;
  double last_lidar_end_time_;
  int init_iter_num_;
  bool b_first_frame_;
  bool imu_need_init_;
  bool is_static_init_;
};

#endif  // IE_IMU_PROCESSING_HPP
