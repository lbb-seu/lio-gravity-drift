#pragma once

#include <Eigen/Core>
#include <Eigen/Geometry>
#include <algorithm>
#include <cmath>
#include <vector>

namespace e2 {

inline Eigen::Matrix3d skew(const Eigen::Vector3d& v) {
  Eigen::Matrix3d m;
  m << 0.0, -v.z(), v.y(),
       v.z(), 0.0, -v.x(),
      -v.y(), v.x(), 0.0;
  return m;
}

inline Eigen::Matrix3d exp_so3(const Eigen::Vector3d& w) {
  const double theta = w.norm();
  if (theta < 1e-10) {
    const Eigen::Matrix3d W = skew(w);
    return Eigen::Matrix3d::Identity() + W + 0.5 * W * W;
  }
  const Eigen::Matrix3d K = skew(w / theta);
  return Eigen::Matrix3d::Identity() + std::sin(theta) * K + (1.0 - std::cos(theta)) * (K * K);
}

inline Eigen::Vector3d log_so3(const Eigen::Matrix3d& R) {
  const double cos_theta = std::clamp(0.5 * (R.trace() - 1.0), -1.0, 1.0);
  const double theta = std::acos(cos_theta);
  const Eigen::Vector3d v(R(2, 1) - R(1, 2), R(0, 2) - R(2, 0), R(1, 0) - R(0, 1));
  if (theta < 1e-7) {
    return 0.5 * v * (1.0 + theta * theta / 6.0);
  }
  if (M_PI - theta < 1e-5) {
    Eigen::AngleAxisd aa(R);
    return aa.angle() * aa.axis();
  }
  return (theta / (2.0 * std::sin(theta))) * v;
}

// Extrinsic rotation from Euler XYZ (roll around X, pitch around Y, yaw around Z):
// R = Rz(yaw) * Ry(pitch) * Rx(roll)
inline Eigen::Matrix3d euler_zyx_to_rot(double roll_rad, double pitch_rad, double yaw_rad) {
  const Eigen::AngleAxisd rx(roll_rad, Eigen::Vector3d::UnitX());
  const Eigen::AngleAxisd ry(pitch_rad, Eigen::Vector3d::UnitY());
  const Eigen::AngleAxisd rz(yaw_rad, Eigen::Vector3d::UnitZ());
  return (rz * ry * rx).toRotationMatrix();
}

struct TimedPose {
  double t = 0.0;
  Eigen::Matrix3d R = Eigen::Matrix3d::Identity();
  Eigen::Vector3d p = Eigen::Vector3d::Zero();
};

class PoseTrajectory {
 public:
  void set_poses(std::vector<TimedPose> poses) {
    poses_ = std::move(poses);
    quats_.resize(poses_.size());
    for (size_t i = 0; i < poses_.size(); ++i) {
      quats_[i] = Eigen::Quaterniond(poses_[i].R).normalized();
      if (i > 0 && quats_[i].dot(quats_[i - 1]) < 0.0) {
        quats_[i].coeffs() *= -1.0;
      }
    }
  }

  bool empty() const { return poses_.empty(); }
  size_t size() const { return poses_.size(); }
  const TimedPose& at(size_t i) const { return poses_[i]; }

  // SLERP for rotation + linear interpolation for translation
  bool interpolate(double t_query, Eigen::Matrix3d& R_out, Eigen::Vector3d& p_out) const {
    if (poses_.empty()) return false;
    if (poses_.size() == 1 || t_query <= poses_.front().t) {
      R_out = poses_.front().R;
      p_out = poses_.front().p;
      return true;
    }
    if (t_query >= poses_.back().t) {
      R_out = poses_.back().R;
      p_out = poses_.back().p;
      return true;
    }
    auto it = std::lower_bound(
        poses_.begin(), poses_.end(), t_query,
        [](const TimedPose& a, double t) { return a.t < t; });
    size_t idx1 = static_cast<size_t>(std::distance(poses_.begin(), it));
    if (idx1 == 0) idx1 = 1;
    size_t idx0 = idx1 - 1;
    const double dt = poses_[idx1].t - poses_[idx0].t;
    const double u = (dt > 1e-12) ? std::clamp((t_query - poses_[idx0].t) / dt, 0.0, 1.0) : 0.0;
    p_out = (1.0 - u) * poses_[idx0].p + u * poses_[idx1].p;
    Eigen::Quaterniond q = quats_[idx0].slerp(u, quats_[idx1]).normalized();
    R_out = q.toRotationMatrix();
    return true;
  }

 private:
  std::vector<TimedPose> poses_;
  std::vector<Eigen::Quaterniond> quats_;
};

}  // namespace e2
