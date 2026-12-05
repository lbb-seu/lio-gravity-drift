#pragma once

#include <Eigen/Core>
#include <Eigen/Geometry>
#include <cmath>
#include <cstdint>
#include <fstream>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

#include "e2/so3.hpp"
#include "e2/voxel_map.hpp"

namespace e2 {

struct FilterConfig {
  int point_filter_num = 4;
  float blind = 2.0f;
  float det_range = 150.0f;
  float max_range = 0.0f;        // F6: <= 0 disables (uses det_range only)
  double cone_delta_deg = 0.0;   // F6: 0.0 disables; z += rho_h * tan(delta)
  float filter_size_surf = 0.5f;
  float filter_size_map = 0.5f;
};

inline float apply_cone_delta_z(float x, float y, float z, double tan_cone_delta) {
  if (tan_cone_delta == 0.0) return z;
  const double rho_h = std::sqrt(static_cast<double>(x) * x + static_cast<double>(y) * y);
  return z + static_cast<float>(rho_h * tan_cone_delta);
}

inline void apply_map_tilt_around(std::vector<MapPoint>& pts,
                                  const Eigen::Vector3d& p_ref,
                                  double roll_deg,
                                  double pitch_deg) {
  if (roll_deg == 0.0 && pitch_deg == 0.0) return;
  const Eigen::Matrix3d R_tilt = euler_zyx_to_rot(
      roll_deg * M_PI / 180.0, pitch_deg * M_PI / 180.0, 0.0);
  for (auto& mp : pts) {
    const Eigen::Vector3d pw(mp.x, mp.y, mp.z);
    const Eigen::Vector3d pw_t = R_tilt * (pw - p_ref) + p_ref;
    mp.x = static_cast<float>(pw_t.x());
    mp.y = static_cast<float>(pw_t.y());
    mp.z = static_cast<float>(pw_t.z());
  }
}

struct RawPoint {
  float x = 0.0f;
  float y = 0.0f;
  float z = 0.0f;
  float t_rel = 0.0f;  // seconds from frame start
};

inline std::vector<RawPoint> load_odyssey_scan(const std::string& bin_path,
                                               const FilterConfig& cfg) {
  std::ifstream ifs(bin_path, std::ios::binary | std::ios::ate);
  if (!ifs) {
    throw std::runtime_error("Failed to open scan: " + bin_path);
  }
  const std::streamsize nbytes = ifs.tellg();
  ifs.seekg(0, std::ios::beg);
  const size_t nfloats = static_cast<size_t>(nbytes) / sizeof(float);
  const size_t npts = nfloats / 6;
  std::vector<float> buf(npts * 6);
  ifs.read(reinterpret_cast<char*>(buf.data()), static_cast<std::streamsize>(npts * 6 * sizeof(float)));

  std::vector<RawPoint> out;
  out.reserve(npts / std::max(1, cfg.point_filter_num));

  const float blind_sq = cfg.blind * cfg.blind;
  const float det_sq = cfg.det_range * cfg.det_range;
  const float max_range_sq = (cfg.max_range > 0.0f) ? (cfg.max_range * cfg.max_range) : -1.0f;
  const double tan_cone_delta = (cfg.cone_delta_deg != 0.0) ? std::tan(cfg.cone_delta_deg * M_PI / 180.0) : 0.0;
  size_t valid_idx = 0;

  for (size_t i = 0; i < npts; ++i) {
    const float x = buf[6 * i + 0];
    const float y = buf[6 * i + 1];
    const float z = buf[6 * i + 2];
    const float t_ns = buf[6 * i + 3];
    if (!std::isfinite(x) || !std::isfinite(y) || !std::isfinite(z) || !std::isfinite(t_ns)) {
      continue;
    }
    if (t_ns < 0.0f || t_ns > 1.5e8f) continue;
    const float r2 = x * x + y * y + z * z;
    if (!(r2 > 0.04f)) continue;

    const size_t cur_valid = valid_idx++;
    if (cfg.point_filter_num > 1 && (cur_valid % static_cast<size_t>(cfg.point_filter_num) != 0)) {
      continue;
    }
    if (r2 < blind_sq || r2 > det_sq) continue;
    if (max_range_sq > 0.0f && r2 > max_range_sq) continue;

    const float z_out = apply_cone_delta_z(x, y, z, tan_cone_delta);
    out.push_back({x, y, z_out, t_ns * 1e-9f});
  }
  return out;
}

inline void deskew_scan(const std::vector<RawPoint>& raw,
                        double t_ref,
                        double dt_offset,
                        const Eigen::Matrix3d& R_ext,
                        const PoseTrajectory& traj,
                        Eigen::Matrix3d& R_ref_out,
                        Eigen::Vector3d& p_ref_out,
                        std::vector<Eigen::Vector3f>* world_pts_out,
                        std::vector<BodyPoint>* body_pts_out) {
  const double t0 = t_ref + dt_offset;
  traj.interpolate(t0, R_ref_out, p_ref_out);
  const Eigen::Matrix3d R_ref_T = R_ref_out.transpose();

  if (world_pts_out) {
    world_pts_out->clear();
    world_pts_out->reserve(raw.size());
  }
  if (body_pts_out) {
    body_pts_out->clear();
    body_pts_out->reserve(raw.size());
  }

  Eigen::Matrix3d R_pt;
  Eigen::Vector3d p_pt;
  for (const auto& rp : raw) {
    const double t_pt = t0 + static_cast<double>(rp.t_rel);
    traj.interpolate(t_pt, R_pt, p_pt);
    const Eigen::Vector3d p_lidar(rp.x, rp.y, rp.z);
    const Eigen::Vector3d p_w = R_pt * (R_ext * p_lidar) + p_pt;
    if (world_pts_out) {
      world_pts_out->emplace_back(static_cast<float>(p_w.x()),
                                  static_cast<float>(p_w.y()),
                                  static_cast<float>(p_w.z()));
    }
    if (body_pts_out) {
      const Eigen::Vector3d p_b = R_ref_T * (p_w - p_ref_out);
      body_pts_out->push_back({static_cast<float>(p_b.x()),
                               static_cast<float>(p_b.y()),
                               static_cast<float>(p_b.z()),
                               rp.t_rel});
    }
  }
}

inline PoseTrajectory load_pose_trajectory(const std::string& path) {
  std::ifstream ifs(path);
  if (!ifs) throw std::runtime_error("Failed to open pose file: " + path);
  std::vector<TimedPose> poses;
  std::string line;
  while (std::getline(ifs, line)) {
    if (line.empty() || line[0] == '#') continue;
    std::istringstream iss(line);
    double t, tx, ty, tz, qx, qy, qz, qw;
    if (!(iss >> t >> tx >> ty >> tz >> qx >> qy >> qz >> qw)) continue;
    TimedPose tp;
    tp.t = t;
    tp.p = Eigen::Vector3d(tx, ty, tz);
    tp.R = Eigen::Quaterniond(qw, qx, qy, qz).normalized().toRotationMatrix();
    poses.push_back(tp);
  }
  PoseTrajectory traj;
  traj.set_poses(std::move(poses));
  return traj;
}

inline std::vector<int64_t> load_timestamps_ns(const std::string& path) {
  std::ifstream ifs(path);
  if (!ifs) throw std::runtime_error("Failed to open timestamps file: " + path);
  std::vector<int64_t> out;
  int64_t v = 0;
  while (ifs >> v) {
    out.push_back(v);
  }
  return out;
}

}  // namespace e2
