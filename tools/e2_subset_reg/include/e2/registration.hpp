#pragma once

#include <Eigen/Core>
#include <Eigen/Dense>
#include <Eigen/Eigenvalues>
#include <utility>
#include <cmath>
#include <vector>

#include "e2/esti_plane.hpp"
#include "e2/so3.hpp"
#include "e2/voxel_map.hpp"

namespace e2 {

struct RegConfig {
  int max_iters = 10;
  float plane_thresh = 0.1f;
  float max_nn_sq_dist = 5.0f;
  float s_thresh = 0.9f;
  bool fixed_assoc = false;
  double conv_trans = 1e-3;
  double conv_rot = 5e-5;
  double min_eff_ratio = 0.3;  // E2 v3 (was 0.6; convergence no longer required, see DESIGN v3)
  bool corner_filter = false;
  double corner_max_nn_dist = 0.8;
  double corner_eig_ratio = 0.05;
};

struct RegResult {
  Eigen::Vector3d e_rot = Eigen::Vector3d::Zero();
  Eigen::Vector3d t_err = Eigen::Vector3d::Zero();
  double t_err_norm = 0.0;
  int n_input = 0;
  int n_eff = 0;
  int n_iters = 0;
  bool converged = false;
  bool failed = true;
  double res_mean = 0.0;
};

struct FixedPlaneAssoc {
  int pt_idx = -1;
  Eigen::Vector3d n = Eigen::Vector3d::Zero();
  double d = 0.0;
};

inline bool passes_corner_filter(const std::vector<pcl::PointXYZ>& near_pts,
                                 const std::vector<float>& sq_dists,
                                 double max_nn_dist,
                                 double max_eig_ratio) {
  if (static_cast<int>(near_pts.size()) < kNumMatchPoints ||
      static_cast<int>(sq_dists.size()) < kNumMatchPoints) {
    return false;
  }
  if (std::sqrt(static_cast<double>(sq_dists[kNumMatchPoints - 1])) >= max_nn_dist) {
    return false;
  }
  Eigen::Vector3d mu = Eigen::Vector3d::Zero();
  for (int j = 0; j < kNumMatchPoints; ++j) {
    mu += Eigen::Vector3d(near_pts[j].x, near_pts[j].y, near_pts[j].z);
  }
  mu /= static_cast<double>(kNumMatchPoints);

  Eigen::Matrix3d cov = Eigen::Matrix3d::Zero();
  for (int j = 0; j < kNumMatchPoints; ++j) {
    const Eigen::Vector3d d(near_pts[j].x - mu.x(),
                            near_pts[j].y - mu.y(),
                            near_pts[j].z - mu.z());
    cov.noalias() += d * d.transpose();
  }
  Eigen::SelfAdjointEigenSolver<Eigen::Matrix3d> es(cov, Eigen::EigenvaluesOnly);
  if (es.info() != Eigen::Success) return false;
  const double lam0 = std::max(0.0, es.eigenvalues()(0));
  const double lam1 = es.eigenvalues()(1);
  if (lam1 <= 1e-12) return false;
  if (lam0 / lam1 >= max_eig_ratio) return false;
  return true;
}

inline RegResult register_subset(const std::vector<BodyPoint>& pts,
                                 const Eigen::Matrix3d& R_ref,
                                 const Eigen::Vector3d& p_ref,
                                 const MapKdTree& map,
                                 const RegConfig& cfg,
                                 std::vector<int>* n_eff_trace = nullptr) {
  RegResult res;
  res.n_input = static_cast<int>(pts.size());
  if (pts.size() < 6 || map.size() < kNumMatchPoints) {
    res.failed = true;
    return res;
  }

  Eigen::Matrix3d R = R_ref;
  Eigen::Vector3d t = p_ref;

  std::vector<FixedPlaneAssoc> fixed_assocs;
  std::vector<pcl::PointXYZ> near_pts;
  std::vector<float> sq_dists;
  near_pts.reserve(kNumMatchPoints);
  sq_dists.reserve(kNumMatchPoints);

  int final_eff = 0;
  double final_res_sum = 0.0;
  bool converged = false;
  int iters_done = 0;
  bool aborted = false;  // E2 v3: hard numerical abort

  for (int iter = 0; iter < cfg.max_iters; ++iter) {
    iters_done = iter + 1;
    Eigen::Matrix<double, 6, 6> H = Eigen::Matrix<double, 6, 6>::Zero();
    Eigen::Matrix<double, 6, 1> g = Eigen::Matrix<double, 6, 1>::Zero();
    int n_eff = 0;
    double res_sum = 0.0;

    if (!cfg.fixed_assoc || iter == 0) {
      if (cfg.fixed_assoc) {
        fixed_assocs.clear();
        fixed_assocs.reserve(pts.size());
      }
      for (int i = 0; i < static_cast<int>(pts.size()); ++i) {
        const Eigen::Vector3d p_b(pts[i].x, pts[i].y, pts[i].z);
        const Eigen::Vector3d p_w = R * p_b + t;

        if (!map.nearest_k(static_cast<float>(p_w.x()),
                           static_cast<float>(p_w.y()),
                           static_cast<float>(p_w.z()),
                           kNumMatchPoints, near_pts, sq_dists)) {
          continue;
        }
        if (sq_dists[kNumMatchPoints - 1] > cfg.max_nn_sq_dist) continue;
        if (cfg.corner_filter &&
            !passes_corner_filter(near_pts, sq_dists, cfg.corner_max_nn_dist, cfg.corner_eig_ratio)) {
          continue;
        }

        Eigen::Matrix<float, 4, 1> pabcd;
        if (!esti_plane<float>(pabcd, near_pts, cfg.plane_thresh)) continue;

        const float pd2 = pabcd(0) * static_cast<float>(p_w.x()) +
                          pabcd(1) * static_cast<float>(p_w.y()) +
                          pabcd(2) * static_cast<float>(p_w.z()) +
                          pabcd(3);
        const float p_norm = static_cast<float>(p_b.norm());
        if (p_norm <= 1e-6f) continue;
        const float s = 1.0f - 0.9f * std::fabs(pd2) / std::sqrt(p_norm);
        if (s <= cfg.s_thresh) continue;

        const Eigen::Vector3d n(pabcd(0), pabcd(1), pabcd(2));
        const double d = pabcd(3);
        if (cfg.fixed_assoc) {
          fixed_assocs.push_back({i, n, d});
        }

        const Eigen::Vector3d C = R.transpose() * n;
        const Eigen::Vector3d A = p_b.cross(C);
        Eigen::Matrix<double, 6, 1> J;
        J.head<3>() = n;
        J.tail<3>() = A;

        const double r = static_cast<double>(pd2);
        H.noalias() += J * J.transpose();
        g.noalias() -= J * r;
        res_sum += std::fabs(r);
        n_eff++;
      }
    } else {
      for (const auto& fa : fixed_assocs) {
        const Eigen::Vector3d p_b(pts[fa.pt_idx].x, pts[fa.pt_idx].y, pts[fa.pt_idx].z);
        const Eigen::Vector3d p_w = R * p_b + t;
        const double r = fa.n.dot(p_w) + fa.d;
        const Eigen::Vector3d C = R.transpose() * fa.n;
        const Eigen::Vector3d A = p_b.cross(C);
        Eigen::Matrix<double, 6, 1> J;
        J.head<3>() = fa.n;
        J.tail<3>() = A;

        H.noalias() += J * J.transpose();
        g.noalias() -= J * r;
        res_sum += std::fabs(r);
        n_eff++;
      }
    }

    final_eff = n_eff;
    final_res_sum = res_sum;
    if (n_eff_trace != nullptr) n_eff_trace->push_back(n_eff);

    if (n_eff < 6) {
      converged = false;
      aborted = true;
      break;
    }

    Eigen::LDLT<Eigen::Matrix<double, 6, 6>> ldlt(H);
    if (ldlt.info() != Eigen::Success) {
      converged = false;
      aborted = true;
      break;
    }
    const Eigen::Matrix<double, 6, 1> dx = ldlt.solve(g);
    if (!dx.allFinite()) {
      converged = false;
      aborted = true;
      break;
    }
    if (dx.head<3>().norm() > 10.0 || dx.tail<3>().norm() > 1.0) {
      converged = false;
      aborted = true;
      break;
    }

    t += dx.head<3>();
    R = R * exp_so3(dx.tail<3>());

    if (dx.head<3>().norm() < cfg.conv_trans && dx.tail<3>().norm() < cfg.conv_rot) {
      converged = true;
      break;
    }
  }

  res.e_rot = log_so3(R_ref.transpose() * R);
  res.t_err = R_ref.transpose() * (t - p_ref);
  res.t_err_norm = (t - p_ref).norm();
  res.n_eff = final_eff;
  res.n_iters = iters_done;
  res.converged = converged;
  res.res_mean = (final_eff > 0) ? (final_res_sum / final_eff) : 0.0;
  // E2 v3: non-convergence within max_iters is recorded but not a failure (re-matching jitter); divergence > 3 deg is.
  const bool diverged = !res.e_rot.allFinite() || std::hypot(res.e_rot.x(), res.e_rot.y()) > 3.0 * M_PI / 180.0;  // unit test starts ~1 deg off; E2 errors are << 1 deg
  res.failed = aborted || diverged || (static_cast<double>(final_eff) < cfg.min_eff_ratio * static_cast<double>(res.n_input));
  return res;
}


// G7: 9-DOF joint Gauss-Newton sharing a single translation t while estimating separate rotations R_A, R_B.
inline std::pair<RegResult, RegResult> register_shared_translation(
    const std::vector<BodyPoint>& pts_A,
    const std::vector<BodyPoint>& pts_B,
    const Eigen::Matrix3d& R_ref,
    const Eigen::Vector3d& p_ref,
    const MapKdTree& map,
    const RegConfig& cfg) {
  RegResult res_A, res_B;
  res_A.n_input = static_cast<int>(pts_A.size());
  res_B.n_input = static_cast<int>(pts_B.size());
  if (pts_A.size() < 3 || pts_B.size() < 3 || (pts_A.size() + pts_B.size()) < 9 ||
      map.size() < kNumMatchPoints) {
    res_A.failed = true;
    res_B.failed = true;
    return {res_A, res_B};
  }

  Eigen::Vector3d t = p_ref;
  Eigen::Matrix3d R_A = R_ref;
  Eigen::Matrix3d R_B = R_ref;

  std::vector<FixedPlaneAssoc> fixed_A, fixed_B;
  std::vector<pcl::PointXYZ> near_pts;
  std::vector<float> sq_dists;
  near_pts.reserve(kNumMatchPoints);
  sq_dists.reserve(kNumMatchPoints);

  int final_eff_A = 0, final_eff_B = 0;
  double final_res_sum_A = 0.0, final_res_sum_B = 0.0;
  bool converged = false;
  int iters_done = 0;
  bool aborted = false;

  for (int iter = 0; iter < cfg.max_iters; ++iter) {
    iters_done = iter + 1;
    Eigen::Matrix<double, 9, 9> H = Eigen::Matrix<double, 9, 9>::Zero();
    Eigen::Matrix<double, 9, 1> g = Eigen::Matrix<double, 9, 1>::Zero();
    int n_eff_A = 0, n_eff_B = 0;
    double res_sum_A = 0.0, res_sum_B = 0.0;

    auto accum_group = [&](const std::vector<BodyPoint>& pts,
                           const Eigen::Matrix3d& R_grp,
                           int rot_offset,
                           std::vector<FixedPlaneAssoc>& fixed_vec,
                           int& n_eff_grp,
                           double& res_sum_grp) {
      if (!cfg.fixed_assoc || iter == 0) {
        if (cfg.fixed_assoc) {
          fixed_vec.clear();
          fixed_vec.reserve(pts.size());
        }
        for (int i = 0; i < static_cast<int>(pts.size()); ++i) {
          const Eigen::Vector3d p_b(pts[i].x, pts[i].y, pts[i].z);
          const Eigen::Vector3d p_w = R_grp * p_b + t;

          if (!map.nearest_k(static_cast<float>(p_w.x()),
                             static_cast<float>(p_w.y()),
                             static_cast<float>(p_w.z()),
                             kNumMatchPoints, near_pts, sq_dists)) {
            continue;
          }
          if (sq_dists[kNumMatchPoints - 1] > cfg.max_nn_sq_dist) continue;
          if (cfg.corner_filter &&
              !passes_corner_filter(near_pts, sq_dists, cfg.corner_max_nn_dist, cfg.corner_eig_ratio)) {
            continue;
          }

          Eigen::Matrix<float, 4, 1> pabcd;
          if (!esti_plane<float>(pabcd, near_pts, cfg.plane_thresh)) continue;

          const float pd2 = pabcd(0) * static_cast<float>(p_w.x()) +
                            pabcd(1) * static_cast<float>(p_w.y()) +
                            pabcd(2) * static_cast<float>(p_w.z()) +
                            pabcd(3);
          const float p_norm = static_cast<float>(p_b.norm());
          if (p_norm <= 1e-6f) continue;
          const float s = 1.0f - 0.9f * std::fabs(pd2) / std::sqrt(p_norm);
          if (s <= cfg.s_thresh) continue;

          const Eigen::Vector3d n(pabcd(0), pabcd(1), pabcd(2));
          const double d = pabcd(3);
          if (cfg.fixed_assoc) {
            fixed_vec.push_back({i, n, d});
          }

          const Eigen::Vector3d C = R_grp.transpose() * n;
          const Eigen::Vector3d A = p_b.cross(C);
          Eigen::Matrix<double, 9, 1> J = Eigen::Matrix<double, 9, 1>::Zero();
          J.segment<3>(0) = n;
          J.segment<3>(rot_offset) = A;

          const double r = static_cast<double>(pd2);
          H.noalias() += J * J.transpose();
          g.noalias() -= J * r;
          res_sum_grp += std::fabs(r);
          n_eff_grp++;
        }
      } else {
        for (const auto& fa : fixed_vec) {
          const Eigen::Vector3d p_b(pts[fa.pt_idx].x, pts[fa.pt_idx].y, pts[fa.pt_idx].z);
          const Eigen::Vector3d p_w = R_grp * p_b + t;
          const double r = fa.n.dot(p_w) + fa.d;
          const Eigen::Vector3d C = R_grp.transpose() * fa.n;
          const Eigen::Vector3d A = p_b.cross(C);
          Eigen::Matrix<double, 9, 1> J = Eigen::Matrix<double, 9, 1>::Zero();
          J.segment<3>(0) = fa.n;
          J.segment<3>(rot_offset) = A;

          H.noalias() += J * J.transpose();
          g.noalias() -= J * r;
          res_sum_grp += std::fabs(r);
          n_eff_grp++;
        }
      }
    };

    accum_group(pts_A, R_A, 3, fixed_A, n_eff_A, res_sum_A);
    accum_group(pts_B, R_B, 6, fixed_B, n_eff_B, res_sum_B);

    final_eff_A = n_eff_A;
    final_eff_B = n_eff_B;
    final_res_sum_A = res_sum_A;
    final_res_sum_B = res_sum_B;

    if (n_eff_A < 3 || n_eff_B < 3 || (n_eff_A + n_eff_B) < 9) {
      converged = false;
      aborted = true;
      break;
    }

    Eigen::LDLT<Eigen::Matrix<double, 9, 9>> ldlt(H);
    if (ldlt.info() != Eigen::Success) {
      converged = false;
      aborted = true;
      break;
    }
    const Eigen::Matrix<double, 9, 1> dx = ldlt.solve(g);
    if (!dx.allFinite()) {
      converged = false;
      aborted = true;
      break;
    }
    const double dt_norm = dx.segment<3>(0).norm();
    const double dA_norm = dx.segment<3>(3).norm();
    const double dB_norm = dx.segment<3>(6).norm();
    if (dt_norm > 10.0 || dA_norm > 1.0 || dB_norm > 1.0) {
      converged = false;
      aborted = true;
      break;
    }

    t += dx.segment<3>(0);
    R_A = R_A * exp_so3(dx.segment<3>(3));
    R_B = R_B * exp_so3(dx.segment<3>(6));

    if (dt_norm < cfg.conv_trans && dA_norm < cfg.conv_rot && dB_norm < cfg.conv_rot) {
      converged = true;
      break;
    }
  }

  const Eigen::Vector3d t_err_body = R_ref.transpose() * (t - p_ref);
  const double t_err_n = (t - p_ref).norm();

  res_A.e_rot = log_so3(R_ref.transpose() * R_A);
  res_A.t_err = t_err_body;
  res_A.t_err_norm = t_err_n;
  res_A.n_eff = final_eff_A;
  res_A.n_iters = iters_done;
  res_A.converged = converged;
  res_A.res_mean = (final_eff_A > 0) ? (final_res_sum_A / final_eff_A) : 0.0;

  res_B.e_rot = log_so3(R_ref.transpose() * R_B);
  res_B.t_err = t_err_body;
  res_B.t_err_norm = t_err_n;
  res_B.n_eff = final_eff_B;
  res_B.n_iters = iters_done;
  res_B.converged = converged;
  res_B.res_mean = (final_eff_B > 0) ? (final_res_sum_B / final_eff_B) : 0.0;

  const bool div_A = !res_A.e_rot.allFinite() ||
                     std::hypot(res_A.e_rot.x(), res_A.e_rot.y()) > 3.0 * M_PI / 180.0;
  const bool div_B = !res_B.e_rot.allFinite() ||
                     std::hypot(res_B.e_rot.x(), res_B.e_rot.y()) > 3.0 * M_PI / 180.0;
  res_A.failed = aborted || div_A || div_B ||
                 (static_cast<double>(final_eff_A) < cfg.min_eff_ratio * static_cast<double>(res_A.n_input));
  res_B.failed = aborted || div_A || div_B ||
                 (static_cast<double>(final_eff_B) < cfg.min_eff_ratio * static_cast<double>(res_B.n_input));
  return {res_A, res_B};
}

}  // namespace e2
