#include <Eigen/Core>
#include <Eigen/QR>
#include <pcl/point_types.h>

#include <cmath>
#include <cstring>
#include <iostream>
#include <random>
#include <set>
#include <tuple>
#include <vector>

#include "e2/esti_plane.hpp"
#include <fstream>
#include "e2/registration.hpp"
#include "e2/scan_io.hpp"
#include "e2/so3.hpp"
#include "e2/subsets.hpp"
#include "e2/voxel_map.hpp"

namespace {

// Reference implementation matching algorithms/vag-fast-lio2/FAST_LIO/include/common_lib.h:226-257
// Used in test_esti_plane_bit_exact to verify bitwise identical output.
bool ref_fastlio_esti_plane(Eigen::Matrix<float, 4, 1>& pca_result,
                            const std::vector<pcl::PointXYZ>& point,
                            const float& threshold) {
  Eigen::Matrix<float, 5, 3> A;
  Eigen::Matrix<float, 5, 1> b;
  A.setZero();
  b.setOnes();
  b *= -1.0f;

  for (int j = 0; j < 5; j++) {
    A(j, 0) = point[j].x;
    A(j, 1) = point[j].y;
    A(j, 2) = point[j].z;
  }

  Eigen::Matrix<float, 3, 1> normvec = A.colPivHouseholderQr().solve(b);

  float n = normvec.norm();
  pca_result(0) = normvec(0) / n;
  pca_result(1) = normvec(1) / n;
  pca_result(2) = normvec(2) / n;
  pca_result(3) = 1.0 / n;

  for (int j = 0; j < 5; j++) {
    if (fabs(pca_result(0) * point[j].x + pca_result(1) * point[j].y +
             pca_result(2) * point[j].z + pca_result(3)) > threshold) {
      return false;
    }
  }
  return true;
}

bool test_esti_plane_bit_exact() {
  std::mt19937 rng(12345);
  std::uniform_real_distribution<float> ud(-50.0f, 50.0f);
  std::normal_distribution<float> nd(0.0f, 0.03f);

  int n_true = 0;
  for (int trial = 0; trial < 1000; ++trial) {
    std::vector<pcl::PointXYZ> pts(5);
    if (trial < 700) {
      // Nearly planar points
      Eigen::Vector3f n(ud(rng), ud(rng), ud(rng));
      if (n.norm() < 1e-3f) n = Eigen::Vector3f(0, 0, 1);
      n.normalize();
      float d = ud(rng);
      if (std::fabs(d) < 1.0f) d = 5.0f;
      Eigen::Vector3f u = n.unitOrthogonal();
      Eigen::Vector3f v = n.cross(u);
      Eigen::Vector3f p0 = -d * n;
      for (int j = 0; j < 5; ++j) {
        Eigen::Vector3f p = p0 + 0.5f * ud(rng) * u + 0.5f * ud(rng) * v + nd(rng) * n;
        pts[j] = pcl::PointXYZ(p.x(), p.y(), p.z());
      }
    } else {
      // Arbitrary random 3D points
      for (int j = 0; j < 5; ++j) {
        pts[j] = pcl::PointXYZ(ud(rng), ud(rng), ud(rng));
      }
    }

    Eigen::Matrix<float, 4, 1> r_ours = Eigen::Matrix<float, 4, 1>::Zero();
    Eigen::Matrix<float, 4, 1> r_ref = Eigen::Matrix<float, 4, 1>::Zero();
    bool ok_ours = e2::esti_plane<float>(r_ours, pts, 0.1f);
    bool ok_ref = ref_fastlio_esti_plane(r_ref, pts, 0.1f);
    if (ok_ours != ok_ref) {
      std::cerr << "[FAIL] test_esti_plane_bit_exact: bool mismatch at trial " << trial << "\n";
      return false;
    }
    if (ok_ours) n_true++;
    if (std::memcmp(r_ours.data(), r_ref.data(), 4 * sizeof(float)) != 0) {
      std::cerr << "[FAIL] test_esti_plane_bit_exact: float bit mismatch at trial " << trial << "\n";
      return false;
    }
  }
  std::cout << "[PASS] test_esti_plane_bit_exact (1000 trials, " << n_true << " valid planes)\n";
  return true;
}

bool test_gn_6dof_recovery() {
  // Build a synthetic room with 6 orthogonal/slanted planes
  std::vector<e2::MapPoint> map_pts;
  auto add_plane = [&](const Eigen::Vector3f& origin,
                       const Eigen::Vector3f& u,
                       const Eigen::Vector3f& v,
                       float span, float step) {
    for (float a = -span; a <= span; a += step) {
      for (float b = -span; b <= span; b += step) {
        Eigen::Vector3f p = origin + a * u + b * v;
        map_pts.push_back({p.x(), p.y(), p.z(), 0});
      }
    }
  };
  add_plane({0, 0, -2}, {1, 0, 0}, {0, 1, 0}, 15.0f, 0.5f);   // floor
  add_plane({0, 0, 8}, {1, 0, 0}, {0, 1, 0}, 15.0f, 0.5f);    // ceiling
  add_plane({15, 0, 3}, {0, 1, 0}, {0, 0, 1}, 12.0f, 0.5f);   // front wall
  add_plane({-15, 0, 3}, {0, 1, 0}, {0, 0, 1}, 12.0f, 0.5f);  // back wall
  add_plane({0, 12, 3}, {1, 0, 0}, {0, 0, 1}, 15.0f, 0.5f);   // left wall
  add_plane({0, -12, 3}, {1, 0, 0}, {0, 0, 1}, 15.0f, 0.5f);  // right wall

  e2::MapKdTree map_tree;
  map_tree.build(map_pts);

  // Sample scan points on those exact planes in true pose (R_true, p_true)
  const Eigen::Matrix3d R_true = e2::euler_zyx_to_rot(0.05, -0.03, 0.4);
  const Eigen::Vector3d p_true(1.2, -0.8, 0.5);
  std::vector<e2::BodyPoint> scan;
  for (size_t i = 0; i < map_pts.size(); i += 7) {
    Eigen::Vector3d pw(map_pts[i].x, map_pts[i].y, map_pts[i].z);
    Eigen::Vector3d pb = R_true.transpose() * (pw - p_true);
    if (pb.norm() > 2.0) {
      scan.push_back({static_cast<float>(pb.x()), static_cast<float>(pb.y()),
                      static_cast<float>(pb.z()), 0.05f});
    }
  }

  // Inject known 6-DOF perturbation into initial guess
  const Eigen::Vector3d pert_rot(0.012, -0.015, 0.018);  // ~1 deg per axis
  const Eigen::Vector3d pert_trans(0.08, -0.06, 0.05);   // meters
  const Eigen::Matrix3d R_init = R_true * e2::exp_so3(pert_rot);
  const Eigen::Vector3d p_init = p_true + pert_trans;

  e2::RegConfig cfg;
  auto res = e2::register_subset(scan, R_init, p_init, map_tree, cfg);
  if (!res.converged || res.failed) {
    std::cerr << "[FAIL] test_gn_6dof_recovery: did not converge (iters=" << res.n_iters
              << ", n_eff=" << res.n_eff << "/" << res.n_input << ")\n";
    return false;
  }

  // Expected: R_est == R_true => R_init^T * R_est == Exp(-pert_rot) => e_rot == -pert_rot
  const Eigen::Vector3d rot_err = res.e_rot - (-pert_rot);
  // Expected: t_est == p_true => R_init^T * (t_est - p_init) == R_init^T * (-pert_trans)
  const Eigen::Vector3d trans_err = res.t_err - (R_init.transpose() * (-pert_trans));

  if (rot_err.norm() >= 1e-4 || trans_err.norm() >= 1e-4) {
    std::cerr << "[FAIL] test_gn_6dof_recovery: rot_err=" << rot_err.norm()
              << " rad, trans_err=" << trans_err.norm() << " m\n";
    return false;
  }
  std::cout << "[PASS] test_gn_6dof_recovery (rot_err=" << rot_err.norm()
            << " rad, trans_err=" << trans_err.norm() << " m, iters=" << res.n_iters << ")\n";
  return true;
}

bool test_subsets_disjoint_and_sector_gap() {
  std::mt19937 rng(999);
  std::uniform_real_distribution<float> r_dist(2.0f, 50.0f);
  std::uniform_real_distribution<float> a_dist(-M_PI, M_PI);
  std::uniform_real_distribution<float> z_dist(-2.0f, 5.0f);

  std::vector<e2::BodyPoint> pts;
  pts.reserve(2500);
  for (int i = 0; i < 2500; ++i) {
    float r = r_dist(rng);
    float a = a_dist(rng);
    // Use t_rel to store unique point ID for disjointness verification
    pts.push_back({r * std::cos(a), r * std::sin(a), z_dist(rng), static_cast<float>(i)});
  }

  // 1. Check RAND subsets disjointness for m in {100, 200, 400, 800, N/2}
  for (int m : {100, 200, 400, 800, 1250}) {
    auto subs = e2::make_rand_subsets(pts, m, 42);
    int expected_K = std::min(8, static_cast<int>(pts.size()) / m);
    if (static_cast<int>(subs.size()) != expected_K) {
      std::cerr << "[FAIL] RAND K mismatch for m=" << m << "\n";
      return false;
    }
    std::set<int> seen;
    for (const auto& sub : subs) {
      if (static_cast<int>(sub.size()) != m) {
        std::cerr << "[FAIL] RAND subset size mismatch for m=" << m << "\n";
        return false;
      }
      for (const auto& p : sub) {
        int id = static_cast<int>(std::round(p.t_rel));
        if (!seen.insert(id).second) {
          std::cerr << "[FAIL] RAND subsets overlap at id=" << id << " for m=" << m << "\n";
          return false;
        }
      }
    }
  }

  // 2. Check SECT gap >= 2.0 m between any two points in different sectors
  auto sectors = e2::make_sector_subsets(pts, 1.0);
  double min_gap = 1e9;
  for (int s1 = 0; s1 < 8; ++s1) {
    for (int s2 = s1 + 1; s2 < 8; ++s2) {
      for (const auto& p1 : sectors[s1]) {
        for (const auto& p2 : sectors[s2]) {
          double d = std::hypot(static_cast<double>(p1.x - p2.x),
                                static_cast<double>(p1.y - p2.y));
          if (d < min_gap) min_gap = d;
        }
      }
    }
  }
  if (min_gap < 2.0 - 1e-4) {
    std::cerr << "[FAIL] SECT min 2D gap=" << min_gap << " < 2.0 m\n";
    return false;
  }
  std::cout << "[PASS] test_subsets_disjoint_and_sector_gap (min_sector_gap=" << min_gap << " m)\n";
  return true;
}

bool test_odd_even_maps_non_overlapping() {
  std::vector<e2::FrameWorldCloud> frames;
  for (int f = 0; f < 20; ++f) {
    e2::FrameWorldCloud fw;
    fw.frame_idx = f;
    for (int i = 0; i < 100; ++i) {
      // Unique coordinates per (f, i) inside voxels so we can check earliest-point & parity
      float x = static_cast<float>(i % 20) * 0.5f + 0.01f * static_cast<float>(f);
      float y = static_cast<float>(i / 20) * 0.5f + 0.01f * static_cast<float>(f);
      float z = 0.01f * static_cast<float>(f);
      fw.pts.emplace_back(x, y, z);
    }
    frames.push_back(std::move(fw));
  }

  auto map_all = e2::build_voxel_map_earliest(frames, 0.5f, e2::MapParity::kAll);
  auto map_odd = e2::build_voxel_map_earliest(frames, 0.5f, e2::MapParity::kOdd);
  auto map_even = e2::build_voxel_map_earliest(frames, 0.5f, e2::MapParity::kEven);

  if (map_odd.empty() || map_even.empty()) {
    std::cerr << "[FAIL] Odd or even map is empty\n";
    return false;
  }
  for (const auto& p : map_all) {
    if (p.frame_idx != 0) {
      std::cerr << "[FAIL] Earliest-point rule violated in map_all: got frame " << p.frame_idx << "\n";
      return false;
    }
  }
  std::set<std::tuple<float, float, float>> odd_coords;
  for (const auto& p : map_odd) {
    if (p.frame_idx % 2 != 1 || p.frame_idx != 1) {
      std::cerr << "[FAIL] map_odd has invalid/non-earliest frame " << p.frame_idx << "\n";
      return false;
    }
    odd_coords.insert({p.x, p.y, p.z});
  }
  for (const auto& p : map_even) {
    if (p.frame_idx % 2 != 0 || p.frame_idx != 0) {
      std::cerr << "[FAIL] map_even has invalid/non-earliest frame " << p.frame_idx << "\n";
      return false;
    }
    if (odd_coords.count({p.x, p.y, p.z}) > 0) {
      std::cerr << "[FAIL] map_odd and map_even share identical point!\n";
      return false;
    }
  }
  std::cout << "[PASS] test_odd_even_maps_non_overlapping (all=" << map_all.size()
            << ", odd=" << map_odd.size() << ", even=" << map_even.size() << ")\n";
  return true;
}


bool test_freeze_normals_constant_assoc() {
  std::vector<e2::MapPoint> map_pts;
  auto add_plane = [&](const Eigen::Vector3f& origin,
                       const Eigen::Vector3f& u,
                       const Eigen::Vector3f& v,
                       float span, float step) {
    for (float a = -span; a <= span; a += step) {
      for (float b = -span; b <= span; b += step) {
        Eigen::Vector3f pt = origin + a * u + b * v;
        map_pts.push_back({pt.x(), pt.y(), pt.z(), 0});
      }
    }
  };
  add_plane({0, 0, -2}, {1, 0, 0}, {0, 1, 0}, 15.0f, 0.5f);
  add_plane({0, 0, 8}, {1, 0, 0}, {0, 1, 0}, 15.0f, 0.5f);
  add_plane({15, 0, 3}, {0, 1, 0}, {0, 0, 1}, 12.0f, 0.5f);
  add_plane({-15, 0, 3}, {0, 1, 0}, {0, 0, 1}, 12.0f, 0.5f);
  add_plane({0, 12, 3}, {1, 0, 0}, {0, 0, 1}, 15.0f, 0.5f);
  add_plane({0, -12, 3}, {1, 0, 0}, {0, 0, 1}, 15.0f, 0.5f);

  e2::MapKdTree map_tree;
  map_tree.build(map_pts);

  const Eigen::Matrix3d R_true = e2::euler_zyx_to_rot(0.03, -0.02, 0.2);
  const Eigen::Vector3d p_true(0.5, -0.4, 0.3);
  std::vector<e2::BodyPoint> scan;
  for (size_t i = 0; i < map_pts.size(); i += 11) {
    Eigen::Vector3d pw(map_pts[i].x, map_pts[i].y, map_pts[i].z);
    Eigen::Vector3d pb = R_true.transpose() * (pw - p_true);
    if (pb.norm() > 2.0) {
      scan.push_back({static_cast<float>(pb.x()), static_cast<float>(pb.y()),
                      static_cast<float>(pb.z()), 0.0f});
    }
  }

  const Eigen::Matrix3d R_init = R_true * e2::exp_so3(Eigen::Vector3d(0.008, -0.006, 0.005));
  const Eigen::Vector3d p_init = p_true + Eigen::Vector3d(0.04, -0.03, 0.02);

  e2::RegConfig cfg;
  cfg.fixed_assoc = true;
  cfg.s_thresh = 0.9f;
  std::vector<int> trace;
  auto res = e2::register_subset(scan, R_init, p_init, map_tree, cfg, &trace);
  if (res.failed || trace.size() < 2 || trace[0] <= 0) {
    std::cerr << "[FAIL] test_freeze_normals_constant_assoc: failed=" << res.failed
              << " iters=" << trace.size() << " n_eff0=" << (trace.empty() ? 0 : trace[0]) << "\n";
    return false;
  }
  for (size_t i = 1; i < trace.size(); ++i) {
    if (trace[i] != trace[0]) {
      std::cerr << "[FAIL] test_freeze_normals_constant_assoc: n_eff changed at iter "
                << i << " (" << trace[i] << " != " << trace[0] << ")\n";
      return false;
    }
  }
  std::cout << "[PASS] test_freeze_normals_constant_assoc (iters=" << trace.size()
            << ", const n_eff=" << trace[0] << ")\n";
  return true;
}

bool test_corner_filter_l_wall() {
  // Synthetic L-shaped wall corner: Wall 1 on x=0 (y in [0,5], z in [0,3]),
  // Wall 2 on y=0 (x in [0.3,5], z in [0,3]).
  std::vector<e2::MapPoint> map_pts;
  for (float z = 0.0f; z <= 3.0f; z += 0.3f) {
    for (float y = 0.0f; y <= 5.0f; y += 0.3f) {
      map_pts.push_back({0.0f, y, z, 0});
    }
    for (float x = 0.3f; x <= 5.0f; x += 0.3f) {
      map_pts.push_back({x, 0.0f, z, 0});
    }
  }
  e2::MapKdTree map_tree;
  map_tree.build(map_pts);

  std::vector<pcl::PointXYZ> near_pts;
  std::vector<float> sq_dists;

  // 1. Corner query: 5 NNs span both walls -> should be rejected by eig ratio >= 0.05
  if (!map_tree.nearest_k(0.15f, 0.15f, 1.5f, e2::kNumMatchPoints, near_pts, sq_dists)) {
    std::cerr << "[FAIL] test_corner_filter_l_wall: nearest_k failed at corner\n";
    return false;
  }
  if (e2::passes_corner_filter(near_pts, sq_dists, 0.8, 0.05)) {
    std::cerr << "[FAIL] test_corner_filter_l_wall: corner match was NOT rejected\n";
    return false;
  }

  // 2. Flat wall interior query -> should pass
  if (!map_tree.nearest_k(0.0f, 2.4f, 1.5f, e2::kNumMatchPoints, near_pts, sq_dists)) {
    std::cerr << "[FAIL] test_corner_filter_l_wall: nearest_k failed on flat wall\n";
    return false;
  }
  if (!e2::passes_corner_filter(near_pts, sq_dists, 0.8, 0.05)) {
    std::cerr << "[FAIL] test_corner_filter_l_wall: flat wall match was falsely rejected\n";
    return false;
  }

  // 3. Distant query (5th NN >= 0.8 m) -> should be rejected by max_nn_dist
  if (!map_tree.nearest_k(0.0f, 2.4f, 3.9f, e2::kNumMatchPoints, near_pts, sq_dists)) {
    std::cerr << "[FAIL] test_corner_filter_l_wall: nearest_k failed at distant query\n";
    return false;
  }
  if (e2::passes_corner_filter(near_pts, sq_dists, 0.8, 0.05)) {
    std::cerr << "[FAIL] test_corner_filter_l_wall: distant match (>=0.8m) was NOT rejected\n";
    return false;
  }

  std::cout << "[PASS] test_corner_filter_l_wall (corner rejected, flat accepted, distant rejected)\n";
  return true;
}

bool test_intra_half_maps_disjoint_union() {
  std::vector<e2::FrameWorldCloud> frames;
  for (int f = 0; f < 5; ++f) {
    e2::FrameWorldCloud fw;
    fw.frame_idx = f;
    // 101 points (odd count!) in distinct voxels across frames so M1 union M2 == M_all exactly
    for (int i = 0; i < 101; ++i) {
      float x = static_cast<float>(i) * 1.0f;
      float y = static_cast<float>(f) * 1.0f;
      float z = 0.0f;
      fw.pts.emplace_back(x, y, z);
    }
    frames.push_back(std::move(fw));
  }

  auto map_all = e2::build_voxel_map_earliest(frames, 0.5f, e2::MapParity::kAll);
  std::vector<e2::MapPoint> m1, m2;
  e2::build_intra_half_maps(frames, 0.5f, 42ULL, m1, m2);

  if (m1.empty() || m2.empty()) {
    std::cerr << "[FAIL] test_intra_half_maps_disjoint_union: M1 or M2 is empty\n";
    return false;
  }

  auto to_key = [](const e2::MapPoint& pt) {
    return std::make_tuple(pt.x, pt.y, pt.z, pt.frame_idx);
  };
  std::set<std::tuple<float, float, float, int>> s_all, s1, s2, s_union;
  for (const auto& pt : map_all) s_all.insert(to_key(pt));
  for (const auto& pt : m1) {
    s1.insert(to_key(pt));
    s_union.insert(to_key(pt));
  }
  for (const auto& pt : m2) {
    auto k = to_key(pt);
    if (s1.count(k) > 0) {
      std::cerr << "[FAIL] test_intra_half_maps_disjoint_union: M1 and M2 overlap!\n";
      return false;
    }
    s2.insert(k);
    s_union.insert(k);
  }
  if (s_union != s_all) {
    std::cerr << "[FAIL] test_intra_half_maps_disjoint_union: M1 U M2 != M_all ("
              << s_union.size() << " vs " << s_all.size() << ")\n";
    return false;
  }
  std::cout << "[PASS] test_intra_half_maps_disjoint_union (all=" << s_all.size()
            << ", M1=" << s1.size() << ", M2=" << s2.size() << ")\n";
  return true;
}

bool test_shared_translation_9dof_recovery() {
  std::vector<e2::MapPoint> map_pts;
  auto add_plane = [&](const Eigen::Vector3f& origin,
                       const Eigen::Vector3f& u,
                       const Eigen::Vector3f& v,
                       float span, float step) {
    for (float a = -span; a <= span; a += step) {
      for (float b = -span; b <= span; b += step) {
        Eigen::Vector3f pt = origin + a * u + b * v;
        map_pts.push_back({pt.x(), pt.y(), pt.z(), 0});
      }
    }
  };
  add_plane({0, 0, -2}, {1, 0, 0}, {0, 1, 0}, 15.0f, 0.5f);
  add_plane({0, 0, 8}, {1, 0, 0}, {0, 1, 0}, 15.0f, 0.5f);
  add_plane({15, 0, 3}, {0, 1, 0}, {0, 0, 1}, 12.0f, 0.5f);
  add_plane({-15, 0, 3}, {0, 1, 0}, {0, 0, 1}, 12.0f, 0.5f);
  add_plane({0, 12, 3}, {1, 0, 0}, {0, 0, 1}, 15.0f, 0.5f);
  add_plane({0, -12, 3}, {1, 0, 0}, {0, 0, 1}, 15.0f, 0.5f);

  e2::MapKdTree map_tree;
  map_tree.build(map_pts);

  const Eigen::Matrix3d R_ref = e2::euler_zyx_to_rot(0.04, -0.02, 0.3);
  const Eigen::Vector3d p_ref(1.0, -0.5, 0.4);

  const Eigen::Vector3d dtheta_A_true(0.012, -0.008, 0.015);
  const Eigen::Vector3d dtheta_B_true(-0.010, 0.014, -0.009);
  const Eigen::Vector3d dt_true(0.04, -0.05, 0.03);

  const Eigen::Matrix3d R_A_true = R_ref * e2::exp_so3(dtheta_A_true);
  const Eigen::Matrix3d R_B_true = R_ref * e2::exp_so3(dtheta_B_true);
  const Eigen::Vector3d p_true = p_ref + dt_true;

  std::vector<e2::BodyPoint> pts_A, pts_B;
  for (size_t i = 0; i < map_pts.size(); i += 7) {
    Eigen::Vector3d pw(map_pts[i].x, map_pts[i].y, map_pts[i].z);
    if ((i / 7) % 2 == 0) {
      Eigen::Vector3d pb = R_A_true.transpose() * (pw - p_true);
      if (pb.norm() > 2.0) {
        pts_A.push_back({static_cast<float>(pb.x()), static_cast<float>(pb.y()),
                         static_cast<float>(pb.z()), 0.0f});
      }
    } else {
      Eigen::Vector3d pb = R_B_true.transpose() * (pw - p_true);
      if (pb.norm() > 2.0) {
        pts_B.push_back({static_cast<float>(pb.x()), static_cast<float>(pb.y()),
                         static_cast<float>(pb.z()), 0.0f});
      }
    }
  }

  e2::RegConfig cfg;
  auto [rA, rB] = e2::register_shared_translation(pts_A, pts_B, R_ref, p_ref, map_tree, cfg);
  const Eigen::Vector3d t_err_true = R_ref.transpose() * dt_true;
  const double err_A = (rA.e_rot - dtheta_A_true).norm();
  const double err_B = (rB.e_rot - dtheta_B_true).norm();
  const double err_t = (rA.t_err - t_err_true).norm();
  const double diff_t = (rA.t_err - rB.t_err).norm();

  if (rA.failed || rB.failed || !rA.converged || !rB.converged ||
      err_A > 1e-4 || err_B > 1e-4 || err_t > 1e-4 || diff_t > 1e-12) {
    std::cerr << "[FAIL] test_shared_translation_9dof_recovery: failed=(" << rA.failed << "," << rB.failed
              << ") err_A=" << err_A << " err_B=" << err_B << " err_t=" << err_t << "\n";
    return false;
  }
  std::cout << "[PASS] test_shared_translation_9dof_recovery (err_A=" << err_A
            << " rad, err_B=" << err_B << " rad, err_t=" << err_t
            << " m, iters=" << rA.n_iters << ")\n";
  return true;
}


bool test_f6_max_range_filter() {
  const std::string tmp_bin = "/tmp/e2_test_f6_max_range.bin";
  std::vector<float> buf;
  // 5 valid points at radii 5, 20, 25.0, 25.1, 60 m
  const std::vector<float> radii = {5.0f, 20.0f, 25.0f, 25.1f, 60.0f};
  for (size_t i = 0; i < radii.size(); ++i) {
    buf.push_back(radii[i]);  // x
    buf.push_back(0.0f);      // y
    buf.push_back(0.0f);      // z
    buf.push_back(static_cast<float>(i) * 1e6f);  // t_ns
    buf.push_back(0.0f);
    buf.push_back(0.0f);
  }
  {
    std::ofstream ofs(tmp_bin, std::ios::binary);
    ofs.write(reinterpret_cast<const char*>(buf.data()),
              static_cast<std::streamsize>(buf.size() * sizeof(float)));
  }

  e2::FilterConfig cfg;
  cfg.point_filter_num = 1;
  cfg.blind = 2.0f;
  cfg.det_range = 150.0f;
  cfg.max_range = 25.0f;
  auto pts = e2::load_odyssey_scan(tmp_bin, cfg);
  if (pts.size() != 3 || std::abs(pts[0].x - 5.0f) > 1e-6f ||
      std::abs(pts[1].x - 20.0f) > 1e-6f || std::abs(pts[2].x - 25.0f) > 1e-6f) {
    std::cerr << "[FAIL] test_f6_max_range_filter: got size=" << pts.size() << "\n";
    return false;
  }
  // Disabled (max_range=0) keeps all 5
  cfg.max_range = 0.0f;
  auto pts_all = e2::load_odyssey_scan(tmp_bin, cfg);
  if (pts_all.size() != 5) {
    std::cerr << "[FAIL] test_f6_max_range_filter (disabled): got size=" << pts_all.size() << "\n";
    return false;
  }
  std::cout << "[PASS] test_f6_max_range_filter (kept 3/5 at 25m, 5/5 when disabled)\n";
  return true;
}

bool test_f6_cone_delta_deg() {
  const std::string tmp_bin = "/tmp/e2_test_f6_cone.bin";
  std::vector<float> buf = {
      30.0f, 40.0f, 2.0f, 1e6f, 0.0f, 0.0f,  // rho_h = 50.0
      -6.0f,  8.0f, -1.0f, 2e6f, 0.0f, 0.0f, // rho_h = 10.0
  };
  {
    std::ofstream ofs(tmp_bin, std::ios::binary);
    ofs.write(reinterpret_cast<const char*>(buf.data()),
              static_cast<std::streamsize>(buf.size() * sizeof(float)));
  }
  const double delta_deg = 0.15;
  const double tan_d = std::tan(delta_deg * M_PI / 180.0);
  e2::FilterConfig cfg;
  cfg.point_filter_num = 1;
  cfg.blind = 2.0f;
  cfg.det_range = 150.0f;
  cfg.cone_delta_deg = delta_deg;
  auto pts = e2::load_odyssey_scan(tmp_bin, cfg);
  if (pts.size() != 2) {
    std::cerr << "[FAIL] test_f6_cone_delta_deg: size=" << pts.size() << "\n";
    return false;
  }
  const double exp_z0 = 2.0 + 50.0 * tan_d;
  const double exp_z1 = -1.0 + 10.0 * tan_d;
  const double err0 = std::abs(static_cast<double>(pts[0].z) - exp_z0);
  const double err1 = std::abs(static_cast<double>(pts[1].z) - exp_z1);
  if (err0 > 1e-5 || err1 > 1e-5 || std::abs(pts[0].x - 30.0f) > 1e-6f) {
    std::cerr << "[FAIL] test_f6_cone_delta_deg: err=(" << err0 << "," << err1 << ")\n";
    return false;
  }
  std::cout << "[PASS] test_f6_cone_delta_deg (max_z_err=" << std::max(err0, err1) << " m)\n";
  return true;
}

bool test_f6_map_tilt_deg() {
  // Build synthetic 3-plane box room centered at p_ref
  const Eigen::Vector3d p_ref(10.0, -5.0, 2.0);
  const Eigen::Matrix3d R_ref = e2::euler_zyx_to_rot(0.0, 0.0, 0.4);  // non-zero yaw
  std::vector<e2::MapPoint> map_pts;
  for (int ix = -12; ix <= 12; ++ix) {
    for (int iy = -12; iy <= 12; ++iy) {
      float x = static_cast<float>(p_ref.x() + ix * 0.5);
      float y = static_cast<float>(p_ref.y() + iy * 0.5);
      map_pts.push_back({x, y, static_cast<float>(p_ref.z() - 2.0), 0});  // floor
    }
  }
  for (int iy = -10; iy <= 10; ++iy) {
    for (int iz = -4; iz <= 6; ++iz) {
      float y = static_cast<float>(p_ref.y() + iy * 0.5);
      float z = static_cast<float>(p_ref.z() + iz * 0.5);
      map_pts.push_back({static_cast<float>(p_ref.x() + 8.0), y, z, 0});  // +x wall
    }
  }
  for (int ix = -10; ix <= 10; ++ix) {
    for (int iz = -4; iz <= 6; ++iz) {
      float x = static_cast<float>(p_ref.x() + ix * 0.5);
      float z = static_cast<float>(p_ref.z() + iz * 0.5);
      map_pts.push_back({x, static_cast<float>(p_ref.y() + 8.0), z, 0});  // +y wall
    }
  }

  // Scan points in body frame from UNTILLED map
  std::vector<e2::BodyPoint> scan_pts;
  for (size_t i = 0; i < map_pts.size(); i += 3) {
    Eigen::Vector3d pw(map_pts[i].x, map_pts[i].y, map_pts[i].z);
    Eigen::Vector3d pb = R_ref.transpose() * (pw - p_ref);
    if (pb.norm() > 2.0) {
      scan_pts.push_back({static_cast<float>(pb.x()), static_cast<float>(pb.y()),
                          static_cast<float>(pb.z()), 0.0f});
    }
  }

  // Tilt ONLY the map around p_ref by (roll=0.6 deg, pitch=-0.8 deg)
  const double roll_deg = 0.6;
  const double pitch_deg = -0.8;
  e2::apply_map_tilt_around(map_pts, p_ref, roll_deg, pitch_deg);
  e2::MapKdTree tree;
  tree.build(map_pts);

  e2::RegConfig rcfg;
  auto res = e2::register_subset(scan_pts, R_ref, p_ref, tree, rcfg);

  // Expected R_est = R_tilt * R_ref => e_rot = log_so3(R_ref^T * R_tilt * R_ref), t_err = 0
  const Eigen::Matrix3d R_tilt = e2::euler_zyx_to_rot(
      roll_deg * M_PI / 180.0, pitch_deg * M_PI / 180.0, 0.0);
  const Eigen::Vector3d exp_e_rot = e2::log_so3(R_ref.transpose() * R_tilt * R_ref);
  const double rot_err = (res.e_rot - exp_e_rot).norm();
  if (res.failed || !res.converged || rot_err > 1e-4 || res.t_err_norm > 1e-3) {
    std::cerr << "[FAIL] test_f6_map_tilt_deg: failed=" << res.failed
              << " rot_err=" << rot_err << " t_err=" << res.t_err_norm << "\n";
    return false;
  }
  std::cout << "[PASS] test_f6_map_tilt_deg (rot_err=" << rot_err
            << " rad, t_err=" << res.t_err_norm << " m, iters=" << res.n_iters << ")\n";
  return true;
}

}  // namespace

int main() {
  bool ok = true;
  ok &= test_esti_plane_bit_exact();
  ok &= test_gn_6dof_recovery();
  ok &= test_subsets_disjoint_and_sector_gap();
  ok &= test_odd_even_maps_non_overlapping();
  ok &= test_freeze_normals_constant_assoc();
  ok &= test_corner_filter_l_wall();
  ok &= test_intra_half_maps_disjoint_union();
  ok &= test_shared_translation_9dof_recovery();
  ok &= test_f6_max_range_filter();
  ok &= test_f6_cone_delta_deg();
  ok &= test_f6_map_tilt_deg();
  if (!ok) {
    std::cerr << "UNIT TESTS FAILED\n";
    return 1;
  }
  std::cout << "ALL 11 UNIT TESTS PASSED\n";
  return 0;
}
