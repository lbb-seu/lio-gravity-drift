#pragma once

#include <Eigen/Core>
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <numeric>
#include <random>
#include <string>
#include <vector>

#include "e2/esti_plane.hpp"
#include "e2/registration.hpp"
#include "e2/so3.hpp"
#include "e2/voxel_map.hpp"

namespace e2 {

struct SubsetSpec {
  std::string variant;
  std::string subset_id;
  int m_target = 0;
  MapParity map_parity = MapParity::kAll;
  bool fixed_assoc = false;
  float s_thresh = 0.9f;
  std::vector<BodyPoint> pts;
};

inline std::vector<std::vector<BodyPoint>> make_rand_subsets(
    const std::vector<BodyPoint>& pts, int m, uint64_t seed) {
  std::vector<std::vector<BodyPoint>> out;
  const int N = static_cast<int>(pts.size());
  if (m <= 0 || N < m) return out;
  const int K = std::min(8, N / m);
  std::vector<int> idx(N);
  std::iota(idx.begin(), idx.end(), 0);
  std::mt19937_64 rng(seed);
  std::shuffle(idx.begin(), idx.end(), rng);
  out.resize(K);
  for (int k = 0; k < K; ++k) {
    out[k].reserve(m);
    for (int j = 0; j < m; ++j) {
      out[k].push_back(pts[idx[k * m + j]]);
    }
  }
  return out;
}

inline std::vector<std::vector<BodyPoint>> make_sector_subsets(
    const std::vector<BodyPoint>& pts, double margin_m = 1.0) {
  constexpr int kNumSectors = 8;
  constexpr double kStep = M_PI / 4.0;
  std::vector<std::vector<BodyPoint>> sectors(kNumSectors);
  for (const auto& p : pts) {
    const double r_xy = std::hypot(static_cast<double>(p.x), static_cast<double>(p.y));
    if (r_xy <= margin_m) continue;
    double phi = std::atan2(static_cast<double>(p.y), static_cast<double>(p.x));
    double shifted = phi + M_PI;
    if (shifted < 0.0) shifted += 2.0 * M_PI;
    if (shifted >= 2.0 * M_PI) shifted -= 2.0 * M_PI;
    int s = static_cast<int>(std::floor(shifted / kStep));
    if (s < 0) s = 0;
    if (s >= kNumSectors) s = kNumSectors - 1;
    const double d_lo_ang = shifted - s * kStep;
    const double d_hi_ang = (s + 1) * kStep - shifted;
    const double d_lo = r_xy * std::sin(d_lo_ang);
    const double d_hi = r_xy * std::sin(d_hi_ang);
    if (d_lo >= margin_m && d_hi >= margin_m) {
      sectors[s].push_back(p);
    }
  }
  return sectors;
}

// E2 v3: interleaved azimuth combs. 16 sectors of 22.5 deg; points within margin_m of a sector boundary dropped
// (gap = 2*margin_m between adjacent sectors). Group A = even sectors, B = odd sectors.
inline void make_comb_groups(const std::vector<BodyPoint>& pts, double margin_m,
                             std::vector<BodyPoint>& A, std::vector<BodyPoint>& B) {
  constexpr int kNum = 16;
  const double kStep = 2.0 * M_PI / kNum;
  A.clear(); B.clear();
  for (const auto& p : pts) {
    const double r_xy = std::hypot(static_cast<double>(p.x), static_cast<double>(p.y));
    if (r_xy <= margin_m) continue;
    double sh = std::atan2(static_cast<double>(p.y), static_cast<double>(p.x)) + M_PI;
    if (sh < 0.0) sh += 2.0 * M_PI;
    if (sh >= 2.0 * M_PI) sh -= 2.0 * M_PI;
    int s = std::min(kNum - 1, std::max(0, static_cast<int>(std::floor(sh / kStep))));
    const double d_lo = r_xy * std::sin(sh - s * kStep), d_hi = r_xy * std::sin((s + 1) * kStep - sh);
    if (d_lo < margin_m || d_hi < margin_m) continue;
    (s % 2 == 0 ? A : B).push_back(p);
  }
}

inline void split_random_halves(const std::vector<BodyPoint>& in,
                                uint64_t seed,
                                std::vector<BodyPoint>& h1,
                                std::vector<BodyPoint>& h2) {
  const size_t n = in.size();
  std::vector<size_t> idx(n);
  std::iota(idx.begin(), idx.end(), 0);
  std::mt19937_64 rng(seed);
  std::shuffle(idx.begin(), idx.end(), rng);
  const size_t half = n / 2;
  h1.clear();
  h2.clear();
  h1.reserve(half);
  h2.reserve(half);
  for (size_t i = 0; i < half; ++i) h1.push_back(in[idx[i]]);
  for (size_t i = half; i < 2 * half; ++i) h2.push_back(in[idx[i]]);
}

struct SharedPairSpec {
  std::string variant;
  std::vector<BodyPoint> pts_A;
  std::vector<BodyPoint> pts_B;
};

inline std::vector<SharedPairSpec> build_shared_translation_pairs(const std::vector<BodyPoint>& pts) {
  std::vector<SharedPairSpec> pairs;
  {
    std::vector<BodyPoint> A, B;
    make_comb_groups(pts, 0.5, A, B);
    pairs.push_back({"COMB_ST", std::move(A), std::move(B)});
  }
  {
    std::vector<BodyPoint> A, B;
    for (const auto& p : pts) {
      if (p.y >= 0.0f) A.push_back(p); else B.push_back(p);
    }
    pairs.push_back({"SPLIT_LR_ST", std::move(A), std::move(B)});
  }
  if (!pts.empty()) {
    std::vector<float> rs;
    rs.reserve(pts.size());
    for (const auto& p : pts) rs.push_back(std::sqrt(p.x * p.x + p.y * p.y + p.z * p.z));
    auto mid = rs.begin() + rs.size() / 2;
    std::nth_element(rs.begin(), mid, rs.end());
    const float r_med = *mid;
    std::vector<BodyPoint> A, B;
    for (const auto& p : pts) {
      const float r = std::sqrt(p.x * p.x + p.y * p.y + p.z * p.z);
      if (r < r_med) A.push_back(p); else B.push_back(p);
    }
    pairs.push_back({"SPLIT_NF_ST", std::move(A), std::move(B)});
  }
  return pairs;
}

inline std::vector<SubsetSpec> build_all_subsets(const std::vector<BodyPoint>& pts,
                                                 uint64_t base_seed,
                                                 int frame_idx,
                                                 bool include_intra_half = false) {
  std::vector<SubsetSpec> tasks;
  const int N = static_cast<int>(pts.size());
  const uint64_t fseed = base_seed ^ (static_cast<uint64_t>(frame_idx) * 2654435761ULL + 0x9e3779b97f4a7c15ULL);

  tasks.push_back({"FULL", "full", N, MapParity::kAll, false, 0.9f, pts});

  std::vector<std::pair<std::string, int>> rand_ms = {
      {"100", 100}, {"200", 200}, {"400", 400}, {"800", 800}, {"half", N / 2}};
  for (size_t mi = 0; mi < rand_ms.size(); ++mi) {
    const int m = rand_ms[mi].second;
    if (m < 6 || N < m) continue;
    auto subs = make_rand_subsets(pts, m, fseed ^ ((mi + 1) * 1000003ULL));
    for (size_t k = 0; k < subs.size(); ++k) {
      tasks.push_back({"RAND", "m" + rand_ms[mi].first + "_k" + std::to_string(k),
                       m, MapParity::kAll, false, 0.9f, std::move(subs[k])});
    }
  }

  auto sectors = make_sector_subsets(pts, 1.0);
  for (int s = 0; s < 8; ++s) {
    const std::string sid = "s" + std::to_string(s);
    const int m = static_cast<int>(sectors[s].size());
    const MapParity oe = (s % 2 == 0) ? MapParity::kEven : MapParity::kOdd;
    tasks.push_back({"SECT", sid, m, MapParity::kAll, false, 0.9f, sectors[s]});
    tasks.push_back({"SECT_OE", sid, m, oe, false, 0.9f, sectors[s]});
    tasks.push_back({"FIXASSOC", sid, m, oe, true, 0.7f, sectors[s]});
  }

  for (const auto& cv : std::vector<std::pair<std::string, double>>{{"COMB", 0.5}, {"COMB2", 1.0}}) {
    std::vector<BodyPoint> A, B;
    make_comb_groups(pts, cv.second, A, B);
    const int mA = static_cast<int>(A.size()), mB = static_cast<int>(B.size());
    tasks.push_back({cv.first, "A", mA, MapParity::kAll, false, 0.9f, A});
    tasks.push_back({cv.first, "B", mB, MapParity::kAll, false, 0.9f, B});
    tasks.push_back({cv.first + "_OE", "A", mA, MapParity::kEven, false, 0.9f, A});
    if (include_intra_half && cv.first == "COMB") {
      tasks.push_back({cv.first + "_OE", "B", mB, MapParity::kOdd, false, 0.9f, B});
      tasks.push_back({"COMB_IH", "A", mA, MapParity::kHalf1, false, 0.9f, A});
      tasks.push_back({"COMB_IH", "B", mB, MapParity::kHalf2, false, 0.9f, std::move(B)});
    } else {
      tasks.push_back({cv.first + "_OE", "B", mB, MapParity::kOdd, false, 0.9f, std::move(B)});
    }
  }

  auto add_split = [&](const std::string& vname,
                       const std::vector<BodyPoint>& A,
                       const std::vector<BodyPoint>& B,
                       uint64_t salt) {
    std::vector<BodyPoint> A1, A2, B1, B2;
    split_random_halves(A, fseed ^ salt, A1, A2);
    split_random_halves(B, fseed ^ (salt + 17ULL), B1, B2);
    tasks.push_back({vname, "A", static_cast<int>(A.size()), MapParity::kAll, false, 0.9f, A});
    tasks.push_back({vname, "B", static_cast<int>(B.size()), MapParity::kAll, false, 0.9f, B});
    tasks.push_back({vname, "A1", static_cast<int>(A1.size()), MapParity::kAll, false, 0.9f, std::move(A1)});
    tasks.push_back({vname, "A2", static_cast<int>(A2.size()), MapParity::kAll, false, 0.9f, std::move(A2)});
    tasks.push_back({vname, "B1", static_cast<int>(B1.size()), MapParity::kAll, false, 0.9f, std::move(B1)});
    tasks.push_back({vname, "B2", static_cast<int>(B2.size()), MapParity::kAll, false, 0.9f, std::move(B2)});
  };

  {
    std::vector<BodyPoint> A, B;
    for (const auto& p : pts) {
      if (p.y >= 0.0f) A.push_back(p); else B.push_back(p);
    }
    add_split("SPLIT_LR", A, B, 0x1111ULL);
  }
  if (!pts.empty()) {
    std::vector<float> rs;
    rs.reserve(pts.size());
    for (const auto& p : pts) rs.push_back(std::sqrt(p.x * p.x + p.y * p.y + p.z * p.z));
    auto mid = rs.begin() + rs.size() / 2;
    std::nth_element(rs.begin(), mid, rs.end());
    const float r_med = *mid;
    std::vector<BodyPoint> A, B;
    for (const auto& p : pts) {
      const float r = std::sqrt(p.x * p.x + p.y * p.y + p.z * p.z);
      if (r < r_med) A.push_back(p); else B.push_back(p);
    }
    add_split("SPLIT_NF", A, B, 0x2222ULL);
  }
  if (!pts.empty()) {
    std::vector<float> ts;
    ts.reserve(pts.size());
    for (const auto& p : pts) ts.push_back(p.t_rel);
    auto mid = ts.begin() + ts.size() / 2;
    std::nth_element(ts.begin(), mid, ts.end());
    const float t_med = *mid;
    std::vector<BodyPoint> A, B;
    for (const auto& p : pts) {
      if (p.t_rel < t_med) A.push_back(p); else B.push_back(p);
    }
    add_split("SPLIT_TB", A, B, 0x3333ULL);
  }

  return tasks;
}

inline std::vector<BodyPoint> make_ctrl_syn_frame(
    const std::vector<BodyPoint>& pts,
    const Eigen::Matrix3d& R_gt,
    const Eigen::Vector3d& p_gt,
    const MapKdTree& full_map,
    double noise_sigma_m,
    uint64_t seed) {
  std::mt19937_64 rng(seed);
  std::normal_distribution<double> nd(0.0, noise_sigma_m);
  const Eigen::Matrix3d R_gt_T = R_gt.transpose();

  std::vector<BodyPoint> syn;
  syn.reserve(pts.size());
  std::vector<pcl::PointXYZ> near_pts;
  std::vector<float> sq_dists;

  for (const auto& pt : pts) {
    const Eigen::Vector3d p_b(pt.x, pt.y, pt.z);
    const Eigen::Vector3d p_w = R_gt * p_b + p_gt;
    if (!full_map.nearest_k(static_cast<float>(p_w.x()),
                            static_cast<float>(p_w.y()),
                            static_cast<float>(p_w.z()),
                            kNumMatchPoints, near_pts, sq_dists)) {
      continue;
    }
    if (sq_dists[kNumMatchPoints - 1] > 5.0f) continue;
    Eigen::Matrix<float, 4, 1> pabcd;
    if (!esti_plane<float>(pabcd, near_pts, 0.1f)) continue;
    const float pd2 = pabcd(0) * static_cast<float>(p_w.x()) +
                      pabcd(1) * static_cast<float>(p_w.y()) +
                      pabcd(2) * static_cast<float>(p_w.z()) +
                      pabcd(3);
    const float p_norm = static_cast<float>(p_b.norm());
    if (p_norm <= 1e-6f) continue;
    const float s = 1.0f - 0.9f * std::fabs(pd2) / std::sqrt(p_norm);
    if (s <= 0.9f) continue;

    const Eigen::Vector3d n(pabcd(0), pabcd(1), pabcd(2));
    const Eigen::Vector3d p_proj_w = p_w - static_cast<double>(pd2) * n;
    const Eigen::Vector3d eps(nd(rng), nd(rng), nd(rng));
    const Eigen::Vector3d p_syn_b = R_gt_T * (p_proj_w + eps - p_gt);
    syn.push_back({static_cast<float>(p_syn_b.x()),
                   static_cast<float>(p_syn_b.y()),
                   static_cast<float>(p_syn_b.z()),
                   pt.t_rel});
  }
  return syn;
}

inline std::vector<BodyPoint> make_ctrl_pos_frame(
    const std::vector<BodyPoint>& syn_pts,
    double sigma_deg,
    uint64_t seed,
    Eigen::Vector3d& inj_rad_out) {
  std::mt19937_64 rng(seed);
  const double sigma_rad = sigma_deg * M_PI / 180.0;
  std::normal_distribution<double> nd(0.0, sigma_rad);
  inj_rad_out = Eigen::Vector3d(nd(rng), nd(rng), nd(rng));
  const Eigen::Matrix3d R_inj_inv = exp_so3(-inj_rad_out);
  std::vector<BodyPoint> out;
  out.reserve(syn_pts.size());
  for (const auto& p : syn_pts) {
    const Eigen::Vector3d v = R_inj_inv * Eigen::Vector3d(p.x, p.y, p.z);
    out.push_back({static_cast<float>(v.x()),
                   static_cast<float>(v.y()),
                   static_cast<float>(v.z()),
                   p.t_rel});
  }
  return out;
}

}  // namespace e2
