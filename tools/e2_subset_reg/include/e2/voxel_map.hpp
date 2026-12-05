#pragma once

#include <Eigen/Core>
#include <pcl/kdtree/kdtree_flann.h>
#include <pcl/point_cloud.h>
#include <pcl/point_types.h>

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <unordered_map>
#include <numeric>
#include <random>
#include <vector>

namespace e2 {

struct BodyPoint {
  float x = 0.0f;
  float y = 0.0f;
  float z = 0.0f;
  float t_rel = 0.0f;  // seconds from scan start
};

struct MapPoint {
  float x = 0.0f;
  float y = 0.0f;
  float z = 0.0f;
  int frame_idx = -1;
};

struct FrameWorldCloud {
  int frame_idx = -1;
  std::vector<Eigen::Vector3f> pts;
};

struct VoxelKey {
  int64_t ix = 0;
  int64_t iy = 0;
  int64_t iz = 0;

  bool operator==(const VoxelKey& o) const {
    return ix == o.ix && iy == o.iy && iz == o.iz;
  }
  bool operator<(const VoxelKey& o) const {
    if (ix != o.ix) return ix < o.ix;
    if (iy != o.iy) return iy < o.iy;
    return iz < o.iz;
  }
};

struct VoxelKeyHash {
  size_t operator()(const VoxelKey& k) const noexcept {
    uint64_t h = static_cast<uint64_t>(k.ix) * 73856093ULL;
    h ^= static_cast<uint64_t>(k.iy) * 19349663ULL;
    h ^= static_cast<uint64_t>(k.iz) * 83492791ULL;
    h ^= (h >> 33);
    h *= 0xff51afd7ed558ccdULL;
    h ^= (h >> 33);
    return static_cast<size_t>(h);
  }
};

inline VoxelKey to_voxel_key(float x, float y, float z, float voxel_size) {
  const float inv = 1.0f / voxel_size;
  return {static_cast<int64_t>(std::floor(x * inv)),
          static_cast<int64_t>(std::floor(y * inv)),
          static_cast<int64_t>(std::floor(z * inv))};
}

// Voxel downsample current frame (centroid per voxel, deterministic key order).
inline std::vector<BodyPoint> downsample_body_voxel(const std::vector<BodyPoint>& pts,
                                                    float voxel_size) {
  if (voxel_size <= 0.0f || pts.empty()) return pts;
  struct Acc {
    double x = 0.0, y = 0.0, z = 0.0, t = 0.0;
    int cnt = 0;
  };
  std::unordered_map<VoxelKey, Acc, VoxelKeyHash> grid;
  grid.reserve(pts.size() / 2 + 16);
  for (const auto& p : pts) {
    auto& a = grid[to_voxel_key(p.x, p.y, p.z, voxel_size)];
    a.x += p.x;
    a.y += p.y;
    a.z += p.z;
    a.t += p.t_rel;
    a.cnt += 1;
  }
  std::vector<std::pair<VoxelKey, BodyPoint>> items;
  items.reserve(grid.size());
  for (const auto& kv : grid) {
    const double inv = 1.0 / kv.second.cnt;
    items.push_back({kv.first,
                     {static_cast<float>(kv.second.x * inv),
                      static_cast<float>(kv.second.y * inv),
                      static_cast<float>(kv.second.z * inv),
                      static_cast<float>(kv.second.t * inv)}});
  }
  std::sort(items.begin(), items.end(),
            [](const auto& a, const auto& b) { return a.first < b.first; });
  std::vector<BodyPoint> out;
  out.reserve(items.size());
  for (const auto& it : items) out.push_back(it.second);
  return out;
}

enum class MapParity { kAll = 0, kOdd = 1, kEven = 2, kHalf1 = 3, kHalf2 = 4 };

// Build voxelized map from chronological frames, keeping the EARLIEST point in each voxel.
inline std::vector<MapPoint> build_voxel_map_earliest(
    const std::vector<FrameWorldCloud>& frames,
    float voxel_size,
    MapParity parity) {
  std::unordered_map<VoxelKey, MapPoint, VoxelKeyHash> grid;
  grid.reserve(200000);
  for (const auto& fr : frames) {
    if (parity == MapParity::kOdd && (fr.frame_idx % 2 == 0)) continue;
    if (parity == MapParity::kEven && (fr.frame_idx % 2 != 0)) continue;
    for (const auto& p : fr.pts) {
      VoxelKey key = to_voxel_key(p.x(), p.y(), p.z(), voxel_size);
      grid.try_emplace(key, MapPoint{p.x(), p.y(), p.z(), fr.frame_idx});
    }
  }
  std::vector<MapPoint> out;
  out.reserve(grid.size());
  for (const auto& kv : grid) {
    out.push_back(kv.second);
  }
  return out;
}


// Split a single frame's world points randomly into two disjoint halves (h1 union h2 == fr.pts).
inline void split_frame_world_halves(const FrameWorldCloud& fr,
                                     uint64_t seed,
                                     FrameWorldCloud& h1,
                                     FrameWorldCloud& h2) {
  h1.frame_idx = fr.frame_idx;
  h2.frame_idx = fr.frame_idx;
  h1.pts.clear();
  h2.pts.clear();
  const size_t n = fr.pts.size();
  std::vector<size_t> idx(n);
  std::iota(idx.begin(), idx.end(), 0);
  std::mt19937_64 rng(seed);
  std::shuffle(idx.begin(), idx.end(), rng);
  const size_t half = n / 2;
  h1.pts.reserve(half);
  h2.pts.reserve(n - half);
  for (size_t i = 0; i < half; ++i) h1.pts.push_back(fr.pts[idx[i]]);
  for (size_t i = half; i < n; ++i) h2.pts.push_back(fr.pts[idx[i]]);
}

// Build two intra-frame half maps M1 and M2 with a fixed deterministic seed per frame.
inline void build_intra_half_maps(const std::vector<FrameWorldCloud>& frames,
                                  float voxel_size,
                                  uint64_t base_seed,
                                  std::vector<MapPoint>& m1_out,
                                  std::vector<MapPoint>& m2_out) {
  std::vector<FrameWorldCloud> f1, f2;
  f1.reserve(frames.size());
  f2.reserve(frames.size());
  for (const auto& fr : frames) {
    const uint64_t fseed =
        base_seed ^ (static_cast<uint64_t>(fr.frame_idx) * 0x9e3779b97f4a7c15ULL + 0xbf58476d1ce4e5b9ULL);
    FrameWorldCloud h1, h2;
    split_frame_world_halves(fr, fseed, h1, h2);
    f1.push_back(std::move(h1));
    f2.push_back(std::move(h2));
  }
  m1_out = build_voxel_map_earliest(f1, voxel_size, MapParity::kAll);
  m2_out = build_voxel_map_earliest(f2, voxel_size, MapParity::kAll);
}

class MapKdTree {
 public:
  void build(const std::vector<MapPoint>& pts) {
    pts_ = pts;
    cloud_.reset(new pcl::PointCloud<pcl::PointXYZ>());
    cloud_->points.resize(pts.size());
    cloud_->width = static_cast<uint32_t>(pts.size());
    cloud_->height = 1;
    cloud_->is_dense = true;
    for (size_t i = 0; i < pts.size(); ++i) {
      cloud_->points[i].x = pts[i].x;
      cloud_->points[i].y = pts[i].y;
      cloud_->points[i].z = pts[i].z;
    }
    if (!pts.empty()) {
      kdtree_.setInputCloud(cloud_);
    }
  }

  size_t size() const { return pts_.size(); }
  bool empty() const { return pts_.empty(); }
  const std::vector<MapPoint>& points() const { return pts_; }

  bool nearest_k(float qx, float qy, float qz, int k,
                 std::vector<pcl::PointXYZ>& out_pts,
                 std::vector<float>& out_sq_dists) const {
    if (static_cast<int>(pts_.size()) < k) return false;
    pcl::PointXYZ q;
    q.x = qx;
    q.y = qy;
    q.z = qz;
    std::vector<int> indices(k);
    out_sq_dists.resize(k);
    int found = kdtree_.nearestKSearch(q, k, indices, out_sq_dists);
    if (found < k) return false;
    out_pts.resize(k);
    for (int i = 0; i < k; ++i) {
      out_pts[i] = cloud_->points[indices[i]];
    }
    return true;
  }

 private:
  std::vector<MapPoint> pts_;
  pcl::PointCloud<pcl::PointXYZ>::Ptr cloud_;
  pcl::KdTreeFLANN<pcl::PointXYZ> kdtree_;
};

}  // namespace e2
