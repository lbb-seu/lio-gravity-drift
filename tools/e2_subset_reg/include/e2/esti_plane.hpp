#pragma once

#include <Eigen/Core>
#include <Eigen/QR>
#include <cmath>
#include <vector>

namespace e2 {

// Copied verbatim from:
//   algorithms/vag-fast-lio2/FAST_LIO/include/common_lib.h (lines 226-257)
// Original NUM_MATCH_POINTS = 5.
// Preserves exact float arithmetic, QR solver (colPivHouseholderQr), and threshold check.
constexpr int kNumMatchPoints = 5;

template <typename T, typename PointT>
bool esti_plane(Eigen::Matrix<T, 4, 1>& pca_result,
                const std::vector<PointT>& point,
                const T& threshold) {
  Eigen::Matrix<T, kNumMatchPoints, 3> A;
  Eigen::Matrix<T, kNumMatchPoints, 1> b;
  A.setZero();
  b.setOnes();
  b *= -1.0f;

  for (int j = 0; j < kNumMatchPoints; j++) {
    A(j, 0) = point[j].x;
    A(j, 1) = point[j].y;
    A(j, 2) = point[j].z;
  }

  Eigen::Matrix<T, 3, 1> normvec = A.colPivHouseholderQr().solve(b);

  T n = normvec.norm();
  pca_result(0) = normvec(0) / n;
  pca_result(1) = normvec(1) / n;
  pca_result(2) = normvec(2) / n;
  pca_result(3) = 1.0 / n;

  for (int j = 0; j < kNumMatchPoints; j++) {
    if (std::fabs(pca_result(0) * point[j].x +
                  pca_result(1) * point[j].y +
                  pca_result(2) * point[j].z +
                  pca_result(3)) > threshold) {
      return false;
    }
  }
  return true;
}

}  // namespace e2
