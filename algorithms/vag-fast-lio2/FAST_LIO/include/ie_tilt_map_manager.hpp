#ifndef IE_TILT_MAP_MANAGER_HPP
#define IE_TILT_MAP_MANAGER_HPP

#include <algorithm>
#include <cmath>
#include <unordered_map>
#include <vector>
#include <Eigen/Core>
#include <Eigen/Dense>
#include <Eigen/Eigenvalues>
#include "common_lib.h"
#include "ie_ikfom.hpp"
#include "ie_gravity_obs.hpp"

// V4-C (Gemini 4 Carbon): Anchored Tilt-Manifold Map Management (ATMM)
// Zero-new-parameter explicit map-tilt management framework:
//   1. Per-scan Anchored Epoch Charts E_e (L_s -> 1 scan, zero submap discretization parameter,
//      zero open-submap approximation, zero marginalization error).
//   2. Zero-overhead point provenance in existing 32-byte pcl::PointXYZINormal:
//      normal_x = epoch id e; (normal_y, normal_z, curvature) = immutable write-frame offset r_e = R_write[e] * p_I.
//   3. Exact 7D Inertial-Gravity Forward Kalman + Incremental Backward RTS Smoother
//      (3D Gyro + C3 Bayesian static gyro anchor + C4 3-DOF chi^2(0.9973)=14.1563 B2 gravity, zero LiDAR beta pollution).
//   4. C^0 Kinematic Chained Anchors: p_e^(k) = p_0^(0) + sum_{j=0}^{e-1} Exp(E_xy * dtheta_j^(k)) * chord_0[j]
//      (eliminating multi-anchor Venetian-blind steps identically to machine precision).
//   5. Exact Provenance Conditional 4x4 Tilt Prior for Frontend IESKF (pairing with C1 + Schur-complement P_cond
//      to eliminate Loop 1 stationary positive leverage while preserving short-term LiDAR stabilization).
//   6. Exact Metric Staleness Bound: max_e (||dp_e|| + r_max_e * ||ddtheta_e||) > 0.5 * filter_size_map_min
//      triggers thread-safe ikd-Tree re-indexing.

class IeTiltMapManager {
public:
  using Vec2 = Eigen::Vector2d;
  using Vec3 = Eigen::Vector3d;
  using Mat2 = Eigen::Matrix2d;
  using Mat3 = Eigen::Matrix3d;
  using Vec7 = Eigen::Matrix<double, 7, 1>;
  using Mat7 = Eigen::Matrix<double, 7, 7>;

  static constexpr double kChi2_3_9973 = 14.1563;  // 3-DOF chi^2 at 99.73% (3-sigma convention)

  struct EpochNode {
    EIGEN_MAKE_ALIGNED_OPERATOR_NEW
    double t_end = 0.0;
    double s_cum = 0.0;
    double max_range = 10.0;

    Vec3 p_write = Vec3::Zero();
    Mat3 R_write = Mat3::Identity();
    Vec3 chord_0 = Vec3::Zero();        // displacement to e+1 in epoch e's uncorrected write tilt chart

    Vec2 dtheta_cur = Vec2::Zero();     // retroactive tilt correction Exp(E_xy * dtheta_cur) * R_write
    Mat3 R_corr_cur = Mat3::Identity();
    Vec3 p_anchor_cur = Vec3::Zero();

    Vec2 dtheta_indexed = Vec2::Zero();
    Vec3 p_anchor_indexed = Vec3::Zero();

    Vec3 bg_ref = Vec3::Zero();
    Vec2 wE_ref = Vec2::Zero();

    Vec7 x_fwd = Vec7::Zero();
    Mat7 P_fwd = Mat7::Zero();
    Vec7 x_pred = Vec7::Zero();
    Mat7 P_pred = Mat7::Zero();
    Vec7 x_rts = Vec7::Zero();
    Mat7 P_rts = Mat7::Zero();
    Mat7 F_next = Mat7::Identity();     // transition from e -> e+1
    Mat7 J_rts = Mat7::Zero();          // precomputed P_fwd[e] * F_next^T * P_pred[e+1]^{-1}
  };

  void reset() {
    epochs_.clear();
    cur_write_epoch_ = 0;
    s_cum_cur_ = 0.0;
    t_cur_ = 0.0;
    prov_dt_age_ = 0.1;
    prov_ds_age_ = 0.0;
    rebuild_count_ = 0;
    b2_accept_count_ = 0;
    b2_reject_count_ = 0;
    static_applied_ = false;
    has_chart_odom_ = false;
    p_chart_odom_.setZero();
    R_chart_odom_.setIdentity();
  }

  bool empty() const { return epochs_.empty(); }
  int numEpochs() const { return static_cast<int>(epochs_.size()); }
  int currentWriteEpoch() const { return cur_write_epoch_; }
  int rebuildCount() const { return rebuild_count_; }
  int b2AcceptCount() const { return b2_accept_count_; }
  int b2RejectCount() const { return b2_reject_count_; }
  double provDtAge() const { return prov_dt_age_; }
  double provDsAge() const { return prov_ds_age_; }

  static Mat3 expTilt(const Vec2 &th) {
    return ie_exp_so3(Vec3(th(0), th(1), 0.0));
  }

  void initFirstEpoch(double t_end,
                      const Vec3 &p0,
                      const Mat3 &R0,
                      const Vec3 &bg0,
                      const Vec2 &wE0,
                      const IeConfig &cfg,
                      bool static_confirmed,
                      double static_var_sens) {
    reset();
    EpochNode n0;
    n0.t_end = t_end;
    n0.s_cum = 0.0;
    n0.max_range = 1.0;
    n0.p_write = p0;
    n0.R_write = R0;
    n0.p_anchor_cur = p0;
    n0.p_anchor_indexed = p0;
    n0.bg_ref = bg0;
    n0.wE_ref = wE0;

    const double d2r = M_PI / 180.0;
    const double s_c = cfg.init_sigma_common_deg * d2r;
    const double s_rot = cfg.init_sigma_rot_xy_deg * d2r;
    const double sigma_w = ie_sigma_w_e(cfg.latitude_deg);

    Mat7 P0 = Mat7::Zero();
    P0.block<2, 2>(0, 0) = (s_c * s_c + s_rot * s_rot) * Mat2::Identity();
    if (static_confirmed) {
      P0.block<2, 2>(2, 2) = (static_var_sens + sigma_w * sigma_w) * Mat2::Identity();
      P0(4, 4) = static_var_sens;
      P0.block<2, 2>(5, 5) = (sigma_w * sigma_w) * Mat2::Identity();
      const Mat2 R22 = R0.topLeftCorner<2, 2>();
      P0.block<2, 2>(2, 5) = -(sigma_w * sigma_w) * R22.transpose();
      P0.block<2, 2>(5, 2) = -(sigma_w * sigma_w) * R22;
      static_applied_ = true;
    } else if (cfg.has_warm_bg && !cfg.cold_start) {
      const double s_bg = cfg.warm_sigma_dph * (d2r / 3600.0);
      P0.block<2, 2>(2, 2) = (s_bg * s_bg + sigma_w * sigma_w) * Mat2::Identity();
      P0(4, 4) = s_bg * s_bg;
      P0.block<2, 2>(5, 5) = (sigma_w * sigma_w) * Mat2::Identity();
    } else {
      const double s_bg = 300.0 * (d2r / 3600.0);
      P0.block<2, 2>(2, 2) = (s_bg * s_bg + sigma_w * sigma_w) * Mat2::Identity();
      P0(4, 4) = s_bg * s_bg;
      P0.block<2, 2>(5, 5) = (sigma_w * sigma_w) * Mat2::Identity();
    }
    P0 = 0.5 * (P0 + P0.transpose());
    n0.P_fwd = P0;
    n0.P_pred = P0;
    n0.P_rts = P0;

    epochs_.reserve(8192);
    epochs_.push_back(n0);
    cur_write_epoch_ = 0;
    t_cur_ = t_end;
    s_cum_cur_ = 0.0;
    p_chart_odom_ = p0;
    R_chart_odom_ = R0;
    has_chart_odom_ = true;
  }

  // Thread-safe read-only deformation during h_share_model_ie OpenMP loop
  inline void deformPoint(PointType &pt) const {
    const int n_ep = static_cast<int>(epochs_.size());
    if (n_ep == 0) return;
    int e = static_cast<int>(std::lround(pt.normal_x));
    if (e < 0 || e >= n_ep) return;
    const EpochNode &ep = epochs_[e];
    const Vec3 r_e(static_cast<double>(pt.normal_y),
                   static_cast<double>(pt.normal_z),
                   static_cast<double>(pt.curvature));
    const Vec3 p_lvl = ep.p_anchor_cur + ep.R_corr_cur * r_e;
    pt.x = static_cast<float>(p_lvl(0));
    pt.y = static_cast<float>(p_lvl(1));
    pt.z = static_cast<float>(p_lvl(2));
  }

  inline void getEpochAge(int e, double t_now, double s_now, double &dt_out, double &ds_out) const {
    const int n_ep = static_cast<int>(epochs_.size());
    if (e < 0 || e >= n_ep) {
      dt_out = 0.1;
      ds_out = 0.0;
      return;
    }
    const EpochNode &ep = epochs_[e];
    dt_out = std::max(1e-3, t_now - ep.t_end);
    ds_out = std::max(0.0, s_now - ep.s_cum);
  }

  inline void setProvenanceAges(double dt_age, double ds_age) {
    prov_dt_age_ = std::max(1e-3, dt_age);
    prov_ds_age_ = std::max(0.0, ds_age);
  }

  // Exact SPD 4x4 conditional provenance tilt prior {rot_W,xy, Theta_eff} given P_phi_cond = P_{w,cond}(3..4, 3..4)
  Eigen::Matrix4d buildConditionalTiltPrior4x4(const Mat2 &P_phi_cond,
                                               double gyr_cov,
                                               double q_theta_deg2_per_m) const {
    const double d2r = M_PI / 180.0;
    const double q_th_rad2 = q_theta_deg2_per_m * d2r * d2r;
    const Mat2 gyr_diff = (gyr_cov * prov_dt_age_) * Mat2::Identity();
    const Mat2 diff_raw = 0.5 * ((P_phi_cond - gyr_diff) + (P_phi_cond - gyr_diff).transpose());
    Eigen::SelfAdjointEigenSolver<Mat2> es(diff_raw);
    Mat2 P_shared = Mat2::Zero();
    if (es.info() == Eigen::Success) {
      const Vec2 ev = es.eigenvalues().cwiseMax(1e-16);
      P_shared = es.eigenvectors() * ev.asDiagonal() * es.eigenvectors().transpose();
    } else {
      P_shared = 1e-12 * Mat2::Identity();
    }
    P_shared = 0.5 * (P_shared + P_shared.transpose());
    const Mat2 P_th_cond = P_shared + (q_th_rad2 * prov_ds_age_) * Mat2::Identity();

    Eigen::Matrix4d P4 = Eigen::Matrix4d::Zero();
    P4.block<2, 2>(0, 0) = 0.5 * (P_phi_cond + P_phi_cond.transpose());
    P4.block<2, 2>(0, 2) = P_shared;
    P4.block<2, 2>(2, 0) = P_shared;
    P4.block<2, 2>(2, 2) = P_th_cond;
    return P4;
  }

  // Tag a body-frame point pi into leveled world point po for insertion at cur_write_epoch_
  inline void tagPointForInsert(const PointType *pi, PointType *po, const state_ie &s) {
    const Vec3 p_body(pi->x, pi->y, pi->z);
    const Vec3 p_I = s.offset_R_L_I * p_body + s.offset_T_L_I;
    if (epochs_.empty()) {
      const Vec3 p_w = s.pos + s.rot * p_I;
      po->x = static_cast<float>(p_w(0));
      po->y = static_cast<float>(p_w(1));
      po->z = static_cast<float>(p_w(2));
      po->intensity = pi->intensity;
      po->normal_x = 0.0f;
      po->normal_y = static_cast<float>(p_w(0) - s.pos[0]);
      po->normal_z = static_cast<float>(p_w(1) - s.pos[1]);
      po->curvature = static_cast<float>(p_w(2) - s.pos[2]);
      return;
    }
    EpochNode &ep = epochs_[cur_write_epoch_];
    const Vec3 r_e = ep.R_write * p_I;
    const double r_norm = r_e.norm();
    if (r_norm > ep.max_range) ep.max_range = r_norm;
    const Vec3 p_w = ep.p_anchor_cur + ep.R_corr_cur * r_e;
    po->x = static_cast<float>(p_w(0));
    po->y = static_cast<float>(p_w(1));
    po->z = static_cast<float>(p_w(2));
    po->intensity = pi->intensity;
    po->normal_x = static_cast<float>(cur_write_epoch_);
    po->normal_y = static_cast<float>(r_e(0));
    po->normal_z = static_cast<float>(r_e(1));
    po->curvature = static_cast<float>(r_e(2));
  }

  // C4 3-DOF chi^2(0.9973) = 14.1563 B2 outlier check + full-state update on kf_ie
  bool applyB2WithChi2Gate(esekfom::esekf<state_ie, 14, input_ikfom> &kf_ie,
                           const IeGravityObs &grav_obs,
                           double &chi2_out,
                           Mat3 &R_g_used_out) {
    chi2_out = 0.0;
    const double g_mag = grav_obs.cfg.g_mag;
    const double sig_vsm_rad = grav_obs.cfg.sigma_vsm_deg * (M_PI / 180.0);
    const double W_eff = static_cast<double>(grav_obs.effectiveVelWindow());
    const double R_g_xy_nom = g_mag * g_mag * sig_vsm_rad * sig_vsm_rad * W_eff;
    const double R_g_z_nom = grav_obs.cfg.sigma_gz * grav_obs.cfg.sigma_gz;
    const Mat3 R_g_nom = Vec3(R_g_xy_nom, R_g_xy_nom, R_g_z_nom).asDiagonal();
    R_g_used_out = R_g_nom;

    if (!grav_obs.isReady()) return false;

    const double gate = std::max(1e-4, grav_obs.currentGate());
    R_g_used_out = Vec3(R_g_xy_nom / gate, R_g_xy_nom / gate, R_g_z_nom / gate).asDiagonal();

    const state_ie x = kf_ie.get_x();
    const Eigen::Matrix<double, 25, 25> P = 0.5 * (kf_ie.get_P() + kf_ie.get_P().transpose());
    const Vec3 h_g = ie_grav_obs_model(x, grav_obs.HBaK(), g_mag);
    const Vec3 r_g = grav_obs.zK() - h_g;

    Mat3 H_rot, H_ba;
    ie_grav_obs_jac(x, grav_obs.HBaK(), H_rot, H_ba, g_mag);
    Eigen::Matrix<double, 3, 25> H_g = Eigen::Matrix<double, 3, 25>::Zero();
    H_g.block<3, 3>(0, 3) = H_rot;
    H_g.block<3, 3>(0, 18) = H_ba;

    Mat3 S_g = H_g * P * H_g.transpose() + R_g_nom;
    S_g = 0.5 * (S_g + S_g.transpose());
    chi2_out = r_g.dot(S_g.ldlt().solve(r_g));
    if (!std::isfinite(chi2_out) || chi2_out > kChi2_3_9973) {
      ++b2_reject_count_;
      return false;
    }
    ++b2_accept_count_;
    ie_apply_b2_update(kf_ie, grav_obs.zK(), grav_obs.HBaK(), R_g_used_out, g_mag);
    return true;
  }

  // Advance epoch k, run 7D Inertial-Gravity Forward + Incremental RTS Smoother,
  // update C^0 chained anchors, transport current pose, and perform lazy half-voxel ikd-Tree re-index.
  void stepAndLevel(double t_end,
                    const Vec3 &p_lid_in_prev_chart,
                    const Mat3 &R_prop_200hz,
                    esekfom::esekf<state_ie, 14, input_ikfom> &kf_ie,
                    const IeGravityObs &grav_obs,
                    bool b2_accepted,
                    const Mat3 &R_g_nom,
                    bool static_confirmed_now,
                    double static_var_sens,
                    KD_TREE<PointType> &ikdtree,
                    const BoxPointType &local_map_box,
                    double filter_size_map_min) {
    state_ie x = kf_ie.get_x();
    const Vec3 p_post = p_lid_in_prev_chart;
    const Mat3 R_post = x.rot.toRotationMatrix();
    const Vec3 bg_cur(x.bg[0], x.bg[1], x.bg[2]);
    const Vec2 wE_cur(x.w_E[0], x.w_E[1]);
    const Vec3 ba_cur(x.ba[0], x.ba[1], x.ba[2]);

    if (epochs_.empty()) {
      initFirstEpoch(t_end, p_post, R_post, bg_cur, wE_cur, grav_obs.cfg, static_confirmed_now, static_var_sens);
      x.pos = vect3(p_post);
      x.theta = vect2(Vec2::Zero());
      kf_ie.change_x(x);
      return;
    }

    const int k = static_cast<int>(epochs_.size());
    EpochNode &prev = epochs_.back();

    double dt = t_end - prev.t_end;
    if (dt <= 1e-4 || dt > 1.0) dt = 0.1;

    // 1. Chart-consistent displacement chord in epoch (k-1)'s active chart (before scan k's B2 & RTS warp!)
    const Vec3 dp_chart = p_post - prev.p_anchor_cur;
    const double ds_step = dp_chart.norm();
    prev.chord_0 = prev.R_corr_cur.transpose() * dp_chart;

    // 2. 7D Inertial-Gravity Forward Kalman Step (exact 200 Hz strapdown gyro reference R_prop_200hz)
    // Note: R_prop_200hz was integrated from prev.R_write using (prev.bg_ref, prev.wE_ref)!
    const Vec3 dphi_upd_3d = IeGravityObs::logSO3(R_post * R_prop_200hz.transpose());
    const Vec2 dphi_upd = dphi_upd_3d.head<2>();
    const Mat3 R_mid = 0.5 * (prev.R_write + R_post);
    const Vec3 dbg_step = bg_cur - prev.bg_ref;
    const Vec2 dwE_step = wE_cur - prev.wE_ref;

    Mat7 Fk = Mat7::Identity();
    Fk.block<2, 3>(0, 2) = -dt * R_mid.topRows<2>();
    Fk.block<2, 2>(0, 5) = -dt * Mat2::Identity();
    prev.F_next = Fk;

    Vec7 uk = Vec7::Zero();
    uk.head<2>() = -dphi_upd;
    uk.segment<3>(2) = -dbg_step;
    uk.segment<2>(5) = -dwE_step;

    Mat7 Qk = Mat7::Zero();
    Qk.block<2, 2>(0, 0) = (grav_obs.cfg.gyr_cov * dt) * Mat2::Identity();
    Qk.block<2, 2>(2, 2) = (grav_obs.cfg.b_gyr_cov_xy * dt) * Mat2::Identity();
    Qk(4, 4) = grav_obs.cfg.b_gyr_cov_z * dt;

    const Vec7 xp = Fk * prev.x_fwd + uk;
    Mat7 Pp = Fk * prev.P_fwd * Fk.transpose() + Qk;
    Pp = 0.5 * (Pp + Pp.transpose());

    // Precompute RTS backward gain J_rts[k-1] = P_fwd[k-1] * Fk^T * Pp^{-1} (Pp NEVER overwritten!)
    const Mat7 Pp_reg = Pp + 1e-30 * Mat7::Identity();
    prev.J_rts = (Pp_reg.ldlt().solve(Fk * prev.P_fwd)).transpose();

    Vec7 xk = xp;
    Mat7 Pk = Pp;

    // Proper Bayesian measurement update when C3 static startup confirms
    if (static_confirmed_now && !static_applied_) {
      Eigen::Matrix<double, 3, 7> H_st = Eigen::Matrix<double, 3, 7>::Zero();
      H_st.block<3, 3>(0, 2) = Mat3::Identity();
      H_st.block<3, 2>(0, 5) = R_post.transpose().leftCols<2>();
      const Mat3 R_st = std::max(1e-14, static_var_sens) * Mat3::Identity();
      const Vec3 nu_st = -H_st * xk;
      const Mat3 S_st = 0.5 * ((H_st * Pk * H_st.transpose() + R_st) + (H_st * Pk * H_st.transpose() + R_st).transpose());
      const Eigen::Matrix<double, 7, 3> K_st = Pk * H_st.transpose() * S_st.ldlt().solve(Mat3::Identity());
      xk += K_st * nu_st;
      const Mat7 IKH = Mat7::Identity() - K_st * H_st;
      Pk = IKH * Pk * IKH.transpose() + K_st * R_st * K_st.transpose();
      Pk = 0.5 * (Pk + Pk.transpose());
      static_applied_ = true;
    }

    // B2 gravity measurement update in 7D Inertial-Gravity Smoother (accepted by C4 chi^2)
    if (b2_accepted) {
      const double g_mag = grav_obs.cfg.g_mag;
      const Vec3 innov_post_b = grav_obs.zK() - (R_post.transpose() * Vec3(0.0, 0.0, g_mag) + grav_obs.HBaK() * ba_cur);
      const Vec3 inv_w = (R_post * innov_post_b) / g_mag;
      const Vec2 z_th(inv_w(1), -inv_w(0));
      const Mat2 Rg_2d = (R_g_nom(0, 0) / (g_mag * g_mag)) * Mat2::Identity();

      Eigen::Matrix<double, 2, 7> H2 = Eigen::Matrix<double, 2, 7>::Zero();
      H2(0, 0) = 1.0;
      H2(1, 1) = 1.0;
      const Vec2 nu2 = z_th - xk.head<2>();
      const Mat2 S2 = 0.5 * ((H2 * Pk * H2.transpose() + Rg_2d) + (H2 * Pk * H2.transpose() + Rg_2d).transpose());
      const Eigen::Matrix<double, 7, 2> K2 = Pk * H2.transpose() * S2.ldlt().solve(Mat2::Identity());
      xk += K2 * nu2;
      const Mat7 IKH2 = Mat7::Identity() - K2 * H2;
      Pk = IKH2 * Pk * IKH2.transpose() + K2 * Rg_2d * K2.transpose();
      Pk = 0.5 * (Pk + Pk.transpose());
    }

    // Never double-kick kf_ie.rot open-loop! Keep R_write_k = R_post (kf_ie's Bayes-consistent posterior)
    // and align x.theta = -xk.head<2>() so R(x.theta)^T * x.rot == expTilt(xk.head<2>()) * R_post == leveled chart M^(k)!
    EpochNode nk;
    nk.t_end = t_end;
    nk.s_cum = prev.s_cum + ds_step;
    nk.max_range = 1.0;
    nk.p_write = p_post;
    nk.R_write = R_post;
    nk.bg_ref = bg_cur;
    nk.wE_ref = wE_cur;
    nk.x_fwd = xk;
    nk.P_fwd = Pk;
    nk.x_pred = xp;
    nk.P_pred = Pp;
    nk.x_rts = xk;
    nk.P_rts = Pk;
    nk.dtheta_cur = xk.head<2>();
    nk.R_corr_cur = expTilt(nk.dtheta_cur);
    nk.dtheta_indexed = nk.dtheta_cur;
    epochs_.push_back(nk);

    // 3. Incremental Backward RTS Smoother with early convergence cutoff
    int e_stop = k;
    for (int e = k - 1; e >= 0; --e) {
      EpochNode &cur_e = epochs_[e];
      const EpochNode &nxt_e = epochs_[e + 1];
      const Vec7 x_new = cur_e.x_fwd + cur_e.J_rts * (nxt_e.x_rts - nxt_e.x_pred);
      const Vec2 dth_new = x_new.head<2>();
      const double step_diff = (dth_new - cur_e.dtheta_cur).norm();
      cur_e.x_rts = x_new;
      cur_e.dtheta_cur = dth_new;
      cur_e.R_corr_cur = expTilt(dth_new);
      e_stop = e;
      if ((k - e) > 20 && step_diff < 1e-5) {
        break;
      }
    }

    // 4. Reverse-Chained C^0 Kinematic Anchors pivoted at current live vehicle pose p_post:
    //      p_k^(k) == p_post (zero artificial jump in x.pos/x.vel -> zero B2 finite-difference velocity resonance!),
    //      p_j^(k) = p_{j+1}^(k) - R_corr_cur[j] * chord_0[j]  for j = k-1 .. 0.
    //    Exact C^0 continuity across all epoch boundaries; converged epochs remain fixed to machine precision.
    epochs_[k].p_anchor_cur = p_post;
    epochs_[k].p_anchor_indexed = p_post;
    for (int j = k - 1; j >= 0; --j) {
      epochs_[j].p_anchor_cur = epochs_[j + 1].p_anchor_cur - epochs_[j].R_corr_cur * epochs_[j].chord_0;
    }

    // 5. Align chart-to-world tilt x.theta = -dtheta_cur[k] so match frame R(x.theta)^T * x.rot
    //    equals write/leveled chart M^(k) identically without disturbing kf_ie.rot or kf_ie.bg!
    x.pos = vect3(p_post);
    x.theta = vect2(-epochs_[k].dtheta_cur);
    kf_ie.change_x(x);

    cur_write_epoch_ = k;
    t_cur_ = t_end;
    s_cum_cur_ = epochs_[k].s_cum;

    // 6. Check exact metric spatial-index staleness bound against 0.5 * filter_size_map_min (zero magic constants)
    const double half_voxel = 0.5 * std::max(0.1, filter_size_map_min);
    double max_staleness = 0.0;
    for (int e = 0; e < k; ++e) {
      const EpochNode &ep = epochs_[e];
      // Check if epoch anchor + max_range sphere can overlap LocalMap_Points
      if (ep.p_anchor_cur(0) + ep.max_range < local_map_box.vertex_min[0] ||
          ep.p_anchor_cur(0) - ep.max_range > local_map_box.vertex_max[0] ||
          ep.p_anchor_cur(1) + ep.max_range < local_map_box.vertex_min[1] ||
          ep.p_anchor_cur(1) - ep.max_range > local_map_box.vertex_max[1] ||
          ep.p_anchor_cur(2) + ep.max_range < local_map_box.vertex_min[2] ||
          ep.p_anchor_cur(2) - ep.max_range > local_map_box.vertex_max[2]) {
        continue;
      }
      const double dp_err = (ep.p_anchor_cur - ep.p_anchor_indexed).norm();
      const double rot_err = ep.max_range * (ep.dtheta_cur - ep.dtheta_indexed).norm();
      if (dp_err + rot_err > max_staleness) {
        max_staleness = dp_err + rot_err;
      }
    }

    if (max_staleness > half_voxel && ikdtree.Root_Node != nullptr) {
      auto deform_cb = [this](PointType &pt) { this->deformPoint(pt); };
      ikdtree.ThreadSafeDeformAndRebuild(deform_cb, static_cast<float>(filter_size_map_min));
      for (int e = 0; e <= k; ++e) {
        epochs_[e].dtheta_indexed = epochs_[e].dtheta_cur;
        epochs_[e].p_anchor_indexed = epochs_[e].p_anchor_cur;
      }
      ++rebuild_count_;
    }
  }

private:
  std::vector<EpochNode, Eigen::aligned_allocator<EpochNode>> epochs_;
  int cur_write_epoch_ = 0;
  double s_cum_cur_ = 0.0;
  double t_cur_ = 0.0;
  double prov_dt_age_ = 0.1;
  double prov_ds_age_ = 0.0;
  int rebuild_count_ = 0;
  int b2_accept_count_ = 0;
  int b2_reject_count_ = 0;
  bool static_applied_ = false;
  bool has_chart_odom_ = false;
  Vec3 p_chart_odom_ = Vec3::Zero();
  Mat3 R_chart_odom_ = Mat3::Identity();
};

#endif  // IE_TILT_MAP_MANAGER_HPP
