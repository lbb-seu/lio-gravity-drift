#ifndef IE_V3_TRACE_HPP
#define IE_V3_TRACE_HPP

#include <Eigen/Dense>
#include <Eigen/Geometry>
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <string>

// Read-only diagnostic tracer for IEV3-D2.
// Controlled exclusively by env vars:
//   IEV3_TRACE=1        : enable logging (default OFF -> zero side effects, bit-exact with IE-v2)
//   IEV3_TRACE_FILE=... : output JSONL path (default "iev3_trace.jsonl")
//   IEV3_TRACE_TMIN=... : optional relative time min [s] (default -1e9)
//   IEV3_TRACE_TMAX=... : optional relative time max [s] (default +1e9)
namespace iev3_trace {

inline bool enabled() {
  static const bool en = []() {
    const char *v = std::getenv("IEV3_TRACE");
    return (v != nullptr) && (std::string(v) == "1");
  }();
  return en;
}

struct Context {
  FILE *fp = nullptr;
  int frame_idx = -1;
  double t_end = 0.0;
  double t_rel = 0.0;
  double tmin = -1e9;
  double tmax = 1e9;
  bool frame_in_window = false;
  bool opened = false;
  double b2_gate = 0.0;
  double b2_W_eff = 0.0;
  double b2_R_g_xy = 0.0;
  double b2_R_g_z = 0.0;

  void ensure_open() {
    if (opened || !enabled()) return;
    opened = true;
    const char *p = std::getenv("IEV3_TRACE_FILE");
    const std::string path = (p && p[0] != '\0') ? std::string(p) : std::string("iev3_trace.jsonl");
    const char *smin = std::getenv("IEV3_TRACE_TMIN");
    const char *smax = std::getenv("IEV3_TRACE_TMAX");
    if (smin && smin[0] != '\0') tmin = std::atof(smin);
    if (smax && smax[0] != '\0') tmax = std::atof(smax);
    fp = std::fopen(path.c_str(), "w");
  }

  ~Context() {
    if (fp) {
      std::fflush(fp);
      std::fclose(fp);
      fp = nullptr;
    }
  }
};

inline Context &ctx() {
  static Context c;
  return c;
}

inline void begin_frame(int frame_idx, double t_end, double t_rel) {
  if (!enabled()) return;
  auto &c = ctx();
  c.ensure_open();
  c.frame_idx = frame_idx;
  c.t_end = t_end;
  c.t_rel = t_rel;
  c.frame_in_window = (c.fp != nullptr) && (t_rel >= c.tmin) && (t_rel <= c.tmax);
}

inline bool is_active() {
  if (!enabled()) return false;
  return ctx().frame_in_window;
}

inline void flush() {
  if (!enabled()) return;
  auto &c = ctx();
  if (c.fp) std::fflush(c.fp);
}

inline void set_b2_meta(double gate, double W_eff, double R_g_xy, double R_g_z) {
  if (!enabled()) return;
  auto &c = ctx();
  c.b2_gate = gate;
  c.b2_W_eff = W_eff;
  c.b2_R_g_xy = R_g_xy;
  c.b2_R_g_z = R_g_z;
}

// Cancellation-free SO(3) log
inline Eigen::Vector3d so3_log(const Eigen::Matrix3d &R) {
  const double tr = std::max(-1.0, std::min(3.0, R.trace()));
  const double c = 0.5 * (tr - 1.0);
  const Eigen::Vector3d w(R(2, 1) - R(1, 2), R(0, 2) - R(2, 0), R(1, 0) - R(0, 1));
  const double wn = w.norm();
  if (wn < 1e-12) return 0.5 * w;
  const double th = std::atan2(0.5 * wn, c);
  return (th / wn) * w;
}

inline Eigen::Matrix<double, 25, 25> to_world_cov(
    const Eigen::Matrix<double, 25, 25> &P,
    const Eigen::Matrix3d &R_W) {
  Eigen::Matrix<double, 25, 25> Pw = 0.5 * (P + P.transpose());
  Pw.block<3, 25>(3, 0) = R_W * Pw.block<3, 25>(3, 0);
  Pw.block<25, 3>(0, 3) = Pw.block<25, 3>(0, 3) * R_W.transpose();
  return 0.5 * (Pw + Pw.transpose());
}

struct BDBlock {
  Eigen::Matrix4d P4 = Eigen::Matrix4d::Zero();
  Eigen::Matrix2d P_BB = Eigen::Matrix2d::Zero();
  Eigen::Matrix2d P_DD = Eigen::Matrix2d::Zero();
  Eigen::Matrix2d P_BD = Eigen::Matrix2d::Zero();
  Eigen::Matrix2d reg = Eigen::Matrix2d::Zero();  // P_BD * P_DD^{-1}
};

inline BDBlock extract_bd(const Eigen::Matrix<double, 25, 25> &Pw) {
  static constexpr int id4[4] = {3, 4, 21, 22};
  BDBlock out;
  for (int a = 0; a < 4; ++a)
    for (int b = 0; b < 4; ++b)
      out.P4(a, b) = Pw(id4[a], id4[b]);
  const double s2 = std::sqrt(0.5);
  Eigen::Matrix4d Tbd;
  Tbd << s2, 0,  s2, 0,
         0,  s2, 0,  s2,
         s2, 0, -s2, 0,
         0,  s2, 0, -s2;
  const Eigen::Matrix4d Pbd = Tbd * out.P4 * Tbd.transpose();
  out.P_BB = Pbd.block<2, 2>(0, 0);
  out.P_DD = Pbd.block<2, 2>(2, 2);
  out.P_BD = Pbd.block<2, 2>(0, 2);
  const double det = out.P_DD.determinant();
  if (std::fabs(det) > 1e-30) {
    out.reg = out.P_BD * out.P_DD.inverse();
  }
  return out;
}

inline Eigen::Matrix<double, 10, 10> extract_sub10(const Eigen::Matrix<double, 25, 25> &Pw) {
  // {rot_Wx, rot_Wy, rot_Wz, th_x, th_y, bg_x, bg_y, bg_z, wE_x, wE_y}
  static constexpr int id10[10] = {3, 4, 5, 21, 22, 15, 16, 17, 23, 24};
  Eigen::Matrix<double, 10, 10> S;
  for (int a = 0; a < 10; ++a)
    for (int b = 0; b < 10; ++b)
      S(a, b) = Pw(id10[a], id10[b]);
  return S;
}

inline void fprint_vec(FILE *fp, const double *v, int n) {
  std::fputc('[', fp);
  for (int i = 0; i < n; ++i) {
    if (i > 0) std::fputc(',', fp);
    if (std::isfinite(v[i]))
      std::fprintf(fp, "%.9e", v[i]);
    else
      std::fputs("null", fp);
  }
  std::fputc(']', fp);
}

template <int R, int C>
inline void fprint_mat_flat(FILE *fp, const Eigen::Matrix<double, R, C> &M) {
  std::fputc('[', fp);
  bool first = true;
  for (int r = 0; r < R; ++r) {
    for (int c = 0; c < C; ++c) {
      if (!first) std::fputc(',', fp);
      first = false;
      const double val = M(r, c);
      if (std::isfinite(val))
        std::fprintf(fp, "%.9e", val);
      else
        std::fputs("null", fp);
    }
  }
  std::fputc(']', fp);
}

inline void fprint_quat(FILE *fp, const Eigen::Matrix3d &R) {
  Eigen::Quaterniond q(R);
  q.normalize();
  double arr[4] = {q.x(), q.y(), q.z(), q.w()};
  fprint_vec(fp, arr, 4);
}

inline void fprint_bd(FILE *fp, const BDBlock &bd) {
  std::fputs("{\"P_BB\":", fp);
  fprint_mat_flat<2, 2>(fp, bd.P_BB);
  std::fputs(",\"P_DD\":", fp);
  fprint_mat_flat<2, 2>(fp, bd.P_DD);
  std::fputs(",\"P_BD\":", fp);
  fprint_mat_flat<2, 2>(fp, bd.P_BD);
  std::fputs(",\"reg\":", fp);
  fprint_mat_flat<2, 2>(fp, bd.reg);
  std::fputs(",\"P4\":", fp);
  fprint_mat_flat<4, 4>(fp, bd.P4);
  std::fputc('}', fp);
}

inline void fprint_inc_bd(FILE *fp, const Eigen::Vector3d &dphi_W, const Eigen::Vector2d &dth) {
  const double s2 = std::sqrt(0.5);
  const Eigen::Vector2d dB = s2 * (dphi_W.head<2>() + dth);
  const Eigen::Vector2d dD = s2 * (dphi_W.head<2>() - dth);
  std::fputs("{\"dphi_W\":", fp);
  fprint_vec(fp, dphi_W.data(), 3);
  std::fputs(",\"dth\":", fp);
  fprint_vec(fp, dth.data(), 2);
  std::fputs(",\"dB\":", fp);
  fprint_vec(fp, dB.data(), 2);
  std::fputs(",\"dD\":", fp);
  fprint_vec(fp, dD.data(), 2);
  std::fputc('}', fp);
}

inline void log_prop(
    int n_imu,
    double dt_frame,
    const Eigen::Matrix3d &R_pre,
    const Eigen::Vector2d &th_pre,
    const Eigen::Matrix<double, 25, 25> &P_pre,
    const Eigen::Matrix3d &R_post,
    const Eigen::Vector2d &th_post,
    const Eigen::Matrix<double, 25, 25> &P_post,
    const Eigen::Vector3d &bg,
    const Eigen::Vector2d &wE,
    const Eigen::Vector3d &ba,
    const Eigen::Vector3d &vel,
    const Eigen::Vector3d &pos) {
  if (!is_active()) return;
  auto &c = ctx();
  FILE *fp = c.fp;
  const Eigen::Vector3d dphi_W = so3_log(R_post * R_pre.transpose());
  const Eigen::Vector2d dth = th_post - th_pre;
  const auto Pw_pre = to_world_cov(P_pre, R_pre);
  const auto Pw_post = to_world_cov(P_post, R_post);
  const auto bd_pre = extract_bd(Pw_pre);
  const auto bd_post = extract_bd(Pw_post);
  const auto sub10 = extract_sub10(Pw_post);

  std::fprintf(fp, "{\"ev\":\"prop\",\"frame\":%d,\"t_end\":%.9f,\"t_rel\":%.6f,\"n_imu\":%d,\"dt\":%.6f",
               c.frame_idx, c.t_end, c.t_rel, n_imu, dt_frame);
  std::fputs(",\"q_pre\":", fp); fprint_quat(fp, R_pre);
  std::fputs(",\"th_pre\":", fp); fprint_vec(fp, th_pre.data(), 2);
  std::fputs(",\"q_post\":", fp); fprint_quat(fp, R_post);
  std::fputs(",\"th_post\":", fp); fprint_vec(fp, th_post.data(), 2);
  std::fputs(",\"inc\":", fp); fprint_inc_bd(fp, dphi_W, dth);
  std::fputs(",\"bg\":", fp); fprint_vec(fp, bg.data(), 3);
  std::fputs(",\"wE\":", fp); fprint_vec(fp, wE.data(), 2);
  std::fputs(",\"ba\":", fp); fprint_vec(fp, ba.data(), 3);
  std::fputs(",\"vel\":", fp); fprint_vec(fp, vel.data(), 3);
  std::fputs(",\"pos\":", fp); fprint_vec(fp, pos.data(), 3);
  std::fputs(",\"P_pre_bd\":", fp); fprint_bd(fp, bd_pre);
  std::fputs(",\"P_post_bd\":", fp); fprint_bd(fp, bd_post);
  std::fputs(",\"P_post_sub10\":", fp); fprint_mat_flat<10, 10>(fp, sub10);
  std::fputs("}\n", fp);
}

// Counterfactual IEKF gain solver (read-only) mirroring esekfom.hpp update_iterated_dyn_share_ie
inline Eigen::Matrix<double, 25, 1> solve_ie_cf(
    const Eigen::Matrix<double, 25, 25> &P_pre,
    const Eigen::Matrix<double, 25, 25> &M_L,
    const Eigen::Matrix3d &R_W_cur,
    const Eigen::Matrix<double, 3, 2> &D_w,
    const Eigen::Matrix3d &G_th,
    const Eigen::Matrix<double, 25, 1> &dx_new_use,
    const Eigen::Matrix<double, 25, 1> &HTr,
    bool c2_drop_rot_xy,
    Eigen::Matrix<double, 25, 25> *P_tilde_eff_w_out = nullptr,
    Eigen::Matrix<double, 25, 25> *S_tilde_w_out = nullptr) {
  static constexpr int kG[3] = {5, 21, 22};
  auto apply_G = [&](Eigen::Matrix<double, 25, 25> &A, const Eigen::Matrix3d &G_op) {
    Eigen::Matrix<double, 3, 25> rg;
    for (int a = 0; a < 3; ++a) rg.row(a) = A.row(kG[a]);
    rg = G_op * rg;
    for (int a = 0; a < 3; ++a) A.row(kG[a]) = rg.row(a);
    Eigen::Matrix<double, 25, 3> cg;
    for (int a = 0; a < 3; ++a) cg.col(a) = A.col(kG[a]);
    cg = cg * G_op.transpose();
    for (int a = 0; a < 3; ++a) A.col(kG[a]) = cg.col(a);
  };

  Eigen::Matrix<double, 25, 25> P_w = to_world_cov(P_pre, R_W_cur);
  apply_G(P_w, G_th);
  P_w = 0.5 * (P_w + P_w.transpose());

  Eigen::Matrix<double, 25, 25> M_w = to_world_cov(M_L, R_W_cur);
  M_w.block<25, 2>(0, 21) += M_w.block<25, 3>(0, 3) * D_w;
  {
    Eigen::Matrix<double, 3, 25> rr = M_w.block<3, 25>(3, 0);
    M_w.block<2, 25>(21, 0) += D_w.transpose() * rr;
  }
  apply_G(M_w, G_th);
  M_w = 0.5 * (M_w + M_w.transpose());

  const int n_tilt = c2_drop_rot_xy ? 2 : 4;
  const int n_act = n_tilt + 16;
  int kAct[20];
  if (c2_drop_rot_xy) {
    kAct[0] = 21; kAct[1] = 22;
  } else {
    kAct[0] = 3; kAct[1] = 4; kAct[2] = 21; kAct[3] = 22;
  }
  static constexpr int kNav[16] = {0, 1, 2, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 18, 19, 20};
  for (int j = 0; j < 16; ++j) kAct[n_tilt + j] = kNav[j];

  Eigen::MatrixXd C_act = Eigen::MatrixXd::Zero(n_act, n_act);
  {
    Eigen::MatrixXd P_t(n_tilt, n_tilt);
    for (int r = 0; r < n_tilt; ++r)
      for (int c = 0; c < n_tilt; ++c)
        P_t(r, c) = P_w(kAct[r], kAct[c]);
    Eigen::LDLT<Eigen::MatrixXd> ldlt_t(P_t);
    Eigen::VectorXd d_t = ldlt_t.vectorD().cwiseMax(0.0).cwiseSqrt();
    Eigen::MatrixXd L_t = ldlt_t.matrixL();
    C_act.topLeftCorner(n_tilt, n_tilt) = ldlt_t.transpositionsP().transpose() * (L_t * d_t.asDiagonal());
  }
  {
    Eigen::Matrix<double, 16, 16> P_n;
    for (int r = 0; r < 16; ++r)
      for (int c = 0; c < 16; ++c)
        P_n(r, c) = P_w(kAct[n_tilt + r], kAct[n_tilt + c]);
    Eigen::LDLT<Eigen::Matrix<double, 16, 16>> ldlt_n(P_n);
    Eigen::Matrix<double, 16, 1> d_n = ldlt_n.vectorD().cwiseMax(0.0).cwiseSqrt();
    Eigen::Matrix<double, 16, 16> L_n = ldlt_n.matrixL();
    C_act.bottomRightCorner(16, 16) = ldlt_n.transpositionsP().transpose() * (L_n * d_n.asDiagonal());
  }

  if (P_tilde_eff_w_out) {
    Eigen::Matrix<double, 25, 25> Pt = Eigen::Matrix<double, 25, 25>::Zero();
    for (int r = 0; r < n_tilt; ++r)
      for (int c = 0; c < n_tilt; ++c)
        Pt(kAct[r], kAct[c]) = P_w(kAct[r], kAct[c]);
    for (int r = 0; r < 16; ++r)
      for (int c = 0; c < 16; ++c)
        Pt(kAct[n_tilt + r], kAct[n_tilt + c]) = P_w(kAct[n_tilt + r], kAct[n_tilt + c]);
    apply_G(Pt, G_th.transpose());
    Pt.block<3, 25>(3, 0) += D_w * Pt.block<2, 25>(21, 0);
    {
      Eigen::Matrix<double, 25, 2> ct = Pt.block<25, 2>(0, 21);
      Pt.block<25, 3>(0, 3) += ct * D_w.transpose();
    }
    *P_tilde_eff_w_out = 0.5 * (Pt + Pt.transpose());
  }

  Eigen::MatrixXd M_act(n_act, n_act);
  for (int r = 0; r < n_act; ++r)
    for (int c = 0; c < n_act; ++c)
      M_act(r, c) = M_w(kAct[r], kAct[c]);

  Eigen::MatrixXd W_act = Eigen::MatrixXd::Identity(n_act, n_act) + C_act.transpose() * M_act * C_act;
  W_act = 0.5 * (W_act + W_act.transpose());
  Eigen::MatrixXd S_act = C_act * W_act.llt().solve(C_act.transpose());
  S_act = 0.5 * (S_act + S_act.transpose());

  Eigen::Matrix<double, 25, 25> S_w = Eigen::Matrix<double, 25, 25>::Zero();
  for (int r = 0; r < n_act; ++r)
    for (int c = 0; c < n_act; ++c)
      S_w(kAct[r], kAct[c]) = S_act(r, c);
  apply_G(S_w, G_th.transpose());
  S_w.block<3, 25>(3, 0) += D_w * S_w.block<2, 25>(21, 0);
  {
    Eigen::Matrix<double, 25, 2> ct = S_w.block<25, 2>(0, 21);
    S_w.block<25, 3>(0, 3) += ct * D_w.transpose();
  }
  S_w = 0.5 * (S_w + S_w.transpose());
  if (S_tilde_w_out) *S_tilde_w_out = S_w;

  Eigen::Matrix<double, 25, 25> S_b = S_w;
  S_b.block<3, 25>(3, 0) = R_W_cur.transpose() * S_b.block<3, 25>(3, 0);
  S_b.block<25, 3>(0, 3) = S_b.block<25, 3>(0, 3) * R_W_cur;
  S_b = 0.5 * (S_b + S_b.transpose());

  Eigen::Matrix<double, 25, 1> K_h = S_b * HTr;
  Eigen::Matrix<double, 25, 25> K_x = S_b * M_L;
  return K_h + (K_x - Eigen::Matrix<double, 25, 25>::Identity()) * dx_new_use;
}

inline void log_iter(
    int it,
    int npts,
    double res_mean,
    double res_rms,
    const Eigen::Matrix3d &R_W_cur,
    const Eigen::Vector2d &th_cur,
    const Eigen::Matrix3d &R_W_next,
    const Eigen::Vector2d &th_next,
    const Eigen::Matrix<double, 3, 2> &JE_cur,
    const Eigen::Matrix<double, 3, 2> &D_w,
    const Eigen::Matrix3d &G_th,
    const Eigen::Matrix<double, 25, 25> &P_pre,
    const Eigen::Matrix<double, 25, 25> &P_sym,
    const Eigen::Matrix<double, 25, 25> &M_L,
    const Eigen::Matrix<double, 25, 25> &S_tilde,
    const Eigen::Matrix<double, 25, 1> &HTr,
    const Eigen::Matrix<double, 25, 1> &K_h,
    const Eigen::Matrix<double, 25, 25> &K_x,
    const Eigen::Matrix<double, 25, 1> &dx_new_pre_Tj,
    const Eigen::Matrix<double, 25, 1> &dx_new_post_Tj,
    const Eigen::Matrix<double, 25, 1> &dx_actual,
    double hB_rel) {
  if (!is_active()) return;
  auto &c = ctx();
  FILE *fp = c.fp;

  const auto P_pre_w = to_world_cov(P_pre, R_W_cur);
  const auto P_sym_w = to_world_cov(P_sym, R_W_cur);
  const auto M_w = to_world_cov(M_L, R_W_cur);
  const auto S_w = to_world_cov(S_tilde, R_W_cur);

  Eigen::Matrix<double, 25, 25> P_tilde_w;
  (void)solve_ie_cf(P_pre, M_L, R_W_cur, D_w, G_th, dx_new_post_Tj, HTr, false, &P_tilde_w, nullptr);

  const Eigen::Matrix<double, 3, 2> Z32 = Eigen::Matrix<double, 3, 2>::Zero();
  const Eigen::Matrix3d I3 = Eigen::Matrix3d::Identity();
  const auto dx_no_Tj = solve_ie_cf(P_pre, M_L, R_W_cur, Z32, G_th, dx_new_pre_Tj, HTr, false);
  const auto dx_no_G = solve_ie_cf(P_pre, M_L, R_W_cur, D_w, I3, dx_new_post_Tj, HTr, false);
  const auto dx_no_Tj_no_G = solve_ie_cf(P_pre, M_L, R_W_cur, Z32, I3, dx_new_pre_Tj, HTr, false);
  const auto dx_C2 = solve_ie_cf(P_pre, M_L, R_W_cur, D_w, G_th, dx_new_post_Tj, HTr, true);

  const Eigen::Matrix<double, 25, 25> KmI = K_x - Eigen::Matrix<double, 25, 25>::Identity();
  const Eigen::Matrix<double, 25, 1> dx_prior_pre = KmI * dx_new_pre_Tj;
  const Eigen::Matrix<double, 25, 1> dx_Tj_dxnew = KmI * (dx_new_post_Tj - dx_new_pre_Tj);

  Eigen::Matrix<double, 25, 1> HTr_w = HTr;
  HTr_w.segment<3>(3) = R_W_cur * HTr.segment<3>(3);
  const double s2 = std::sqrt(0.5);
  const Eigen::Vector2d HTr_B = s2 * (HTr_w.segment<2>(3) + HTr_w.segment<2>(21));
  const Eigen::Vector2d HTr_D = s2 * (HTr_w.segment<2>(3) - HTr_w.segment<2>(21));
  const Eigen::Vector2d HTr_B_exact = JE_cur.transpose() * HTr_w.segment<3>(3) + HTr_w.segment<2>(21);

  Eigen::Matrix<double, 25, 1> HTr_w_tilt = Eigen::Matrix<double, 25, 1>::Zero();
  HTr_w_tilt(3) = HTr_w(3); HTr_w_tilt(4) = HTr_w(4);
  HTr_w_tilt(21) = HTr_w(21); HTr_w_tilt(22) = HTr_w(22);
  Eigen::Matrix<double, 25, 1> HTr_w_nav = HTr_w - HTr_w_tilt;
  const Eigen::Matrix<double, 25, 1> Kh_w_from_tilt = S_w * HTr_w_tilt;
  const Eigen::Matrix<double, 25, 1> Kh_w_from_nav = S_w * HTr_w_nav;

  const auto bd_pre = extract_bd(P_pre_w);
  const auto bd_sym = extract_bd(P_sym_w);
  const auto bd_tilde = extract_bd(P_tilde_w);
  const auto bd_S = extract_bd(S_w);
  const auto bd_M = extract_bd(M_w);

  Eigen::Vector2d d_lidar_rad = Eigen::Vector2d::Zero();
  if (std::fabs(bd_M.P_DD.determinant()) > 1e-20) {
    d_lidar_rad = bd_M.P_DD.inverse() * HTr_D;
  }

  static constexpr int id5[5] = {3, 4, 5, 21, 22};
  Eigen::Matrix<double, 5, 5> Pt5;
  for (int a = 0; a < 5; ++a)
    for (int b = 0; b < 5; ++b)
      Pt5(a, b) = P_tilde_w(id5[a], id5[b]);

  std::fprintf(fp, "{\"ev\":\"iter\",\"frame\":%d,\"t_rel\":%.6f,\"it\":%d,\"npts\":%d,\"res_mean\":%.6e,\"res_rms\":%.6e,\"hB_rel\":%.6e,\"D_w_norm\":%.6e",
               c.frame_idx, c.t_rel, it, npts, res_mean, res_rms, hB_rel, D_w.norm());
  std::fputs(",\"q_cur\":", fp); fprint_quat(fp, R_W_cur);
  std::fputs(",\"th_cur\":", fp); fprint_vec(fp, th_cur.data(), 2);
  std::fputs(",\"q_next\":", fp); fprint_quat(fp, R_W_next);
  std::fputs(",\"th_next\":", fp); fprint_vec(fp, th_next.data(), 2);

  std::fputs(",\"dx\":", fp); fprint_inc_bd(fp, R_W_cur * dx_actual.segment<3>(3), dx_actual.segment<2>(21));
  std::fputs(",\"Kh\":", fp); fprint_inc_bd(fp, R_W_cur * K_h.segment<3>(3), K_h.segment<2>(21));
  std::fputs(",\"Kh_from_tilt\":", fp); fprint_inc_bd(fp, Kh_w_from_tilt.segment<3>(3), Kh_w_from_tilt.segment<2>(21));
  std::fputs(",\"Kh_from_nav\":", fp); fprint_inc_bd(fp, Kh_w_from_nav.segment<3>(3), Kh_w_from_nav.segment<2>(21));
  std::fputs(",\"prior_pre\":", fp); fprint_inc_bd(fp, R_W_cur * dx_prior_pre.segment<3>(3), dx_prior_pre.segment<2>(21));
  std::fputs(",\"prior_Tj_dxnew\":", fp); fprint_inc_bd(fp, R_W_cur * dx_Tj_dxnew.segment<3>(3), dx_Tj_dxnew.segment<2>(21));
  std::fputs(",\"dx_new_pre\":", fp); fprint_inc_bd(fp, R_W_cur * dx_new_pre_Tj.segment<3>(3), dx_new_pre_Tj.segment<2>(21));

  std::fputs(",\"cf_no_Tj\":", fp); fprint_inc_bd(fp, R_W_cur * dx_no_Tj.segment<3>(3), dx_no_Tj.segment<2>(21));
  std::fputs(",\"cf_no_G\":", fp); fprint_inc_bd(fp, R_W_cur * dx_no_G.segment<3>(3), dx_no_G.segment<2>(21));
  std::fputs(",\"cf_no_Tj_no_G\":", fp); fprint_inc_bd(fp, R_W_cur * dx_no_Tj_no_G.segment<3>(3), dx_no_Tj_no_G.segment<2>(21));
  std::fputs(",\"cf_C2\":", fp); fprint_inc_bd(fp, R_W_cur * dx_C2.segment<3>(3), dx_C2.segment<2>(21));

  std::fputs(",\"HTr_B\":", fp); fprint_vec(fp, HTr_B.data(), 2);
  std::fputs(",\"HTr_D\":", fp); fprint_vec(fp, HTr_D.data(), 2);
  std::fputs(",\"HTr_B_exact\":", fp); fprint_vec(fp, HTr_B_exact.data(), 2);
  std::fputs(",\"d_lidar_rad\":", fp); fprint_vec(fp, d_lidar_rad.data(), 2);
  std::fputs(",\"dx_pos_norm\":", fp); std::fprintf(fp, "%.6e", dx_actual.segment<3>(0).norm());

  std::fputs(",\"P_pre_bd\":", fp); fprint_bd(fp, bd_pre);
  std::fputs(",\"P_sym_bd\":", fp); fprint_bd(fp, bd_sym);
  std::fputs(",\"P_tilde_bd\":", fp); fprint_bd(fp, bd_tilde);
  std::fputs(",\"P_tilde_5x5\":", fp); fprint_mat_flat<5, 5>(fp, Pt5);
  std::fputs(",\"S_bd\":", fp); fprint_bd(fp, bd_S);
  std::fputs(",\"M_bd\":", fp); fprint_bd(fp, bd_M);
  std::fputs("}\n", fp);
}

inline void log_df(
    int it_final,
    int converged_t,
    const Eigen::Matrix3d &R_prop,
    const Eigen::Vector2d &th_prop,
    const Eigen::Matrix3d &R_final,
    const Eigen::Vector2d &th_final,
    const Eigen::Matrix<double, 3, 2> &D_f_w,
    const Eigen::Matrix<double, 25, 25> &P_pre_so3,
    const Eigen::Matrix3d &R_pre_boxplus,
    const Eigen::Matrix<double, 25, 25> &P_pre_df,
    const Eigen::Matrix<double, 25, 25> &P_post_df) {
  if (!is_active()) return;
  auto &c = ctx();
  FILE *fp = c.fp;
  const Eigen::Vector3d dphi_W_lidar = so3_log(R_final * R_prop.transpose());
  const Eigen::Vector2d dth_lidar = th_final - th_prop;
  const auto bd_pre_so3 = extract_bd(to_world_cov(P_pre_so3, R_pre_boxplus));
  const auto bd_pre_df = extract_bd(to_world_cov(P_pre_df, R_final));
  const auto Pw_post = to_world_cov(P_post_df, R_final);
  const auto bd_post_df = extract_bd(Pw_post);
  const auto sub10 = extract_sub10(Pw_post);

  std::fprintf(fp, "{\"ev\":\"df\",\"frame\":%d,\"t_rel\":%.6f,\"it_final\":%d,\"t_conv\":%d,\"D_f_norm\":%.6e",
               c.frame_idx, c.t_rel, it_final, converged_t, D_f_w.norm());
  std::fputs(",\"lidar_inc\":", fp); fprint_inc_bd(fp, dphi_W_lidar, dth_lidar);
  std::fputs(",\"q_post_lidar\":", fp); fprint_quat(fp, R_final);
  std::fputs(",\"th_post_lidar\":", fp); fprint_vec(fp, th_final.data(), 2);
  std::fputs(",\"P_pre_so3_bd\":", fp); fprint_bd(fp, bd_pre_so3);
  std::fputs(",\"P_pre_df_bd\":", fp); fprint_bd(fp, bd_pre_df);
  std::fputs(",\"P_post_df_bd\":", fp); fprint_bd(fp, bd_post_df);
  std::fputs(",\"P_post_lidar_sub10\":", fp); fprint_mat_flat<10, 10>(fp, sub10);
  std::fputs("}\n", fp);
}

inline void log_b2(
    bool ready,
    double gate,
    double W_eff,
    double R_g_xy,
    double R_g_z,
    const Eigen::Matrix3d &R_pre,
    const Eigen::Vector2d &th_pre,
    const Eigen::Matrix3d &R_post,
    const Eigen::Vector2d &th_post,
    const Eigen::Vector3d &r_g,
    const Eigen::Matrix3d &S_g,
    const Eigen::Matrix<double, 25, 3> &K_g,
    const Eigen::Matrix<double, 25, 1> &dx_g,
    const Eigen::Matrix<double, 25, 25> &P_post) {
  if (!is_active()) return;
  auto &c = ctx();
  FILE *fp = c.fp;
  const Eigen::Vector3d dphi_W = so3_log(R_post * R_pre.transpose());
  const Eigen::Vector2d dth = th_post - th_pre;
  const Eigen::Vector3d r_g_W = R_pre * r_g;
  double chi2 = 0.0;
  if (ready && std::fabs(S_g.determinant()) > 1e-30) {
    chi2 = r_g.transpose() * S_g.ldlt().solve(r_g);
  }
  const Eigen::Matrix3d K_rot_W = R_pre * K_g.block<3, 3>(3, 0);
  const Eigen::Matrix<double, 2, 3> K_th = K_g.block<2, 3>(21, 0);
  const Eigen::Matrix3d K_bg = K_g.block<3, 3>(15, 0);
  const Eigen::Matrix<double, 2, 3> K_wE = K_g.block<2, 3>(23, 0);
  const Eigen::Vector3d dbg = dx_g.segment<3>(15);
  const Eigen::Vector2d dwE = dx_g.segment<2>(23);
  const auto Pw_post = to_world_cov(P_post, R_post);
  const auto bd_post = extract_bd(Pw_post);
  const auto sub10 = extract_sub10(Pw_post);

  std::fprintf(fp, "{\"ev\":\"b2\",\"frame\":%d,\"t_rel\":%.6f,\"ready\":%d,\"gate\":%.6e,\"W_eff\":%.2f,\"R_g_xy\":%.6e,\"R_g_z\":%.6e,\"chi2\":%.6e",
               c.frame_idx, c.t_rel, ready ? 1 : 0, gate, W_eff, R_g_xy, R_g_z, chi2);
  std::fputs(",\"r_g\":", fp); fprint_vec(fp, r_g.data(), 3);
  std::fputs(",\"r_g_W\":", fp); fprint_vec(fp, r_g_W.data(), 3);
  std::fputs(",\"S_g\":", fp); fprint_mat_flat<3, 3>(fp, S_g);
  std::fputs(",\"K_rot_W\":", fp); fprint_mat_flat<3, 3>(fp, K_rot_W);
  std::fputs(",\"K_th\":", fp); fprint_mat_flat<2, 3>(fp, K_th);
  std::fputs(",\"K_bg\":", fp); fprint_mat_flat<3, 3>(fp, K_bg);
  std::fputs(",\"K_wE\":", fp); fprint_mat_flat<2, 3>(fp, K_wE);
  std::fputs(",\"inc\":", fp); fprint_inc_bd(fp, dphi_W, dth);
  std::fputs(",\"dbg\":", fp); fprint_vec(fp, dbg.data(), 3);
  std::fputs(",\"dwE\":", fp); fprint_vec(fp, dwE.data(), 2);
  std::fputs(",\"q_post\":", fp); fprint_quat(fp, R_post);
  std::fputs(",\"th_post\":", fp); fprint_vec(fp, th_post.data(), 2);
  std::fputs(",\"P_post_bd\":", fp); fprint_bd(fp, bd_post);
  std::fputs(",\"P_post_sub10\":", fp); fprint_mat_flat<10, 10>(fp, sub10);
  std::fputs("}\n", fp);
}

inline void log_post_map(
    const Eigen::Matrix3d &R_pre_static,
    const Eigen::Vector2d &th_pre_static,
    const Eigen::Matrix3d &R_final,
    const Eigen::Vector2d &th_final,
    const Eigen::Matrix3d &R_map,
    const Eigen::Vector3d &pos_final,
    const Eigen::Vector3d &vel_final,
    int feats_down_size,
    int effct_feat_num,
    int add_point_size,
    int last_added_ds,
    int last_added_nods,
    int ikdtree_valid) {
  if (!is_active()) return;
  auto &c = ctx();
  FILE *fp = c.fp;
  const Eigen::Vector3d dphi_W_st = so3_log(R_final * R_pre_static.transpose());
  const Eigen::Vector2d dth_st = th_final - th_pre_static;

  std::fprintf(fp, "{\"ev\":\"post_map\",\"frame\":%d,\"t_end\":%.9f,\"t_rel\":%.6f,\"feats_down\":%d,\"effct_feat\":%d,\"add_pts\":%d,\"add_ds\":%d,\"add_nods\":%d,\"ikdtree_valid\":%d",
               c.frame_idx, c.t_end, c.t_rel, feats_down_size, effct_feat_num, add_point_size, last_added_ds, last_added_nods, ikdtree_valid);
  std::fputs(",\"static_inc\":", fp); fprint_inc_bd(fp, dphi_W_st, dth_st);
  std::fputs(",\"q_final\":", fp); fprint_quat(fp, R_final);
  std::fputs(",\"th_final\":", fp); fprint_vec(fp, th_final.data(), 2);
  std::fputs(",\"q_map\":", fp); fprint_quat(fp, R_map);
  std::fputs(",\"pos\":", fp); fprint_vec(fp, pos_final.data(), 3);
  std::fputs(",\"vel\":", fp); fprint_vec(fp, vel_final.data(), 3);
  std::fputs("}\n", fp);
  std::fflush(fp);
}

}  // namespace iev3_trace

#endif  // IE_V3_TRACE_HPP
