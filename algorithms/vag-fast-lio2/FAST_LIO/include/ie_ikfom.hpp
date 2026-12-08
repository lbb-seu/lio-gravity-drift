#ifndef IE_IKFOM_H
#define IE_IKFOM_H

#include <algorithm>
#include <cmath>
#include <Eigen/Core>
#include <Eigen/Dense>
#include <Eigen/Geometry>
#include <IKFoM_toolkit/esekfom/esekfom.hpp>
#include <ie_v3_trace.hpp>

// IE-v2 (FINAL3.1 / PRELOCK_IEV2.md) 25-DOF state manifold:
//   - Remove S2 grav; gravity is constant g_w = (0, 0, -g) in gravity-aligned world frame W
//   - Add vect2 theta (map-to-gravity horizontal tilt [theta_x, theta_y])
//   - Add vect2 w_E (world-frame horizontal Earth rotation [w_E_x, w_E_y], Q_wE = 0)
//   - Tangent layout (DOF = 25):
//       0..2:   pos (p_W)
//       3..5:   rot (R_W)
//       6..8:   offset_R_L_I (R_LI)
//       9..11:  offset_T_L_I (t_LI)
//       12..14: vel (v_W)
//       15..17: bg  (b_g)
//       18..20: ba  (b_a)
//       21..22: theta (Theta)
//       23..24: w_E (w_E,xy)
//   - state_ie::DIM = 25, state_ie::DOF = 25, process_noise_ie::DOF = 14

constexpr double IE_G_MAG = 9.81;
constexpr double IE_OMEGA_E = 7.2921159e-5;  // rad/s (15.041 deg/h)

MTK_BUILD_MANIFOLD(state_ie,
((vect3, pos))
((SO3, rot))
((SO3, offset_R_L_I))
((vect3, offset_T_L_I))
((vect3, vel))
((vect3, bg))
((vect3, ba))
((vect2, theta))
((vect2, w_E))
);

MTK_BUILD_MANIFOLD(process_noise_ie,
((vect3, ng))
((vect3, na))
((vect3, nbg))
((vect3, nba))
((vect2, ntheta))
);

static_assert(state_ie::DIM == 25, "state_ie::DIM must be 25");
static_assert(state_ie::DOF == 25, "state_ie::DOF must be 25");
static_assert(process_noise_ie::DOF == 14, "process_noise_ie::DOF must be 14");

// Latitude-derived vertical Earth rotation omega_{E,z} = Omega_E * sin(phi)
inline double &ie_earth_rot_z_storage()
{
    static double omega_e_z = 0.0;
    return omega_e_z;
}

inline void ie_set_latitude_deg(double lat_deg)
{
    ie_earth_rot_z_storage() = IE_OMEGA_E * std::sin(lat_deg * (M_PI / 180.0));
}

inline double ie_get_omega_e_z()
{
    return ie_earth_rot_z_storage();
}

inline double ie_sigma_w_e(double lat_deg)
{
    return IE_OMEGA_E * std::cos(lat_deg * (M_PI / 180.0)) / std::sqrt(2.0);
}

inline Eigen::Vector3d ie_omega_e_w(const state_ie &s)
{
    return Eigen::Vector3d(s.w_E[0], s.w_E[1], ie_get_omega_e_z());
}

inline Eigen::Matrix3d ie_hat(const Eigen::Vector3d &v)
{
    Eigen::Matrix3d K;
    K <<  0.0,   -v.z(),  v.y(),
          v.z(),  0.0,   -v.x(),
         -v.y(),  v.x(),  0.0;
    return K;
}

inline Eigen::Matrix3d ie_exp_so3(const Eigen::Vector3d &w)
{
    double ang2 = w.squaredNorm();
    Eigen::Matrix3d K;
    K <<  0.0,   -w.z(),  w.y(),
          w.z(),  0.0,   -w.x(),
         -w.y(),  w.x(),  0.0;
    if (ang2 < 1e-12) {
        return Eigen::Matrix3d::Identity() + K + 0.5 * K * K;
    }
    double ang = std::sqrt(ang2);
    return Eigen::Matrix3d::Identity() + (std::sin(ang) / ang) * K + ((1.0 - std::cos(ang)) / ang2) * (K * K);
}

inline Eigen::Matrix3d ie_R_theta(const Eigen::Vector2d &th)
{
    return ie_exp_so3(Eigen::Vector3d(th(0), th(1), 0.0));
}

inline Eigen::Matrix3d ie_R_theta(const vect2 &th)
{
    return ie_exp_so3(Eigen::Vector3d(th[0], th[1], 0.0));
}

// Cancellation-free SO(3) left Jacobian J_l(v) = I + c1 [v]_x + c2 [v]_x^2
inline Eigen::Matrix3d ie_J_l_so3(const Eigen::Vector3d &v)
{
    const double v2 = v.squaredNorm();
    const Eigen::Matrix3d K = ie_hat(v);
    double c1, c2;
    if (v2 < 1e-8) {
        c1 = 0.5 - v2 / 24.0;
        c2 = (1.0 / 6.0) - v2 / 120.0;
    } else {
        const double vn = std::sqrt(v2);
        const double s_half = std::sin(0.5 * vn);
        c1 = (2.0 * s_half * s_half) / v2;
        c2 = (1.0 - std::sin(vn) / vn) / v2;
    }
    return Eigen::Matrix3d::Identity() + c1 * K + c2 * (K * K);
}

// Right Jacobian wrt 2D horizontal tilt theta:
//   R(theta + dtheta) = R(theta) * exp([J_theta * dtheta]_x)
//   R(theta + dtheta)^T * u = R(theta)^T * u + [R(theta)^T * u]_x * J_theta * dtheta
// where J_theta = J_l(-[theta_x, theta_y, 0]^T) * E_xy.
inline Eigen::Matrix<double, 3, 2> ie_J_theta(const Eigen::Vector2d &th)
{
    return ie_J_l_so3(Eigen::Vector3d(-th(0), -th(1), 0.0)).leftCols<2>();
}

inline Eigen::Matrix<double, 3, 2> ie_J_theta(const vect2 &th)
{
    return ie_J_theta(Eigen::Vector2d(th[0], th[1]));
}

inline Eigen::Matrix<double, 25, 1> get_f_ie(state_ie &s, const input_ikfom &in)
{
    Eigen::Matrix<double, 25, 1> res = Eigen::Matrix<double, 25, 1>::Zero();
    const Eigen::Matrix3d R_rot = s.rot.toRotationMatrix();
    const Eigen::Vector3d omega_e_b = R_rot.transpose() * ie_omega_e_w(s);
    const Eigen::Vector3d omega(
        in.gyro[0] - s.bg[0] - omega_e_b(0),
        in.gyro[1] - s.bg[1] - omega_e_b(1),
        in.gyro[2] - s.bg[2] - omega_e_b(2));
    const Eigen::Vector3d acc_unbiased(in.acc[0] - s.ba[0], in.acc[1] - s.ba[1], in.acc[2] - s.ba[2]);
    const Eigen::Matrix3d R_th = ie_R_theta(s.theta);
    const Eigen::Vector3d v_map = R_th.transpose() * Eigen::Vector3d(s.vel[0], s.vel[1], s.vel[2]);
    const Eigen::Vector3d a_inertial = R_rot * acc_unbiased + Eigen::Vector3d(0.0, 0.0, -IE_G_MAG);

    res.segment<3>(0) = v_map;
    res.segment<3>(3) = omega;
    res.segment<3>(12) = a_inertial;
    return res;
}

inline Eigen::Matrix<double, 25, 25> df_dx_ie(state_ie &s, const input_ikfom &in)
{
    Eigen::Matrix<double, 25, 25> cov = Eigen::Matrix<double, 25, 25>::Zero();
    const Eigen::Matrix3d R_th = ie_R_theta(s.theta);
    const Eigen::Matrix<double, 3, 2> J_th = ie_J_theta(s.theta);
    const Eigen::Vector3d vel_vec(s.vel[0], s.vel[1], s.vel[2]);
    const Eigen::Vector3d v_map = R_th.transpose() * vel_vec;
    const Eigen::Matrix3d R_rot = s.rot.toRotationMatrix();
    const Eigen::Vector3d omega_e_b = R_rot.transpose() * ie_omega_e_w(s);

    cov.block<3, 3>(0, 12) = R_th.transpose();
    cov.block<3, 2>(0, 21) = ie_hat(v_map) * J_th;
    // IEV2-A5 (Addendum C item 7): the rot-rot block d(-R_W^T * omega_E,W)/d(delta_phi_B) = -[R_W^T * omega_E,W]_x,
    // i.e. -[omega_E,W]_x * delta_phi_W in world coordinates, is intentionally OMITTED from the error-state F
    // (and hence from the discrete transport F_x1 used for P and Q propagation). It is O(Omega_E * |delta_phi|)
    // (~0.8 deg/h at 3 deg), second order like the other dropped terms, and it precessed only the R_W half of
    // the tilt common mode about the vertical while Theta stayed fixed (antisymmetric P_cd source).
    // Nominal kinematics (get_f_ie) still subtract R_W^T * omega_E,W; the w_E Jacobian below is kept.
    (void)omega_e_b;
    cov.block<3, 3>(3, 15) = -Eigen::Matrix3d::Identity();
    // d(omega_m - bg - R_W^T * omega_E,W) / d(w_E,xy) = -R_W^T * E_xy
    cov.block<3, 2>(3, 23) = -R_rot.transpose().leftCols<2>();

    const Eigen::Vector3d acc_(in.acc[0] - s.ba[0], in.acc[1] - s.ba[1], in.acc[2] - s.ba[2]);
    cov.block<3, 3>(12, 3) = -R_rot * ie_hat(acc_);
    cov.block<3, 3>(12, 18) = -R_rot;
    return cov;
}

inline Eigen::Matrix<double, 25, 14> df_dw_ie(state_ie &s, const input_ikfom & /*in*/)
{
    Eigen::Matrix<double, 25, 14> cov = Eigen::Matrix<double, 25, 14>::Zero();
    cov.block<3, 3>(3, 0) = -Eigen::Matrix3d::Identity();
    cov.block<3, 3>(12, 3) = -s.rot.toRotationMatrix();
    cov.block<3, 3>(15, 6) = Eigen::Matrix3d::Identity();
    cov.block<3, 3>(18, 9) = Eigen::Matrix3d::Identity();
    cov.block<2, 2>(21, 12) = Eigen::Matrix2d::Identity();
    return cov;
}

inline Eigen::Matrix<double, 14, 14> process_noise_cov_ie()
{
    return Eigen::Matrix<double, 14, 14>::Zero();
}

// Map-frame point matching transformation: p_m = p_W + R(theta)^T * R_W * (R_LI * p_L + t_LI)
inline Eigen::Vector3d ie_point_to_map(const state_ie &s, const Eigen::Vector3d &p_L)
{
    Eigen::Vector3d p_I = s.offset_R_L_I.toRotationMatrix() * p_L +
                          Eigen::Vector3d(s.offset_T_L_I[0], s.offset_T_L_I[1], s.offset_T_L_I[2]);
    Eigen::Matrix3d R_th = ie_R_theta(s.theta);
    return Eigen::Vector3d(s.pos[0], s.pos[1], s.pos[2]) + R_th.transpose() * (s.rot.toRotationMatrix() * p_I);
}

// Direct gravity-frame map insertion transformation (FINAL3.1):
//   p_{w,ins} = p_W + R_W * (R_LI * p_L + t_LI)
inline Eigen::Vector3d ie_point_to_world(const state_ie &s, const Eigen::Vector3d &p_L)
{
    Eigen::Vector3d p_I = s.offset_R_L_I.toRotationMatrix() * p_L +
                          Eigen::Vector3d(s.offset_T_L_I[0], s.offset_T_L_I[1], s.offset_T_L_I[2]);
    return Eigen::Vector3d(s.pos[0], s.pos[1], s.pos[2]) + s.rot.toRotationMatrix() * p_I;
}

// Point-to-plane Jacobian row (1 x 25) of h_i(x) = n_M^T * p_m(x) + d
inline Eigen::Matrix<double, 1, 25> ie_point_plane_jac(
    const state_ie &s,
    const Eigen::Vector3d &p_L,
    const Eigen::Vector3d &n_M,
    bool extrinsic_est_en,
    bool no_theta)
{
    Eigen::Matrix<double, 1, 25> row = Eigen::Matrix<double, 1, 25>::Zero();
    Eigen::Matrix3d R_LI = s.offset_R_L_I.toRotationMatrix();
    Eigen::Vector3d t_LI(s.offset_T_L_I[0], s.offset_T_L_I[1], s.offset_T_L_I[2]);
    Eigen::Vector3d p_I = R_LI * p_L + t_LI;
    Eigen::Matrix3d R_rot = s.rot.toRotationMatrix();
    Eigen::Matrix3d R_th = ie_R_theta(s.theta);

    // C = R^T * R(theta) * n_M
    Eigen::Vector3d C = R_rot.transpose() * (R_th * n_M);
    // A = [p_I]_x * C
    Eigen::Vector3d A = p_I.cross(C);

    row.segment<3>(0) = n_M.transpose();
    row.segment<3>(3) = A.transpose();
    if (extrinsic_est_en) {
        Eigen::Vector3d B = p_L.cross(R_LI.transpose() * C);
        row.segment<3>(6) = B.transpose();
        row.segment<3>(9) = C.transpose();
    }
    if (!no_theta) {
        // dh/dTheta = (n_M x (R(theta)^T * R * p_I))^T * J_theta
        Eigen::Vector3d q_m = R_th.transpose() * (R_rot * p_I);
        Eigen::Matrix<double, 3, 2> J_th = ie_J_theta(s.theta);
        row.segment<2>(21) = (n_M.cross(q_m)).transpose() * J_th;
    }
    return row;
}

// Gravity observation model in current body frame B_k:
//   h_g(x) = R_k^T * (-g_w) + H_ba_k * b_a,  where -g_w = (0, 0, +g_mag)
inline Eigen::Vector3d ie_grav_obs_model(
    const state_ie &s,
    const Eigen::Matrix3d &H_ba_k,
    double g_mag = IE_G_MAG)
{
    Eigen::Vector3d neg_g_w(0.0, 0.0, g_mag);
    Eigen::Vector3d ba(s.ba[0], s.ba[1], s.ba[2]);
    return s.rot.toRotationMatrix().transpose() * neg_g_w + H_ba_k * ba;
}

// Gravity observation Jacobians:
//   dh_g / d(rot_B) = [R_k^T * (-g_w)]_x
//   dh_g / d(b_a)   = H_ba_k
inline void ie_grav_obs_jac(
    const state_ie &s,
    const Eigen::Matrix3d &H_ba_k,
    Eigen::Matrix3d &H_rot_out,
    Eigen::Matrix3d &H_ba_out,
    double g_mag = IE_G_MAG)
{
    Eigen::Vector3d neg_g_w(0.0, 0.0, g_mag);
    Eigen::Vector3d u_b = s.rot.toRotationMatrix().transpose() * neg_g_w;
    H_rot_out = ie_hat(u_b);
    H_ba_out = H_ba_k;
}

// Effective yaw coupling vector c(Theta) = (J_l(alpha) E_xy)^T e_z = (1-cos(th))/th^2 * [-th_y, th_x]^T
// (PRELOCK_IEV2.md Addendum B / CARBON_K2_THETA_PROJECTOR.md §2).
inline Eigen::Vector2d ie_theta_c(const Eigen::Vector2d &th)
{
    const double th2 = th.squaredNorm();
    double coeff;
    if (th2 < 1e-8) {
        coeff = 0.5 - th2 / 24.0;
    } else {
        const double th_n = std::sqrt(th2);
        const double s_half = std::sin(0.5 * th_n);
        coeff = (2.0 * s_half * s_half) / th2;
    }
    return Eigen::Vector2d(-coeff * th(1), coeff * th(0));
}

// Orthogonal matrix G(Theta) on {5 (rot_z), 21 (Theta_x), 22 (Theta_y)} with row 0 = gamma^{-1}[1, -c^T].
inline Eigen::Matrix3d ie_theta_G(const Eigen::Vector2d &th)
{
    const Eigen::Vector2d c = ie_theta_c(th);
    const double gamma = std::sqrt(1.0 + c.squaredNorm());
    const double inv_gamma = 1.0 / gamma;
    const double k_cc = 1.0 / (gamma * (1.0 + gamma));
    Eigen::Matrix3d G;
    G(0, 0) = inv_gamma;
    G(0, 1) = -inv_gamma * c(0);
    G(0, 2) = -inv_gamma * c(1);
    G(1, 0) = inv_gamma * c(0);
    G(1, 1) = 1.0 - k_cc * c(0) * c(0);
    G(1, 2) = -k_cc * c(0) * c(1);
    G(2, 0) = inv_gamma * c(1);
    G(2, 1) = -k_cc * c(0) * c(1);
    G(2, 2) = 1.0 - k_cc * c(1) * c(1);
    return G;
}

inline void ie_apply_G_sim(Eigen::Matrix<double, 25, 25> &A, const Eigen::Matrix3d &G_op)
{
    static constexpr int kG[3] = {5, 21, 22};
    Eigen::Matrix<double, 3, 25> rows_g;
    for (int a = 0; a < 3; ++a) rows_g.row(a) = A.row(kG[a]);
    rows_g = G_op * rows_g;
    for (int a = 0; a < 3; ++a) A.row(kG[a]) = rows_g.row(a);
    Eigen::Matrix<double, 25, 3> cols_g;
    for (int a = 0; a < 3; ++a) cols_g.col(a) = A.col(kG[a]);
    cols_g = cols_g * G_op.transpose();
    for (int a = 0; a < 3; ++a) A.col(kG[a]) = cols_g.col(a);
}

// Orthogonal symmetric projectors (FINAL3.1 §2.1 + Addendum B): Pi_tilt(Theta) + Pi_nav(Theta) + Pi_0 = I_25
inline void ie_build_subspace_projectors(
    const Eigen::Matrix3d &R_W,
    Eigen::Matrix<double, 25, 25> &Pi_tilt,
    Eigen::Matrix<double, 25, 25> &Pi_nav,
    Eigen::Matrix<double, 25, 25> &Pi_0,
    const Eigen::Vector2d &theta = Eigen::Vector2d::Zero())
{
    const Eigen::Vector2d c = ie_theta_c(theta);
    const double gamma = std::sqrt(1.0 + c.squaredNorm());
    Eigen::Vector3d n3(1.0 / gamma, -c(0) / gamma, -c(1) / gamma);
    const Eigen::Matrix3d P_n3 = n3 * n3.transpose();
    const Eigen::Matrix3d P_t3 = Eigen::Matrix3d::Identity() - P_n3;
    static constexpr int kG[3] = {5, 21, 22};

    Pi_tilt.setZero();
    Pi_tilt(3, 3) = 1.0;
    Pi_tilt(4, 4) = 1.0;
    for (int r = 0; r < 3; ++r)
        for (int s = 0; s < 3; ++s)
            Pi_tilt(kG[r], kG[s]) = P_t3(r, s);
    Pi_tilt.block<3, 25>(3, 0) = R_W.transpose() * Pi_tilt.block<3, 25>(3, 0);
    Pi_tilt.block<25, 3>(0, 3) = Pi_tilt.block<25, 3>(0, 3) * R_W;
    Pi_tilt = 0.5 * (Pi_tilt + Pi_tilt.transpose());

    Pi_nav.setZero();
    Pi_nav.block<3, 3>(0, 0) = Eigen::Matrix3d::Identity();
    Pi_nav.block<3, 3>(6, 6) = Eigen::Matrix3d::Identity();
    Pi_nav.block<3, 3>(9, 9) = Eigen::Matrix3d::Identity();
    Pi_nav.block<3, 3>(12, 12) = Eigen::Matrix3d::Identity();
    Pi_nav.block<3, 3>(18, 18) = Eigen::Matrix3d::Identity();
    for (int r = 0; r < 3; ++r)
        for (int s = 0; s < 3; ++s)
            Pi_nav(kG[r], kG[s]) = P_n3(r, s);
    Pi_nav.block<3, 25>(3, 0) = R_W.transpose() * Pi_nav.block<3, 25>(3, 0);
    Pi_nav.block<25, 3>(0, 3) = Pi_nav.block<25, 3>(0, 3) * R_W;
    Pi_nav = 0.5 * (Pi_nav + Pi_nav.transpose());

    Pi_0.setZero();
    Pi_0.block<3, 3>(15, 15) = Eigen::Matrix3d::Identity();
    Pi_0.block<2, 2>(23, 23) = Eigen::Matrix2d::Identity();
}

// Decoupled prior: P_tilde = Pi_tilt(Theta) P^- Pi_tilt(Theta) + Pi_nav(Theta) P^- Pi_nav(Theta)
inline Eigen::Matrix<double, 25, 25> ie_subspace_decoupled_P(
    const Eigen::Matrix<double, 25, 25> &P,
    const Eigen::Matrix3d &R_W,
    const Eigen::Vector2d &theta = Eigen::Vector2d::Zero())
{
    Eigen::Matrix<double, 25, 25> Pi_tilt, Pi_nav, Pi_0;
    ie_build_subspace_projectors(R_W, Pi_tilt, Pi_nav, Pi_0, theta);
    Eigen::Matrix<double, 25, 25> P_sym = 0.5 * (P + P.transpose());
    Eigen::Matrix<double, 25, 25> P_tilde = Pi_tilt * P_sym * Pi_tilt + Pi_nav * P_sym * Pi_nav;
    return 0.5 * (P_tilde + P_tilde.transpose());
}

// World-aligned decoupled gain matrix with Theta-dependent G(Theta):
//   S_tilde_L^W = Q_W * S_tilde_L * Q_W^T,  where Q_W = block_diag(I_3, R_W, I_19)
//   M_L_w = Q_W * M_L * Q_W^T (already in world-aligned rot coordinates).
inline Eigen::Matrix<double, 25, 25> ie_subspace_decoupled_S_L_world(
    const Eigen::Matrix<double, 25, 25> &P,
    const Eigen::Matrix3d &R_W,
    const Eigen::Matrix<double, 25, 25> &M_w_in,
    const Eigen::Vector2d &theta = Eigen::Vector2d::Zero())
{
    const Eigen::Matrix3d G_th = ie_theta_G(theta);

    Eigen::Matrix<double, 25, 25> P_w = 0.5 * (P + P.transpose());
    P_w.block<3, 25>(3, 0) = R_W * P_w.block<3, 25>(3, 0);
    P_w.block<25, 3>(0, 3) = P_w.block<25, 3>(0, 3) * R_W.transpose();
    ie_apply_G_sim(P_w, G_th);
    P_w = 0.5 * (P_w + P_w.transpose());

    Eigen::Matrix<double, 25, 25> M_w = 0.5 * (M_w_in + M_w_in.transpose());
    ie_apply_G_sim(M_w, G_th);
    M_w = 0.5 * (M_w + M_w.transpose());

    // Active 20 indices ordered as: [tilt(4): 3,4,21,22] + [nav(16): 0,1,2,5,6,7,8,9,10,11,12,13,14,18,19,20]
    static constexpr int kAct[20] = {
        3, 4, 21, 22,
        0, 1, 2, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 18, 19, 20
    };

    Eigen::Matrix<double, 4, 4> P_t;
    for (int r = 0; r < 4; ++r)
        for (int c = 0; c < 4; ++c)
            P_t(r, c) = P_w(kAct[r], kAct[c]);

    Eigen::Matrix<double, 16, 16> P_n;
    for (int r = 0; r < 16; ++r)
        for (int c = 0; c < 16; ++c)
            P_n(r, c) = P_w(kAct[4 + r], kAct[4 + c]);

    Eigen::Matrix<double, 20, 20> C = Eigen::Matrix<double, 20, 20>::Zero();
    {
        Eigen::LDLT<Eigen::Matrix<double, 4, 4>> ldlt_t(P_t);
        Eigen::Matrix<double, 4, 1> d_t = ldlt_t.vectorD().cwiseMax(0.0).cwiseSqrt();
        Eigen::Matrix<double, 4, 4> L_t = ldlt_t.matrixL();
        C.block<4, 4>(0, 0) = ldlt_t.transpositionsP().transpose() * (L_t * d_t.asDiagonal());
    }
    {
        Eigen::LDLT<Eigen::Matrix<double, 16, 16>> ldlt_n(P_n);
        Eigen::Matrix<double, 16, 1> d_n = ldlt_n.vectorD().cwiseMax(0.0).cwiseSqrt();
        Eigen::Matrix<double, 16, 16> L_n = ldlt_n.matrixL();
        C.block<16, 16>(4, 4) = ldlt_n.transpositionsP().transpose() * (L_n * d_n.asDiagonal());
    }

    Eigen::Matrix<double, 20, 20> M_20;
    for (int r = 0; r < 20; ++r)
        for (int c = 0; c < 20; ++c)
            M_20(r, c) = M_w(kAct[r], kAct[c]);

    Eigen::Matrix<double, 20, 20> W_20 = Eigen::Matrix<double, 20, 20>::Identity() + C.transpose() * M_20 * C;
    W_20 = 0.5 * (W_20 + W_20.transpose());
    Eigen::Matrix<double, 20, 20> Z_20 = W_20.llt().solve(C.transpose());
    Eigen::Matrix<double, 20, 20> S_20 = C * Z_20;
    S_20 = 0.5 * (S_20 + S_20.transpose());

    Eigen::Matrix<double, 25, 25> S_w = Eigen::Matrix<double, 25, 25>::Zero();
    for (int r = 0; r < 20; ++r)
        for (int c = 0; c < 20; ++c)
            S_w(kAct[r], kAct[c]) = S_20(r, c);
    ie_apply_G_sim(S_w, G_th.transpose());
    return 0.5 * (S_w + S_w.transpose());
}

// Body-frame decoupled gain matrix: S_tilde_L = Q_W^T * S_tilde_L^W * Q_W
inline Eigen::Matrix<double, 25, 25> ie_subspace_decoupled_S_L(
    const Eigen::Matrix<double, 25, 25> &P,
    const Eigen::Matrix3d &R_W,
    const Eigen::Matrix<double, 25, 25> &M_L,
    const Eigen::Vector2d &theta = Eigen::Vector2d::Zero())
{
    Eigen::Matrix<double, 25, 25> M_w = 0.5 * (M_L + M_L.transpose());
    M_w.block<3, 25>(3, 0) = R_W * M_w.block<3, 25>(3, 0);
    M_w.block<25, 3>(0, 3) = M_w.block<25, 3>(0, 3) * R_W.transpose();
    M_w = 0.5 * (M_w + M_w.transpose());

    Eigen::Matrix<double, 25, 25> S_w = ie_subspace_decoupled_S_L_world(P, R_W, M_w, theta);
    S_w.block<3, 25>(3, 0) = R_W.transpose() * S_w.block<3, 25>(3, 0);
    S_w.block<25, 3>(0, 3) = S_w.block<25, 3>(0, 3) * R_W;
    return 0.5 * (S_w + S_w.transpose());
}

// Overload accepting pre-projected P_tilde directly (uses symmetric LDLT push-through)
inline Eigen::Matrix<double, 25, 25> ie_subspace_decoupled_S_L(
    const Eigen::Matrix<double, 25, 25> &P_tilde,
    const Eigen::Matrix<double, 25, 25> &M_L)
{
    Eigen::LDLT<Eigen::Matrix<double, 25, 25>> ldlt(0.5 * (P_tilde + P_tilde.transpose()));
    Eigen::Matrix<double, 25, 1> d = ldlt.vectorD().cwiseMax(0.0).cwiseSqrt();
    Eigen::Matrix<double, 25, 25> L = ldlt.matrixL();
    Eigen::Matrix<double, 25, 25> C = ldlt.transpositionsP().transpose() * (L * d.asDiagonal());
    Eigen::Matrix<double, 25, 25> W = Eigen::Matrix<double, 25, 25>::Identity() + C.transpose() * M_L * C;
    W = 0.5 * (W + W.transpose());
    Eigen::Matrix<double, 25, 25> S_tilde = C * W.llt().solve(C.transpose());
    return 0.5 * (S_tilde + S_tilde.transpose());
}

// Full 25x25 Joseph covariance update:
//   P_L^+ = (I - S_tilde * M_L) * P^- * (I - S_tilde * M_L)^T + S_tilde * M_L * S_tilde^T
inline Eigen::Matrix<double, 25, 25> ie_joseph_cov_update(
    const Eigen::Matrix<double, 25, 25> &P,
    const Eigen::Matrix<double, 25, 25> &S_tilde,
    const Eigen::Matrix<double, 25, 25> &M_L)
{
    Eigen::Matrix<double, 25, 25> P_sym = 0.5 * (P + P.transpose());
    Eigen::Matrix<double, 25, 25> I_SM = Eigen::Matrix<double, 25, 25>::Identity() - S_tilde * M_L;
    Eigen::Matrix<double, 25, 25> P_post = I_SM * P_sym * I_SM.transpose() + S_tilde * M_L * S_tilde.transpose();
    return 0.5 * (P_post + P_post.transpose());
}

// Sequential full-state B2 gravity update (unprojected, Joseph form) executed after LiDAR update
inline void ie_apply_b2_update(
    esekfom::esekf<state_ie, 14, input_ikfom> &kf_ie,
    const Eigen::Vector3d &z_k,
    const Eigen::Matrix3d &H_ba_k,
    const Eigen::Matrix3d &R_g,
    double g_mag = IE_G_MAG)
{
    state_ie x = kf_ie.get_x();
    Eigen::Matrix<double, 25, 25> P = 0.5 * (kf_ie.get_P() + kf_ie.get_P().transpose());

    const Eigen::Vector3d h_g = ie_grav_obs_model(x, H_ba_k, g_mag);
    const Eigen::Vector3d r_g = z_k - h_g;

    Eigen::Matrix3d H_rot, H_ba;
    ie_grav_obs_jac(x, H_ba_k, H_rot, H_ba, g_mag);

    Eigen::Matrix<double, 3, 25> H_g = Eigen::Matrix<double, 3, 25>::Zero();
    H_g.block<3, 3>(0, 3) = H_rot;
    H_g.block<3, 3>(0, 18) = H_ba;

    Eigen::Matrix3d S_g = H_g * P * H_g.transpose() + R_g;
    S_g = 0.5 * (S_g + S_g.transpose());
    Eigen::Matrix<double, 25, 3> K_g = P * H_g.transpose() * S_g.ldlt().solve(Eigen::Matrix3d::Identity());

    Eigen::Matrix3d R_pre_b2_tr;
    Eigen::Vector2d th_pre_b2_tr;
    if (iev3_trace::is_active()) {
        R_pre_b2_tr = x.rot.toRotationMatrix();
        th_pre_b2_tr << x.theta[0], x.theta[1];
    }
    Eigen::Matrix<double, 25, 1> dx_g = K_g * r_g;
    x.boxplus(dx_g);

    Eigen::Matrix<double, 25, 25> I_KH = Eigen::Matrix<double, 25, 25>::Identity() - K_g * H_g;
    Eigen::Matrix<double, 25, 25> P_post = I_KH * P * I_KH.transpose() + K_g * R_g * K_g.transpose();
    P_post = 0.5 * (P_post + P_post.transpose());

    // Transport P_post across dx_g on SO(3) blocks (rot at 3, offset_R_L_I at 6)
    for (int idx : {3, 6}) {
        MTK::vect<3, double> seg_SO3;
        seg_SO3(0) = dx_g(idx);
        seg_SO3(1) = dx_g(idx + 1);
        seg_SO3(2) = dx_g(idx + 2);
        const Eigen::Matrix3d J_inv = MTK::A_matrix(seg_SO3).transpose();
        P_post.block<3, 25>(idx, 0) = J_inv * P_post.block<3, 25>(idx, 0);
        P_post.block<25, 3>(0, idx) = P_post.block<25, 3>(0, idx) * J_inv.transpose();
    }
    P_post = 0.5 * (P_post + P_post.transpose());

    if (iev3_trace::is_active()) {
        const auto &c_tr = iev3_trace::ctx();
        iev3_trace::log_b2(
            true, c_tr.b2_gate, c_tr.b2_W_eff, c_tr.b2_R_g_xy, c_tr.b2_R_g_z,
            R_pre_b2_tr, th_pre_b2_tr,
            x.rot.toRotationMatrix(), Eigen::Vector2d(x.theta[0], x.theta[1]),
            r_g, S_g, K_g, dx_g, P_post);
    }
    kf_ie.change_x(x);
    kf_ie.change_P(P_post);
}

// 1D CARE steady-state gyro bias variance P_{22,inf} (FINAL3.1 §2.2)
inline double ie_care_p22_inf(double gyr_cov, double b_gyr_cov_xy, double R_g_c = 2.159e-5)
{
    const double rgc = std::max(1e-12, R_g_c);
    const double q_bg = std::max(1e-20, b_gyr_cov_xy);
    const double q_g = std::max(1e-20, gyr_cov);
    const double omega0 = std::pow(q_bg / rgc, 0.25);
    const double K_phi = std::sqrt(q_g / rgc + 2.0 * omega0 * omega0);
    return K_phi * omega0 * omega0 * rgc;
}

// Common-mode basis B(Theta) (25 x 2) satisfying H_L(Theta) * B(Theta) = 0:
//   B_rot = R_W^T * J_l(E_xy * Theta) * E_xy, B_theta = I_2 (when !no_theta), zero elsewhere.
//   At Theta = 0, reduces to B_rot = R_W^T * E_xy.
inline Eigen::Matrix<double, 25, 2> ie_common_mode_B(
    const Eigen::Matrix3d &R0,
    bool no_theta = false,
    const Eigen::Vector2d &theta = Eigen::Vector2d::Zero())
{
    Eigen::Matrix<double, 25, 2> B = Eigen::Matrix<double, 25, 2>::Zero();
    const Eigen::Matrix<double, 3, 2> J_l_xy = ie_J_l_so3(Eigen::Vector3d(theta(0), theta(1), 0.0)).leftCols<2>();
    B.block<3, 2>(3, 0) = R0.transpose() * J_l_xy;
    if (!no_theta) {
        B.block<2, 2>(21, 0) = Eigen::Matrix2d::Identity();
    }
    return B;
}

// Apply unified (b_g, w_E) prior block to P (FINAL3.1 §2.2, PRELOCK_IEV2.md):
//   P_{bg,xy}    = (var_sens_xy + sigma_w^2) * I_2
//   P_{bg,z}     = var_sens_z
//   P_{wE}       = sigma_w^2 * I_2
//   P_{bg,xy,wE} = -kappa * sigma_w^2 * R_{W,22}^T
// Cross-covariances of (bg, w_E) with all other states are zeroed.
inline void ie_apply_unified_bg_wE_block(
    Eigen::Matrix<double, 25, 25> &P,
    const Eigen::Matrix3d &R_W,
    double var_sens_xy,
    double var_sens_z,
    double sigma_w,
    double kappa)
{
    const int bw_idx[5] = {15, 16, 17, 23, 24};
    for (int a = 0; a < 5; ++a) {
        const int ia = bw_idx[a];
        P.row(ia).setZero();
        P.col(ia).setZero();
    }
    const double sw2 = sigma_w * sigma_w;
    P(15, 15) = var_sens_xy + sw2;
    P(16, 16) = var_sens_xy + sw2;
    P(17, 17) = var_sens_z;
    P(23, 23) = sw2;
    P(24, 24) = sw2;

    const Eigen::Matrix2d R22 = R_W.topLeftCorner<2, 2>();
    const Eigen::Matrix2d cross = (-kappa * sw2) * R22.transpose();
    P.block<2, 2>(15, 23) = cross;
    P.block<2, 2>(23, 15) = cross.transpose();
    P = 0.5 * (P + P.transpose());
}

// Build 25x25 initial covariance P0 with correlated tilt common-mode B and unified (b_g, w_E) prior.
inline Eigen::Matrix<double, 25, 25> ie_build_init_P(
    const Eigen::Matrix3d &R0,
    bool no_theta,
    double sigma_c_deg,
    double sigma_rot_indep_deg,
    double var_sens_xy,
    double var_sens_z,
    double sigma_w,
    double kappa,
    double sigma_ba_mg)
{
    const double deg2rad = M_PI / 180.0;
    const double s_c = sigma_c_deg * deg2rad;
    const double s_rot = sigma_rot_indep_deg * deg2rad;
    const double s_ba = sigma_ba_mg * 9.81e-3;

    Eigen::Matrix<double, 25, 25> P = Eigen::Matrix<double, 25, 25>::Zero();
    P.block<3, 3>(0, 0) = 1e-4 * Eigen::Matrix3d::Identity();
    Eigen::Matrix3d P_rot_w = Eigen::Vector3d(s_rot * s_rot, s_rot * s_rot, 1e-4).asDiagonal();
    P.block<3, 3>(3, 3) = R0.transpose() * P_rot_w * R0;
    P.block<3, 3>(6, 6) = 1e-5 * Eigen::Matrix3d::Identity();
    P.block<3, 3>(9, 9) = 1e-5 * Eigen::Matrix3d::Identity();
    P.block<3, 3>(12, 12) = 4.0 * Eigen::Matrix3d::Identity();
    P.block<3, 3>(18, 18) = (s_ba * s_ba) * Eigen::Matrix3d::Identity();
    P(21, 21) = P(22, 22) = 1e-10;

    const Eigen::Matrix<double, 25, 2> B = ie_common_mode_B(R0, no_theta);
    P += (s_c * s_c) * (B * B.transpose());

    ie_apply_unified_bg_wE_block(P, R0, var_sens_xy, var_sens_z, sigma_w, kappa);
    return P;
}

// Experimental IEV3-D4 exact gauge-consistent map-write transition F_w^exact(alpha):
//   Nominal: Theta^+ = (1 - alpha) * Theta, R_W^+ = R_W (unchanged)
//   Error (world-aligned rot):
//     dphi_W,xy^+ = dphi_W,xy
//     dTheta^+    = A(Theta^+)^{-1} [ (1 - alpha) A(Theta) dTheta + alpha dphi_W,xy ]
//     dphi_W,z^+  = dphi_W,z + c(Theta^+)^T dTheta^+ - c(Theta)^T dTheta
//   Preserves common-mode span B_W(Theta) -> B_W(Theta^+) and Addendum B effective yaw exactly (<1e-15),
//   leaves horizontal world tilt and Pi_0 (bg, w_E) untouched, and preserves SPD for alpha in [0, 1).
inline void ie_apply_write_transition(
    state_ie &x,
    Eigen::Matrix<double, 25, 25> &P,
    double alpha_in)
{
    const double alpha = std::max(0.0, std::min(1.0, alpha_in));
    if (alpha <= 0.0) return;

    const Eigen::Vector2d th_old(x.theta[0], x.theta[1]);
    const Eigen::Vector2d th_new = (1.0 - alpha) * th_old;

    const Eigen::Matrix<double, 3, 2> JE_old =
        ie_J_l_so3(Eigen::Vector3d(th_old(0), th_old(1), 0.0)).leftCols<2>();
    const Eigen::Matrix<double, 3, 2> JE_new =
        ie_J_l_so3(Eigen::Vector3d(th_new(0), th_new(1), 0.0)).leftCols<2>();
    const Eigen::Matrix2d A_old = JE_old.topRows<2>();
    const Eigen::Matrix2d A_new_inv = JE_new.topRows<2>().inverse();
    const Eigen::Vector2d c_old = ie_theta_c(th_old);
    const Eigen::Vector2d c_new = ie_theta_c(th_new);

    const Eigen::Matrix2d F_th_th = (1.0 - alpha) * (A_new_inv * A_old);
    const Eigen::Matrix2d F_th_phi = alpha * A_new_inv;

    Eigen::Matrix<double, 25, 25> Fw_W = Eigen::Matrix<double, 25, 25>::Identity();
    Fw_W.block<2, 2>(21, 21) = F_th_th;
    Fw_W.block<2, 2>(21, 3) = F_th_phi;
    Fw_W.block<1, 2>(5, 3) = c_new.transpose() * F_th_phi;
    Fw_W.block<1, 2>(5, 21) = c_new.transpose() * F_th_th - c_old.transpose();

    const Eigen::Matrix3d R_W = x.rot.toRotationMatrix();
    Eigen::Matrix<double, 25, 25> Fw_B = Fw_W;
    Fw_B.block<3, 25>(3, 0) = R_W.transpose() * Fw_B.block<3, 25>(3, 0);
    Fw_B.block<25, 3>(0, 3) = Fw_B.block<25, 3>(0, 3) * R_W;

    Eigen::Matrix<double, 25, 25> P_sym = 0.5 * (P + P.transpose());
    P = Fw_B * P_sym * Fw_B.transpose();
    P = 0.5 * (P + P.transpose());

    x.theta = vect2(th_new);
}

#endif  // IE_IKFOM_H
