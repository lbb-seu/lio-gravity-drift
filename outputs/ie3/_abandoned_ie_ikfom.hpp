#ifndef IE_IKFOM_H
#define IE_IKFOM_H

#include <cmath>
#include <Eigen/Core>
#include <Eigen/Geometry>
#include <IKFoM_toolkit/esekfom/esekfom.hpp>

// IE-IESKF state manifold (PRELOCK_IE.md + CARBON_REVIEW.md):
//   - Remove S2 grav; gravity is constant g_w = (0, 0, -g) in gravity-aligned world frame W
//   - Add vect2 theta (map-to-gravity horizontal tilt [theta_x, theta_y])
//   - pos stores map-frame position t_M; rot, vel live in gravity frame W; t_M_dot = R(theta)^T * vel
//   - state_ie::DIM = 23, state_ie::DOF = 23, process_noise_ie::DOF = 14

constexpr double IE_G_MAG = 9.81;

MTK_BUILD_MANIFOLD(state_ie,
((vect3, pos))
((SO3, rot))
((SO3, offset_R_L_I))
((vect3, offset_T_L_I))
((vect3, vel))
((vect3, bg))
((vect3, ba))
((vect2, theta))
);

MTK_BUILD_MANIFOLD(process_noise_ie,
((vect3, ng))
((vect3, na))
((vect3, nbg))
((vect3, nba))
((vect2, ntheta))
);

static_assert(state_ie::DIM == 23, "state_ie::DIM must be 23");
static_assert(state_ie::DOF == 23, "state_ie::DOF must be 23");
static_assert(process_noise_ie::DOF == 14, "process_noise_ie::DOF must be 14");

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

// Right Jacobian wrt 2D horizontal tilt theta:
//   R(theta + dtheta) = R(theta) * exp([J_theta * dtheta]_x)
//   R(theta + dtheta)^T * u = R(theta)^T * u + [R(theta)^T * u]_x * J_theta * dtheta
// where J_theta = A(-[theta_x, theta_y, 0]^T) * E_xy  (Carbon #4).
inline Eigen::Matrix<double, 3, 2> ie_J_theta(const Eigen::Vector2d &th)
{
    MTK::vect<3, double> neg_phi;
    neg_phi[0] = -th(0);
    neg_phi[1] = -th(1);
    neg_phi[2] = 0.0;
    Eigen::Matrix3d A_neg = MTK::A_matrix(neg_phi);
    return A_neg.leftCols<2>();
}

inline Eigen::Matrix<double, 3, 2> ie_J_theta(const vect2 &th)
{
    return ie_J_theta(Eigen::Vector2d(th[0], th[1]));
}

inline Eigen::Matrix<double, 23, 1> get_f_ie(state_ie &s, const input_ikfom &in)
{
    Eigen::Matrix<double, 23, 1> res = Eigen::Matrix<double, 23, 1>::Zero();
    Eigen::Vector3d omega(in.gyro[0] - s.bg[0], in.gyro[1] - s.bg[1], in.gyro[2] - s.bg[2]);
    Eigen::Vector3d acc_unbiased(in.acc[0] - s.ba[0], in.acc[1] - s.ba[1], in.acc[2] - s.ba[2]);
    Eigen::Matrix3d R_th = ie_R_theta(s.theta);
    Eigen::Vector3d v_map = R_th.transpose() * Eigen::Vector3d(s.vel[0], s.vel[1], s.vel[2]);
    Eigen::Vector3d a_inertial = s.rot.toRotationMatrix() * acc_unbiased + Eigen::Vector3d(0.0, 0.0, -IE_G_MAG);

    res.segment<3>(0) = v_map;
    res.segment<3>(3) = omega;
    res.segment<3>(12) = a_inertial;
    return res;
}

inline Eigen::Matrix<double, 23, 23> df_dx_ie(state_ie &s, const input_ikfom &in)
{
    Eigen::Matrix<double, 23, 23> cov = Eigen::Matrix<double, 23, 23>::Zero();
    Eigen::Matrix3d R_th = ie_R_theta(s.theta);
    Eigen::Matrix<double, 3, 2> J_th = ie_J_theta(s.theta);
    Eigen::Vector3d vel_vec(s.vel[0], s.vel[1], s.vel[2]);
    Eigen::Vector3d v_map = R_th.transpose() * vel_vec;

    cov.block<3, 3>(0, 12) = R_th.transpose();
    cov.block<3, 2>(0, 21) = ie_hat(v_map) * J_th;
    cov.block<3, 3>(3, 15) = -Eigen::Matrix3d::Identity();

    Eigen::Vector3d acc_(in.acc[0] - s.ba[0], in.acc[1] - s.ba[1], in.acc[2] - s.ba[2]);
    Eigen::Matrix3d R_rot = s.rot.toRotationMatrix();
    cov.block<3, 3>(12, 3) = -R_rot * ie_hat(acc_);
    cov.block<3, 3>(12, 18) = -R_rot;
    return cov;
}

inline Eigen::Matrix<double, 23, 14> df_dw_ie(state_ie &s, const input_ikfom & /*in*/)
{
    Eigen::Matrix<double, 23, 14> cov = Eigen::Matrix<double, 23, 14>::Zero();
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

// Map-frame point transformation: p_m = t_M + R(theta)^T * R * (R_LI * p_L + t_LI)
inline Eigen::Vector3d ie_point_to_map(const state_ie &s, const Eigen::Vector3d &p_L)
{
    Eigen::Vector3d p_I = s.offset_R_L_I.toRotationMatrix() * p_L +
                          Eigen::Vector3d(s.offset_T_L_I[0], s.offset_T_L_I[1], s.offset_T_L_I[2]);
    Eigen::Matrix3d R_th = ie_R_theta(s.theta);
    return Eigen::Vector3d(s.pos[0], s.pos[1], s.pos[2]) + R_th.transpose() * (s.rot.toRotationMatrix() * p_I);
}

// Point-to-plane Jacobian row (1 x 23) of h_i(x) = n_M^T * p_m(x) + d
inline Eigen::Matrix<double, 1, 23> ie_point_plane_jac(
    const state_ie &s,
    const Eigen::Vector3d &p_L,
    const Eigen::Vector3d &n_M,
    bool extrinsic_est_en,
    bool no_theta)
{
    Eigen::Matrix<double, 1, 23> row = Eigen::Matrix<double, 1, 23>::Zero();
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

// Compute horizontal tilt correction delta = (dx, dy, 0)^T in rad (PRELOCK_IE2 §3):
//   delta = (u_meas x e_z) / ||u_meas x e_z|| * arccos(clamp(u_meas . e_z, -1, 1))
inline Eigen::Vector3d ie_relevel_delta_from_up(const Eigen::Vector3d &u_vec)
{
    const double n = u_vec.norm();
    if (n < 1e-9) return Eigen::Vector3d::Zero();
    const Eigen::Vector3d u = u_vec / n;
    const Eigen::Vector3d ez(0.0, 0.0, 1.0);
    const Eigen::Vector3d cross = u.cross(ez);
    const double cn = cross.norm();
    if (cn < 1e-12) return Eigen::Vector3d::Zero();
    const double c = std::max(-1.0, std::min(1.0, u.dot(ez)));
    const double ang = std::acos(c);
    return (cross / cn) * ang;
}

// Compute sigma_init^2 (rad^2) per LOCKED PRELOCK_IE2 §3.3:
//   sigma_init^2 = W * sigma_vsm^2 / max(sum_g, 1)
//                + (sigma_ba_0 / g)^2
//                + (sigma_bg_0 * (T_init - 1) / 2)^2
inline double ie_compute_relevel_sigma2(
    int W_eff,
    double sigma_vsm_rad,
    double wsum,
    double sigma_ba_0_mps2,
    double g_mag,
    double sigma_bg_0_rads,
    double T_init)
{
    const double term_obs = (static_cast<double>(W_eff) * sigma_vsm_rad * sigma_vsm_rad) / std::max(wsum, 1.0);
    const double ba_rad = sigma_ba_0_mps2 / std::max(g_mag, 1e-3);
    const double bg_rad = sigma_bg_0_rads * std::max(0.0, (T_init - 1.0) * 0.5);
    return term_obs + ba_rad * ba_rad + bg_rad * bg_rad;
}

// Rank-2 common-mode perturbation basis B (23 x 2) at re-leveling (PRELOCK_IE3 B1):
//   Map-frame point p_m = t_M + R(theta)^T * R * p_I and v_M = R(theta)^T * v are
//   first-order invariant (h_x * B = 0) when:
//     L_th   = R(theta) * J_theta(theta)
//     B_rot  = R^T * L_th
//     B_vel  = -[v]_x * L_th
//     B_theta = I_2 (when !no_theta)
inline Eigen::Matrix<double, 23, 2> ie_relevel_B(const state_ie &s, bool no_theta)
{
    Eigen::Matrix<double, 23, 2> B = Eigen::Matrix<double, 23, 2>::Zero();
    const Eigen::Matrix3d R_cur = s.rot.toRotationMatrix();
    const Eigen::Vector3d v_cur(s.vel[0], s.vel[1], s.vel[2]);
    if (!no_theta) {
        const Eigen::Matrix<double, 3, 2> L_th = ie_R_theta(s.theta) * ie_J_theta(s.theta);
        B.block<3, 2>(3, 0)  = R_cur.transpose() * L_th;
        B.block<3, 2>(12, 0) = -ie_hat(v_cur) * L_th;
        B.block<2, 2>(21, 0) = Eigen::Matrix2d::Identity();
    } else {
        B.block<3, 2>(3, 0)  = R_cur.transpose().leftCols<2>();
        B.block<3, 2>(12, 0) = -ie_hat(v_cur).leftCols<2>();
    }
    return B;
}

// Apply dynamic-start re-leveling at t = T_init per PRELOCK_IE2 §3 + PRELOCK_IE3 B1:
//   - State: rot <- Exp(delta)*rot, vel <- Exp(delta)*vel, theta <- delta_xy (pos unchanged)
//   - Covariance:
//       1) Rotate vel rows/cols in P by Exp(delta) (F_delta * P * F_delta^T, with frozen P_theta zeroed)
//       2) Positive-definite rank-2 common-mode injection: P += B * (sigma2_init * I_2) * B^T
//          where B = ie_relevel_B(s, no_theta) satisfies h_x * B = 0 to first order.
// Precondition: theta was frozen at 0 during t < T_init, so R(theta_new)^T * R_new == R_old exactly.
inline Eigen::Vector3d ie_apply_init_relevel(
    state_ie &s,
    Eigen::Matrix<double, 23, 23> &P,
    const Eigen::Vector3d &u_meas,
    double sigma2_init,
    bool no_theta,
    bool has_valid_meas = true)
{
    const Eigen::Vector3d delta = has_valid_meas ? ie_relevel_delta_from_up(u_meas) : Eigen::Vector3d::Zero();
    const Eigen::Matrix3d R_delta = ie_exp_so3(delta);
    const Eigen::Matrix3d R_old = s.rot.toRotationMatrix();
    const Eigen::Matrix3d R_new = R_delta * R_old;

    Eigen::Quaterniond q_new(R_new);
    q_new.normalize();
    s.rot = SO3(q_new);

    const Eigen::Vector3d v_old(s.vel[0], s.vel[1], s.vel[2]);
    const Eigen::Vector3d v_new = R_delta * v_old;
    s.vel = vect3(v_new);

    if (!no_theta) {
        s.theta = vect2(Eigen::Vector2d(delta(0), delta(1)));
    } else {
        s.theta = vect2(Eigen::Vector2d::Zero());
    }

    // Step 1: F_delta * P * F_delta^T (left-rotate vel rows/cols by Exp(delta); clear frozen P_theta)
    P.middleRows<3>(12) = R_delta * P.middleRows<3>(12);
    P.middleCols<3>(12) = P.middleCols<3>(12) * R_delta.transpose();
    P.middleRows<2>(21).setZero();
    P.middleCols<2>(21).setZero();

    // Step 2: Rank-2 common-mode covariance injection B * (sigma2_init * I_2) * B^T (B1: h_x * B = 0)
    const Eigen::Matrix<double, 23, 2> B = ie_relevel_B(s, no_theta);
    P += sigma2_init * (B * B.transpose());
    if (no_theta) {
        P(21, 21) = 1e-10;
        P(22, 22) = 1e-10;
    }
    P = 0.5 * (P + P.transpose());
    return delta;
}

#endif  // IE_IKFOM_H
