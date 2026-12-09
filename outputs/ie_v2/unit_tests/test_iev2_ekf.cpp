
#include <cmath>
#include <cstdio>
#include <iostream>
#include <random>
#include <vector>
#include <Eigen/Dense>
#include <Eigen/Eigenvalues>
#include "use-ikfom.hpp"

using Vec2 = Eigen::Vector2d;
using Vec3 = Eigen::Vector3d;
using Mat3 = Eigen::Matrix3d;
using Mat25 = Eigen::Matrix<double, 25, 25>;
using Vec25 = Eigen::Matrix<double, 25, 1>;

static state_ie make_random_state(std::mt19937_64 &rng) {
    std::uniform_real_distribution<double> u(-1.0, 1.0);
    state_ie s;
    s.pos = vect3(Vec3(10.0 * u(rng), 10.0 * u(rng), 3.0 * u(rng)));
    Vec3 rvec(0.5 * u(rng), 0.5 * u(rng), 1.8 * u(rng));
    s.rot = SO3(Eigen::Quaterniond(ie_exp_so3(rvec)));
    Vec3 ext_r(0.05 * u(rng), 0.05 * u(rng), 0.05 * u(rng));
    s.offset_R_L_I = SO3(Eigen::Quaterniond(ie_exp_so3(ext_r)));
    s.offset_T_L_I = vect3(Vec3(0.2 * u(rng), 0.2 * u(rng), 0.2 * u(rng)));
    s.vel = vect3(Vec3(12.0 * u(rng), 5.0 * u(rng), 2.0 * u(rng)));
    s.bg = vect3(Vec3(1e-3 * u(rng), 1e-3 * u(rng), 1e-3 * u(rng)));
    s.ba = vect3(Vec3(0.15 * u(rng), 0.15 * u(rng), 0.15 * u(rng)));
    s.theta = vect2(Vec2(0.35 * u(rng), 0.35 * u(rng)));
    // Use O(1e-4) to O(1e-2) w_E to exercise the Earth-rotation Jacobian strongly
    s.w_E = vect2(Vec2(5e-4 * u(rng), 5e-4 * u(rng)));
    return s;
}

static double rel_err(const Eigen::MatrixXd &A, const Eigen::MatrixXd &B) {
    double diff = (A - B).norm();
    double denom = std::max(1.0, std::max(A.norm(), B.norm()));
    return diff / denom;
}

static state_ie boxplus_copy(state_ie s, int col, double eps) {
    Vec25 dx = Vec25::Zero();
    dx(col) = eps;
    s.boxplus(dx);
    return s;
}

static std::vector<Vec3> g_pts_L, g_n_M;
static std::vector<double> g_d_plane;
static bool g_no_theta = false;

static void test_h_share_p2p(state_ie &s, esekfom::dyn_share_datastruct<double> &ekfom) {
    const int M = static_cast<int>(g_pts_L.size());
    ekfom.h_x = Eigen::MatrixXd::Zero(M, 25);
    ekfom.h = Eigen::VectorXd::Zero(M);
    for (int i = 0; i < M; ++i) {
        Vec3 pm = ie_point_to_map(s, g_pts_L[i]);
        double pd2 = g_n_M[i].dot(pm) + g_d_plane[i];
        ekfom.h_x.row(i) = ie_point_plane_jac(s, g_pts_L[i], g_n_M[i], false, g_no_theta);
        ekfom.h(i) = -pd2;
    }
    ekfom.valid = true;
}

// ---- Addendum C (IEV2-A4) reference inner iteration ----
//   prefix=true : Addendum B as implemented before IEV2-A4 (G(Theta_j) re-evaluated each iteration, no gauge transport)
//   prefix=false: Addendum C (G frozen at Theta^-, M_j pulled back / S pushed forward by T_j, dx_new = T_j dx)
//   T_j (body at x_j): rot += R_j^T (J_l(alpha_j) - J_l(alpha^-)) E_xy * dTheta  (maps B(Theta^-) exactly onto B(Theta_j))
static Eigen::Matrix<double, 3, 2> addc_JE(const Vec2 &th) {
    return ie_J_l_so3(Vec3(th(0), th(1), 0.0)).leftCols<2>();
}
static Vec25 addc_ref_step(const state_ie &x_in, const state_ie &s0_in, const Mat25 &P0, double R_lidar, bool prefix,
                           double *hB_rel = nullptr) {
    state_ie xr = x_in, s0 = s0_in;
    esekfom::dyn_share_datastruct<double> ds;
    test_h_share_p2p(xr, ds);
    Vec25 dx_prev;
    xr.boxminus(dx_prev, s0);
    Mat25 P_tr = P0;
    Vec25 dx_tr = dx_prev;
    for (int idx : {3, 6}) {
        Mat3 Jinv = ie_exp_so3(-dx_prev.segment<3>(idx));
        dx_tr.segment<3>(idx) = Jinv * dx_tr.segment<3>(idx);
        P_tr.block<3, 25>(idx, 0) = Jinv * P_tr.block<3, 25>(idx, 0);
        P_tr.block<25, 3>(0, idx) = P_tr.block<25, 3>(0, idx) * Jinv.transpose();
    }
    const Mat3 Rj = xr.rot.toRotationMatrix();
    const Vec2 th0(s0.theta[0], s0.theta[1]), thj(xr.theta[0], xr.theta[1]);
    Mat25 M_L = (ds.h_x.transpose() * ds.h_x) / R_lidar;
    M_L = 0.5 * (M_L + M_L.transpose());
    Vec25 HTr = (ds.h_x.transpose() * ds.h) / R_lidar;
    Mat25 Tb = Mat25::Identity();
    Tb.block<3, 2>(3, 21) = Rj.transpose() * (addc_JE(thj) - addc_JE(th0));
    // Prior common-mode axis B(Theta^-) seen at x_j (world-invariant exp(-dphi) transport): rot = R_j^T J_l(alpha^-) E_xy
    Eigen::Matrix<double, 25, 2> B0 = ie_common_mode_B(Rj, false, th0);
    Mat25 St;
    if (prefix) {
        St = ie_subspace_decoupled_S_L(P_tr, Rj, M_L, thj);
        if (hB_rel) *hB_rel = (ds.h_x * B0).norm() / (ds.h_x.norm() * B0.norm());
    } else {
        Mat25 Mg = Tb.transpose() * M_L * Tb;
        St = Tb * ie_subspace_decoupled_S_L(P_tr, Rj, Mg, th0) * Tb.transpose();
        dx_tr = Tb * dx_tr;
        if (hB_rel) *hB_rel = (ds.h_x * (Tb * B0)).norm() / (ds.h_x.norm() * B0.norm());
    }
    Vec25 delta_next = St * (HTr + M_L * dx_tr);
    return delta_next - dx_tr;
}

int main() {
    std::mt19937_64 rng(20261207ULL);
    std::uniform_real_distribution<double> u(-1.0, 1.0);
    const double eps = 1e-6;
    const int N_TRIALS = 25;

    ie_set_latitude_deg(49.24);

    double max_err_df_dx = 0.0;
    double max_err_df_dx_wE = 0.0;
    double max_err_df_dx_rot_wE = 0.0;
    double max_err_predict_Fx_wE = 0.0;
    double a5_omitted_rotrot_ana_max = 0.0;     // |J_ana(3:5,3:5)| must be exactly 0 (term omitted)
    double a5_omitted_over_retained_max = 0.0;  // ||[R^T w_E]x|| / ||retained rot-row blocks|| (FD-measured)
    double a5_omitted_over_retained_min = 1e300;
    double max_err_df_dw = 0.0;
    double max_err_p2p_full = 0.0;
    double max_err_p2p_theta = 0.0;
    double max_err_p2p_rot = 0.0;
    double max_err_grav_rot = 0.0;
    double max_err_grav_ba = 0.0;

    for (int tr = 0; tr < N_TRIALS; ++tr) {
        state_ie s = make_random_state(rng);
        input_ikfom in;
        in.acc = vect3(Vec3(2.0 * u(rng), 2.0 * u(rng), 9.81 + 2.0 * u(rng)));
        in.gyro = vect3(Vec3(0.5 * u(rng), 0.5 * u(rng), 0.5 * u(rng)));

        // 1. 25x25 df_dx_ie FD check (including Earth-rotation rot-rot and rot-wE blocks)
        Mat25 J_ana = df_dx_ie(s, in);
        Mat25 J_num = Mat25::Zero();
        for (int j = 0; j < 25; ++j) {
            state_ie sp = boxplus_copy(s, j, eps);
            state_ie sm = boxplus_copy(s, j, -eps);
            J_num.col(j) = (get_f_ie(sp, in) - get_f_ie(sm, in)) / (2.0 * eps);
        }
        // IEV2-A5 (Addendum C item 7): the error-state F intentionally OMITS the O(Omega_E * dphi) term
        // d(-R_W^T w_E,W)/d(dphi_B) = -[R_W^T w_E,W]_x  (= -[w_E,W]_x dphi_W). The FD of the nominal
        // kinematics still contains it, so it is removed from the FD reference here; its size relative to
        // the retained rot-row blocks (I_3 for b_g, R^T E_xy for w_E) is recorded.
        {
            const Vec3 omega_e_b = s.rot.toRotationMatrix().transpose() * ie_omega_e_w(s);
            const Mat3 omitted = -ie_hat(omega_e_b);
            const double r = (J_num.block<3, 3>(3, 3) - omitted).cwiseAbs().maxCoeff();  // FD sanity of omitted block
            max_err_df_dx_rot_wE = std::max(max_err_df_dx_rot_wE, r);
            J_num.block<3, 3>(3, 3) -= omitted;
            a5_omitted_rotrot_ana_max = std::max(a5_omitted_rotrot_ana_max, J_ana.block<3, 3>(3, 3).cwiseAbs().maxCoeff());
            const double retained = std::sqrt(J_ana.block<3, 3>(3, 15).squaredNorm() + J_ana.block<3, 2>(3, 23).squaredNorm());
            const double ratio = omitted.norm() / retained;
            a5_omitted_over_retained_max = std::max(a5_omitted_over_retained_max, ratio);
            a5_omitted_over_retained_min = std::min(a5_omitted_over_retained_min, ratio);
        }
        max_err_df_dx = std::max(max_err_df_dx, rel_err(J_ana, J_num));
        max_err_df_dx_wE = std::max(max_err_df_dx_wE,
            (J_ana.block<3, 2>(3, 23) - J_num.block<3, 2>(3, 23)).cwiseAbs().maxCoeff());

        // 1b. Discrete predict_ie F_x transition check on (rot, bg, w_E)
        {
            double dt = 0.01;
            auto step_state = [&](state_ie sx) {
                Eigen::Matrix<double, 25, 1> fv = get_f_ie(sx, in);
                sx.oplus(fv, dt);
                return sx;
            };
            state_ie x_nom = step_state(s);
            Eigen::Matrix<double, 3, 8> F_num;
            const int cols8[8] = {3, 4, 5, 15, 16, 17, 23, 24};
            for (int c = 0; c < 8; ++c) {
                state_ie xp = step_state(boxplus_copy(s, cols8[c], eps));
                state_ie xm = step_state(boxplus_copy(s, cols8[c], -eps));
                Vec25 dp, dm;
                xp.boxminus(dp, x_nom);
                xm.boxminus(dm, x_nom);
                F_num.col(c) = (dp.segment<3>(3) - dm.segment<3>(3)) / (2.0 * eps);
            }
            // Extract F_x from predict_ie using basis probes on P
            Eigen::Matrix<double, 25, 1> fv0 = get_f_ie(s, in);
            MTK::vect<3, double> neg_w;
            for (int a = 0; a < 3; ++a) neg_w(a) = -fv0(3 + a) * dt;
            MTK::SO3<double> dR;
            dR.w() = MTK::exp<double, 3>(dR.vec(), neg_w, 0.5);
            Mat3 A_neg = MTK::A_matrix(neg_w);
            Eigen::Matrix<double, 3, 8> F_ana;
            // IEV2-A5: J_ana(3:5,3:5) == 0 by design; the FD reference F_num still contains the omitted
            // O(Omega_E * dphi) term, which is removed from it here (A_neg * (-[R^T w_E]x) * dt).
            {
                const Vec3 omega_e_b = s.rot.toRotationMatrix().transpose() * ie_omega_e_w(s);
                F_num.block<3, 3>(0, 0) -= A_neg * (-ie_hat(omega_e_b)) * dt;
            }
            F_ana.block<3, 3>(0, 0) = dR.toRotationMatrix() + A_neg * J_ana.block<3, 3>(3, 3) * dt;
            F_ana.block<3, 3>(0, 3) = A_neg * J_ana.block<3, 3>(3, 15) * dt;
            F_ana.block<3, 2>(0, 6) = A_neg * J_ana.block<3, 2>(3, 23) * dt;
            max_err_predict_Fx_wE = std::max(max_err_predict_Fx_wE, rel_err(F_ana, F_num));
        }

        // 2. df_dw_ie (25x14)
        auto eval_f_with_w = [&](const Eigen::Matrix<double, 14, 1> &w) {
            input_ikfom in_w = in;
            in_w.gyro = vect3(Vec3(in.gyro[0] - w(0), in.gyro[1] - w(1), in.gyro[2] - w(2)));
            in_w.acc  = vect3(Vec3(in.acc[0]  - w(3), in.acc[1]  - w(4), in.acc[2]  - w(5)));
            Vec25 f = get_f_ie(s, in_w);
            f.segment<3>(15) += w.segment<3>(6);
            f.segment<3>(18) += w.segment<3>(9);
            f.segment<2>(21) += w.segment<2>(12);
            return f;
        };
        Eigen::Matrix<double, 25, 14> W_ana = df_dw_ie(s, in);
        Eigen::Matrix<double, 25, 14> W_num = Eigen::Matrix<double, 25, 14>::Zero();
        for (int j = 0; j < 14; ++j) {
            Eigen::Matrix<double, 14, 1> wp = Eigen::Matrix<double, 14, 1>::Zero();
            Eigen::Matrix<double, 14, 1> wm = Eigen::Matrix<double, 14, 1>::Zero();
            wp(j) = eps; wm(j) = -eps;
            W_num.col(j) = (eval_f_with_w(wp) - eval_f_with_w(wm)) / (2.0 * eps);
        }
        max_err_df_dw = std::max(max_err_df_dw, rel_err(W_ana, W_num));

        // 3. Point-to-plane Jacobian (1x25)
        Vec3 p_L(15.0 * u(rng), 15.0 * u(rng), 4.0 * u(rng));
        Vec3 n_M(u(rng), u(rng), u(rng));
        n_M.normalize();
        double d_pl = 3.0 * u(rng);
        Eigen::Matrix<double, 1, 25> H_p2p_ana = ie_point_plane_jac(s, p_L, n_M, true, false);
        Eigen::Matrix<double, 1, 25> H_p2p_num = Eigen::Matrix<double, 1, 25>::Zero();
        for (int j = 0; j < 25; ++j) {
            state_ie sp = boxplus_copy(s, j, eps);
            state_ie sm = boxplus_copy(s, j, -eps);
            double hp = n_M.dot(ie_point_to_map(sp, p_L)) + d_pl;
            double hm = n_M.dot(ie_point_to_map(sm, p_L)) + d_pl;
            H_p2p_num(0, j) = (hp - hm) / (2.0 * eps);
        }
        max_err_p2p_full  = std::max(max_err_p2p_full,  rel_err(H_p2p_ana, H_p2p_num));
        max_err_p2p_rot   = std::max(max_err_p2p_rot,   rel_err(H_p2p_ana.segment<3>(3), H_p2p_num.segment<3>(3)));
        max_err_p2p_theta = std::max(max_err_p2p_theta, rel_err(H_p2p_ana.segment<2>(21), H_p2p_num.segment<2>(21)));

        // 4. Gravity observation Jacobian
        Mat3 H_ba_k = 0.5 * ie_exp_so3(Vec3(0.2 * u(rng), 0.2 * u(rng), 0.6 * u(rng))) +
                      0.5 * ie_exp_so3(Vec3(0.2 * u(rng), 0.2 * u(rng), -0.4 * u(rng)));
        Mat3 H_rot_ana, H_ba_ana;
        ie_grav_obs_jac(s, H_ba_k, H_rot_ana, H_ba_ana, IE_G_MAG);
        Mat3 H_rot_num = Mat3::Zero();
        Mat3 H_ba_num = Mat3::Zero();
        for (int j = 0; j < 3; ++j) {
            state_ie sp = boxplus_copy(s, 3 + j, eps);
            state_ie sm = boxplus_copy(s, 3 + j, -eps);
            H_rot_num.col(j) = (ie_grav_obs_model(sp, H_ba_k, IE_G_MAG) - ie_grav_obs_model(sm, H_ba_k, IE_G_MAG)) / (2.0 * eps);
            state_ie bp = boxplus_copy(s, 18 + j, eps);
            state_ie bm = boxplus_copy(s, 18 + j, -eps);
            H_ba_num.col(j) = (ie_grav_obs_model(bp, H_ba_k, IE_G_MAG) - ie_grav_obs_model(bm, H_ba_k, IE_G_MAG)) / (2.0 * eps);
        }
        max_err_grav_rot = std::max(max_err_grav_rot, rel_err(H_rot_ana, H_rot_num));
        max_err_grav_ba  = std::max(max_err_grav_ba,  rel_err(H_ba_ana,  H_ba_num));
    }

    // 5. Q_c / dt discretization rate-invariance & SO(3) covariance transport (25-DOF)
    double q_rate_rel_err = 0.0;
    double rot_transport_err = 0.0;
    {
        ie_set_latitude_deg(0.0);  // zero w_E_z for pure transport check
        state_ie s0;
        s0.rot = SO3(Eigen::Quaterniond::Identity());
        s0.vel = vect3(Vec3(10.0, 0.0, 0.0));
        s0.theta = vect2(Vec2::Zero());
        s0.w_E = vect2(Vec2::Zero());
        input_ikfom in;
        in.acc = vect3(Vec3(0.0, 0.0, IE_G_MAG));
        in.gyro = vect3(Vec3::Zero());
        double epsi[25];
        std::fill(epsi, epsi + 25, 1e-3);

        esekfom::esekf<state_ie, 14, input_ikfom> kf1, kf2;
        kf1.init_dyn_share(get_f_ie, df_dx_ie, df_dw_ie, test_h_share_p2p, 4, epsi);
        kf2.init_dyn_share(get_f_ie, df_dx_ie, df_dw_ie, test_h_share_p2p, 4, epsi);
        kf1.change_x(s0); kf2.change_x(s0);
        Mat25 P0 = Mat25::Identity() * 1e-6;
        kf1.change_P(P0); kf2.change_P(P0);

        Eigen::Matrix<double, 14, 14> Qc = Eigen::Matrix<double, 14, 14>::Zero();
        Qc.block<3, 3>(0, 0) = 1.9e-9 * Mat3::Identity();
        Qc.block<3, 3>(3, 3) = 0.25 * Mat3::Identity();
        Qc.block<3, 3>(6, 6) = 1.4e-12 * Mat3::Identity();
        Qc.block<3, 3>(9, 9) = 2.9e-6 * Mat3::Identity();
        Qc.block<2, 2>(12, 12) = 7.6e-6 * Eigen::Matrix2d::Identity();

        double dt1 = 0.004;
        Eigen::Matrix<double, 14, 14> Q1 = Qc / dt1;
        for (int k = 0; k < 25; ++k) kf1.predict_ie(dt1, Q1, in);

        double dt2 = 0.02;
        Eigen::Matrix<double, 14, 14> Q2 = Qc / dt2;
        for (int k = 0; k < 5; ++k) kf2.predict_ie(dt2, Q2, in);

        double expected_Pth = 1e-6 + 0.1 * 7.6e-6;
        q_rate_rel_err = std::max(
            std::fabs(kf1.get_P()(21, 21) - expected_Pth) / expected_Pth,
            std::fabs(kf2.get_P()(21, 21) - expected_Pth) / expected_Pth);

        // SO3 transport
        in.gyro = vect3(Vec3(0.4, -0.3, 0.8));
        esekfom::esekf<state_ie, 14, input_ikfom> kf_r;
        kf_r.init_dyn_share(get_f_ie, df_dx_ie, df_dw_ie, test_h_share_p2p, 4, epsi);
        kf_r.change_x(s0);
        Mat25 P_r = Mat25::Zero();
        P_r(3, 3) = 1.5e-6; P_r(4, 4) = 1.2e-6; P_r(5, 5) = 2.0e-10;
        kf_r.change_P(P_r);
        Eigen::Matrix<double, 14, 14> Q0 = Eigen::Matrix<double, 14, 14>::Zero();
        double dt = 0.005;
        for (int k = 0; k < 200; ++k) kf_r.predict_ie(dt, Q0, in);
        Mat3 R_end = kf_r.get_x().rot.toRotationMatrix();
        Mat3 PW_end = R_end * kf_r.get_P().block<3, 3>(3, 3) * R_end.transpose();
        Mat3 PW_ref = P_r.block<3, 3>(3, 3);
        rot_transport_err = (PW_end - PW_ref).norm() / PW_ref.norm();
        ie_set_latitude_deg(49.24);
    }

    // 6. Subspace decoupling checks (FINAL3.1 §2.1 indicators ① & ②)
    double max_cross_gain_xy_from_z = 0.0;
    double max_cross_gain_z_from_xy = 0.0;
    double max_pi0_cov_diff = 0.0;
    double max_pi0_state_diff = 0.0;
    double max_p_post_asym = 0.0;
    double min_p_post_eig = 1e9;
    double max_sym_cloud_tilt_from_yaw = 0.0;
    double max_iekf_step_spec_err = 0.0;

    // 6a. Indicator ①: Extreme P ratios + arbitrary R_W -> world cross-axis gain < 1e-15
    for (int tr = 0; tr < 40; ++tr) {
        Mat3 R_W = ie_exp_so3(Vec3(0.6 * u(rng), 0.6 * u(rng), 3.14 * u(rng)));
        // Build random SPD 25x25 matrix with extreme anisotropy and strong cross-covariances
        Eigen::Matrix<double, 25, 25> A_rand;
        for (int r = 0; r < 25; ++r)
            for (int c = 0; c < 25; ++c)
                A_rand(r, c) = u(rng);
        Mat25 P_ext = A_rand * A_rand.transpose() * 1e-4 + Mat25::Identity() * 1e-6;
        // Inject extreme bg & rot anisotropy: 100:1 or 1:100
        double r_bg = (tr % 2 == 0) ? 100.0 : 0.01;
        Eigen::Matrix<double, 25, 1> scale = Eigen::Matrix<double, 25, 1>::Ones();
        scale(3) = 100.0; scale(4) = 100.0; scale(5) = 1.0;
        scale(15) = r_bg; scale(16) = r_bg; scale(17) = 1.0;
        P_ext = scale.asDiagonal() * P_ext * scale.asDiagonal();
        P_ext = 0.5 * (P_ext + P_ext.transpose());

        Mat25 P_tilde = ie_subspace_decoupled_P(P_ext, R_W);

        // Rotational LiDAR observation in world-aligned rot coords: H_M_W = R_W * H_M * Q^T
        //   H_M_W[:, 3:6] = I_3, H_M_W[:, 21:23] = -E_xy (exact zero tilt-nav coupling in M_L^W)
        Eigen::Matrix<double, 3, 25> H_M_w = Eigen::Matrix<double, 3, 25>::Zero();
        H_M_w.block<3, 3>(0, 3) = Mat3::Identity();
        H_M_w(0, 21) = -1.0;
        H_M_w(1, 22) = -1.0;
        const double R_L = (0.015 * M_PI / 180.0) * (0.015 * M_PI / 180.0);
        Mat25 M_L_w = (H_M_w.transpose() * H_M_w) / R_L;
        Mat25 S_tilde_w = ie_subspace_decoupled_S_L_world(P_ext, R_W, M_L_w);
        Eigen::Matrix<double, 25, 3> K_tilde_w = S_tilde_w * (H_M_w.transpose() / R_L);

        // World-frame rotational gain: E_xy^T * R_W * K_tilde[rot] * R_W^T * e_z == K_tilde_w[3:5, 2]
        Mat3 K_world = K_tilde_w.block<3, 3>(3, 0);
        max_cross_gain_xy_from_z = std::max(max_cross_gain_xy_from_z, K_world.block<2, 1>(0, 2).cwiseAbs().maxCoeff());
        max_cross_gain_z_from_xy = std::max(max_cross_gain_z_from_xy, K_world.block<1, 2>(2, 0).cwiseAbs().maxCoeff());

        // Check Joseph invariants on full body-frame P_ext using body-frame M_L and S_tilde
        Eigen::Matrix<double, 3, 25> H_M = Eigen::Matrix<double, 3, 25>::Zero();
        H_M.block<3, 3>(0, 3) = Mat3::Identity();
        H_M.block<3, 2>(0, 21) = -R_W.transpose().leftCols<2>();
        Mat25 M_L = (H_M.transpose() * H_M) / R_L;
        Mat25 S_tilde = ie_subspace_decoupled_S_L(P_ext, R_W, M_L);
        Mat25 P_L_plus = ie_joseph_cov_update(P_ext, S_tilde, M_L);
        Mat25 Pi_tilt, Pi_nav, Pi_0;
        ie_build_subspace_projectors(R_W, Pi_tilt, Pi_nav, Pi_0);
        double pi0_diff = (Pi_0 * (P_L_plus - P_ext) * Pi_0).cwiseAbs().maxCoeff();
        max_pi0_cov_diff = std::max(max_pi0_cov_diff, pi0_diff);
        max_p_post_asym = std::max(max_p_post_asym, (P_L_plus - P_L_plus.transpose()).cwiseAbs().maxCoeff());
        Eigen::SelfAdjointEigenSolver<Mat25> es(P_L_plus, Eigen::EigenvaluesOnly);
        min_p_post_eig = std::min(min_p_post_eig, es.eigenvalues().minCoeff());
    }

    // 6b. Indicator ②: Full 25D IEKF via kf_ie.update_iterated_dyn_share_ie (multi-iter & spec check)
    for (int tr = 0; tr < 10; ++tr) {
        state_ie s0 = make_random_state(rng);
        s0.offset_R_L_I = SO3(Eigen::Quaterniond::Identity());
        s0.offset_T_L_I = vect3(Vec3::Zero());
        g_no_theta = false;
        g_pts_L.clear(); g_n_M.clear(); g_d_plane.clear();
        for (int i = 0; i < 40; ++i) {
            Vec3 pL(10.0 * u(rng), 10.0 * u(rng), 3.0 * u(rng));
            Vec3 nM(u(rng), u(rng), u(rng)); nM.normalize();
            Vec3 pm = ie_point_to_map(s0, pL);
            g_pts_L.push_back(pL);
            g_n_M.push_back(nM);
            g_d_plane.push_back(-nM.dot(pm) + 0.02 * u(rng));
        }

        // Dense SPD prior with strong cross-covariances
        Eigen::Matrix<double, 25, 25> A_rand;
        for (int r = 0; r < 25; ++r)
            for (int c = 0; c < 25; ++c)
                A_rand(r, c) = u(rng);
        Mat25 P0 = 1e-4 * (A_rand * A_rand.transpose()) + 1e-4 * Mat25::Identity();
        P0 = 0.5 * (P0 + P0.transpose());

        const double R_lidar = 0.001;
        double epsi[25];
        std::fill(epsi, epsi + 25, 1e-10);

        // Run multi-iter IEKF (maximum_iter = 4) and check Pi_0 invariance, SPD, symmetry
        esekfom::esekf<state_ie, 14, input_ikfom> kf;
        kf.init_dyn_share(get_f_ie, df_dx_ie, df_dw_ie, test_h_share_p2p, 4, epsi);
        kf.change_x(s0);
        kf.change_P(P0);
        double solve_t = 0.0;
        kf.update_iterated_dyn_share_ie(R_lidar, solve_t);

        state_ie x_post = kf.get_x();
        Mat25 P_post = kf.get_P();
        Mat25 Pi_tilt, Pi_nav, Pi_0;
        ie_build_subspace_projectors(x_post.rot.toRotationMatrix(), Pi_tilt, Pi_nav, Pi_0);
        max_pi0_cov_diff = std::max(max_pi0_cov_diff, (Pi_0 * (P_post - P0) * Pi_0).cwiseAbs().maxCoeff());
        Vec25 dx_tot;
        x_post.boxminus(dx_tot, s0);
        max_pi0_state_diff = std::max(max_pi0_state_diff, (Pi_0 * dx_tot).cwiseAbs().maxCoeff());
        max_p_post_asym = std::max(max_p_post_asym, (P_post - P_post.transpose()).cwiseAbs().maxCoeff());
        Eigen::SelfAdjointEigenSolver<Mat25> es(P_post, Eigen::EigenvaluesOnly);
        min_p_post_eig = std::min(min_p_post_eig, es.eigenvalues().minCoeff());

        // Single-iteration exact check against closed-form specification:
        //   delta_x^{(1)} = S_tilde_0 * (sigma_p^{-2} H_0^T r_0)
        // and 2-iteration check:
        //   delta_x^{(2)} = S_tilde_1 * (sigma_p^{-2} H_1^T r_1 + M_{L,1} * delta_x_new^{(1)})
        esekfom::esekf<state_ie, 14, input_ikfom> kf_2it;
        kf_2it.init_dyn_share(get_f_ie, df_dx_ie, df_dw_ie, test_h_share_p2p, 1, epsi); // i=-1, 0 -> 2 iters
        kf_2it.change_x(s0);
        kf_2it.change_P(P0);
        kf_2it.update_iterated_dyn_share_ie(R_lidar, solve_t);

        // Manually run the exact 2 iterations per PRELOCK_IEV2.md specification (Addendum C inner iteration:
        //   delta_x^{(j+1)} = S_tilde_j (sigma_p^{-2} H_j^T r_j + M_{L,j} T_j delta_x^{(j)}),
        //   S_tilde_j = (T_j Ptilde^-(Theta^-) T_j^T)(I + M_{L,j} T_j Ptilde^- T_j^T)^{-1})
        state_ie x_ref = s0;
        for (int iter = 0; iter < 2; ++iter) {
            Vec25 step = addc_ref_step(x_ref, s0, P0, R_lidar, false);
            x_ref.boxplus(step);
        }
        Vec25 diff_spec;
        kf_2it.get_x().boxminus(diff_spec, x_ref);
        max_iekf_step_spec_err = std::max(max_iekf_step_spec_err, diff_spec.norm());
    }

    // 6c. 25D symmetric point cloud: pure world yaw residual -> horizontal tilt step < 1e-14
    {
        state_ie s0;
        s0.pos = vect3(Vec3::Zero());
        Mat3 R_W = ie_exp_so3(Vec3(0.35, -0.25, 1.1));
        s0.rot = SO3(Eigen::Quaterniond(R_W));
        s0.offset_R_L_I = SO3(Eigen::Quaterniond::Identity());
        s0.offset_T_L_I = vect3(Vec3::Zero());
        s0.vel = vect3(Vec3::Zero());
        s0.bg = vect3(Vec3::Zero());
        s0.ba = vect3(Vec3::Zero());
        s0.theta = vect2(Vec2::Zero());
        s0.w_E = vect2(Vec2::Zero());

        // Symmetric vertical walls around origin in world frame:
        //   p_W in {(±L, 0, ±h), (0, ±L, ±h)} with horizontal normals -> M_L has exact zero tilt-nav cross terms
        g_pts_L.clear(); g_n_M.clear(); g_d_plane.clear();
        const double L = 10.0, H = 2.0;
        const double dpsi = 0.01;  // pure world yaw perturbation
        const Mat3 R_yaw = ie_exp_so3(Vec3(0.0, 0.0, dpsi));
        auto add_wall = [&](const Vec3 &pW, const Vec3 &nW) {
            Vec3 pL = R_W.transpose() * pW;
            // Perturb plane distance according to pure world yaw residual r_i = nW^T * (R_yaw * pW - pW)
            // Using linearized pure yaw residual: d_plane = -nW^T * pW - nW^T * (e_z x pW) * dpsi
            double d_pl = -nW.dot(pW) - nW.dot(Vec3(0, 0, 1).cross(pW)) * dpsi;
            g_pts_L.push_back(pL);
            g_n_M.push_back(nW);
            g_d_plane.push_back(d_pl);
        };
        for (double sgn_z : {-1.0, 1.0}) {
            for (double sgn_t : {-1.0, 1.0}) {
                // Walls at x = ±L with points at y = ±L/2, z = ±H
                add_wall(Vec3( L, sgn_t * 5.0, sgn_z * H), Vec3( 1, 0, 0));
                add_wall(Vec3(-L, sgn_t * 5.0, sgn_z * H), Vec3(-1, 0, 0));
                // Walls at y = ±L with points at x = ±L/2, z = ±H
                add_wall(Vec3(sgn_t * 5.0,  L, sgn_z * H), Vec3(0,  1, 0));
                add_wall(Vec3(sgn_t * 5.0, -L, sgn_z * H), Vec3(0, -1, 0));
            }
        }
        // Extreme P with strong tilt-yaw cross-covariance
        Eigen::Matrix<double, 25, 25> A_rand;
        for (int r = 0; r < 25; ++r)
            for (int c = 0; c < 25; ++c)
                A_rand(r, c) = u(rng);
        Mat25 P0 = 1e-3 * (A_rand * A_rand.transpose()) + 1e-4 * Mat25::Identity();
        P0 = 0.5 * (P0 + P0.transpose());

        esekfom::dyn_share_datastruct<double> ds;
        test_h_share_p2p(s0, ds);
        Mat25 Pt = ie_subspace_decoupled_P(P0, R_W);
        Mat25 M_L = (ds.h_x.transpose() * ds.h_x) / 0.001;
        Mat25 St = ie_subspace_decoupled_S_L(P0, R_W, M_L);
        Vec25 dx_L = St * (ds.h_x.transpose() * ds.h / 0.001);
        Vec3 dphi_W = R_W * dx_L.segment<3>(3);
        max_sym_cloud_tilt_from_yaw = dphi_W.head<2>().cwiseAbs().maxCoeff();
    }

    // 6d. Addendum B (CARBON_K2_THETA_PROJECTOR.md §2): Theta-hat dependent projector G(Theta_hat)
    //     Random Theta_hat in [0, 5 deg] (incl. small-angle Taylor regime), extreme P ratios, random R_W:
    //       1) ||H_L(Theta_hat) * B(Theta_hat)|| < 1e-12
    //       2) Cross-axis gain (yaw -> tilt) < 1e-12 (analytic + end-to-end update_iterated_dyn_share_ie)
    //       3) Pi_0 gain == 0 (exact zero on S_tilde, K_tilde, dx, and Pi_0*(P^+ - P^-)*Pi_0)
    double addb_G_ortho_err = 0.0;
    double addb_proj_inv_err = 0.0;
    double addb_HL_B_max = 0.0;
    double addb_HL_Ptilde_B_max = 0.0;
    double addb_3d_sigma_c_leakage = 0.0;
    double addb_cross_yaw_tilt_analytic = 0.0;
    double addb_cross_yaw_pitilt_analytic = 0.0;
    double addb_cross_yaw_tilt_ekf = 0.0;
    double addb_pi0_gain_max = 0.0;
    {
        const double deg2rad = M_PI / 180.0;
        const double special_angles[5] = {0.0, 1e-9, 1e-6, 1e-4, 5.0 * deg2rad};
        for (int tr = 0; tr < 50; ++tr) {
            double ang;
            if (tr < 5) {
                ang = special_angles[tr];
            } else {
                ang = (0.5 * (u(rng) + 1.0)) * (5.0 * deg2rad);
            }
            double az = M_PI * u(rng);
            Vec2 th(ang * std::cos(az), ang * std::sin(az));
            Mat3 R_W = ie_exp_so3(Vec3(0.7 * u(rng), 0.7 * u(rng), 3.14159 * u(rng)));

            // Check G(Theta) orthogonality and exact projector identities
            Mat3 G = ie_theta_G(th);
            addb_G_ortho_err = std::max(addb_G_ortho_err, (G.transpose() * G - Mat3::Identity()).cwiseAbs().maxCoeff());
            addb_G_ortho_err = std::max(addb_G_ortho_err, (G * G.transpose() - Mat3::Identity()).cwiseAbs().maxCoeff());

            Mat25 Pi_tilt, Pi_nav, Pi_0;
            ie_build_subspace_projectors(R_W, Pi_tilt, Pi_nav, Pi_0, th);
            auto B_th = ie_common_mode_B(R_W, false, th);
            addb_proj_inv_err = std::max(addb_proj_inv_err, (Pi_tilt + Pi_nav + Pi_0 - Mat25::Identity()).cwiseAbs().maxCoeff());
            addb_proj_inv_err = std::max(addb_proj_inv_err, (Pi_tilt * Pi_nav).cwiseAbs().maxCoeff());
            addb_proj_inv_err = std::max(addb_proj_inv_err, (Pi_nav * B_th).cwiseAbs().maxCoeff());
            addb_proj_inv_err = std::max(addb_proj_inv_err, (Pi_tilt * B_th - B_th).cwiseAbs().maxCoeff());

            // Extreme anisotropic dense SPD P + large (3 deg)^2 common-mode B(Theta) B(Theta)^T
            Eigen::Matrix<double, 25, 25> A_rand;
            for (int r = 0; r < 25; ++r)
                for (int c = 0; c < 25; ++c)
                    A_rand(r, c) = u(rng);
            // Extreme variance ratios: rot_xy:rot_z = 10000:1, bg_xy:bg_z up to 1e6:1, dense cross-covariances
            Mat25 P_ext = A_rand * A_rand.transpose() * 1e-8 + Mat25::Identity() * 1e-9;
            Eigen::Matrix<double, 25, 1> sc = Eigen::Matrix<double, 25, 1>::Ones();
            double r_aniso = (tr % 3 == 0) ? 1000.0 : ((tr % 3 == 1) ? 0.01 : 100.0);
            sc(3) = 100.0; sc(4) = 100.0; sc(5) = 1.0;
            sc(15) = r_aniso; sc(16) = r_aniso; sc(17) = 1.0;
            sc(21) = 100.0; sc(22) = 100.0;
            P_ext = sc.asDiagonal() * P_ext * sc.asDiagonal();
            const double s_c = 3.0 * deg2rad;
            P_ext += (s_c * s_c) * (B_th * B_th.transpose());
            P_ext = 0.5 * (P_ext + P_ext.transpose());

            // Check ||H_L(Theta) * B(Theta)|| < 1e-12 over 20 random 3D points/planes
            state_ie s_th;
            s_th.pos = vect3(Vec3(3.0 * u(rng), 3.0 * u(rng), 2.0 * u(rng)));
            s_th.rot = SO3(Eigen::Quaterniond(R_W));
            s_th.offset_R_L_I = SO3(Eigen::Quaterniond(ie_exp_so3(Vec3(0.05 * u(rng), 0.05 * u(rng), 0.1 * u(rng)))));
            s_th.offset_T_L_I = vect3(Vec3(0.1 * u(rng), 0.1 * u(rng), 0.1 * u(rng)));
            s_th.vel = vect3(Vec3::Zero());
            s_th.bg = vect3(Vec3::Zero());
            s_th.ba = vect3(Vec3::Zero());
            s_th.theta = vect2(th);
            s_th.w_E = vect2(Vec2::Zero());

            Eigen::Matrix<double, 20, 25> H_L;
            for (int pt = 0; pt < 20; ++pt) {
                Vec3 p_L(20.0 * u(rng), 20.0 * u(rng), 5.0 * u(rng));
                Vec3 n_M(u(rng), u(rng), u(rng));
                n_M.normalize();
                H_L.row(pt) = ie_point_plane_jac(s_th, p_L, n_M, true, false);
            }
            addb_HL_B_max = std::max(addb_HL_B_max, (H_L * B_th).norm());
            Mat25 P_common = (s_c * s_c) * (B_th * B_th.transpose());
            Mat25 P_tilde_common = ie_subspace_decoupled_P(P_common, R_W, th);
            addb_HL_Ptilde_B_max = std::max(addb_HL_Ptilde_B_max, (H_L * P_tilde_common).norm());

            // Analytic pure world-yaw observation at Theta_hat in world coordinates:
            //   h_yaw^W = [0, 0, 1 on {3,4,5}, -c(Theta)^T on {21,22}] = gamma * n_psi(Theta)^T
            const Eigen::Vector2d c_th = ie_theta_c(th);
            Eigen::Matrix<double, 1, 25> H_yaw_w = Eigen::Matrix<double, 1, 25>::Zero();
            H_yaw_w(0, 5) = 1.0;
            H_yaw_w(0, 21) = -c_th(0);
            H_yaw_w(0, 22) = -c_th(1);
            const double R_L = (0.015 * deg2rad) * (0.015 * deg2rad);
            Mat25 M_yaw_w = (H_yaw_w.transpose() * H_yaw_w) / R_L;
            Mat25 S_yaw_w = ie_subspace_decoupled_S_L_world(P_ext, R_W, M_yaw_w, th);
            Vec25 K_yaw_w = S_yaw_w * (H_yaw_w.transpose() / R_L);

            // Cross-axis gain (yaw -> world roll/pitch tilt {3,4}) AND yaw -> Pi_tilt(Theta)^W
            addb_cross_yaw_tilt_analytic = std::max(
                addb_cross_yaw_tilt_analytic, K_yaw_w.segment<2>(3).cwiseAbs().maxCoeff());
            Mat25 Pi_tilt_w = Pi_tilt;
            Pi_tilt_w.block<3, 25>(3, 0) = R_W * Pi_tilt_w.block<3, 25>(3, 0);
            Pi_tilt_w.block<25, 3>(0, 3) = Pi_tilt_w.block<25, 3>(0, 3) * R_W.transpose();
            addb_cross_yaw_pitilt_analytic = std::max(
                addb_cross_yaw_pitilt_analytic, (Pi_tilt_w * K_yaw_w).cwiseAbs().maxCoeff());

            // Also verify full 3D rotational observation has ZERO sigma_c common-mode leakage into gain
            Eigen::Matrix<double, 3, 25> H_xi_w = Eigen::Matrix<double, 3, 25>::Zero();
            H_xi_w.block<3, 3>(0, 3) = Mat3::Identity();
            H_xi_w.block<3, 2>(0, 21) = -ie_J_l_so3(Vec3(th(0), th(1), 0.0)).leftCols<2>();
            Mat25 M_xi_w = (H_xi_w.transpose() * H_xi_w) / R_L;
            Mat25 S_xi_w = ie_subspace_decoupled_S_L_world(P_ext, R_W, M_xi_w, th);
            Eigen::Matrix<double, 25, 3> K_xi_w = S_xi_w * (H_xi_w.transpose() / R_L);
            // Boost common-mode prior by 10x variance (sigma_c: 3 deg -> 9.5 deg) and check gain invariance
            Mat25 P_ext_big = P_ext + (9.0 * s_c * s_c) * (B_th * B_th.transpose());
            Mat25 S_xi_w_big = ie_subspace_decoupled_S_L_world(P_ext_big, R_W, M_xi_w, th);
            Eigen::Matrix<double, 25, 3> K_xi_w_big = S_xi_w_big * (H_xi_w.transpose() / R_L);
            addb_3d_sigma_c_leakage = std::max(
                addb_3d_sigma_c_leakage, (K_xi_w_big.block<2, 1>(3, 2) - K_xi_w.block<2, 1>(3, 2)).cwiseAbs().maxCoeff());

            // Pi_0 gain MUST be identically 0
            addb_pi0_gain_max = std::max(addb_pi0_gain_max, (Pi_0 * S_yaw_w).cwiseAbs().maxCoeff());
            addb_pi0_gain_max = std::max(addb_pi0_gain_max, (Pi_0 * K_yaw_w).cwiseAbs().maxCoeff());
            addb_pi0_gain_max = std::max(addb_pi0_gain_max, (Pi_0 * S_xi_w).cwiseAbs().maxCoeff());
            addb_pi0_gain_max = std::max(addb_pi0_gain_max, (Pi_0 * K_xi_w).cwiseAbs().maxCoeff());

            // End-to-end update_iterated_dyn_share_ie test with pure world yaw point cloud at Theta_hat:
            //   Vertical walls at z=0 in world frame: p_W = (±L, ±Y, 0) with n_W = (±1,0,0),
            //   and (±Y, ±L, 0) with n_W = (0,±1,0) -> tau_W = p_W x n_W = [0, 0, tau_z] (pure world yaw).
            s_th.pos = vect3(Vec3::Zero());
            s_th.offset_R_L_I = SO3(Eigen::Quaterniond::Identity());
            s_th.offset_T_L_I = vect3(Vec3::Zero());
            const Mat3 R_th = ie_R_theta(th);
            g_no_theta = false;
            g_pts_L.clear(); g_n_M.clear(); g_d_plane.clear();
            const double L_w = 10.0, Y_w = 5.0, dpsi = 0.01;
            auto add_yaw_wall = [&](const Vec3 &pW, const Vec3 &nW) {
                Vec3 pL = R_W.transpose() * pW;
                Vec3 nM = R_th.transpose() * nW;
                Vec3 pm = R_th.transpose() * pW;
                // Pure world yaw residual r = nW^T * (e_z x pW) * dpsi
                double d_pl = -nM.dot(pm) - nW.dot(Vec3(0, 0, 1).cross(pW)) * dpsi;
                g_pts_L.push_back(pL);
                g_n_M.push_back(nM);
                g_d_plane.push_back(d_pl);
            };
            for (double sy : {-1.0, 1.0}) {
                add_yaw_wall(Vec3( L_w, sy * Y_w, 0.0), Vec3( 1, 0, 0));
                add_yaw_wall(Vec3(-L_w, sy * Y_w, 0.0), Vec3(-1, 0, 0));
                add_yaw_wall(Vec3(sy * Y_w,  L_w, 0.0), Vec3(0,  1, 0));
                add_yaw_wall(Vec3(sy * Y_w, -L_w, 0.0), Vec3(0, -1, 0));
            }
            double epsi_b[25];
            std::fill(epsi_b, epsi_b + 25, 1e-12);
            esekfom::esekf<state_ie, 14, input_ikfom> kf_b;
            kf_b.init_dyn_share(get_f_ie, df_dx_ie, df_dw_ie, test_h_share_p2p, 0, epsi_b);  // 1-step exact check
            kf_b.change_x(s_th);
            kf_b.change_P(P_ext);
            double solve_tb = 0.0;
            kf_b.update_iterated_dyn_share_ie(0.001, solve_tb);

            Vec25 dx_b;
            kf_b.get_x().boxminus(dx_b, s_th);
            Vec3 dphi_W_b = R_W * dx_b.segment<3>(3);
            addb_cross_yaw_tilt_ekf = std::max(addb_cross_yaw_tilt_ekf, dphi_W_b.head<2>().cwiseAbs().maxCoeff());
            addb_pi0_gain_max = std::max(addb_pi0_gain_max, (Pi_0 * dx_b).cwiseAbs().maxCoeff());
            addb_pi0_gain_max = std::max(addb_pi0_gain_max, (Pi_0 * (kf_b.get_P() - P_ext) * Pi_0).cwiseAbs().maxCoeff());
        }
    }

    // 6e. Addendum C (IEV2-A4): intra-frame IEKF oscillation reproduction and convergence.
    //   Large common-mode prior sigma_c = 3 deg (P_common/P_diff ~ 5e6), Theta^- != 0 (0.1..4 deg), up to 10 IEKF iterations,
    //   synthetic road + two walls + facade, observable tilt/yaw/pos errors, 2 cm plane noise.
    double addc_prefix_max_growth = 0.0;     // pre-fix (Addendum B) max step_k / step_1, k >= 3
    int addc_prefix_diverge_cases = 0;       // pre-fix cases whose late step exceeds 10x the first step
    double addc_prefix_hB_rel_max = 0.0;     // pre-fix ||H_j B(Theta^-)|| / (||H_j|| ||B||) over iterations
    double addc_fix_hTB_rel_max = 0.0;       // fix: ||H_j T_j B(Theta^-)|| / (||H_j|| ||B||) over iterations
    double addc_fix_max_contraction = 0.0;   // fix: max step_k / step_{k-1} (step_{k-1} above 1e-9 deg floor)
    double addc_fix_last_step_deg = 0.0;     // fix: max |dTheta| of the 10th iteration
    double addc_fix_max_dtheta_deg = 0.0;    // fix: max |Theta^+ - Theta^-|
    double addc_fix_ref_err = 0.0;           // fix: kf 3-iteration result vs manual Addendum C reference
    double addc_pi0_max = 0.0;               // fix: Pi_0 state & covariance change
    bool addc_finite = true;
    int addc_cases = 0;
    {
        const double deg = M_PI / 180.0;
        const double th_mags[4] = {0.1, 0.5, 2.0, 4.0};
        std::normal_distribution<double> nd(0.0, 1.0);
        for (int im = 0; im < 4; ++im) {
            for (int sd = 0; sd < 2; ++sd) {
                ++addc_cases;
                state_ie s0;
                s0.pos = vect3(Vec3::Zero());
                const Mat3 RW = ie_exp_so3(Vec3(0.3 * deg * u(rng), 0.3 * deg * u(rng), M_PI * u(rng)));
                s0.rot = SO3(Eigen::Quaterniond(RW));
                s0.offset_R_L_I = SO3(Eigen::Quaterniond::Identity());
                s0.offset_T_L_I = vect3(Vec3::Zero());
                s0.vel = vect3(Vec3(8.0, 0.0, 0.0));
                s0.bg = vect3(Vec3::Zero());
                s0.ba = vect3(Vec3::Zero());
                const double az = M_PI * u(rng);
                const Vec2 th0(th_mags[im] * deg * std::cos(az), th_mags[im] * deg * std::sin(az));
                s0.theta = vect2(th0);
                s0.w_E = vect2(Vec2::Zero());

                Vec25 dg = Vec25::Zero();
                dg.segment<3>(0).setConstant(1e-6); dg.segment<3>(3).setConstant(5e-10); dg.segment<3>(6).setConstant(1e-8);
                dg.segment<3>(9).setConstant(1e-8); dg.segment<3>(12).setConstant(1e-4); dg.segment<3>(15).setConstant(1e-10);
                dg.segment<3>(18).setConstant(1e-6); dg.segment<2>(21).setConstant(5e-10); dg.segment<2>(23).setConstant(1e-10);
                Mat25 P0 = dg.asDiagonal();
                const Eigen::Matrix<double, 25, 2> B0 = ie_common_mode_B(RW, false, th0);
                const double s_c = 3.0 * deg;
                P0 += s_c * s_c * B0 * B0.transpose();
                P0 = 0.5 * (P0 + P0.transpose());

                Vec25 dtrue = Vec25::Zero();
                dtrue.segment<3>(0) = Vec3(0.02, -0.01, 0.01);
                dtrue.segment<3>(3) = RW.transpose() * Vec3(0.01 * deg, -0.008 * deg, (sd == 0 ? 0.03 : 0.1) * deg);
                dtrue += B0 * Vec2(0.15 * deg, -0.1 * deg);
                state_ie xt = s0;
                xt.boxplus(dtrue);
                const Mat3 Rmt = ie_R_theta(xt.theta).transpose() * xt.rot.toRotationMatrix();
                const Vec3 pt(xt.pos[0], xt.pos[1], xt.pos[2]);
                g_no_theta = false;
                g_pts_L.clear(); g_n_M.clear(); g_d_plane.clear();
                auto add_pt = [&](const Vec3 &pm, const Vec3 &nM) {
                    g_pts_L.push_back(Rmt.transpose() * (pm - pt));
                    g_n_M.push_back(nM);
                    g_d_plane.push_back(-nM.dot(pm) + 0.02 * nd(rng));
                };
                for (int i = 0; i < 300; ++i) add_pt(Vec3(40 * u(rng), 40 * u(rng), -1.8), Vec3(0, 0, 1));
                for (int i = 0; i < 150; ++i) add_pt(Vec3(40 * u(rng), 8.0, 4 * u(rng) + 2), Vec3(0, -1, 0));
                for (int i = 0; i < 150; ++i) add_pt(Vec3(40 * u(rng), -9.0, 4 * u(rng) + 2), Vec3(0, 1, 0));
                for (int i = 0; i < 50; ++i) add_pt(Vec3(35.0, 8 * u(rng), 4 * u(rng) + 2), Vec3(-1, 0, 0));
                const double R_lidar = 0.001;
                const int N_IT = 10;

                // (a) pre-fix reference (Addendum B as implemented before IEV2-A4)
                {
                    state_ie xr = s0;
                    double step1 = 0.0, late = 0.0;
                    for (int k = 0; k < N_IT; ++k) {
                        double hb = 0.0;
                        Vec25 st = addc_ref_step(xr, s0, P0, R_lidar, true, &hb);
                        if (!st.allFinite()) { break; }
                        xr.boxplus(st);
                        const double sdeg = st.segment<2>(21).norm() / deg;
                        if (k == 0) step1 = std::max(sdeg, 1e-12);
                        if (k >= 2) {
                            addc_prefix_max_growth = std::max(addc_prefix_max_growth, sdeg / step1);
                            late = std::max(late, sdeg);
                        }
                        addc_prefix_hB_rel_max = std::max(addc_prefix_hB_rel_max, hb);
                    }
                    if (late > 10.0 * step1) ++addc_prefix_diverge_cases;
                }
                // (b) fix: manual Addendum C reference (gauge-null check per iterate)
                state_ie x_ref3 = s0;
                {
                    state_ie xr = s0;
                    for (int k = 0; k < N_IT; ++k) {
                        double hb = 0.0;
                        Vec25 st = addc_ref_step(xr, s0, P0, R_lidar, false, &hb);
                        if (!st.allFinite()) { addc_finite = false; break; }
                        xr.boxplus(st);
                        if (k == 2) x_ref3 = xr;
                        addc_fix_hTB_rel_max = std::max(addc_fix_hTB_rel_max, hb);
                    }
                }
                // (c) fix: production esekf::update_iterated_dyn_share_ie with 1..10 IEKF iterations
                double epsi_c[25];
                std::fill(epsi_c, epsi_c + 25, 1e-15);
                Vec2 th_prev = th0;
                double step_prev = -1.0;
                for (int m = 0; m < N_IT; ++m) {
                    esekfom::esekf<state_ie, 14, input_ikfom> kf_c;
                    kf_c.init_dyn_share(get_f_ie, df_dx_ie, df_dw_ie, test_h_share_p2p, m, epsi_c);
                    kf_c.change_x(s0);
                    kf_c.change_P(P0);
                    double solve_tc = 0.0;
                    kf_c.update_iterated_dyn_share_ie(R_lidar, solve_tc);
                    state_ie xk = kf_c.get_x();
                    Vec25 dk;
                    xk.boxminus(dk, s0);
                    if (!dk.allFinite() || !kf_c.get_P().allFinite()) { addc_finite = false; break; }
                    const Vec2 thk(xk.theta[0], xk.theta[1]);
                    const double sdeg = (thk - th_prev).norm() / deg;
                    if (step_prev > 1e-9) addc_fix_max_contraction = std::max(addc_fix_max_contraction, sdeg / step_prev);
                    step_prev = sdeg;
                    th_prev = thk;
                    if (m == 2) {
                        Vec25 de;
                        xk.boxminus(de, x_ref3);
                        addc_fix_ref_err = std::max(addc_fix_ref_err, de.norm());
                    }
                    if (m == N_IT - 1) {
                        addc_fix_last_step_deg = std::max(addc_fix_last_step_deg, sdeg);
                        addc_fix_max_dtheta_deg = std::max(addc_fix_max_dtheta_deg, (thk - th0).norm() / deg);
                        Mat25 Pi_t, Pi_n, Pi_z;
                        ie_build_subspace_projectors(RW, Pi_t, Pi_n, Pi_z);
                        addc_pi0_max = std::max(addc_pi0_max, (Pi_z * dk).cwiseAbs().maxCoeff());
                        addc_pi0_max = std::max(addc_pi0_max, (Pi_z * (kf_c.get_P() - P0) * Pi_z).cwiseAbs().maxCoeff());
                    }
                }
            }
        }
    }

    // 7. Unified prior (kappa in {0, 1}) & Correlated P0 checks
    double p0_max_asym = 0.0;
    double p0_min_eig = 1e9;
    double p0_notheta_min_eig = 1e9;
    double hx_B_max_inf = 0.0;
    double dfdx_B_pos_max_inf = 0.0;
    double blk4_min_eig_k0 = 1e9, blk4_max_cond_k0 = 0.0;
    double blk4_min_eig_k1 = 1e9, blk4_max_cond_k1 = 0.0;

    const double dph2rads = (M_PI / 180.0) / 3600.0;
    const double sigma_w = ie_sigma_w_e(49.24);
    const double s_warm = 15.0 * dph2rads;
    const double var_sens_warm = std::max(1e-18, s_warm * s_warm - sigma_w * sigma_w);
    const double p22_M = ie_care_p22_inf(1.9039e-9, 1.4e-12, 2.159e-5);
    const double p22_E = ie_care_p22_inf(2.4e-8, 3.0e-12, 2.159e-5);
    const double T_stats[4] = {1.0, 5.0, 20.0, 100.0};

    for (int tr = 0; tr < 30; ++tr) {
        state_ie s = make_random_state(rng);
        s.theta = vect2(Vec2::Zero());
        s.vel = vect3(Vec3::Zero());
        Mat3 R0 = s.rot.toRotationMatrix();
        const double ba_mg = (tr % 2 == 0) ? 0.51 : 5.196;

        // Warm start (kappa = 0)
        Mat25 P0_k0 = ie_build_init_P(R0, false, 3.0, 0.1, var_sens_warm, s_warm * s_warm, sigma_w, 0.0, ba_mg);
        Mat25 P0_nt = ie_build_init_P(R0, true,  3.0, 0.1, var_sens_warm, s_warm * s_warm, sigma_w, 0.0, ba_mg);
        p0_max_asym = std::max(p0_max_asym, (P0_k0 - P0_k0.transpose()).cwiseAbs().maxCoeff());
        p0_max_asym = std::max(p0_max_asym, (P0_nt - P0_nt.transpose()).cwiseAbs().maxCoeff());

        Eigen::SelfAdjointEigenSolver<Mat25> es0(P0_k0, Eigen::EigenvaluesOnly);
        p0_min_eig = std::min(p0_min_eig, es0.eigenvalues().minCoeff());
        Eigen::SelfAdjointEigenSolver<Mat25> es_nt(P0_nt, Eigen::EigenvaluesOnly);
        p0_notheta_min_eig = std::min(p0_notheta_min_eig, es_nt.eigenvalues().minCoeff());

        auto extract_4x4 = [](const Mat25 &P) {
            Eigen::Matrix4d M4;
            const int idx4[4] = {15, 16, 23, 24};
            for (int r = 0; r < 4; ++r)
                for (int c = 0; c < 4; ++c)
                    M4(r, c) = P(idx4[r], idx4[c]);
            return M4;
        };
        {
            Eigen::Matrix4d M4 = extract_4x4(P0_k0);
            Eigen::SelfAdjointEigenSolver<Eigen::Matrix4d> e4(M4, Eigen::EigenvaluesOnly);
            double lmin = e4.eigenvalues().minCoeff(), lmax = e4.eigenvalues().maxCoeff();
            blk4_min_eig_k0 = std::min(blk4_min_eig_k0, lmin);
            blk4_max_cond_k0 = std::max(blk4_max_cond_k0, lmax / std::max(lmin, 1e-30));
        }

        // Static start (kappa = 1) across T_stat and M/E
        for (double Ts : T_stats) {
            double var_s = (tr % 2 == 0) ? (p22_M + 1.9039e-9 / Ts) : (p22_E + 2.4e-8 / Ts);
            Mat25 P0_k1 = ie_build_init_P(R0, false, 3.0, 0.1, var_s, var_s, sigma_w, 1.0, ba_mg);
            Eigen::Matrix4d M4 = extract_4x4(P0_k1);
            Eigen::SelfAdjointEigenSolver<Eigen::Matrix4d> e4(M4, Eigen::EigenvaluesOnly);
            double lmin = e4.eigenvalues().minCoeff(), lmax = e4.eigenvalues().maxCoeff();
            blk4_min_eig_k1 = std::min(blk4_min_eig_k1, lmin);
            blk4_max_cond_k1 = std::max(blk4_max_cond_k1, lmax / std::max(lmin, 1e-30));
        }

        auto B = ie_common_mode_B(R0, false);
        for (int pt = 0; pt < 10; ++pt) {
            Vec3 p_L(20.0 * u(rng), 20.0 * u(rng), 5.0 * u(rng));
            Vec3 n_M(u(rng), u(rng), u(rng)); n_M.normalize();
            Eigen::Matrix<double, 1, 25> h_x = ie_point_plane_jac(s, p_L, n_M, true, false);
            hx_B_max_inf = std::max(hx_B_max_inf, (h_x * B).cwiseAbs().maxCoeff());
        }
        input_ikfom in;
        in.acc = vect3(R0.transpose() * Vec3(0.0, 0.0, IE_G_MAG));
        in.gyro = vect3(Vec3::Zero());
        dfdx_B_pos_max_inf = std::max(dfdx_B_pos_max_inf, (df_dx_ie(s, in) * B).topRows<3>().cwiseAbs().maxCoeff());
    }

    printf("{"
           "\"df_dx_rel_err\": %.3e, \"df_dx_wE_abs_err\": %.3e, \"df_dx_rot_wE_abs_err\": %.3e, "
           "\"predict_Fx_wE_rel_err\": %.3e, \"df_dw_rel_err\": %.3e, "
           "\"p2p_full_rel_err\": %.3e, \"p2p_rot_rel_err\": %.3e, \"p2p_theta_rel_err\": %.3e, "
           "\"grav_rot_rel_err\": %.3e, \"grav_ba_rel_err\": %.3e, "
           "\"q_rate_rel_err\": %.3e, \"rot_transport_rel_err\": %.3e, "
           "\"cross_gain_xy_from_z\": %.3e, \"cross_gain_z_from_xy\": %.3e, "
           "\"pi0_cov_diff\": %.3e, \"pi0_state_diff\": %.3e, "
           "\"p_post_asym\": %.3e, \"p_post_min_eig\": %.6e, "
           "\"sym_cloud_tilt_from_yaw\": %.3e, \"iekf_2iter_spec_err\": %.3e, "
           "\"p0_max_asym\": %.3e, \"p0_min_eig\": %.6e, \"p0_notheta_min_eig\": %.6e, "
           "\"hx_B_max_inf\": %.3e, \"dfdx_B_pos_max_inf\": %.3e, "
           "\"blk4_min_eig_k0\": %.6e, \"blk4_max_cond_k0\": %.4f, "
           "\"blk4_min_eig_k1\": %.6e, \"blk4_max_cond_k1\": %.4f, "
           "\"addb_G_ortho_err\": %.3e, \"addb_proj_inv_err\": %.3e, "
           "\"addb_HL_B_max\": %.3e, \"addb_HL_Ptilde_B_max\": %.3e, \"addb_3d_sigma_c_leakage\": %.3e, "
           "\"addb_cross_yaw_tilt_analytic\": %.3e, \"addb_cross_yaw_pitilt_analytic\": %.3e, "
           "\"addb_cross_yaw_tilt_ekf\": %.3e, \"addb_pi0_gain_max\": %.3e, "
           "\"addc_cases\": %d, \"addc_prefix_max_growth\": %.3e, \"addc_prefix_diverge_cases\": %d, "
           "\"addc_prefix_hB_rel_max\": %.3e, \"addc_fix_hTB_rel_max\": %.3e, \"addc_fix_max_contraction\": %.3e, "
           "\"addc_fix_last_step_deg\": %.3e, \"addc_fix_max_dtheta_deg\": %.3e, \"addc_fix_ref_err\": %.3e, "
           "\"addc_pi0_max\": %.3e, \"addc_finite\": %s, "
           "\"a5_omitted_rotrot_ana_max\": %.3e, \"a5_omitted_over_retained_max\": %.3e, \"a5_omitted_over_retained_min\": %.3e"
           "}\n",
           max_err_df_dx, max_err_df_dx_wE, max_err_df_dx_rot_wE,
           max_err_predict_Fx_wE, max_err_df_dw,
           max_err_p2p_full, max_err_p2p_rot, max_err_p2p_theta,
           max_err_grav_rot, max_err_grav_ba,
           q_rate_rel_err, rot_transport_err,
           max_cross_gain_xy_from_z, max_cross_gain_z_from_xy,
           max_pi0_cov_diff, max_pi0_state_diff,
           max_p_post_asym, min_p_post_eig,
           max_sym_cloud_tilt_from_yaw, max_iekf_step_spec_err,
           p0_max_asym, p0_min_eig, p0_notheta_min_eig,
           hx_B_max_inf, dfdx_B_pos_max_inf,
           blk4_min_eig_k0, blk4_max_cond_k0,
           blk4_min_eig_k1, blk4_max_cond_k1,
           addb_G_ortho_err, addb_proj_inv_err,
           addb_HL_B_max, addb_HL_Ptilde_B_max, addb_3d_sigma_c_leakage,
           addb_cross_yaw_tilt_analytic, addb_cross_yaw_pitilt_analytic,
           addb_cross_yaw_tilt_ekf, addb_pi0_gain_max,
           addc_cases, addc_prefix_max_growth, addc_prefix_diverge_cases,
           addc_prefix_hB_rel_max, addc_fix_hTB_rel_max, addc_fix_max_contraction,
           addc_fix_last_step_deg, addc_fix_max_dtheta_deg, addc_fix_ref_err,
           addc_pi0_max, addc_finite ? "true" : "false",
           a5_omitted_rotrot_ana_max, a5_omitted_over_retained_max, a5_omitted_over_retained_min);
    return 0;
}
