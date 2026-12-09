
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

static state_ie make_random_state(std::mt19937_64 &rng) {
    std::uniform_real_distribution<double> u(-1.0, 1.0);
    state_ie s;
    s.pos = vect3(Vec3(10.0 * u(rng), 10.0 * u(rng), 3.0 * u(rng)));
    Vec3 rvec(0.4 * u(rng), 0.4 * u(rng), 1.5 * u(rng));
    s.rot = SO3(Eigen::Quaterniond(ie_exp_so3(rvec)));
    Vec3 ext_r(0.05 * u(rng), 0.05 * u(rng), 0.05 * u(rng));
    s.offset_R_L_I = SO3(Eigen::Quaterniond(ie_exp_so3(ext_r)));
    s.offset_T_L_I = vect3(Vec3(0.2 * u(rng), 0.2 * u(rng), 0.2 * u(rng)));
    s.vel = vect3(Vec3(12.0 * u(rng), 5.0 * u(rng), 2.0 * u(rng)));
    s.bg = vect3(Vec3(1e-3 * u(rng), 1e-3 * u(rng), 1e-3 * u(rng)));
    s.ba = vect3(Vec3(0.15 * u(rng), 0.15 * u(rng), 0.15 * u(rng)));
    s.theta = vect2(Vec2(0.35 * u(rng), 0.35 * u(rng)));
    return s;
}

static double rel_err(const Eigen::MatrixXd &A, const Eigen::MatrixXd &B) {
    double diff = (A - B).norm();
    double denom = std::max(1.0, std::max(A.norm(), B.norm()));
    return diff / denom;
}

static state_ie boxplus_copy(state_ie s, int col, double eps) {
    Eigen::Matrix<double, 23, 1> dx = Eigen::Matrix<double, 23, 1>::Zero();
    dx(col) = eps;
    s.boxplus(dx);
    return s;
}

static std::vector<Vec3> g_pts_L, g_n_M;
static std::vector<double> g_d_plane;
static Vec3 g_z_grav;
static Mat3 g_H_ba_k;
static Eigen::DiagonalMatrix<double, 3> g_W_g;
static bool g_use_grav = true;
static bool g_ba_frozen = false;

static void test_h_share(state_ie &s, esekfom::dyn_share_datastruct<double> &ekfom) {
    const int M = static_cast<int>(g_pts_L.size());
    const int G = g_use_grav ? 3 : 0;
    ekfom.h_x = Eigen::MatrixXd::Zero(M + G, 23);
    ekfom.h = Eigen::VectorXd::Zero(M + G);
    for (int i = 0; i < M; ++i) {
        Vec3 pm = ie_point_to_map(s, g_pts_L[i]);
        double pd2 = g_n_M[i].dot(pm) + g_d_plane[i];
        ekfom.h_x.row(i) = ie_point_plane_jac(s, g_pts_L[i], g_n_M[i], false, false);
        ekfom.h(i) = -pd2;
    }
    if (g_use_grav) {
        Vec3 h_g = ie_grav_obs_model(s, g_H_ba_k, IE_G_MAG);
        Mat3 H_rot, H_ba;
        ie_grav_obs_jac(s, g_H_ba_k, H_rot, H_ba, IE_G_MAG);
        ekfom.h_x.block<3, 3>(M, 3) = g_W_g * H_rot;
        if (!g_ba_frozen) {
            ekfom.h_x.block<3, 3>(M, 18) = g_W_g * H_ba;
        }
        ekfom.h.segment<3>(M) = g_W_g * (g_z_grav - h_g);
    }
    ekfom.valid = true;
}

int main() {
    std::mt19937_64 rng(20261207ULL);
    std::uniform_real_distribution<double> u(-1.0, 1.0);
    const double eps = 1e-6;
    const int N_TRIALS = 20;

    double max_err_df_dx = 0.0;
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

        // 1. df_dx_ie (23 x 23)
        Eigen::Matrix<double, 23, 23> J_ana = df_dx_ie(s, in);
        Eigen::Matrix<double, 23, 23> J_num = Eigen::Matrix<double, 23, 23>::Zero();
        for (int j = 0; j < 23; ++j) {
            state_ie sp = boxplus_copy(s, j, eps);
            state_ie sm = boxplus_copy(s, j, -eps);
            J_num.col(j) = (get_f_ie(sp, in) - get_f_ie(sm, in)) / (2.0 * eps);
        }
        max_err_df_dx = std::max(max_err_df_dx, rel_err(J_ana, J_num));

        // 2. df_dw_ie (23 x 14)
        auto eval_f_with_w = [&](const Eigen::Matrix<double, 14, 1> &w) {
            input_ikfom in_w = in;
            in_w.gyro = vect3(Vec3(in.gyro[0] - w(0), in.gyro[1] - w(1), in.gyro[2] - w(2)));
            in_w.acc  = vect3(Vec3(in.acc[0]  - w(3), in.acc[1]  - w(4), in.acc[2]  - w(5)));
            Eigen::Matrix<double, 23, 1> f = get_f_ie(s, in_w);
            f.segment<3>(15) += w.segment<3>(6);
            f.segment<3>(18) += w.segment<3>(9);
            f.segment<2>(21) += w.segment<2>(12);
            return f;
        };
        Eigen::Matrix<double, 23, 14> W_ana = df_dw_ie(s, in);
        Eigen::Matrix<double, 23, 14> W_num = Eigen::Matrix<double, 23, 14>::Zero();
        for (int j = 0; j < 14; ++j) {
            Eigen::Matrix<double, 14, 1> wp = Eigen::Matrix<double, 14, 1>::Zero();
            Eigen::Matrix<double, 14, 1> wm = Eigen::Matrix<double, 14, 1>::Zero();
            wp(j) = eps; wm(j) = -eps;
            W_num.col(j) = (eval_f_with_w(wp) - eval_f_with_w(wm)) / (2.0 * eps);
        }
        max_err_df_dw = std::max(max_err_df_dw, rel_err(W_ana, W_num));

        // 3. Point-to-plane Jacobian
        Vec3 p_L(15.0 * u(rng), 15.0 * u(rng), 4.0 * u(rng));
        Vec3 n_M(u(rng), u(rng), u(rng));
        n_M.normalize();
        double d_pl = 3.0 * u(rng);
        Eigen::Matrix<double, 1, 23> H_p2p_ana = ie_point_plane_jac(s, p_L, n_M, true, false);
        Eigen::Matrix<double, 1, 23> H_p2p_num = Eigen::Matrix<double, 1, 23>::Zero();
        for (int j = 0; j < 23; ++j) {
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

    // 5. Q_c / dt discretization rate-invariance check
    double q_rate_rel_err = 0.0;
    {
        state_ie s0;
        s0.rot = SO3(Eigen::Quaterniond::Identity());
        s0.vel = vect3(Vec3(10.0, 0.0, 0.0));
        s0.theta = vect2(Vec2(0.0, 0.0));
        input_ikfom in;
        in.acc = vect3(Vec3(0.0, 0.0, IE_G_MAG));
        in.gyro = vect3(Vec3(0.0, 0.0, 0.0));
        double epsi[23];
        std::fill(epsi, epsi + 23, 1e-3);

        esekfom::esekf<state_ie, 14, input_ikfom> kf1, kf2;
        kf1.init_dyn_share(get_f_ie, df_dx_ie, df_dw_ie, test_h_share, 4, epsi);
        kf2.init_dyn_share(get_f_ie, df_dx_ie, df_dw_ie, test_h_share, 4, epsi);
        kf1.change_x(s0); kf2.change_x(s0);
        Eigen::Matrix<double, 23, 23> P0 = Eigen::Matrix<double, 23, 23>::Identity() * 1e-6;
        kf1.change_P(P0); kf2.change_P(P0);

        Eigen::Matrix<double, 14, 14> Qc = Eigen::Matrix<double, 14, 14>::Zero();
        Qc.block<3,3>(0,0) = 1.9e-9 * Mat3::Identity();
        Qc.block<3,3>(3,3) = 0.25 * Mat3::Identity();
        Qc.block<3,3>(6,6) = 1.4e-12 * Mat3::Identity();
        Qc.block<3,3>(9,9) = 2.9e-6 * Mat3::Identity();
        Qc.block<2,2>(12,12) = 7.6e-6 * Eigen::Matrix2d::Identity();

        double dt1 = 0.004;
        Eigen::Matrix<double, 14, 14> Q1 = Qc / dt1;
        for (int k = 0; k < 25; ++k) kf1.predict_ie(dt1, Q1, in);

        double dt2 = 0.02;
        Eigen::Matrix<double, 14, 14> Q2 = Qc / dt2;
        for (int k = 0; k < 5; ++k) kf2.predict_ie(dt2, Q2, in);

        double expected_Pth = 1e-6 + 0.1 * 7.6e-6;
        double e1 = std::fabs(kf1.get_P()(21, 21) - expected_Pth) / expected_Pth;
        double e2 = std::fabs(kf2.get_P()(21, 21) - expected_Pth) / expected_Pth;
        q_rate_rel_err = std::max(e1, e2);
    }

    // 5b. predict_ie SO3 covariance transport check
    double rot_transport_err = 0.0;
    {
        state_ie s0;
        s0.rot = SO3(Eigen::Quaterniond::Identity());
        input_ikfom in;
        in.acc = vect3(Vec3(0.0, 0.0, IE_G_MAG));
        in.gyro = vect3(Vec3(0.4, -0.3, 0.8));
        double epsi[23];
        std::fill(epsi, epsi + 23, 1e-3);
        esekfom::esekf<state_ie, 14, input_ikfom> kf_r;
        kf_r.init_dyn_share(get_f_ie, df_dx_ie, df_dw_ie, test_h_share, 4, epsi);
        kf_r.change_x(s0);
        Eigen::Matrix<double, 23, 23> P0 = Eigen::Matrix<double, 23, 23>::Zero();
        P0(3,3) = 1.5e-6; P0(4,4) = 1.2e-6; P0(5,5) = 2.0e-10;
        kf_r.change_P(P0);
        Eigen::Matrix<double, 14, 14> Q0 = Eigen::Matrix<double, 14, 14>::Zero();
        double dt = 0.005;
        for (int k = 0; k < 200; ++k) kf_r.predict_ie(dt, Q0, in);
        Mat3 R_end = kf_r.get_x().rot.toRotationMatrix();
        Mat3 PW_end = R_end * kf_r.get_P().block<3,3>(3,3) * R_end.transpose();
        Mat3 PW_ref = P0.block<3,3>(3,3);
        rot_transport_err = (PW_end - PW_ref).norm() / PW_ref.norm();
    }

    // 6. Full 23-DOF update_iterated_dyn_share_ie check
    double update_dx_err = 0.0;
    double update_P_err = 0.0;
    {
        g_use_grav = true;
        g_ba_frozen = false;
        state_ie s0 = make_random_state(rng);
        g_pts_L.clear(); g_n_M.clear(); g_d_plane.clear();
        for (int i = 0; i < 40; ++i) {
            Vec3 pL(10.0 * u(rng), 10.0 * u(rng), 3.0 * u(rng));
            Vec3 nM(u(rng), u(rng), u(rng)); nM.normalize();
            Vec3 pm = ie_point_to_map(s0, pL);
            g_pts_L.push_back(pL);
            g_n_M.push_back(nM);
            g_d_plane.push_back(-nM.dot(pm) + 0.02 * u(rng));
        }
        g_H_ba_k = ie_exp_so3(Vec3(0.05, -0.04, 0.25));
        g_z_grav = ie_grav_obs_model(s0, g_H_ba_k, IE_G_MAG) + Vec3(0.05, -0.04, 0.02);
        const double R_lidar = 0.001;
        g_W_g = Eigen::DiagonalMatrix<double, 3>(std::sqrt(R_lidar / 0.02), std::sqrt(R_lidar / 0.02), std::sqrt(R_lidar / 0.09));

        double epsi[23];
        std::fill(epsi, epsi + 23, 1e-9);
        esekfom::esekf<state_ie, 14, input_ikfom> kf;
        kf.init_dyn_share(get_f_ie, df_dx_ie, df_dw_ie, test_h_share, 0, epsi);
        kf.change_x(s0);
        Eigen::Matrix<double, 23, 23> P0 = Eigen::Matrix<double, 23, 23>::Zero();
        P0.diagonal() << 1e-3, 1e-3, 1e-3,
                         1e-3, 1e-3, 1e-4,
                         1e-5, 1e-5, 1e-5,
                         1e-5, 1e-5, 1e-5,
                         1.0,  1.0,  1.0,
                         1e-6, 1e-6, 1e-6,
                         2e-3, 2e-3, 2e-3,
                         1e-3, 1e-3;
        kf.change_P(P0);

        esekfom::dyn_share_datastruct<double> ds;
        state_ie s_copy = s0;
        test_h_share(s_copy, ds);
        Eigen::MatrixXd H = ds.h_x;
        Eigen::VectorXd h_vec = ds.h;
        Eigen::Matrix<double, 23, 23> Info = P0.inverse() + (H.transpose() * H) / R_lidar;
        Eigen::Matrix<double, 23, 23> P_ref = Info.inverse();
        Eigen::Matrix<double, 23, 1> dx_ref = P_ref * (H.transpose() * h_vec) / R_lidar;
        Eigen::Matrix<double, 23, 23> J_tr = Eigen::Matrix<double, 23, 23>::Identity();
        MTK::vect<3, double> d_rot(Vec3(dx_ref(3), dx_ref(4), dx_ref(5)));
        MTK::vect<3, double> d_off(Vec3(dx_ref(6), dx_ref(7), dx_ref(8)));
        J_tr.block<3, 3>(3, 3) = MTK::A_matrix(d_rot).transpose();
        J_tr.block<3, 3>(6, 6) = MTK::A_matrix(d_off).transpose();
        Eigen::Matrix<double, 23, 23> P_ref_tr = J_tr * P_ref * J_tr.transpose();

        double solve_t = 0.0;
        kf.update_iterated_dyn_share_ie(R_lidar, solve_t);
        Eigen::Matrix<double, 23, 1> dx_got;
        state_ie x_post = kf.get_x();
        x_post.boxminus(dx_got, s0);
        update_dx_err = rel_err(dx_got, dx_ref);
        update_P_err  = rel_err(kf.get_P(), P_ref_tr);
    }

    // 7. Re-leveling consistency + IE-3 B1: h_x * B == 0 (< 1e-9) & no roll sigma collapse
    double max_relevel_pm_err = 0.0;
    double max_relevel_vel_err = 0.0;
    double max_relevel_grav_err = 0.0;
    double max_relevel_P_exact_err = 0.0;
    double min_relevel_P_eig = 1e9;
    double sigma2_formula_err = 0.0;
    double fallback_delta_err = 0.0;
    double max_b1_hxB_err = 0.0;
    double max_b1_dfvelB_err = 0.0;
    {
        const double deg2rad = M_PI / 180.0;
        const double dph2rads = deg2rad / 3600.0;
        double s2 = ie_compute_relevel_sigma2(7, 0.3182 * deg2rad, 35.0, 0.51 * 9.81e-3, 9.81, 300.0 * dph2rads, 5.0);
        double s2_ref = 7.0 * std::pow(0.3182 * deg2rad, 2) / 35.0
                        + std::pow(0.51e-3, 2)
                        + std::pow(300.0 * dph2rads * 2.0, 2);
        sigma2_formula_err = std::fabs(s2 - s2_ref) / s2_ref;
    }

    for (int tr = 0; tr < 30; ++tr) {
        state_ie s = make_random_state(rng);
        s.theta = vect2(Vec2::Zero());

        Eigen::Matrix<double, 23, 23> A = Eigen::Matrix<double, 23, 23>::NullaryExpr([&]() { return 0.02 * u(rng); });
        Eigen::Matrix<double, 23, 23> P = A * A.transpose() + 1e-4 * Eigen::Matrix<double, 23, 23>::Identity();
        P.middleRows<2>(21).setZero();
        P.middleCols<2>(21).setZero();
        P(21, 21) = P(22, 22) = 1e-10;
        Eigen::Matrix<double, 23, 23> P_before = P;

        // Test tilts up to ~15 deg (0.26 rad)
        Vec3 tilt_M(0.26 * u(rng), 0.26 * u(rng), 0.0);
        Vec3 u_meas = ie_exp_so3(tilt_M).transpose() * Vec3(0.0, 0.0, 1.0);

        std::vector<Vec3> pts_L(20), pm_before(20);
        for (int k = 0; k < 20; ++k) {
            pts_L[k] = Vec3(30.0 * u(rng), 30.0 * u(rng), 8.0 * u(rng));
            pm_before[k] = ie_point_to_map(s, pts_L[k]);
        }
        Vec3 v_map_before = ie_R_theta(s.theta).transpose() * Vec3(s.vel[0], s.vel[1], s.vel[2]);
        Vec3 g_body_true = s.rot.toRotationMatrix().transpose() * u_meas;

        const double sigma2_init = 1.5e-5;
        Vec3 delta = ie_apply_init_relevel(s, P, u_meas, sigma2_init, false, true);

        for (int k = 0; k < 20; ++k) {
            Vec3 pm_after = ie_point_to_map(s, pts_L[k]);
            max_relevel_pm_err = std::max(max_relevel_pm_err, (pm_after - pm_before[k]).norm());
        }
        Vec3 v_map_after = ie_R_theta(s.theta).transpose() * Vec3(s.vel[0], s.vel[1], s.vel[2]);
        max_relevel_vel_err = std::max(max_relevel_vel_err, (v_map_after - v_map_before).norm());
        Vec3 g_body_pred = s.rot.toRotationMatrix().transpose() * Vec3(0.0, 0.0, 1.0);
        max_relevel_grav_err = std::max(max_relevel_grav_err, (g_body_pred - g_body_true).norm());

        // B1 check: h_x * B == 0 for ALL LiDAR points & normals (both extrinsic_est_en=false and true)
        Eigen::Matrix<double, 23, 2> B = ie_relevel_B(s, false);
        for (int k = 0; k < 20; ++k) {
            Vec3 n_M(u(rng), u(rng), u(rng));
            n_M.normalize();
            Eigen::Matrix<double, 1, 23> hx0 = ie_point_plane_jac(s, pts_L[k], n_M, false, false);
            Eigen::Matrix<double, 1, 23> hx1 = ie_point_plane_jac(s, pts_L[k], n_M, true, false);
            max_b1_hxB_err = std::max(max_b1_hxB_err, (hx0 * B).lpNorm<Eigen::Infinity>());
            max_b1_hxB_err = std::max(max_b1_hxB_err, (hx1 * B).lpNorm<Eigen::Infinity>());
        }
        input_ikfom in0;
        in0.acc = vect3(Vec3(0.0, 0.0, IE_G_MAG));
        in0.gyro = vect3(Vec3::Zero());
        Eigen::Matrix<double, 23, 23> dfdx = df_dx_ie(s, in0);
        max_b1_dfvelB_err = std::max(max_b1_dfvelB_err, (dfdx.block<3, 23>(0, 0) * B).lpNorm<Eigen::Infinity>());

        // Exact F_delta * P * F_delta^T + sigma2_init * B * B^T check + SPD
        Eigen::Matrix<double, 23, 23> F = Eigen::Matrix<double, 23, 23>::Identity();
        F.block<3, 3>(12, 12) = ie_exp_so3(delta);
        F.block<2, 2>(21, 21).setZero();
        Eigen::Matrix<double, 23, 23> P_ref = F * P_before * F.transpose() + sigma2_init * (B * B.transpose());
        max_relevel_P_exact_err = std::max(max_relevel_P_exact_err, rel_err(P, P_ref));

        Eigen::SelfAdjointEigenSolver<Eigen::Matrix<double, 23, 23>> eig(P);
        min_relevel_P_eig = std::min(min_relevel_P_eig, eig.eigenvalues().minCoeff());
    }

    // 7e. Fallback when sum_g < 1e-3 -> delta == 0, still SPD
    {
        state_ie s = make_random_state(rng);
        s.theta = vect2(Vec2::Zero());
        Eigen::Matrix<double, 23, 23> P = 1e-4 * Eigen::Matrix<double, 23, 23>::Identity();
        P(21, 21) = P(22, 22) = 1e-10;
        Vec3 d0 = ie_apply_init_relevel(s, P, Vec3(0.3, -0.2, 0.9), 2e-4, false, false);
        Eigen::SelfAdjointEigenSolver<Eigen::Matrix<double, 23, 23>> eig(P);
        fallback_delta_err = d0.norm() + (eig.eigenvalues().minCoeff() > 0.0 ? 0.0 : 1.0);
    }

    // 7f. B1 PG1-like single-frame LiDAR-only update right after re-leveling
    double b1_roll_sigma_ratio = 0.0;
    double b1_pitch_sigma_ratio = 0.0;
    {
        const double deg2rad = M_PI / 180.0;
        state_ie s;
        s.pos = vect3(Vec3(5.0, 2.0, 0.5));
        s.rot = SO3(Eigen::Quaterniond(ie_exp_so3(Vec3(0.0, 0.0, 0.3))));
        s.offset_R_L_I = SO3(Eigen::Quaterniond::Identity());
        s.offset_T_L_I = vect3(Vec3::Zero());
        s.vel = vect3(Vec3(4.0, 0.2, 0.3));
        s.bg = vect3(Vec3::Zero());
        s.ba = vect3(Vec3::Zero());
        s.theta = vect2(Vec2::Zero());

        Eigen::Matrix<double, 23, 23> P = Eigen::Matrix<double, 23, 23>::Zero();
        P.diagonal() << 1e-5, 1e-5, 1e-5,
                        1e-9, 1e-9, 1e-9,
                        1e-5, 1e-5, 1e-5,
                        1e-5, 1e-5, 1e-5,
                        1e-3, 1e-3, 1e-3,
                        1e-7, 1e-7, 1e-7,
                        2.5e-5, 2.5e-5, 2.5e-5,
                        1e-10, 1e-10;
        Vec3 tilt_pg1(0.0281 * deg2rad, 2.6311 * deg2rad, 0.0);
        Vec3 u_meas = ie_exp_so3(tilt_pg1).transpose() * Vec3(0.0, 0.0, 1.0);
        const double sig_init = 0.2164 * deg2rad;
        ie_apply_init_relevel(s, P, u_meas, sig_init * sig_init, false, true);

        const double s_roll_pre = std::sqrt(P(3, 3));
        const double s_pitch_pre = std::sqrt(P(4, 4));

        g_use_grav = false;
        g_pts_L.clear(); g_n_M.clear(); g_d_plane.clear();
        for (int i = 0; i < 200; ++i) {
            Vec3 pL(20.0 * u(rng), 20.0 * u(rng), 5.0 * u(rng));
            Vec3 nM(u(rng), u(rng), u(rng)); nM.normalize();
            Vec3 pm = ie_point_to_map(s, pL);
            g_pts_L.push_back(pL);
            g_n_M.push_back(nM);
            g_d_plane.push_back(-nM.dot(pm));
        }
        double epsi[23];
        std::fill(epsi, epsi + 23, 1e-6);
        esekfom::esekf<state_ie, 14, input_ikfom> kf;
        kf.init_dyn_share(get_f_ie, df_dx_ie, df_dw_ie, test_h_share, 3, epsi);
        kf.change_x(s);
        kf.change_P(P);
        double st = 0.0;
        kf.update_iterated_dyn_share_ie(0.001, st);
        const auto P_post = kf.get_P();
        b1_roll_sigma_ratio = std::sqrt(P_post(3, 3)) / s_roll_pre;
        b1_pitch_sigma_ratio = std::sqrt(P_post(4, 4)) / s_pitch_pre;
    }

    // 8. IE-3 B3 check: P(rot, ba) builds naturally under Q_ba=0, H_ba=0 without P overwrite
    double b3_P_rot_ba_norm = 0.0;
    double b3_P_min_eig = 0.0;
    double b3_sigma_ba_ratio = 0.0;
    {
        state_ie s0;
        s0.rot = SO3(Eigen::Quaterniond::Identity());
        s0.pos = vect3(Vec3::Zero());
        s0.vel = vect3(Vec3::Zero());
        s0.bg = vect3(Vec3::Zero());
        s0.ba = vect3(Vec3::Zero());
        s0.theta = vect2(Vec2::Zero());
        s0.offset_R_L_I = SO3(Eigen::Quaterniond::Identity());
        s0.offset_T_L_I = vect3(Vec3::Zero());

        const double deg2rad = M_PI / 180.0;
        const double s_ba0 = 5.196 * 9.81e-3;
        Eigen::Matrix<double, 23, 23> P0 = Eigen::Matrix<double, 23, 23>::Zero();
        P0.diagonal() << 1e-4, 1e-4, 1e-4,
                         std::pow(2.0 * deg2rad, 2), std::pow(2.0 * deg2rad, 2), 1e-4,
                         1e-5, 1e-5, 1e-5,
                         1e-5, 1e-5, 1e-5,
                         4.0, 4.0, 4.0,
                         1e-10, 1e-10, 1e-10,
                         s_ba0 * s_ba0, s_ba0 * s_ba0, s_ba0 * s_ba0,
                         std::pow(2.0 * deg2rad, 2), std::pow(2.0 * deg2rad, 2);

        double epsi[23];
        std::fill(epsi, epsi + 23, 1e-6);
        esekfom::esekf<state_ie, 14, input_ikfom> kf;
        kf.init_dyn_share(get_f_ie, df_dx_ie, df_dw_ie, test_h_share, 1, epsi);
        kf.change_x(s0);
        kf.change_P(P0);

        g_pts_L.clear(); g_n_M.clear(); g_d_plane.clear();
        for (int i = 0; i < 60; ++i) {
            Vec3 pL(15.0 * u(rng), 15.0 * u(rng), 4.0 * u(rng));
            Vec3 nM(u(rng), u(rng), u(rng)); nM.normalize();
            Vec3 pm = ie_point_to_map(s0, pL);
            g_pts_L.push_back(pL);
            g_n_M.push_back(nM);
            g_d_plane.push_back(-nM.dot(pm));
        }
        g_H_ba_k = Mat3::Identity();
        g_z_grav = Vec3(0.0, 0.0, IE_G_MAG);
        g_W_g = Eigen::DiagonalMatrix<double, 3>(std::sqrt(0.001 / 0.02), std::sqrt(0.001 / 0.02), std::sqrt(0.001 / 0.09));
        g_use_grav = true;
        g_ba_frozen = true;

        input_ikfom in;
        in.acc = vect3(Vec3(0.0, 0.0, IE_G_MAG));
        in.gyro = vect3(Vec3::Zero());
        double dt = 0.004;
        Eigen::Matrix<double, 14, 14> Q = Eigen::Matrix<double, 14, 14>::Zero();
        Q.block<3,3>(0,0) = (5.2885e-9 / dt) * Mat3::Identity();
        Q.block<3,3>(3,3) = (0.25 / dt) * Mat3::Identity();

        for (int scan = 0; scan < 40; ++scan) {
            for (int k = 0; k < 25; ++k) kf.predict_ie(dt, Q, in);
            double st = 0.0;
            kf.update_iterated_dyn_share_ie(0.001, st);
        }
        const auto P_end = kf.get_P();
        b3_P_rot_ba_norm = P_end.block<3, 3>(3, 18).norm();
        b3_sigma_ba_ratio = std::sqrt(P_end(18, 18)) / s_ba0;
        Eigen::SelfAdjointEigenSolver<Eigen::Matrix<double, 23, 23>> eig(P_end);
        b3_P_min_eig = eig.eigenvalues().minCoeff();
    }

    printf("{\"df_dx_rel_err\": %.12e, \"df_dw_rel_err\": %.12e, \"p2p_full_rel_err\": %.12e, \"p2p_rot_rel_err\": %.12e, \"p2p_theta_rel_err\": %.12e, \"grav_rot_rel_err\": %.12e, \"grav_ba_rel_err\": %.12e, \"q_rate_rel_err\": %.12e, \"update_dx_rel_err\": %.12e, \"update_P_rel_err\": %.12e, \"rot_transport_rel_err\": %.12e, \"relevel_pm_max_err\": %.12e, \"relevel_vel_max_err\": %.12e, \"relevel_grav_max_err\": %.12e, \"relevel_P_exact_rel_err\": %.12e, \"relevel_P_min_eig\": %.12e, \"sigma2_formula_err\": %.12e, \"fallback_delta_err\": %.12e, \"b1_hxB_max_err\": %.12e, \"b1_dfvelB_max_err\": %.12e, \"b1_roll_sigma_ratio\": %.12e, \"b1_pitch_sigma_ratio\": %.12e, \"b3_P_rot_ba_norm\": %.12e, \"b3_sigma_ba_ratio\": %.12e, \"b3_P_min_eig\": %.12e}\n",
           max_err_df_dx, max_err_df_dw, max_err_p2p_full, max_err_p2p_rot, max_err_p2p_theta,
           max_err_grav_rot, max_err_grav_ba, q_rate_rel_err, update_dx_err, update_P_err, rot_transport_err,
           max_relevel_pm_err, max_relevel_vel_err, max_relevel_grav_err,
           max_relevel_P_exact_err, min_relevel_P_eig, sigma2_formula_err, fallback_delta_err,
           max_b1_hxB_err, max_b1_dfvelB_err, b1_roll_sigma_ratio, b1_pitch_sigma_ratio,
           b3_P_rot_ba_norm, b3_sigma_ba_ratio, b3_P_min_eig);
    return 0;
}
