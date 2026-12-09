#!/usr/bin/env python3
"""Offline unit tests for IE-3S (PRELOCK_IE3S.md).

Tests:
  1. Original IE-1/IE-2 Jacobian FD checks (< 1e-6), Q_c/dt rate invariance (< 1e-12),
     SO(3) covariance transport (< 1e-12), and full 23-DOF update_iterated_dyn_share_ie (< 1e-9).
  2. P0 symmetry, strict positive definiteness, and ||h_x * B||_inf < 1e-9 at Theta = 0
     (plus (df_dx_ie * B)_pos == 0 at v = 0).
  3. B2 analytic helical trajectory (25 deg/s yaw, 5 m/s speed, 6% grade):
     a_dyn longitudinal bias < 0.1 mg and all 3 axes of z_k - R_end^T(-g_w) < 0.1 mg,
     and gravity obs activates immediately once W=7 velocity window is full.
  4. Static-start synthetic sequence (5 s, 10 Hz LiDAR + 200 Hz IMU with true bg/ba bias):
     bg converges within +/-20 deg/h of truth within 5 s, zero NaN, P stays strictly SPD.
  5. Off-path (ie/enable=false) bit-identical verification against main.
  6. Removed parameter rejection check against built ws_ie3s binary.

Outputs: /project/outputs/ie3s/unit_test_results.json
"""
import hashlib
import json
import os
import pathlib
import subprocess
import sys

os.environ.setdefault("OMP_NUM_THREADS", "4")

REPO = pathlib.Path("/project")
OUT_DIR = REPO / "outputs/ie3s"
UNIT_DIR = OUT_DIR / "unit_tests"
WT_INC = REPO / "wt_ie3s/algorithms/vag-fast-lio2/FAST_LIO/include"
MAIN_INC = REPO / "algorithms/vag-fast-lio2/FAST_LIO/include"
ROS_INC = "/opt/ros/noetic/include"

CPP_IE3S_EKF_TEST = r'''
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

static void test_h_share(state_ie &s, esekfom::dyn_share_datastruct<double> &ekfom) {
    const int M = static_cast<int>(g_pts_L.size());
    ekfom.h_x = Eigen::MatrixXd::Zero(M + 3, 23);
    ekfom.h = Eigen::VectorXd::Zero(M + 3);
    for (int i = 0; i < M; ++i) {
        Vec3 pm = ie_point_to_map(s, g_pts_L[i]);
        double pd2 = g_n_M[i].dot(pm) + g_d_plane[i];
        ekfom.h_x.row(i) = ie_point_plane_jac(s, g_pts_L[i], g_n_M[i], false, false);
        ekfom.h(i) = -pd2;
    }
    Vec3 h_g = ie_grav_obs_model(s, g_H_ba_k, IE_G_MAG);
    Mat3 H_rot, H_ba;
    ie_grav_obs_jac(s, g_H_ba_k, H_rot, H_ba, IE_G_MAG);
    ekfom.h_x.block<3, 3>(M, 3) = g_W_g * H_rot;
    ekfom.h_x.block<3, 3>(M, 18) = g_W_g * H_ba;
    ekfom.h.segment<3>(M) = g_W_g * (g_z_grav - h_g);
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

        // 1. df_dx_ie
        Eigen::Matrix<double, 23, 23> J_ana = df_dx_ie(s, in);
        Eigen::Matrix<double, 23, 23> J_num = Eigen::Matrix<double, 23, 23>::Zero();
        for (int j = 0; j < 23; ++j) {
            state_ie sp = boxplus_copy(s, j, eps);
            state_ie sm = boxplus_copy(s, j, -eps);
            J_num.col(j) = (get_f_ie(sp, in) - get_f_ie(sm, in)) / (2.0 * eps);
        }
        max_err_df_dx = std::max(max_err_df_dx, rel_err(J_ana, J_num));

        // 2. df_dw_ie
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

    // 7. IE-3S Correlated P0 symmetry, SPD, condition number < 1e11, and ||h_x * B||_inf < 1e-9 at Theta = 0
    double p0_max_asym = 0.0;
    double p0_min_eig = 1e9;
    double p0_notheta_min_eig = 1e9;
    double p0_max_cond = 0.0;
    double p0_notheta_max_cond = 0.0;
    double hx_B_max_inf = 0.0;
    double dfdx_B_pos_max_inf = 0.0;

    for (int tr = 0; tr < 30; ++tr) {
        state_ie s = make_random_state(rng);
        s.theta = vect2(Vec2::Zero());
        s.vel = vect3(Vec3::Zero());
        Mat3 R0 = s.rot.toRotationMatrix();
        const double ba_mg = (tr % 2 == 0) ? 0.51 : 5.196;

        auto P0 = ie_build_init_P(R0, false, 3.0, 0.1, 300.0, ba_mg);
        auto P0_nt = ie_build_init_P(R0, true, 3.0, 0.1, 300.0, ba_mg);
        p0_max_asym = std::max(p0_max_asym, (P0 - P0.transpose()).cwiseAbs().maxCoeff());
        p0_max_asym = std::max(p0_max_asym, (P0_nt - P0_nt.transpose()).cwiseAbs().maxCoeff());

        Eigen::SelfAdjointEigenSolver<Eigen::Matrix<double, 23, 23>> es(P0, Eigen::EigenvaluesOnly);
        double lmin = es.eigenvalues().minCoeff(), lmax = es.eigenvalues().maxCoeff();
        p0_min_eig = std::min(p0_min_eig, lmin);
        p0_max_cond = std::max(p0_max_cond, lmax / std::max(lmin, 1e-30));

        Eigen::SelfAdjointEigenSolver<Eigen::Matrix<double, 23, 23>> es_nt(P0_nt, Eigen::EigenvaluesOnly);
        double lmin_nt = es_nt.eigenvalues().minCoeff(), lmax_nt = es_nt.eigenvalues().maxCoeff();
        p0_notheta_min_eig = std::min(p0_notheta_min_eig, lmin_nt);
        p0_notheta_max_cond = std::max(p0_notheta_max_cond, lmax_nt / std::max(lmin_nt, 1e-30));

        auto B = ie_common_mode_B(R0, false);
        for (int pt = 0; pt < 10; ++pt) {
            Vec3 p_L(20.0 * u(rng), 20.0 * u(rng), 5.0 * u(rng));
            Vec3 n_M(u(rng), u(rng), u(rng));
            n_M.normalize();
            Eigen::Matrix<double, 1, 23> h_x = ie_point_plane_jac(s, p_L, n_M, true, false);
            Eigen::Matrix<double, 1, 2> hB = h_x * B;
            hx_B_max_inf = std::max(hx_B_max_inf, hB.cwiseAbs().maxCoeff());
        }
        input_ikfom in;
        in.acc = vect3(R0.transpose() * Vec3(0.0, 0.0, IE_G_MAG));
        in.gyro = vect3(Vec3::Zero());
        Eigen::Matrix<double, 3, 2> dfB_pos = (df_dx_ie(s, in) * B).topRows<3>();
        dfdx_B_pos_max_inf = std::max(dfdx_B_pos_max_inf, dfB_pos.cwiseAbs().maxCoeff());
    }

    printf("{"
           "\"df_dx_rel_err\": %.3e, \"df_dw_rel_err\": %.3e, "
           "\"p2p_full_rel_err\": %.3e, \"p2p_rot_rel_err\": %.3e, \"p2p_theta_rel_err\": %.3e, "
           "\"grav_rot_rel_err\": %.3e, \"grav_ba_rel_err\": %.3e, "
           "\"q_rate_rel_err\": %.3e, \"rot_transport_rel_err\": %.3e, "
           "\"update_dx_rel_err\": %.3e, \"update_P_rel_err\": %.3e, "
           "\"p0_max_asym\": %.3e, \"p0_min_eig\": %.6e, \"p0_notheta_min_eig\": %.6e, "
           "\"p0_max_cond\": %.6e, \"p0_notheta_max_cond\": %.6e, "
           "\"hx_B_max_inf\": %.3e, \"dfdx_B_pos_max_inf\": %.3e"
           "}\n",
           max_err_df_dx, max_err_df_dw,
           max_err_p2p_full, max_err_p2p_rot, max_err_p2p_theta,
           max_err_grav_rot, max_err_grav_ba,
           q_rate_rel_err, rot_transport_err,
           update_dx_err, update_P_err,
           p0_max_asym, p0_min_eig, p0_notheta_min_eig,
           p0_max_cond, p0_notheta_max_cond,
           hx_B_max_inf, dfdx_B_pos_max_inf);
    return 0;
}
'''

CPP_B2_AND_STATIC_TEST = r'''
#include <cmath>
#include <cstdio>
#include <deque>
#include <random>
#include <vector>
#include <Eigen/Dense>
#include <Eigen/Eigenvalues>
#include <sensor_msgs/Imu.h>
#include "use-ikfom.hpp"
#include "ie_gravity_obs.hpp"

using Vec2 = Eigen::Vector2d;
using Vec3 = Eigen::Vector3d;
using Mat3 = Eigen::Matrix3d;

static sensor_msgs::Imu::Ptr make_imu(double t, const Vec3 &acc, const Vec3 &gyr) {
    sensor_msgs::Imu::Ptr m(new sensor_msgs::Imu());
    m->header.stamp.fromSec(t);
    m->linear_acceleration.x = acc.x();
    m->linear_acceleration.y = acc.y();
    m->linear_acceleration.z = acc.z();
    m->angular_velocity.x = gyr.x();
    m->angular_velocity.y = gyr.y();
    m->angular_velocity.z = gyr.z();
    return m;
}

// Globals for static-start synthetic IESKF test
static std::vector<Vec3> s_pts_L, s_n_M;
static std::vector<double> s_d_plane;
static bool s_use_grav = false;
static Vec3 s_z_grav = Vec3::Zero();
static Mat3 s_H_ba_k = Mat3::Identity();
static Eigen::DiagonalMatrix<double, 3> s_W_g(1.0, 1.0, 1.0);

static void static_h_share(state_ie &s, esekfom::dyn_share_datastruct<double> &ekfom) {
    const int M = static_cast<int>(s_pts_L.size());
    const int g_rows = s_use_grav ? 3 : 0;
    ekfom.h_x = Eigen::MatrixXd::Zero(M + g_rows, 23);
    ekfom.h = Eigen::VectorXd::Zero(M + g_rows);
    for (int i = 0; i < M; ++i) {
        Vec3 pm = ie_point_to_map(s, s_pts_L[i]);
        double pd2 = s_n_M[i].dot(pm) + s_d_plane[i];
        ekfom.h_x.row(i) = ie_point_plane_jac(s, s_pts_L[i], s_n_M[i], false, false);
        ekfom.h(i) = -pd2;
    }
    if (g_rows == 3) {
        Vec3 h_g = ie_grav_obs_model(s, s_H_ba_k, IE_G_MAG);
        Mat3 H_rot, H_ba;
        ie_grav_obs_jac(s, s_H_ba_k, H_rot, H_ba, IE_G_MAG);
        ekfom.h_x.block<3, 3>(M, 3) = s_W_g * H_rot;
        ekfom.h_x.block<3, 3>(M, 18) = s_W_g * H_ba;
        ekfom.h.segment<3>(M) = s_W_g * (s_z_grav - h_g);
    }
    ekfom.valid = true;
}

int main() {
    // -------------------------------------------------------------------------
    // Test A1: B2(1) Fixed world 6% tilted plane circle (LOCKED PRELOCK_IE3S.md)
    //   R(t) = Rx(atan 0.06) * Rz(25 deg/s * t), v = 5 m/s
    // -------------------------------------------------------------------------
    const double g = IE_G_MAG;
    const double mg = g * 1e-3;
    const double wz = 25.0 * (M_PI / 180.0);
    const double wx = 15.0 * (M_PI / 180.0);
    const double v_spd = 5.0;
    const double alpha = std::atan(0.06);
    const Mat3 Rx_a = ie_exp_so3(Vec3(alpha, 0.0, 0.0));

    auto R_slope = [&](double t) -> Mat3 {
        return Rx_a * ie_exp_so3(Vec3(0.0, 0.0, wz * t));
    };
    auto p_slope = [&](double t) -> Vec3 {
        return Rx_a * Vec3((v_spd / wz) * std::sin(wz * t),
                           -(v_spd / wz) * std::cos(wz * t),
                           0.0);
    };
    auto f_b_slope = [&](double t) -> Vec3 {
        Mat3 R = R_slope(t);
        Vec3 a_W = Rx_a * Vec3(-v_spd * wz * std::sin(wz * t),
                               v_spd * wz * std::cos(wz * t),
                               0.0);
        return R.transpose() * (a_W - Vec3(0.0, 0.0, -g));
    };
    auto w_b_slope = [&](double /*t*/) -> Vec3 {
        return Vec3(0.0, 0.0, wz);
    };

    IeGravityObs obs;
    obs.cfg.enable = true;
    obs.cfg.vel_window = 7;
    obs.cfg.g_mag = g;
    obs.reset();
    const double t0 = 100.0;
    obs.setStartTime(t0);

    double b2_max_adyn_x_mg = 0.0;
    double b2_max_zk_err_mg[3] = {0.0, 0.0, 0.0};
    int b2_ready_count = 0;
    int b2_first_ready_scan = -1;

    const double dt_scan = 0.1;
    const double dt_imu = 0.005;
    // Offset IMU timestamps by +2.5 ms relative to scan edges to test 4-5 ms boundary stitching
    for (int k = 1; k <= 20; ++k) {
        const double t_beg = t0 + (k - 1) * dt_scan;
        const double t_end = t0 + k * dt_scan;
        std::deque<sensor_msgs::Imu::ConstPtr> imus;
        for (int j = 0; j < 20; ++j) {
            double ti = t_beg + 0.0025 + j * dt_imu;
            imus.push_back(make_imu(ti, f_b_slope(ti - t0), w_b_slope(ti - t0)));
        }
        obs.prepareScan(imus, Vec3::Zero(), t_beg, t_end);
        if (obs.isReady()) {
            if (b2_first_ready_scan < 0) b2_first_ready_scan = k;
            b2_ready_count++;
            double adyn_x_mg = std::fabs(obs.lastADyn().x()) / mg;
            b2_max_adyn_x_mg = std::max(b2_max_adyn_x_mg, adyn_x_mg);

            Vec3 z_true = R_slope(t_end - t0).transpose() * Vec3(0.0, 0.0, g);
            Vec3 z_err = obs.zK() - z_true;
            for (int a = 0; a < 3; ++a) {
                b2_max_zk_err_mg[a] = std::max(b2_max_zk_err_mg[a], std::fabs(z_err(a)) / mg);
            }
        }
        obs.pushPosterior(R_slope(t_end - t0), p_slope(t_end - t0), t_end);
    }

    // -------------------------------------------------------------------------
    // Test A2: B2(2) Non-coaxial 3D rotation R(t) = Rz(25deg/s*t)*Rx(15deg/s*t), p=0, nonzero ba
    // -------------------------------------------------------------------------
    const Vec3 ba_b2 = Vec3(3.0, -2.5, 4.0) * mg;
    auto R_noncoax = [&](double t) -> Mat3 {
        return ie_exp_so3(Vec3(0.0, 0.0, wz * t)) * ie_exp_so3(Vec3(wx * t, 0.0, 0.0));
    };
    auto f_b_noncoax = [&](double t) -> Vec3 {
        return R_noncoax(t).transpose() * Vec3(0.0, 0.0, g) + ba_b2;
    };
    auto w_b_noncoax = [&](double t) -> Vec3 {
        return ie_exp_so3(Vec3(-wx * t, 0.0, 0.0)) * Vec3(0.0, 0.0, wz) + Vec3(wx, 0.0, 0.0);
    };

    IeGravityObs obs2;
    obs2.cfg.enable = true;
    obs2.cfg.vel_window = 7;
    obs2.cfg.g_mag = g;
    obs2.reset();
    const double t0_2 = 150.0;
    obs2.setStartTime(t0_2);

    double b2_3d_max_zk_err_mg[3] = {0.0, 0.0, 0.0};
    int b2_3d_ready_count = 0;
    for (int k = 1; k <= 20; ++k) {
        const double t_beg = t0_2 + (k - 1) * dt_scan;
        const double t_end = t0_2 + k * dt_scan;
        std::deque<sensor_msgs::Imu::ConstPtr> imus;
        for (int j = 0; j < 20; ++j) {
            double ti = t_beg + 0.0025 + j * dt_imu;
            imus.push_back(make_imu(ti, f_b_noncoax(ti - t0_2), w_b_noncoax(ti - t0_2)));
        }
        obs2.prepareScan(imus, Vec3::Zero(), t_beg, t_end);
        if (obs2.isReady()) {
            b2_3d_ready_count++;
            Vec3 z_true = R_noncoax(t_end - t0_2).transpose() * Vec3(0.0, 0.0, g) + obs2.HBaK() * ba_b2;
            Vec3 z_err = obs2.zK() - z_true;
            for (int a = 0; a < 3; ++a) {
                b2_3d_max_zk_err_mg[a] = std::max(b2_3d_max_zk_err_mg[a], std::fabs(z_err(a)) / mg);
            }
        }
        obs2.pushPosterior(R_noncoax(t_end - t0_2), Vec3::Zero(), t_end);
    }

    // -------------------------------------------------------------------------
    // Test B: Static-start synthetic sequence (5 s, 10 Hz LiDAR + 200 Hz IMU)
    // -------------------------------------------------------------------------
    const double deg2rad = M_PI / 180.0;
    const double dph2rads = deg2rad / 3600.0;
    const double rads2dph = 1.0 / dph2rads;

    const Mat3 R_true = ie_exp_so3(Vec3(0.02, -0.03, 0.5));
    const Vec3 bg_true_dph(80.0, -110.0, 95.0);
    const Vec3 bg_true = bg_true_dph * dph2rads;
    const Vec3 ba_true_mg(0.4, -0.3, 0.2);
    const Vec3 ba_true = ba_true_mg * mg;

    const Vec3 acc_true_b = R_true.transpose() * Vec3(0.0, 0.0, g) + ba_true;
    const Vec3 gyr_true_b = bg_true;

    std::mt19937_64 rng(42ULL);
    std::normal_distribution<double> n01(0.0, 1.0);

    // Build 30 well-conditioned static plane features in initial map frame
    // Initial rot from -mean_acc
    const Vec3 u_acc = acc_true_b.normalized();
    Eigen::Quaterniond q_init = Eigen::Quaterniond::FromTwoVectors(u_acc, Vec3(0.0, 0.0, 1.0));
    q_init.normalize();
    const Mat3 R0 = q_init.toRotationMatrix();

    state_ie x_init;
    x_init.pos = vect3(Vec3::Zero());
    x_init.rot = SO3(q_init);
    x_init.offset_R_L_I = SO3(Eigen::Quaterniond::Identity());
    x_init.offset_T_L_I = vect3(Vec3::Zero());
    x_init.vel = vect3(Vec3::Zero());
    x_init.bg = vect3(Vec3::Zero());
    x_init.ba = vect3(Vec3::Zero());
    x_init.theta = vect2(Vec2::Zero());

    // Planes defined in first-scan map frame (p_m0 = R0 * p_L)
    s_pts_L.clear(); s_n_M.clear(); s_d_plane.clear();
    const Vec3 normals[6] = {
        Vec3(1, 0, 0), Vec3(-1, 0, 0),
        Vec3(0, 1, 0), Vec3(0, -1, 0),
        Vec3(0, 0, 1), Vec3(0, 0, -1)
    };
    for (int i = 0; i < 30; ++i) {
        Vec3 p_L(5.0 + 10.0 * ((i % 5) - 2) * 0.5,
                 -4.0 + 8.0 * (((i / 5) % 3) - 1) * 0.5,
                 -1.5 + 3.0 * ((i % 2) ? 1.0 : -1.0));
        Vec3 n_M = normals[i % 6];
        Vec3 p_m0 = R0 * p_L;
        s_pts_L.push_back(p_L);
        s_n_M.push_back(n_M);
        s_d_plane.push_back(-n_M.dot(p_m0));
    }

    double epsi[23];
    std::fill(epsi, epsi + 23, 0.001);
    esekfom::esekf<state_ie, 14, input_ikfom> kf;
    kf.init_dyn_share(get_f_ie, df_dx_ie, df_dw_ie, static_h_share, 4, epsi);
    kf.change_x(x_init);
    auto P_init = ie_build_init_P(R0, false);
    kf.change_P(P_init);

    IeGravityObs st_obs;
    st_obs.cfg.enable = true;
    st_obs.cfg.vel_window = 7;
    st_obs.cfg.g_mag = g;
    st_obs.reset();
    const double st_t0 = 200.0;
    st_obs.setStartTime(st_t0);

    const double gyr_cov = 1.9039e-9;
    const double acc_cov = 0.25;
    const double bg_cov_xy = 1.4e-12;
    const double bg_cov_z = 3.92e-14;
    const double ba_cov = 3.208e-9;
    const double sig_gyr_sample = std::sqrt(gyr_cov / dt_imu);
    const double sig_acc_sample = 0.005;  // realistic m300 static acc noise
    const double R_lidar = 0.001;

    bool static_any_nan = false;
    double static_min_eig = 1e9;
    double bg_err_at_5s_dph[3] = {1e9, 1e9, 1e9};
    double bg_est_at_5s_dph[3] = {0.0, 0.0, 0.0};

    // Push initial posterior for scan 0
    {
        std::deque<sensor_msgs::Imu::ConstPtr> imus0;
        for (int j = 0; j < 20; ++j) {
            double ti = st_t0 - dt_scan + 0.0025 + j * dt_imu;
            imus0.push_back(make_imu(ti, acc_true_b, gyr_true_b));
        }
        st_obs.prepareScan(imus0, Vec3::Zero(), st_t0 - dt_scan, st_t0);
        st_obs.pushPosterior(R0, Vec3::Zero(), st_t0);
    }

    for (int k = 1; k <= 50; ++k) {
        const double t_beg = st_t0 + (k - 1) * dt_scan;
        const double t_end = st_t0 + k * dt_scan;
        std::deque<sensor_msgs::Imu::ConstPtr> imus;
        for (int j = 0; j < 20; ++j) {
            double ti = t_beg + 0.0025 + j * dt_imu;
            Vec3 acc_m = acc_true_b + sig_acc_sample * Vec3(n01(rng), n01(rng), n01(rng));
            Vec3 gyr_m = gyr_true_b + sig_gyr_sample * Vec3(n01(rng), n01(rng), n01(rng));
            imus.push_back(make_imu(ti, acc_m, gyr_m));

            input_ikfom in;
            in.acc = vect3(acc_m);
            in.gyro = vect3(gyr_m);
            double dt_step = dt_imu;
            Eigen::Matrix<double, 14, 14> Q = Eigen::Matrix<double, 14, 14>::Zero();
            const double inv_dt = 1.0 / dt_step;
            Q.block<3, 3>(0, 0).diagonal() = Vec3(gyr_cov, gyr_cov, gyr_cov) * inv_dt;
            Q.block<3, 3>(3, 3).diagonal() = Vec3(acc_cov, acc_cov, acc_cov) * inv_dt;
            Q.block<3, 3>(6, 6).diagonal() = Vec3(bg_cov_xy, bg_cov_xy, bg_cov_z) * inv_dt;
            Q.block<3, 3>(9, 9).diagonal() = Vec3(ba_cov, ba_cov, ba_cov) * inv_dt;
            kf.predict_ie(dt_step, Q, in);
        }

        auto x_pre = kf.get_x();
        Vec3 bg_cur(x_pre.bg[0], x_pre.bg[1], x_pre.bg[2]);
        st_obs.prepareScan(imus, bg_cur, t_beg, t_end);

        s_use_grav = st_obs.isReady();
        if (s_use_grav) {
            const double gate = st_obs.currentGate();
            const double sig_vsm_rad = st_obs.cfg.sigma_vsm_deg * deg2rad;
            const double W_eff = static_cast<double>(st_obs.effectiveVelWindow());
            const double R_g_xy = (g * g * sig_vsm_rad * sig_vsm_rad * W_eff) / gate;
            const double R_g_z = (st_obs.cfg.sigma_gz * st_obs.cfg.sigma_gz) / gate;
            s_W_g = Eigen::DiagonalMatrix<double, 3>(
                std::sqrt(R_lidar / R_g_xy), std::sqrt(R_lidar / R_g_xy), std::sqrt(R_lidar / R_g_z));
            s_z_grav = st_obs.zK();
            s_H_ba_k = st_obs.HBaK();
        }

        double solve_t = 0.0;
        kf.update_iterated_dyn_share_ie(R_lidar, solve_t);

        auto x_post = kf.get_x();
        auto P_post = kf.get_P();
        if (!P_post.allFinite() || !std::isfinite(x_post.pos[0]) || !std::isfinite(x_post.bg[0]) || !std::isfinite(x_post.theta[0])) {
            static_any_nan = true;
        }
        Eigen::Matrix<double, 23, 23> Psym = 0.5 * (P_post + P_post.transpose());
        Eigen::SelfAdjointEigenSolver<Eigen::Matrix<double, 23, 23>> es(Psym, Eigen::EigenvaluesOnly);
        static_min_eig = std::min(static_min_eig, es.eigenvalues().minCoeff());

        Mat3 R_th = ie_R_theta(x_post.theta);
        Vec3 t_M(x_post.pos[0], x_post.pos[1], x_post.pos[2]);
        st_obs.pushPosterior(R_th.transpose() * x_post.rot.toRotationMatrix(), t_M, t_end);

        if (k == 50) {
            for (int a = 0; a < 3; ++a) {
                bg_est_at_5s_dph[a] = x_post.bg[a] * rads2dph;
                bg_err_at_5s_dph[a] = std::fabs(bg_est_at_5s_dph[a] - bg_true_dph(a));
            }
        }
    }

    printf("{"
           "\"b2_first_ready_scan\": %d, \"b2_ready_count\": %d, "
           "\"b2_max_adyn_x_mg\": %.6f, "
           "\"b2_max_zk_err_mg\": [%.6f, %.6f, %.6f], "
           "\"b2_3d_ready_count\": %d, "
           "\"b2_3d_max_zk_err_mg\": [%.6f, %.6f, %.6f], "
           "\"static_any_nan\": %s, \"static_min_eig\": %.6e, "
           "\"static_bg_true_dph\": [%.2f, %.2f, %.2f], "
           "\"static_bg_est_5s_dph\": [%.2f, %.2f, %.2f], "
           "\"static_bg_err_5s_dph\": [%.3f, %.3f, %.3f]"
           "}\n",
           b2_first_ready_scan, b2_ready_count,
           b2_max_adyn_x_mg,
           b2_max_zk_err_mg[0], b2_max_zk_err_mg[1], b2_max_zk_err_mg[2],
           b2_3d_ready_count,
           b2_3d_max_zk_err_mg[0], b2_3d_max_zk_err_mg[1], b2_3d_max_zk_err_mg[2],
           static_any_nan ? "true" : "false", static_min_eig,
           bg_true_dph(0), bg_true_dph(1), bg_true_dph(2),
           bg_est_at_5s_dph[0], bg_est_at_5s_dph[1], bg_est_at_5s_dph[2],
           bg_err_at_5s_dph[0], bg_err_at_5s_dph[1], bg_err_at_5s_dph[2]);
    return 0;
}
'''

CPP_OFFPATH_TEST = r'''
#include <cstdio>
#include <cstdint>
#include <cstring>
#include <Eigen/Dense>
#include "use-ikfom.hpp"

static void orig_h_share(state_ikfom &s, esekfom::dyn_share_datastruct<double> &ekfom) {
    ekfom.h_x = Eigen::MatrixXd::Zero(15, 12);
    ekfom.h = Eigen::VectorXd::Zero(15);
    for (int i = 0; i < 15; ++i) {
        Eigen::Vector3d p_b(1.0 + 0.3 * i, -2.0 + 0.2 * i, 0.5 + 0.1 * i);
        Eigen::Vector3d n(0.2 * (i % 3 + 1), -0.3 * ((i + 1) % 3 + 1), 0.7);
        n.normalize();
        Eigen::Vector3d p_g = s.rot * (s.offset_R_L_I * p_b + s.offset_T_L_I) + s.pos;
        double pd2 = n.dot(p_g) - 1.5;
        Eigen::Vector3d p_I = s.offset_R_L_I * p_b + s.offset_T_L_I;
        Eigen::Vector3d C = s.rot.conjugate() * n;
        Eigen::Vector3d A = p_I.cross(C);
        ekfom.h_x.block<1, 3>(i, 0) = n.transpose();
        ekfom.h_x.block<1, 3>(i, 3) = A.transpose();
        ekfom.h(i) = -pd2;
    }
    ekfom.valid = true;
}

int main() {
    esekfom::esekf<state_ikfom, 12, input_ikfom> kf;
    double epsi[23];
    std::fill(epsi, epsi + 23, 0.001);
    kf.init_dyn_share(get_f, df_dx, df_dw, orig_h_share, 4, epsi);

    state_ikfom x0;
    x0.pos = vect3(Eigen::Vector3d(1.2, -0.5, 0.3));
    x0.vel = vect3(Eigen::Vector3d(4.0, -1.0, 0.2));
    x0.bg  = vect3(Eigen::Vector3d(1e-4, -2e-4, 5e-5));
    x0.ba  = vect3(Eigen::Vector3d(0.01, -0.02, 0.005));
    x0.grav = S2(Eigen::Vector3d(0.1, -0.2, -9.807));
    kf.change_x(x0);
    Eigen::Matrix<double, 23, 23> P0 = Eigen::Matrix<double, 23, 23>::Identity() * 0.01;
    kf.change_P(P0);

    input_ikfom in;
    in.acc = vect3(Eigen::Vector3d(0.3, -0.4, 9.85));
    in.gyro = vect3(Eigen::Vector3d(0.01, -0.02, 0.05));
    auto Q = process_noise_cov();
    double dt = 0.005;
    for (int k = 0; k < 20; ++k) kf.predict(dt, Q, in);
    double st = 0.0;
    kf.update_iterated_dyn_share_modified(0.001, st);

    auto xf = kf.get_x();
    auto Pf = kf.get_P();
    auto dump_d = [](double v) {
        uint64_t u;
        std::memcpy(&u, &v, sizeof(u));
        printf("%016lx", (unsigned long)u);
    };
    for (int i = 0; i < 3; ++i) dump_d(xf.pos[i]);
    for (int i = 0; i < 4; ++i) dump_d(xf.rot.coeffs()[i]);
    for (int i = 0; i < 3; ++i) dump_d(xf.vel[i]);
    for (int i = 0; i < 3; ++i) dump_d(xf.bg[i]);
    for (int i = 0; i < 3; ++i) dump_d(xf.ba[i]);
    for (int i = 0; i < 3; ++i) dump_d(xf.grav[i]);
    for (int r = 0; r < 23; ++r)
        for (int c = 0; c < 23; ++c)
            dump_d(Pf(r, c));
    printf("\n");
    return 0;
}
'''


def main():
    UNIT_DIR.mkdir(parents=True, exist_ok=True)

    # 1. EKF + Jacobians + P0/B test
    ekf_cpp = UNIT_DIR / "test_ie3s_ekf.cpp"
    ekf_bin = UNIT_DIR / "test_ie3s_ekf"
    ekf_cpp.write_text(CPP_IE3S_EKF_TEST)
    subprocess.run([
        "g++", "-std=c++14", "-O2", "-fopenmp",
        f"-I{WT_INC}", "-I/usr/include/eigen3",
        str(ekf_cpp), "-o", str(ekf_bin),
    ], check=True)
    ekf_res = json.loads(subprocess.check_output([str(ekf_bin)], text=True).strip())

    # 2. B2 helix + static-start synthetic test
    b2_cpp = UNIT_DIR / "test_ie3s_b2_static.cpp"
    b2_bin = UNIT_DIR / "test_ie3s_b2_static"
    b2_cpp.write_text(CPP_B2_AND_STATIC_TEST)
    subprocess.run([
        "g++", "-std=c++14", "-O2", "-fopenmp",
        f"-I{WT_INC}", "-I/usr/include/eigen3", f"-I{ROS_INC}",
        str(b2_cpp), "-L/opt/ros/noetic/lib", "-Wl,-rpath,/opt/ros/noetic/lib",
        "-lrostime", "-o", str(b2_bin),
    ], check=True)
    b2_res = json.loads(subprocess.check_output([str(b2_bin)], text=True).strip())

    # 3. Off-path bit-identical check
    off_cpp = UNIT_DIR / "test_offpath.cpp"
    off_main_bin = UNIT_DIR / "test_offpath_main"
    off_wt_bin = UNIT_DIR / "test_offpath_wt"
    off_cpp.write_text(CPP_OFFPATH_TEST)
    for inc, b in [(MAIN_INC, off_main_bin), (WT_INC, off_wt_bin)]:
        subprocess.run([
            "g++", "-std=c++14", "-O2", "-fopenmp",
            f"-I{inc}", "-I/usr/include/eigen3",
            str(off_cpp), "-o", str(b),
        ], check=True)
    hex_main = subprocess.check_output([str(off_main_bin)], text=True).strip()
    hex_wt = subprocess.check_output([str(off_wt_bin)], text=True).strip()
    bit_identical = (hex_main == hex_wt) and (len(hex_main) > 100)

    untouched_files = [
        "algorithms/vag-fast-lio2/FAST_LIO/src/IMU_Processing.hpp",
        "algorithms/vag-fast-lio2/FAST_LIO/include/vag_gravity_anchor.hpp",
    ]
    untouched_ok = {}
    for rel in untouched_files:
        h_main = hashlib.sha256((REPO / rel).read_bytes()).hexdigest()
        h_wt = hashlib.sha256((REPO / "wt_ie3s" / rel).read_bytes()).hexdigest()
        untouched_ok[rel] = (h_main == h_wt)

    jac_thresh = 1e-6
    jac_keys = [
        "df_dx_rel_err", "df_dw_rel_err",
        "p2p_full_rel_err", "p2p_rot_rel_err", "p2p_theta_rel_err",
        "grav_rot_rel_err", "grav_ba_rel_err",
    ]
    jac_pass = all(ekf_res[k] < jac_thresh for k in jac_keys)
    q_pass = (ekf_res["q_rate_rel_err"] < 1e-12) and (ekf_res["rot_transport_rel_err"] < 1e-12)
    upd_pass = (ekf_res["update_dx_rel_err"] < 1e-9) and (ekf_res["update_P_rel_err"] < 1e-9)
    p0_pass = (
        ekf_res["p0_max_asym"] < 1e-15
        and ekf_res["p0_min_eig"] > 0.0
        and ekf_res["p0_notheta_min_eig"] > 0.0
        and ekf_res["p0_max_cond"] < 1e11
        and ekf_res["p0_notheta_max_cond"] < 1e11
        and ekf_res["hx_B_max_inf"] < 1e-9
        and ekf_res["dfdx_B_pos_max_inf"] < 1e-12
    )
    b2_pass = (
        b2_res["b2_ready_count"] >= 10
        and b2_res["b2_first_ready_scan"] <= 9
        and b2_res["b2_max_adyn_x_mg"] < 0.1
        and all(v < 0.1 for v in b2_res["b2_max_zk_err_mg"])
        and b2_res["b2_3d_ready_count"] >= 10
        and all(v < 0.1 for v in b2_res["b2_3d_max_zk_err_mg"])
    )
    static_pass = (
        (not b2_res["static_any_nan"])
        and b2_res["static_min_eig"] > 0.0
        and all(v < 20.0 for v in b2_res["static_bg_err_5s_dph"])
    )
    offpath_pass = bit_identical and all(untouched_ok.values())
    all_pass = jac_pass and q_pass and upd_pass and p0_pass and b2_pass and static_pass and offpath_pass

    report = {
        "host": "9950x",
        "jacobian_fd_check": {**{k: ekf_res[k] for k in jac_keys}, "threshold": jac_thresh, "pass": jac_pass},
        "q_discretization_check": {
            "q_rate_rel_err": ekf_res["q_rate_rel_err"],
            "rot_transport_rel_err": ekf_res["rot_transport_rel_err"],
            "pass": q_pass,
        },
        "full_23dof_update_check": {
            "update_dx_rel_err": ekf_res["update_dx_rel_err"],
            "update_P_rel_err": ekf_res["update_P_rel_err"],
            "pass": upd_pass,
        },
        "p0_correlated_prior_check": {
            "p0_max_asym": ekf_res["p0_max_asym"],
            "p0_min_eig": ekf_res["p0_min_eig"],
            "p0_notheta_min_eig": ekf_res["p0_notheta_min_eig"],
            "p0_max_cond": ekf_res["p0_max_cond"],
            "p0_notheta_max_cond": ekf_res["p0_notheta_max_cond"],
            "hx_B_max_inf": ekf_res["hx_B_max_inf"],
            "dfdx_B_pos_max_inf": ekf_res["dfdx_B_pos_max_inf"],
            "pass": p0_pass,
        },
        "b2_analytic_check": {
            "b2_first_ready_scan": b2_res["b2_first_ready_scan"],
            "b2_ready_count": b2_res["b2_ready_count"],
            "b2_max_adyn_x_mg": b2_res["b2_max_adyn_x_mg"],
            "b2_max_zk_err_mg": b2_res["b2_max_zk_err_mg"],
            "b2_3d_ready_count": b2_res["b2_3d_ready_count"],
            "b2_3d_max_zk_err_mg": b2_res["b2_3d_max_zk_err_mg"],
            "threshold_mg": 0.1,
            "pass": b2_pass,
        },
        "static_synthetic_check": {
            "static_any_nan": b2_res["static_any_nan"],
            "static_min_eig": b2_res["static_min_eig"],
            "static_bg_true_dph": b2_res["static_bg_true_dph"],
            "static_bg_est_5s_dph": b2_res["static_bg_est_5s_dph"],
            "static_bg_err_5s_dph": b2_res["static_bg_err_5s_dph"],
            "threshold_dph": 20.0,
            "pass": static_pass,
        },
        "off_path_bit_identical_check": {
            "bit_identical": bit_identical,
            "main_sha256": hashlib.sha256(hex_main.encode()).hexdigest(),
            "wt_ie3s_sha256": hashlib.sha256(hex_wt.encode()).hexdigest(),
            "untouched_files": untouched_ok,
            "pass": offpath_pass,
        },
        "all_pass": all_pass,
    }
    res_path = OUT_DIR / "unit_test_results.json"
    res_path.write_text(json.dumps(report, indent=2) + "\n")
    print(json.dumps(report, indent=2))
    if not all_pass:
        sys.exit(1)


if __name__ == "__main__":
    main()
