#!/usr/bin/env python3
"""Offline unit tests for IE-2 (LOCKED PRELOCK_IE2.md).

Checks:
  1. All existing IE-1 checks:
     - Finite-difference verification (central diff, rel err < 1e-6) of df_dx_ie,
       df_dw_ie, point-to-plane Jacobian (incl. Theta), gravity obs Jacobian.
     - Q_c/dt rate invariance & SO(3) covariance transport (0.5 fix).
     - Full 23-DOF update_iterated_dyn_share_ie vs exact dense Kalman update.
     - Off-path (ie/enable=false) bit-identical verification against main.
  2. New IE-2 checks (LOCKED PRELOCK_IE2.md §1-3):
     - Re-leveling rot & Theta consistency: same set of LiDAR points p_L produce
       invariant map-frame coordinates p_m before and after ie_apply_init_relevel
       (zero map tearing!).
     - Velocity map-frame projection R(Theta)^T * v invariance & exact gravity alignment.
     - Exact rank-2 common-mode covariance update:
       P_after == F_delta * P_pre * F_delta^T + sigma2_init * B * B^T, symmetric, strictly SPD.
     - Exact sigma2_init formula check & fallback has_valid_meas=false (delta=0).
     - Disabled init_relevel (ie/init_relevel=false) bit-identical to IE-1 gravity obs,
       plus static-start skip ([0,1]s disp<0.05, max_vel<0.10, mean_gyr<0.5deg/s)
       and dynamic-start Theta freeze + [1,5]s accumulation + t=5s trigger in IeGravityObs.

Outputs: /project/outputs/ie2/unit_test_results.json
"""
import hashlib
import json
import os
import pathlib
import subprocess
import sys

os.environ.setdefault("OMP_NUM_THREADS", "4")

REPO = pathlib.Path("/project")
OUT_DIR = REPO / "outputs/ie2"
WT_INC = REPO / "wt_ie/algorithms/vag-fast-lio2/FAST_LIO/include"
MAIN_INC = REPO / "algorithms/vag-fast-lio2/FAST_LIO/include"
ROS_INC = "/opt/ros/noetic/include"

CPP_IE2_TEST = r'''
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
    std::mt19937_64 rng(20261206ULL);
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

    // 7. IE-2 LOCKED PRELOCK_IE2 §3 Re-leveling map/velocity/gravity & rank-2 covariance check
    double max_relevel_pm_err = 0.0;
    double max_relevel_vel_err = 0.0;
    double max_relevel_grav_err = 0.0;
    double max_relevel_P_exact_err = 0.0;
    double min_relevel_P_eig = 1e9;
    double sigma2_formula_err = 0.0;
    double fallback_delta_err = 0.0;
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
        s.theta = vect2(Vec2::Zero());  // frozen Theta == 0 on t < T_init

        Eigen::Matrix<double, 23, 23> A = Eigen::Matrix<double, 23, 23>::NullaryExpr([&]() { return 0.02 * u(rng); });
        Eigen::Matrix<double, 23, 23> P = A * A.transpose() + 1e-4 * Eigen::Matrix<double, 23, 23>::Identity();
        P.middleRows<2>(21).setZero();
        P.middleCols<2>(21).setZero();
        P(21, 21) = P(22, 22) = 1e-10;
        Eigen::Matrix<double, 23, 23> P_before = P;

        Vec3 tilt_M(0.18 * u(rng), 0.18 * u(rng), 0.0);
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

        // 7a. Map-frame coordinates p_m must be strictly invariant (no map tearing!)
        for (int k = 0; k < 20; ++k) {
            Vec3 pm_after = ie_point_to_map(s, pts_L[k]);
            max_relevel_pm_err = std::max(max_relevel_pm_err, (pm_after - pm_before[k]).norm());
        }
        // 7b. Map-frame velocity projection R(theta)^T * v invariant
        Vec3 v_map_after = ie_R_theta(s.theta).transpose() * Vec3(s.vel[0], s.vel[1], s.vel[2]);
        max_relevel_vel_err = std::max(max_relevel_vel_err, (v_map_after - v_map_before).norm());
        // 7c. Gravity alignment
        Vec3 g_body_pred = s.rot.toRotationMatrix().transpose() * Vec3(0.0, 0.0, 1.0);
        max_relevel_grav_err = std::max(max_relevel_grav_err, (g_body_pred - g_body_true).norm());
        // 7d. Exact F_delta * P * F_delta^T + sigma2_init * B * B^T check + SPD
        Eigen::Matrix<double, 23, 23> F = Eigen::Matrix<double, 23, 23>::Identity();
        F.block<3, 3>(12, 12) = ie_exp_so3(delta);
        F.block<2, 2>(21, 21).setZero();
        Eigen::Matrix<double, 23, 2> B = Eigen::Matrix<double, 23, 2>::Zero();
        B.block<3, 2>(3, 0) = s.rot.toRotationMatrix().transpose().leftCols<2>();
        B.block<3, 2>(12, 0) = -ie_hat(Vec3(s.vel[0], s.vel[1], s.vel[2])).leftCols<2>();
        B.block<2, 2>(21, 0) = Eigen::Matrix2d::Identity();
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

    printf("{\"df_dx_rel_err\": %.12e, \"df_dw_rel_err\": %.12e, \"p2p_full_rel_err\": %.12e, \"p2p_rot_rel_err\": %.12e, \"p2p_theta_rel_err\": %.12e, \"grav_rot_rel_err\": %.12e, \"grav_ba_rel_err\": %.12e, \"q_rate_rel_err\": %.12e, \"update_dx_rel_err\": %.12e, \"update_P_rel_err\": %.12e, \"rot_transport_rel_err\": %.12e, \"relevel_pm_max_err\": %.12e, \"relevel_vel_max_err\": %.12e, \"relevel_grav_max_err\": %.12e, \"relevel_P_exact_rel_err\": %.12e, \"relevel_P_min_eig\": %.12e, \"sigma2_formula_err\": %.12e, \"fallback_delta_err\": %.12e}\n",
           max_err_df_dx, max_err_df_dw, max_err_p2p_full, max_err_p2p_rot, max_err_p2p_theta,
           max_err_grav_rot, max_err_grav_ba, q_rate_rel_err, update_dx_err, update_P_err, rot_transport_err,
           max_relevel_pm_err, max_relevel_vel_err, max_relevel_grav_err,
           max_relevel_P_exact_err, min_relevel_P_eig, sigma2_formula_err, fallback_delta_err);
    return 0;
}
'''

CPP_GRAVOBS_TEST = r'''
#include <cmath>
#include <cstdio>
#include <cstdint>
#include <cstring>
#include <deque>
#include <Eigen/Dense>
#include <boost/make_shared.hpp>
#include <sensor_msgs/Imu.h>
#include "use-ikfom.hpp"
#include "ie_gravity_obs.hpp"

static std::deque<sensor_msgs::Imu::ConstPtr> make_scan_imus(
    double t_beg, double t_end, const Eigen::Vector3d &acc, const Eigen::Vector3d &gyr, int n = 25)
{
    std::deque<sensor_msgs::Imu::ConstPtr> q;
    for (int i = 0; i < n; ++i) {
        auto m = boost::make_shared<sensor_msgs::Imu>();
        double t = t_beg + (t_end - t_beg) * (double(i) / std::max(1, n - 1));
        m->header.stamp.fromSec(t);
        m->linear_acceleration.x = acc(0);
        m->linear_acceleration.y = acc(1);
        m->linear_acceleration.z = acc(2);
        m->angular_velocity.x = gyr(0);
        m->angular_velocity.y = gyr(1);
        m->angular_velocity.z = gyr(2);
        q.push_back(m);
    }
    return q;
}

static std::vector<double> run_sim(bool init_relevel, bool dynamic_start,
                                   bool &saw_trigger, double &trigger_t,
                                   int &ready_before_5s, int &ready_after_5s,
                                   int &frozen_before_5s, int &frozen_after_5s,
                                   double &delta_deg_out, bool &is_static_out)
{
    IeGravityObs obs;
    obs.cfg.enable = true;
    obs.cfg.init_relevel = init_relevel;
    obs.cfg.init_relevel_T = 5.0;
    obs.cfg.grav_start_T = 1.0;
    obs.reset();
    obs.setStartTime(100.0);

    const double tilt_rad = 3.0 * M_PI / 180.0;
    const Eigen::Matrix3d R_true_tilt = ie_R_theta(Eigen::Vector2d(0.0, tilt_rad));
    const Eigen::Vector3d g_map_up = R_true_tilt.transpose() * Eigen::Vector3d(0.0, 0.0, 9.81);

    saw_trigger = false;
    trigger_t = -1.0;
    ready_before_5s = 0;
    ready_after_5s = 0;
    frozen_before_5s = 0;
    frozen_after_5s = 0;
    delta_deg_out = 0.0;
    std::vector<double> trace;

    for (int k = 0; k < 70; ++k) {
        double t_beg = 100.0 + 0.1 * k;
        double t_end = t_beg + 0.1;
        double el = t_end - 100.0;
        Eigen::Vector3d gyr = dynamic_start ? Eigen::Vector3d(0.0, 0.0, 0.02) : Eigen::Vector3d(0.0, 0.0, 0.001);
        Eigen::Vector3d vel_cur = (dynamic_start || el > 1.5) ? Eigen::Vector3d(1.5, 0.0, 0.0) : Eigen::Vector3d::Zero();
        Eigen::Vector3d acc = g_map_up + gyr.cross(vel_cur);
        auto imus = make_scan_imus(t_beg, t_end, acc, gyr);
        if (init_relevel) {
            obs.observeInitImu(imus, 100.0);
        }
        obs.prepareScan(imus, Eigen::Vector3d::Zero(), t_beg, t_end);
        if (obs.isThetaFrozen()) {
            if (el < 5.0 - 1e-6) frozen_before_5s++;
            else frozen_after_5s++;
        }
        if (obs.consumeInitRelevelTrigger()) {
            saw_trigger = true;
            trigger_t = el;
            if (obs.hasValidInitMeas()) {
                Eigen::Vector3d d = ie_relevel_delta_from_up(obs.initMeasUp());
                delta_deg_out = d.norm() * 180.0 / M_PI;
            }
        }
        if (obs.isReady()) {
            if (el < 5.0 - 1e-6) ready_before_5s++;
            else ready_after_5s++;
        }
        trace.push_back(obs.isReady() ? 1.0 : 0.0);
        trace.push_back(obs.currentGate());
        for (int i = 0; i < 3; ++i) trace.push_back(obs.zK()(i));
        for (int r = 0; r < 3; ++r)
            for (int c = 0; c < 3; ++c)
                trace.push_back(obs.HBaK()(r, c));

        // Motion: static stays at 0 on [0, 1.5]s then cruises; dynamic moves from t=0 at 1.5 m/s
        Eigen::Vector3d t_M = dynamic_start ? Eigen::Vector3d(1.5 * el, 0.0, 0.0)
                                            : Eigen::Vector3d(1.5 * std::max(0.0, el - 1.5), 0.0, 0.0);
        if (init_relevel) {
            obs.observeInitKinematics(t_M, vel_cur, el);
        }
        obs.pushPosterior(Eigen::Matrix3d::Identity(), t_M, t_end);
    }
    is_static_out = obs.initIsStatic();
    return trace;
}

int main() {
    bool trig_off = false, trig_stat = false, trig_dyn = false, trig_off_dyn = false;
    bool st_off = false, st_stat = false, st_dyn = false, st_off_dyn = false;
    double t_off = -1, t_stat = -1, t_dyn = -1, t_off_dyn = -1;
    int rb_off = 0, ra_off = 0, fb_off = 0, fa_off = 0;
    int rb_stat = 0, ra_stat = 0, fb_stat = 0, fa_stat = 0;
    int rb_dyn = 0, ra_dyn = 0, fb_dyn = 0, fa_dyn = 0;
    int rb_od = 0, ra_od = 0, fb_od = 0, fa_od = 0;
    double d_off = 0, d_stat = 0, d_dyn = 0, d_off_dyn = 0;

    auto tr_off_static = run_sim(false, false, trig_off, t_off, rb_off, ra_off, fb_off, fa_off, d_off, st_off);
    auto tr_on_static  = run_sim(true,  false, trig_stat, t_stat, rb_stat, ra_stat, fb_stat, fa_stat, d_stat, st_stat);
    auto tr_on_dynamic = run_sim(true,  true,  trig_dyn, t_dyn, rb_dyn, ra_dyn, fb_dyn, fa_dyn, d_dyn, st_dyn);
    auto tr_off_dyn    = run_sim(false, true,  trig_off_dyn, t_off_dyn, rb_od, ra_od, fb_od, fa_od, d_off_dyn, st_off_dyn);

    bool static_skip_bit_identical = (tr_off_static == tr_on_static);

    printf("{\"static_skip_bit_identical\": %s, \"static_detected\": %s, \"static_triggered\": %s, \"static_frozen\": %d, \"dyn_detected_static\": %s, \"dyn_triggered\": %s, \"dyn_trigger_t\": %.3f, \"dyn_ready_before_5s\": %d, \"dyn_ready_after_5s\": %d, \"dyn_frozen_before_5s\": %d, \"dyn_frozen_after_5s\": %d, \"dyn_delta_deg\": %.6f, \"off_dyn_triggered\": %s, \"off_dyn_ready_before_5s\": %d, \"off_dyn_frozen\": %d}\n",
           static_skip_bit_identical ? "true" : "false",
           st_stat ? "true" : "false",
           trig_stat ? "true" : "false",
           fb_stat + fa_stat,
           st_dyn ? "true" : "false",
           trig_dyn ? "true" : "false",
           t_dyn, rb_dyn, ra_dyn, fb_dyn, fa_dyn, d_dyn,
           trig_off_dyn ? "true" : "false",
           rb_od, fb_od + fa_od);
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
    OUT_DIR.mkdir(parents=True, exist_ok=True)

    ie2_cpp = OUT_DIR / "test_ie2_ekf.cpp"
    ie2_bin = OUT_DIR / "test_ie2_ekf"
    ie2_cpp.write_text(CPP_IE2_TEST)
    subprocess.run([
        "g++", "-std=c++14", "-O2", "-fopenmp",
        f"-I{WT_INC}", "-I/usr/include/eigen3",
        str(ie2_cpp), "-o", str(ie2_bin),
    ], check=True)
    ekf_res = json.loads(subprocess.check_output([str(ie2_bin)], text=True).strip())

    gobs_cpp = OUT_DIR / "test_ie2_gravobs.cpp"
    gobs_bin = OUT_DIR / "test_ie2_gravobs"
    gobs_cpp.write_text(CPP_GRAVOBS_TEST)
    subprocess.run([
        "g++", "-std=c++14", "-O2", "-fopenmp",
        f"-I{WT_INC}", "-I/usr/include/eigen3", f"-I{ROS_INC}",
        str(gobs_cpp), "-L/opt/ros/noetic/lib", "-Wl,-rpath,/opt/ros/noetic/lib",
        "-lrostime", "-o", str(gobs_bin),
    ], check=True)
    gobs_res = json.loads(subprocess.check_output([str(gobs_bin)], text=True).strip())

    off_cpp = OUT_DIR / "test_offpath.cpp"
    off_main_bin = OUT_DIR / "test_offpath_main"
    off_wt_bin = OUT_DIR / "test_offpath_wt"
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
        h_wt = hashlib.sha256((REPO / "wt_ie" / rel).read_bytes()).hexdigest()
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
    relevel_pass = (
        ekf_res["relevel_pm_max_err"] < 1e-11
        and ekf_res["relevel_vel_max_err"] < 1e-11
        and ekf_res["relevel_grav_max_err"] < 1e-12
        and ekf_res["relevel_P_exact_rel_err"] < 1e-12
        and ekf_res["relevel_P_min_eig"] > 0.0
        and ekf_res["sigma2_formula_err"] < 1e-12
        and ekf_res["fallback_delta_err"] < 1e-12
    )
    gobs_pass = (
        gobs_res["static_skip_bit_identical"]
        and gobs_res["static_detected"]
        and (not gobs_res["static_triggered"])
        and (gobs_res["static_frozen"] == 0)
        and (not gobs_res["dyn_detected_static"])
        and gobs_res["dyn_triggered"]
        and (abs(gobs_res["dyn_trigger_t"] - 5.0) < 0.25)
        and (gobs_res["dyn_ready_before_5s"] == 0)
        and (gobs_res["dyn_ready_after_5s"] > 0)
        and (gobs_res["dyn_frozen_before_5s"] > 30)
        and (gobs_res["dyn_frozen_after_5s"] == 0)
        and (abs(gobs_res["dyn_delta_deg"] - 3.0) < 1e-3)
        and (not gobs_res["off_dyn_triggered"])
        and (gobs_res["off_dyn_ready_before_5s"] > 0)
        and (gobs_res["off_dyn_frozen"] == 0)
    )
    offpath_pass = bit_identical and all(untouched_ok.values())
    all_pass = jac_pass and q_pass and upd_pass and relevel_pass and gobs_pass and offpath_pass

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
        "relevel_consistency_check": {
            "relevel_pm_max_err": ekf_res["relevel_pm_max_err"],
            "relevel_vel_max_err": ekf_res["relevel_vel_max_err"],
            "relevel_grav_max_err": ekf_res["relevel_grav_max_err"],
            "relevel_P_exact_rel_err": ekf_res["relevel_P_exact_rel_err"],
            "relevel_P_min_eig": ekf_res["relevel_P_min_eig"],
            "sigma2_formula_err": ekf_res["sigma2_formula_err"],
            "fallback_delta_err": ekf_res["fallback_delta_err"],
            "pass": relevel_pass,
        },
        "gravobs_init_relevel_check": {**gobs_res, "pass": gobs_pass},
        "off_path_bit_identical_check": {
            "bit_identical": bit_identical,
            "main_sha256": hashlib.sha256(hex_main.encode()).hexdigest(),
            "wt_ie_sha256": hashlib.sha256(hex_wt.encode()).hexdigest(),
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
