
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
