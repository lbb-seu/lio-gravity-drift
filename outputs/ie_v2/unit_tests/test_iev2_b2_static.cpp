
#include <cmath>
#include <cstdio>
#include <deque>
#include <random>
#include <vector>
#include <Eigen/Dense>
#include <Eigen/Eigenvalues>
#include <sensor_msgs/Imu.h>
#include "IMU_Processing.hpp"
#include "ie_gravity_obs.hpp"
#include "ie_imu_processing.hpp"

using Vec2 = Eigen::Vector2d;
using Vec3 = Eigen::Vector3d;
using Mat3 = Eigen::Matrix3d;
using Mat25 = Eigen::Matrix<double, 25, 25>;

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

static std::vector<Vec3> s_pts_L, s_n_M;
static std::vector<double> s_d_plane;

static void static_h_share_p2p(state_ie &s, esekfom::dyn_share_datastruct<double> &ekfom) {
    const int M = static_cast<int>(s_pts_L.size());
    ekfom.h_x = Eigen::MatrixXd::Zero(M, 25);
    ekfom.h = Eigen::VectorXd::Zero(M);
    for (int i = 0; i < M; ++i) {
        Vec3 pm = ie_point_to_map(s, s_pts_L[i]);
        double pd2 = s_n_M[i].dot(pm) + s_d_plane[i];
        ekfom.h_x.row(i) = ie_point_plane_jac(s, s_pts_L[i], s_n_M[i], false, false);
        ekfom.h(i) = -pd2;
    }
    ekfom.valid = true;
}

int main() {
    const double g = IE_G_MAG;
    const double mg = g * 1e-3;
    const double deg2rad = M_PI / 180.0;
    const double dph2rads = deg2rad / 3600.0;
    const double rads2dph = 1.0 / dph2rads;
    const double wz = 25.0 * deg2rad;
    const double wx = 15.0 * deg2rad;
    const double v_spd = 5.0;
    const double alpha = std::atan(0.06);
    const Mat3 Rx_a = ie_exp_so3(Vec3(alpha, 0.0, 0.0));
    const double dt_scan = 0.1;
    const double dt_imu = 0.005;

    // Nonzero Earth rotation vector at lat=49.24 deg, azimuth=37 deg
    ie_set_latitude_deg(49.24);
    const double wE_horiz = IE_OMEGA_E * std::cos(49.24 * deg2rad);
    const Vec3 omega_E_W(wE_horiz * std::cos(0.65), wE_horiz * std::sin(0.65), ie_get_omega_e_z());

    // -------------------------------------------------------------------------
    // Test A1: B2(1) 6% tilted plane circle WITH Earth rotation omega_E_W
    // -------------------------------------------------------------------------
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
    auto w_b_slope_raw = [&](double t) -> Vec3 {
        // Measured gyro includes Earth rotation R_W(t)^T * omega_E_W
        return Vec3(0.0, 0.0, wz) + R_slope(t).transpose() * omega_E_W;
    };

    IeGravityObs obs;
    obs.cfg.enable = true;
    obs.cfg.vel_window = 7;
    obs.cfg.g_mag = g;
    obs.reset();
    const double t0 = 100.0;
    obs.setStartTime(t0);

    // Gauge-rotated copies for Test A3 (zeroth-order gauge invariance < 1e-12)
    // (a) Constant map tilt gauge R_G = R(Theta_0) on pushPosterior
    const Mat3 R_G_tilt = ie_R_theta(Vec2(0.05, -0.07));
    IeGravityObs obs_gtilt;
    obs_gtilt.cfg = obs.cfg;
    obs_gtilt.reset();
    obs_gtilt.setStartTime(t0);

    // (b) Constant world yaw gauge R_z(psi_0) rotating R_W and omega_E_W together
    const Mat3 R_G_yaw = ie_exp_so3(Vec3(0.0, 0.0, 1.234));
    const Vec3 omega_E_W_yaw = R_G_yaw * omega_E_W;
    IeGravityObs obs_gyaw;
    obs_gyaw.cfg = obs.cfg;
    obs_gyaw.reset();
    obs_gyaw.setStartTime(t0);

    double b2_max_adyn_x_mg = 0.0;
    double b2_max_zk_err_mg[3] = {0.0, 0.0, 0.0};
    double b2_gauge_tilt_max_err = 0.0;
    double b2_gauge_yaw_max_err = 0.0;
    int b2_ready_count = 0;
    int b2_first_ready_scan = -1;

    for (int k = 1; k <= 20; ++k) {
        const double t_beg = t0 + (k - 1) * dt_scan;
        const double t_end = t0 + k * dt_scan;
        std::deque<sensor_msgs::Imu::ConstPtr> imus;
        for (int j = 0; j < 20; ++j) {
            double ti = t_beg + 0.0025 + j * dt_imu;
            imus.push_back(make_imu(ti, f_b_slope(ti - t0), w_b_slope_raw(ti - t0)));
        }
        Mat3 R_start = R_slope(t_beg - t0);
        obs.prepareScan(imus, Vec3::Zero(), R_start, omega_E_W, t_beg, t_end);
        obs_gtilt.prepareScan(imus, Vec3::Zero(), R_start, omega_E_W, t_beg, t_end);
        obs_gyaw.prepareScan(imus, Vec3::Zero(), R_G_yaw * R_start, omega_E_W_yaw, t_beg, t_end);

        if (obs.isReady()) {
            if (b2_first_ready_scan < 0) b2_first_ready_scan = k;
            b2_ready_count++;
            b2_max_adyn_x_mg = std::max(b2_max_adyn_x_mg, std::fabs(obs.lastADyn().x()) / mg);
            Vec3 z_true = R_slope(t_end - t0).transpose() * Vec3(0.0, 0.0, g);
            Vec3 z_err = obs.zK() - z_true;
            for (int a = 0; a < 3; ++a) {
                b2_max_zk_err_mg[a] = std::max(b2_max_zk_err_mg[a], std::fabs(z_err(a)) / mg);
            }
            b2_gauge_tilt_max_err = std::max(b2_gauge_tilt_max_err, (obs_gtilt.zK() - obs.zK()).cwiseAbs().maxCoeff());
            b2_gauge_yaw_max_err  = std::max(b2_gauge_yaw_max_err,  (obs_gyaw.zK()  - obs.zK()).cwiseAbs().maxCoeff());
        }
        Mat3 R_end = R_slope(t_end - t0);
        Vec3 p_end = p_slope(t_end - t0);
        obs.pushPosterior(R_end, p_end, t_end);
        obs_gtilt.pushPosterior(R_G_tilt.transpose() * R_end, R_G_tilt.transpose() * p_end, t_end);
        obs_gyaw.pushPosterior(R_G_yaw * R_end, R_G_yaw * p_end, t_end);
    }

    // -------------------------------------------------------------------------
    // Test A2: B2(2) Non-coaxial 3D rotation WITH Earth rotation omega_E_W
    // -------------------------------------------------------------------------
    const Vec3 ba_b2 = Vec3(3.0, -2.5, 4.0) * mg;
    auto R_noncoax = [&](double t) -> Mat3 {
        return ie_exp_so3(Vec3(0.0, 0.0, wz * t)) * ie_exp_so3(Vec3(wx * t, 0.0, 0.0));
    };
    auto f_b_noncoax = [&](double t) -> Vec3 {
        return R_noncoax(t).transpose() * Vec3(0.0, 0.0, g) + ba_b2;
    };
    auto w_b_noncoax_raw = [&](double t) -> Vec3 {
        return ie_exp_so3(Vec3(-wx * t, 0.0, 0.0)) * Vec3(0.0, 0.0, wz) + Vec3(wx, 0.0, 0.0)
               + R_noncoax(t).transpose() * omega_E_W;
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
            imus.push_back(make_imu(ti, f_b_noncoax(ti - t0_2), w_b_noncoax_raw(ti - t0_2)));
        }
        obs2.prepareScan(imus, Vec3::Zero(), R_noncoax(t_beg - t0_2), omega_E_W, t_beg, t_end);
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
    // Test B1: Online static startup (5 s, 10 Hz LiDAR + 200 Hz IMU) -> kappa=1
    // -------------------------------------------------------------------------
    const Mat3 R_true = ie_exp_so3(Vec3(0.02, -0.03, 0.5));
    const Vec3 bg_true_dph(80.0, -110.0, 95.0);
    const Vec3 bg_true = bg_true_dph * dph2rads;
    const Vec3 ba_true = Vec3(0.4, -0.3, 0.2) * mg;
    const Vec3 acc_true_b = R_true.transpose() * Vec3(0.0, 0.0, g) + ba_true;
    const Vec3 gyr_true_b = bg_true + R_true.transpose() * omega_E_W;

    std::mt19937_64 rng(42ULL);
    std::normal_distribution<double> n01(0.0, 1.0);

    const Vec3 u_acc = acc_true_b.normalized();
    Eigen::Quaterniond q_init = Eigen::Quaterniond::FromTwoVectors(u_acc, Vec3(0.0, 0.0, 1.0));
    q_init.normalize();
    const Mat3 R0 = q_init.toRotationMatrix();

    IeConfig cfg_st;
    cfg_st.enable = true;
    cfg_st.latitude_deg = 49.24;
    cfg_st.cold_start = false;
    cfg_st.vel_window = 7;

    ImuProcessIE imu_proc;
    imu_proc.set_config(cfg_st);

    state_ie x_init;
    x_init.pos = vect3(Vec3::Zero());
    x_init.rot = SO3(q_init);
    x_init.offset_R_L_I = SO3(Eigen::Quaterniond::Identity());
    x_init.offset_T_L_I = vect3(Vec3::Zero());
    x_init.vel = vect3(Vec3::Zero());
    x_init.bg = vect3(Vec3::Zero());
    x_init.ba = vect3(Vec3::Zero());
    x_init.theta = vect2(Vec2::Zero());
    x_init.w_E = vect2(Vec2::Zero());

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

    double epsi[25];
    std::fill(epsi, epsi + 25, 0.001);
    esekfom::esekf<state_ie, 14, input_ikfom> kf;
    kf.init_dyn_share(get_f_ie, df_dx_ie, df_dw_ie, static_h_share_p2p, 4, epsi);
    kf.change_x(x_init);
    const double sigma_w = ie_sigma_w_e(49.24);
    const double s_warm = 15.0 * dph2rads;
    Mat25 P_st0 = ie_build_init_P(R0, false, 3.0, 0.1,
                                  std::max(1e-18, s_warm * s_warm - sigma_w * sigma_w),
                                  s_warm * s_warm, sigma_w, 0.0, 0.51);
    kf.change_P(P_st0);

    IeGravityObs st_obs;
    st_obs.cfg = cfg_st;
    st_obs.reset();
    const double st_t0 = 200.0;
    st_obs.setStartTime(st_t0);

    const double sig_gyr_sample = std::sqrt(cfg_st.gyr_cov / dt_imu);
    const double sig_acc_sample = 0.005;
    const double R_lidar = 0.001;

    bool static_any_nan = false;
    double static_min_eig = 1e9;
    double static_blk4_max_cond = 0.0;
    double bg_err_at_5s_dph[3] = {1e9, 1e9, 1e9};
    bool static_confirmed_at_5s = false;
    bool static_locked_after_move = false;

    for (int k = 1; k <= 55; ++k) {
        const double t_beg = st_t0 + (k - 1) * dt_scan;
        const double t_end = st_t0 + k * dt_scan;
        const bool moving_phase = (k > 50);
        std::deque<sensor_msgs::Imu::ConstPtr> imus;
        for (int j = 0; j < 20; ++j) {
            double ti = t_beg + 0.0025 + j * dt_imu;
            Vec3 acc_m = acc_true_b + sig_acc_sample * Vec3(n01(rng), n01(rng), n01(rng));
            Vec3 gyr_m = gyr_true_b + sig_gyr_sample * Vec3(n01(rng), n01(rng), n01(rng));
            if (moving_phase) {
                gyr_m.z() += 0.15 * std::sin(20.0 * (ti - st_t0));
            }
            imus.push_back(make_imu(ti, acc_m, gyr_m));

            input_ikfom in;
            in.acc = vect3(acc_m);
            in.gyro = vect3(gyr_m);
            double dt_step = dt_imu;
            Eigen::Matrix<double, 14, 14> Q = Eigen::Matrix<double, 14, 14>::Zero();
            const double inv_dt = 1.0 / dt_step;
            Q.block<3, 3>(0, 0).diagonal() = Vec3(cfg_st.gyr_cov, cfg_st.gyr_cov, cfg_st.gyr_cov) * inv_dt;
            Q.block<3, 3>(3, 3).diagonal() = Vec3(cfg_st.acc_cov, cfg_st.acc_cov, cfg_st.acc_cov) * inv_dt;
            Q.block<3, 3>(6, 6).diagonal() = Vec3(cfg_st.b_gyr_cov_xy, cfg_st.b_gyr_cov_xy, cfg_st.b_gyr_cov_z) * inv_dt;
            Q.block<3, 3>(9, 9).diagonal() = Vec3(cfg_st.b_acc_cov, cfg_st.b_acc_cov, cfg_st.b_acc_cov) * inv_dt;
            kf.predict_ie(dt_step, Q, in);
        }

        auto x_pre = kf.get_x();
        st_obs.prepareScan(imus, Vec3(x_pre.bg[0], x_pre.bg[1], x_pre.bg[2]),
                           x_pre.rot.toRotationMatrix(), ie_omega_e_w(x_pre), t_beg, t_end);
        double solve_t = 0.0;
        kf.update_iterated_dyn_share_ie(R_lidar, solve_t);
        if (st_obs.isReady()) {
            const double gate = st_obs.currentGate();
            const double sig_vsm_rad = st_obs.cfg.sigma_vsm_deg * deg2rad;
            const double W_eff = static_cast<double>(st_obs.effectiveVelWindow());
            const double R_g_xy = (g * g * sig_vsm_rad * sig_vsm_rad * W_eff) / gate;
            const double R_g_z  = (st_obs.cfg.sigma_gz * st_obs.cfg.sigma_gz) / gate;
            Mat3 R_g = Vec3(R_g_xy, R_g_xy, R_g_z).asDiagonal();
            ie_apply_b2_update(kf, st_obs.zK(), st_obs.HBaK(), R_g, g);
        }
        imu_proc.updateStaticStartup(imus, kf, t_end);

        auto x_post = kf.get_x();
        auto P_post = kf.get_P();
        if (!P_post.allFinite() || !std::isfinite(x_post.pos[0]) || !std::isfinite(x_post.bg[0])) {
            static_any_nan = true;
        }
        Mat25 Psym = 0.5 * (P_post + P_post.transpose());
        Eigen::SelfAdjointEigenSolver<Mat25> es(Psym, Eigen::EigenvaluesOnly);
        static_min_eig = std::min(static_min_eig, es.eigenvalues().minCoeff());

        Mat3 R_th = ie_R_theta(x_post.theta);
        Vec3 pW(x_post.pos[0], x_post.pos[1], x_post.pos[2]);
        st_obs.pushPosterior(R_th.transpose() * x_post.rot.toRotationMatrix(), pW, t_end);

        if (k == 50) {
            static_confirmed_at_5s = imu_proc.is_static_confirmed();
            // Note: static bg = bg_true + R_true^T * [w_E_x, w_E_y, 0], so compare against bg_true + horizontal wE_b
            Vec3 wE_horiz_b = R_true.transpose() * Vec3(omega_E_W(0), omega_E_W(1), 0.0);
            Vec3 bg_eff_true = bg_true + wE_horiz_b;
            for (int a = 0; a < 3; ++a) {
                bg_err_at_5s_dph[a] = std::fabs(x_post.bg[a] - bg_eff_true(a)) * rads2dph;
            }
            Eigen::Matrix4d M4;
            const int idx4[4] = {15, 16, 23, 24};
            for (int r = 0; r < 4; ++r)
                for (int c = 0; c < 4; ++c)
                    M4(r, c) = P_post(idx4[r], idx4[c]);
            Eigen::SelfAdjointEigenSolver<Eigen::Matrix4d> e4(M4, Eigen::EigenvaluesOnly);
            static_blk4_max_cond = e4.eigenvalues().maxCoeff() / std::max(e4.eigenvalues().minCoeff(), 1e-30);
        }
        if (k == 55) {
            static_locked_after_move = imu_proc.is_static_locked_off();
        }
    }

    // -------------------------------------------------------------------------
    // Test B2 (Addendum A): Pure-IMU conditional sigma_c in IMU_init_ie + kappa=1
    //   1) Static synthetic data (M & E): sigma_c = sigma_{c,stat}, kappa -> 1
    //   2) Cold-start static data: sigma_c = 3.0 deg, static locked off
    //   3) Dynamic synthetic data (gyr std, ||w_bar||, ||f_bar||-g): sigma_c = 3.0 deg, no false trigger
    // -------------------------------------------------------------------------
    const double rad2deg = 180.0 / M_PI;
    auto make_meas = [&](double t_beg, double t_end, const std::deque<sensor_msgs::Imu::ConstPtr> &imus) {
        MeasureGroup mg;
        mg.lidar_beg_time = t_beg;
        mg.lidar_end_time = t_end;
        mg.lidar.reset(new PointCloudXYZI());
        mg.imu = imus;
        return mg;
    };

    // Case A1: Static M startup via Process() -> IMU_init_ie + 1.5 s updateStaticStartup
    double adda_stat_m_sigma_c_deg = -1.0;
    double adda_stat_m_P_sigma_c_deg = -1.0;
    bool adda_stat_m_confirmed = false;
    double adda_stat_m_kappa_err = 1e9;
    {
        ImuProcessIE ip_sm;
        ip_sm.set_config(cfg_st);  // M: init_sigma_rot_xy_deg=0.1, init_sigma_ba_mg=0.51, cold_start=false
        esekfom::esekf<state_ie, 14, input_ikfom> kf_sm;
        kf_sm.init_dyn_share(get_f_ie, df_dx_ie, df_dw_ie, static_h_share_p2p, 4, epsi);
        PointCloudXYZI::Ptr pcl_un(new PointCloudXYZI());

        // First scan triggers IMU_init_ie (20 samples > MAX_INI_COUNT=10)
        std::deque<sensor_msgs::Imu::ConstPtr> imus0;
        for (int j = 0; j < 20; ++j) {
            double ti = 500.0 + 0.0025 + j * dt_imu;
            Vec3 acc_m = acc_true_b + sig_acc_sample * Vec3(n01(rng), n01(rng), n01(rng));
            Vec3 gyr_m = gyr_true_b + sig_gyr_sample * Vec3(n01(rng), n01(rng), n01(rng));
            imus0.push_back(make_imu(ti, acc_m, gyr_m));
        }
        MeasureGroup mg0 = make_meas(500.0, 500.1, imus0);
        ip_sm.Process(mg0, kf_sm, pcl_un);
        adda_stat_m_sigma_c_deg = ip_sm.init_sigma_common_used_deg();
        Mat25 P0_sm = kf_sm.get_P();
        adda_stat_m_P_sigma_c_deg = std::sqrt(P0_sm(21, 21)) * rad2deg;

        // Next 15 scans (1.5 s) static pure-IMU (even with synthetic LIO pos drift > 0.05 m/s)
        for (int k = 1; k <= 15; ++k) {
            double tb = 500.0 + k * dt_scan;
            double te = tb + dt_scan;
            std::deque<sensor_msgs::Imu::ConstPtr> imus;
            for (int j = 0; j < 20; ++j) {
                double ti = tb + 0.0025 + j * dt_imu;
                Vec3 acc_m = acc_true_b + sig_acc_sample * Vec3(n01(rng), n01(rng), n01(rng));
                Vec3 gyr_m = gyr_true_b + sig_gyr_sample * Vec3(n01(rng), n01(rng), n01(rng));
                imus.push_back(make_imu(ti, acc_m, gyr_m));
            }
            state_ie xs = kf_sm.get_x();
            xs.pos = vect3(Vec3(0.06 * k * dt_scan, 0.0, 0.0));  // spurious LIO pos drift must NOT block pure-IMU
            kf_sm.change_x(xs);
            ip_sm.updateStaticStartup(imus, kf_sm, te);
        }
        adda_stat_m_confirmed = ip_sm.is_static_confirmed();
        // Verify kappa = 1 directly from P(15:17, 23:25) == -sigma_w^2 * R_{W,22}^T
        const Mat3 R_W_sm = kf_sm.get_x().rot.toRotationMatrix();
        const double sw = ie_sigma_w_e(cfg_st.latitude_deg);
        const Eigen::Matrix2d expected_cross = -(sw * sw) * R_W_sm.topLeftCorner<2, 2>().transpose();
        const Eigen::Matrix2d actual_cross = kf_sm.get_P().block<2, 2>(15, 23);
        adda_stat_m_kappa_err = (actual_cross - expected_cross).cwiseAbs().maxCoeff();
    }

    // Case A2: Static E startup via Process() -> sigma_c = 0.314 deg
    double adda_stat_e_sigma_c_deg = -1.0;
    double adda_stat_e_P_sigma_c_deg = -1.0;
    {
        IeConfig cfg_e = cfg_st;
        cfg_e.init_sigma_ba_mg = 5.196;  // E-grade locked sigma_ba0
        ImuProcessIE ip_se;
        ip_se.set_config(cfg_e);
        esekfom::esekf<state_ie, 14, input_ikfom> kf_se;
        kf_se.init_dyn_share(get_f_ie, df_dx_ie, df_dw_ie, static_h_share_p2p, 4, epsi);
        PointCloudXYZI::Ptr pcl_un(new PointCloudXYZI());

        std::deque<sensor_msgs::Imu::ConstPtr> imus0;
        for (int j = 0; j < 20; ++j) {
            double ti = 520.0 + 0.0025 + j * dt_imu;
            Vec3 acc_m = acc_true_b + sig_acc_sample * Vec3(n01(rng), n01(rng), n01(rng));
            Vec3 gyr_m = gyr_true_b + sig_gyr_sample * Vec3(n01(rng), n01(rng), n01(rng));
            imus0.push_back(make_imu(ti, acc_m, gyr_m));
        }
        MeasureGroup mg0 = make_meas(520.0, 520.1, imus0);
        ip_se.Process(mg0, kf_se, pcl_un);
        adda_stat_e_sigma_c_deg = ip_se.init_sigma_common_used_deg();
        adda_stat_e_P_sigma_c_deg = std::sqrt(kf_se.get_P()(21, 21)) * rad2deg;
    }

    // Case A3: Cold-start static data -> sigma_c MUST stay 3.0 deg, static locked off
    double adda_cold_sigma_c_deg = -1.0;
    bool adda_cold_locked_off = false;
    bool adda_cold_false_trigger = false;
    {
        IeConfig cfg_c = cfg_st;
        cfg_c.cold_start = true;
        ImuProcessIE ip_c;
        ip_c.set_config(cfg_c);
        esekfom::esekf<state_ie, 14, input_ikfom> kf_c;
        kf_c.init_dyn_share(get_f_ie, df_dx_ie, df_dw_ie, static_h_share_p2p, 4, epsi);
        PointCloudXYZI::Ptr pcl_un(new PointCloudXYZI());

        std::deque<sensor_msgs::Imu::ConstPtr> imus0;
        for (int j = 0; j < 20; ++j) {
            double ti = 540.0 + 0.0025 + j * dt_imu;
            Vec3 acc_m = acc_true_b + sig_acc_sample * Vec3(n01(rng), n01(rng), n01(rng));
            Vec3 gyr_m = gyr_true_b + sig_gyr_sample * Vec3(n01(rng), n01(rng), n01(rng));
            imus0.push_back(make_imu(ti, acc_m, gyr_m));
        }
        MeasureGroup mg0 = make_meas(540.0, 540.1, imus0);
        ip_c.Process(mg0, kf_c, pcl_un);
        adda_cold_sigma_c_deg = std::sqrt(kf_c.get_P()(21, 21)) * rad2deg;
        adda_cold_locked_off = ip_c.is_static_locked_off();
        adda_cold_false_trigger = ip_c.is_static_confirmed();
    }

    // Case D1: Dynamic gyro std (> 3*sqrt(Q_gyr*f_s)) -> sigma_c = 3.0 deg, no false trigger
    double dyn_gyr_std_sigma_c_deg = -1.0;
    bool dyn_gyr_false_trigger = false;
    bool dyn_gyr_locked_off = false;
    {
        ImuProcessIE ip_gyr;
        ip_gyr.set_config(cfg_st);
        esekfom::esekf<state_ie, 14, input_ikfom> kf_g;
        kf_g.init_dyn_share(get_f_ie, df_dx_ie, df_dw_ie, static_h_share_p2p, 4, epsi);
        PointCloudXYZI::Ptr pcl_un(new PointCloudXYZI());
        for (int k = 0; k <= 15; ++k) {
            const double t_beg = 600.0 + k * dt_scan;
            const double t_end = t_beg + dt_scan;
            std::deque<sensor_msgs::Imu::ConstPtr> imus;
            for (int j = 0; j < 20; ++j) {
                double ti = t_beg + 0.0025 + j * dt_imu;
                Vec3 gyr_m = gyr_true_b + 10.0 * sig_gyr_sample * Vec3(n01(rng), n01(rng), n01(rng));
                imus.push_back(make_imu(ti, acc_true_b, gyr_m));
            }
            if (k == 0) {
                MeasureGroup mg0 = make_meas(t_beg, t_end, imus);
                ip_gyr.Process(mg0, kf_g, pcl_un);
                dyn_gyr_std_sigma_c_deg = std::sqrt(kf_g.get_P()(21, 21)) * rad2deg;
            } else {
                ip_gyr.updateStaticStartup(imus, kf_g, t_end);
            }
            if (ip_gyr.is_static_confirmed()) dyn_gyr_false_trigger = true;
        }
        dyn_gyr_locked_off = ip_gyr.is_static_locked_off();
    }

    // Case D2: Dynamic gyro mean norm (||w_bar|| > 3*sigma_{bg,cold} + Omega_E) -> sigma_c = 3.0 deg
    double dyn_gyr_norm_sigma_c_deg = -1.0;
    bool dyn_gyr_norm_false_trigger = false;
    bool dyn_gyr_norm_locked_off = false;
    {
        ImuProcessIE ip_wn;
        ip_wn.set_config(cfg_st);
        esekfom::esekf<state_ie, 14, input_ikfom> kf_wn;
        kf_wn.init_dyn_share(get_f_ie, df_dx_ie, df_dw_ie, static_h_share_p2p, 4, epsi);
        PointCloudXYZI::Ptr pcl_un(new PointCloudXYZI());
        for (int k = 0; k <= 15; ++k) {
            const double t_beg = 700.0 + k * dt_scan;
            const double t_end = t_beg + dt_scan;
            std::deque<sensor_msgs::Imu::ConstPtr> imus;
            for (int j = 0; j < 20; ++j) {
                double ti = t_beg + 0.0025 + j * dt_imu;
                // Smooth steady turn 0.02 rad/s (~1.15 deg/s > 4.44e-3 rad/s), quiet gyro noise
                Vec3 gyr_m = gyr_true_b + Vec3(0.0, 0.0, 0.02) + sig_gyr_sample * Vec3(n01(rng), n01(rng), n01(rng));
                imus.push_back(make_imu(ti, acc_true_b, gyr_m));
            }
            if (k == 0) {
                MeasureGroup mg0 = make_meas(t_beg, t_end, imus);
                ip_wn.Process(mg0, kf_wn, pcl_un);
                dyn_gyr_norm_sigma_c_deg = std::sqrt(kf_wn.get_P()(21, 21)) * rad2deg;
            } else {
                ip_wn.updateStaticStartup(imus, kf_wn, t_end);
            }
            if (ip_wn.is_static_confirmed()) dyn_gyr_norm_false_trigger = true;
        }
        dyn_gyr_norm_locked_off = ip_wn.is_static_locked_off();
    }

    // Case D3: Dynamic accel norm (| ||f_bar|| - g | > 3*sqrt(sigma_ba0^2 + g^2*R_gc/dt)) -> sigma_c = 3.0 deg
    double dyn_acc_norm_sigma_c_deg = -1.0;
    bool dyn_acc_norm_false_trigger = false;
    bool dyn_acc_norm_locked_off = false;
    {
        ImuProcessIE ip_an;
        ip_an.set_config(cfg_st);
        esekfom::esekf<state_ie, 14, input_ikfom> kf_an;
        kf_an.init_dyn_share(get_f_ie, df_dx_ie, df_dw_ie, static_h_share_p2p, 4, epsi);
        PointCloudXYZI::Ptr pcl_un(new PointCloudXYZI());
        for (int k = 0; k <= 15; ++k) {
            const double t_beg = 800.0 + k * dt_scan;
            const double t_end = t_beg + dt_scan;
            std::deque<sensor_msgs::Imu::ConstPtr> imus;
            for (int j = 0; j < 20; ++j) {
                double ti = t_beg + 0.0025 + j * dt_imu;
                Vec3 gyr_m = gyr_true_b + sig_gyr_sample * Vec3(n01(rng), n01(rng), n01(rng));
                // Strong linear acceleration adding +0.8 m/s^2 to ||f_bar|| (> ~0.43 m/s^2 threshold)
                Vec3 acc_m = acc_true_b * ((g + 0.8) / g) + sig_acc_sample * Vec3(n01(rng), n01(rng), n01(rng));
                imus.push_back(make_imu(ti, acc_m, gyr_m));
            }
            if (k == 0) {
                MeasureGroup mg0 = make_meas(t_beg, t_end, imus);
                ip_an.Process(mg0, kf_an, pcl_un);
                dyn_acc_norm_sigma_c_deg = std::sqrt(kf_an.get_P()(21, 21)) * rad2deg;
            } else {
                ip_an.updateStaticStartup(imus, kf_an, t_end);
            }
            if (ip_an.is_static_confirmed()) dyn_acc_norm_false_trigger = true;
        }
        dyn_acc_norm_locked_off = ip_an.is_static_locked_off();
    }

    printf("{"
           "\"b2_first_ready_scan\": %d, \"b2_ready_count\": %d, "
           "\"b2_max_adyn_x_mg\": %.6f, "
           "\"b2_max_zk_err_mg\": [%.6f, %.6f, %.6f], "
           "\"b2_3d_ready_count\": %d, "
           "\"b2_3d_max_zk_err_mg\": [%.6f, %.6f, %.6f], "
           "\"b2_gauge_tilt_max_err\": %.3e, \"b2_gauge_yaw_max_err\": %.3e, "
           "\"static_any_nan\": %s, \"static_min_eig\": %.6e, "
           "\"static_confirmed_at_5s\": %s, \"static_locked_after_move\": %s, "
           "\"static_blk4_cond\": %.4f, "
           "\"static_bg_err_5s_dph\": [%.3f, %.3f, %.3f], "
           "\"adda_stat_m_sigma_c_deg\": %.6f, \"adda_stat_m_P_sigma_c_deg\": %.6f, "
           "\"adda_stat_m_confirmed\": %s, \"adda_stat_m_kappa_err\": %.3e, "
           "\"adda_stat_e_sigma_c_deg\": %.6f, \"adda_stat_e_P_sigma_c_deg\": %.6f, "
           "\"adda_cold_sigma_c_deg\": %.6f, \"adda_cold_locked_off\": %s, \"adda_cold_false_trigger\": %s, "
           "\"dyn_gyr_std_sigma_c_deg\": %.6f, \"dyn_gyr_false_trigger\": %s, \"dyn_gyr_locked_off\": %s, "
           "\"dyn_gyr_norm_sigma_c_deg\": %.6f, \"dyn_gyr_norm_false_trigger\": %s, \"dyn_gyr_norm_locked_off\": %s, "
           "\"dyn_acc_norm_sigma_c_deg\": %.6f, \"dyn_acc_norm_false_trigger\": %s, \"dyn_acc_norm_locked_off\": %s"
           "}\n",
           b2_first_ready_scan, b2_ready_count,
           b2_max_adyn_x_mg,
           b2_max_zk_err_mg[0], b2_max_zk_err_mg[1], b2_max_zk_err_mg[2],
           b2_3d_ready_count,
           b2_3d_max_zk_err_mg[0], b2_3d_max_zk_err_mg[1], b2_3d_max_zk_err_mg[2],
           b2_gauge_tilt_max_err, b2_gauge_yaw_max_err,
           static_any_nan ? "true" : "false", static_min_eig,
           static_confirmed_at_5s ? "true" : "false", static_locked_after_move ? "true" : "false",
           static_blk4_max_cond,
           bg_err_at_5s_dph[0], bg_err_at_5s_dph[1], bg_err_at_5s_dph[2],
           adda_stat_m_sigma_c_deg, adda_stat_m_P_sigma_c_deg,
           adda_stat_m_confirmed ? "true" : "false", adda_stat_m_kappa_err,
           adda_stat_e_sigma_c_deg, adda_stat_e_P_sigma_c_deg,
           adda_cold_sigma_c_deg, adda_cold_locked_off ? "true" : "false", adda_cold_false_trigger ? "true" : "false",
           dyn_gyr_std_sigma_c_deg, dyn_gyr_false_trigger ? "true" : "false", dyn_gyr_locked_off ? "true" : "false",
           dyn_gyr_norm_sigma_c_deg, dyn_gyr_norm_false_trigger ? "true" : "false", dyn_gyr_norm_locked_off ? "true" : "false",
           dyn_acc_norm_sigma_c_deg, dyn_acc_norm_false_trigger ? "true" : "false", dyn_acc_norm_locked_off ? "true" : "false");
    return 0;
}
