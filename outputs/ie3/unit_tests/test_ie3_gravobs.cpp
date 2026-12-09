
#include <cmath>
#include <cstdio>
#include <cstdint>
#include <cstring>
#include <deque>
#include <vector>
#include <Eigen/Dense>
#include <boost/make_shared.hpp>
#include <sensor_msgs/Imu.h>
#include "use-ikfom.hpp"
#include "ie_gravity_obs.hpp"

using Vec3 = Eigen::Vector3d;
using Mat3 = Eigen::Matrix3d;

static std::deque<sensor_msgs::Imu::ConstPtr> make_scan_imus(
    double t_beg, double t_end, const Vec3 &acc, const Vec3 &gyr, int n = 25)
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

struct HelixStats {
    double max_adyn_x_err_mg = 0.0;
    double mean_adyn_x_err_mg = 0.0;
    double max_zk_err_mg = 0.0;
    int n_eval = 0;
};

static HelixStats run_analytic_helix(double yaw_rate_dps, double speed_mps, double slope_grade, bool pitched_body) {
    IeGravityObs obs;
    obs.cfg.enable = true;
    obs.cfg.init_relevel = false;
    obs.cfg.grav_start_T = 1.0;
    obs.cfg.vel_window = 7;
    obs.reset();
    obs.setStartTime(0.0);

    const double wz = yaw_rate_dps * M_PI / 180.0;
    const double gamma = std::atan(slope_grade);
    const double vh = speed_mps * std::cos(gamma);
    const double vz = speed_mps * std::sin(gamma);
    const double radius = vh / std::fabs(wz);
    const double sgn = (wz >= 0.0) ? 1.0 : -1.0;
    const double g = obs.cfg.g_mag;
    const Vec3 g_w(0.0, 0.0, -g);

    const Mat3 R_pitch = pitched_body ? ie_exp_so3(Vec3(0.0, -gamma, 0.0)) : Mat3::Identity();

    auto pose_at = [&](double t, Mat3 &R_out, Vec3 &p_out, Vec3 &a_W_out, Vec3 &w_b_out) {
        const double psi = wz * t;
        const Mat3 R_yaw = ie_exp_so3(Vec3(0.0, 0.0, psi));
        R_out = R_yaw * R_pitch;
        p_out = Vec3(sgn * radius * std::sin(psi),
                     sgn * radius * (1.0 - std::cos(psi)),
                     vz * t);
        a_W_out = Vec3(-sgn * radius * wz * wz * std::sin(psi),
                       +sgn * radius * wz * wz * std::cos(psi),
                       0.0);
        w_b_out = R_pitch.transpose() * Vec3(0.0, 0.0, wz);
    };

    HelixStats st;
    double sum_adyn_x_mg = 0.0;
    const double dt_scan = 0.1;
    const int n_imu_per_scan = 25;

    for (int k = 0; k < 40; ++k) {
        const double t_beg = k * dt_scan;
        const double t_end = (k + 1) * dt_scan;

        std::deque<sensor_msgs::Imu::ConstPtr> imus;
        for (int i = 0; i < n_imu_per_scan; ++i) {
            const double ti = t_beg + dt_scan * (static_cast<double>(i) / static_cast<double>(n_imu_per_scan - 1));
            Mat3 R_i; Vec3 p_i, a_W_i, w_b_i;
            pose_at(ti, R_i, p_i, a_W_i, w_b_i);
            const Vec3 f_b_i = R_i.transpose() * (a_W_i - g_w);
            auto m = boost::make_shared<sensor_msgs::Imu>();
            m->header.stamp.fromSec(ti);
            m->linear_acceleration.x = f_b_i(0);
            m->linear_acceleration.y = f_b_i(1);
            m->linear_acceleration.z = f_b_i(2);
            m->angular_velocity.x = w_b_i(0);
            m->angular_velocity.y = w_b_i(1);
            m->angular_velocity.z = w_b_i(2);
            imus.push_back(m);
        }

        obs.prepareScan(imus, Vec3::Zero(), t_beg, t_end);
        Mat3 R_end; Vec3 p_end, a_W_end, w_b_end;
        pose_at(t_end, R_end, p_end, a_W_end, w_b_end);

        if (obs.isReady() && k >= 15) {
            const double t_mid_eval = t_end - 4.0 * dt_scan - 0.5 * dt_scan;
            Mat3 R_m; Vec3 p_m, a_W_m, w_b_m;
            pose_at(t_mid_eval, R_m, p_m, a_W_m, w_b_m);
            const Vec3 a_dyn_true = R_m.transpose() * a_W_m;
            const double adyn_x_err_mg = std::fabs(obs.lastAdyn()(0) - a_dyn_true(0)) / g * 1000.0;
            sum_adyn_x_mg += (obs.lastAdyn()(0) - a_dyn_true(0)) / g * 1000.0;
            st.max_adyn_x_err_mg = std::max(st.max_adyn_x_err_mg, adyn_x_err_mg);

            const Vec3 z_true = R_end.transpose() * (-g_w);
            const double zk_err_mg = (obs.zK() - z_true).norm() / g * 1000.0;
            st.max_zk_err_mg = std::max(st.max_zk_err_mg, zk_err_mg);
            st.n_eval++;
        }

        obs.pushPosterior(R_end, p_end, t_end);
    }
    if (st.n_eval > 0) st.mean_adyn_x_err_mg = sum_adyn_x_mg / st.n_eval;
    return st;
}

static std::vector<double> run_sim(bool init_relevel, bool dynamic_start,
                                   bool &saw_trigger, double &trigger_t,
                                   int &ready_before_5s, int &ready_after_5s,
                                   int &frozen_before_5s, int &frozen_after_5s,
                                   double &delta_deg_out, bool &is_static_out,
                                   Vec3 &mean_gyr_out, int &n_init_samp_out)
{
    IeGravityObs obs;
    obs.cfg.enable = true;
    obs.cfg.init_relevel = init_relevel;
    obs.cfg.init_relevel_T = 5.0;
    obs.cfg.grav_start_T = 1.0;
    obs.reset();
    obs.setStartTime(100.0);

    const double tilt_rad = 3.0 * M_PI / 180.0;
    const Mat3 R_true_tilt = ie_R_theta(Eigen::Vector2d(0.0, tilt_rad));
    const Vec3 g_map_up = R_true_tilt.transpose() * Vec3(0.0, 0.0, 9.81);

    saw_trigger = false;
    trigger_t = -1.0;
    ready_before_5s = 0;
    ready_after_5s = 0;
    frozen_before_5s = 0;
    frozen_after_5s = 0;
    delta_deg_out = 0.0;
    mean_gyr_out = Vec3::Zero();
    n_init_samp_out = 0;
    std::vector<double> trace;

    for (int k = 0; k < 70; ++k) {
        double t_beg = 100.0 + 0.1 * k;
        double t_end = t_beg + 0.1;
        double el = t_end - 100.0;
        Vec3 gyr = dynamic_start ? Vec3(0.0, 0.0, 0.02) : Vec3(0.0002, -0.0003, 0.0005);
        Vec3 vel_cur = (dynamic_start || el > 1.5) ? Vec3(1.5, 0.0, 0.0) : Vec3::Zero();
        Vec3 acc = g_map_up + gyr.cross(vel_cur);
        auto imus = make_scan_imus(t_beg, t_end, acc, gyr);
        obs.observeInitImu(imus, 100.0);
        obs.prepareScan(imus, Vec3::Zero(), t_beg, t_end);
        bool st_f = false; double d_m = 0, mv = 0, mg = 0; int ns = 0;
        if (obs.consumeStaticDecisionEvent(st_f, d_m, mv, mg, ns)) {
            mean_gyr_out = obs.initStaticMeanGyr();
            n_init_samp_out = ns;
        }
        if (obs.isThetaFrozen()) {
            if (el < 5.0 - 1e-6) frozen_before_5s++;
            else frozen_after_5s++;
        }
        if (obs.consumeInitRelevelTrigger()) {
            saw_trigger = true;
            trigger_t = el;
            if (obs.hasValidInitMeas()) {
                Vec3 d = ie_relevel_delta_from_up(obs.initMeasUp());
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

        Vec3 t_M = dynamic_start ? Vec3(1.5 * el, 0.0, 0.0)
                                 : Vec3(1.5 * std::max(0.0, el - 1.5), 0.0, 0.0);
        obs.observeInitKinematics(t_M, vel_cur, el);
        obs.pushPosterior(Mat3::Identity(), t_M, t_end);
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
    Vec3 mg_off, mg_stat, mg_dyn, mg_od;
    int ns_off = 0, ns_stat = 0, ns_dyn = 0, ns_od = 0;

    auto tr_off_static = run_sim(false, false, trig_off, t_off, rb_off, ra_off, fb_off, fa_off, d_off, st_off, mg_off, ns_off);
    auto tr_on_static  = run_sim(true,  false, trig_stat, t_stat, rb_stat, ra_stat, fb_stat, fa_stat, d_stat, st_stat, mg_stat, ns_stat);
    auto tr_on_dynamic = run_sim(true,  true,  trig_dyn, t_dyn, rb_dyn, ra_dyn, fb_dyn, fa_dyn, d_dyn, st_dyn, mg_dyn, ns_dyn);
    auto tr_off_dyn    = run_sim(false, true,  trig_off_dyn, t_off_dyn, rb_od, ra_od, fb_od, fa_od, d_off_dyn, st_off_dyn, mg_od, ns_od);

    bool static_skip_bit_identical = (tr_off_static == tr_on_static);
    double b4_mean_gyr_err = (mg_stat - Vec3(0.0002, -0.0003, 0.0005)).norm();

    auto h_pitch_pos = run_analytic_helix(+25.0, 5.0, 0.06, true);
    auto h_pitch_neg = run_analytic_helix(-25.0, 5.0, 0.06, true);
    auto h_level_pos = run_analytic_helix(+25.0, 5.0, 0.06, false);
    auto h_level_neg = run_analytic_helix(-25.0, 5.0, 0.06, false);
    // Pure rotation on 6% slope (v=0) isolates exact dR_fwd half-frame alignment without matched-kernel centripetal curvature
    auto h_rot_pos   = run_analytic_helix(+25.0, 0.0, 0.06, true);
    auto h_rot_neg   = run_analytic_helix(-25.0, 0.0, 0.06, true);

    double max_adyn_x_mg = std::max(
        std::max(h_pitch_pos.max_adyn_x_err_mg, h_pitch_neg.max_adyn_x_err_mg),
        std::max(h_level_pos.max_adyn_x_err_mg, h_level_neg.max_adyn_x_err_mg));
    double max_zk_mg = std::max(
        std::max(h_pitch_pos.max_zk_err_mg, h_pitch_neg.max_zk_err_mg),
        std::max(h_level_pos.max_zk_err_mg, h_level_neg.max_zk_err_mg));
    double max_rot_zk_mg = std::max(h_rot_pos.max_zk_err_mg, h_rot_neg.max_zk_err_mg);

    printf("{\"static_skip_bit_identical\": %s, \"static_detected\": %s, \"static_triggered\": %s, \"static_frozen\": %d, \"dyn_detected_static\": %s, \"dyn_triggered\": %s, \"dyn_trigger_t\": %.3f, \"dyn_ready_before_5s\": %d, \"dyn_ready_after_5s\": %d, \"dyn_frozen_before_5s\": %d, \"dyn_frozen_after_5s\": %d, \"dyn_delta_deg\": %.6f, \"off_dyn_triggered\": %s, \"off_dyn_ready_before_5s\": %d, \"off_dyn_frozen\": %d, \"b4_static_n_samples\": %d, \"b4_mean_gyr_err\": %.12e, \"b4_off_static_detected\": %s, \"b4_off_dyn_detected_static\": %s, \"b2_helix_pitch_pos_adyn_x_mg\": %.12e, \"b2_helix_pitch_neg_adyn_x_mg\": %.12e, \"b2_helix_level_pos_adyn_x_mg\": %.12e, \"b2_helix_level_neg_adyn_x_mg\": %.12e, \"b2_helix_max_adyn_x_mg\": %.12e, \"b2_helix_max_zk_mg\": %.12e, \"b2_pure_rot_max_zk_mg\": %.12e, \"b2_helix_n_eval\": %d}\n",
           static_skip_bit_identical ? "true" : "false",
           st_stat ? "true" : "false",
           trig_stat ? "true" : "false",
           fb_stat + fa_stat,
           st_dyn ? "true" : "false",
           trig_dyn ? "true" : "false",
           t_dyn, rb_dyn, ra_dyn, fb_dyn, fa_dyn, d_dyn,
           trig_off_dyn ? "true" : "false",
           rb_od, fb_od + fa_od,
           ns_stat, b4_mean_gyr_err,
           st_off ? "true" : "false",
           st_off_dyn ? "true" : "false",
           h_pitch_pos.max_adyn_x_err_mg,
           h_pitch_neg.max_adyn_x_err_mg,
           h_level_pos.max_adyn_x_err_mg,
           h_level_neg.max_adyn_x_err_mg,
           max_adyn_x_mg,
           max_zk_mg,
           max_rot_zk_mg,
           h_pitch_pos.n_eval);
    return 0;
}
