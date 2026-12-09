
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
