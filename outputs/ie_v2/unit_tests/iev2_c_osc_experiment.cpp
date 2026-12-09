// IEV2-A4 offline experiment: reproduce intra-frame IEKF oscillation (large common-mode prior,
// Theta_hat != 0, multiple IEKF iterations) and compare projector / transport variants.
//   A: moving G(Theta_j), exp(-dphi) transport            (current code)
//   B: frozen G(Theta^-), exp(-dphi) transport            (P_tilde^W fixed across iterations)
//   C: P_tilde^- built at x^- (frozen), exact J_r transport
//   D: moving G(Theta_j), exact J_r transport
#include <cmath>
#include <cstdio>
#include <random>
#include <vector>
#include <Eigen/Dense>
#include "use-ikfom.hpp"

using Vec2 = Eigen::Vector2d; using Vec3 = Eigen::Vector3d; using Mat3 = Eigen::Matrix3d;
using Mat25 = Eigen::Matrix<double, 25, 25>; using Vec25 = Eigen::Matrix<double, 25, 1>;
static const double D2R = M_PI / 180.0;

static std::vector<Vec3> g_pL, g_nM; static std::vector<double> g_d;
static void hfun(const state_ie &s, Eigen::MatrixXd &Hx, Eigen::VectorXd &h) {
    const int M = (int)g_pL.size();
    Hx = Eigen::MatrixXd::Zero(M, 25); h = Eigen::VectorXd::Zero(M);
    for (int i = 0; i < M; ++i) {
        Vec3 pm = ie_point_to_map(s, g_pL[i]);
        h(i) = -(g_nM[i].dot(pm) + g_d[i]);
        Hx.row(i) = ie_point_plane_jac(s, g_pL[i], g_nM[i], false, false);
    }
}

struct Res { std::vector<double> step_deg; std::vector<Vec2> th; double final_dth_deg; bool finite; };

static Res run(int variant, const state_ie &x0, const Mat25 &P0, int n_iter) {
    Res r; r.finite = true;
    state_ie x = x0;
    const Vec2 th0(x0.theta[0], x0.theta[1]);
    const double Rl = 0.001;
    Mat25 Pt0 = ie_subspace_decoupled_P(P0, x0.rot.toRotationMatrix(), th0);
    for (int it = 0; it < n_iter; ++it) {
        Eigen::MatrixXd Hx; Eigen::VectorXd h; hfun(x, Hx, h);
        Vec25 dprev; x.boxminus(dprev, x0);
        Mat25 ML = (Hx.transpose() * Hx) / Rl; ML = 0.5 * (ML + ML.transpose());
        Vec25 HTr = (Hx.transpose() * h) / Rl;
        Mat25 St;
        if (variant == 0 || variant == 1 || variant == 3) {
            Mat25 Ptr = P0;
            for (int idx : {3, 6}) {
                Vec3 dphi = dprev.segment<3>(idx);
                Mat3 T = (variant == 3) ? Mat3(ie_J_l_so3(dphi).transpose()) : ie_exp_so3(-dphi);
                Ptr.block<3, 25>(idx, 0) = T * Ptr.block<3, 25>(idx, 0);
                Ptr.block<25, 3>(0, idx) = Ptr.block<25, 3>(0, idx) * T.transpose();
            }
            Vec2 thp = (variant == 1) ? th0 : Vec2(x.theta[0], x.theta[1]);
            St = ie_subspace_decoupled_S_L(Ptr, x.rot.toRotationMatrix(), ML, thp);
        } else if (variant == 5) {
            // E': frozen Pi(Theta^-) -> P_tilde^- once, carried by exp(-dphi) + gauge T_j
            Mat25 Ptr = Pt0;
            for (int idx : {3, 6}) {
                Mat3 T = ie_exp_so3(Vec3(-dprev.segment<3>(idx)));
                Ptr.block<3, 25>(idx, 0) = T * Ptr.block<3, 25>(idx, 0);
                Ptr.block<25, 3>(0, idx) = Ptr.block<25, 3>(0, idx) * T.transpose();
            }
            Vec2 thj(x.theta[0], x.theta[1]);
            Eigen::Matrix<double, 3, 2> Dj = (ie_J_l_so3(Vec3(thj(0), thj(1), 0)) - ie_J_l_so3(Vec3(th0(0), th0(1), 0))).leftCols<2>();
            Mat25 Tg = Mat25::Identity();
            Tg.block<3, 2>(3, 21) = x.rot.toRotationMatrix().transpose() * Dj;
            Mat25 Pe = Tg * Ptr * Tg.transpose();
            Vec25 d = Tg * dprev;
            St = ie_subspace_decoupled_S_L(Pe, ML);
            Vec25 dn = St * (HTr + ML * d);
            Vec25 stp = dn - d;
            if (!stp.allFinite()) { r.finite = false; break; }
            x.boxplus(stp);
            r.step_deg.push_back(stp.segment<2>(21).norm() / D2R);
            r.th.push_back(Vec2(x.theta[0], x.theta[1]) / D2R);
            continue;
        } else if (variant == 4) {
            // E: moving G(Theta_j) + exp(-dphi) + Theta-gauge transport T_j: rot += R_j^T (J_l(a_j)-J_l(a^-))E dTheta
            Mat25 Ptr = P0;
            for (int idx : {3, 6}) {
                Mat3 T = ie_exp_so3(Vec3(-dprev.segment<3>(idx)));
                Ptr.block<3, 25>(idx, 0) = T * Ptr.block<3, 25>(idx, 0);
                Ptr.block<25, 3>(0, idx) = Ptr.block<25, 3>(0, idx) * T.transpose();
            }
            Vec2 thj(x.theta[0], x.theta[1]);
            Eigen::Matrix<double, 3, 2> Dj = (ie_J_l_so3(Vec3(thj(0), thj(1), 0)) - ie_J_l_so3(Vec3(th0(0), th0(1), 0))).leftCols<2>();
            Mat25 Tg = Mat25::Identity();
            Tg.block<3, 2>(3, 21) = x.rot.toRotationMatrix().transpose() * Dj;
            Mat25 Pe = Tg * Ptr * Tg.transpose();
            Vec25 d = Tg * dprev;
            St = ie_subspace_decoupled_S_L(Pe, x.rot.toRotationMatrix(), ML, thj);
            Vec25 dn = St * (HTr + ML * d);
            Vec25 stp = dn - d;
            if (!stp.allFinite()) { r.finite = false; break; }
            x.boxplus(stp);
            r.step_deg.push_back(stp.segment<2>(21).norm() / D2R);
            r.th.push_back(Vec2(x.theta[0], x.theta[1]) / D2R);
            continue;
        } else {
            Mat25 Pe = Pt0;
            for (int idx : {3, 6}) {
                Mat3 T = ie_J_l_so3(Vec3(dprev.segment<3>(idx))).transpose();
                Pe.block<3, 25>(idx, 0) = T * Pe.block<3, 25>(idx, 0);
                Pe.block<25, 3>(0, idx) = Pe.block<25, 3>(0, idx) * T.transpose();
            }
            St = ie_subspace_decoupled_S_L(Pe, ML);
        }
        Vec25 dnext = St * (HTr + ML * dprev);
        Vec25 step = dnext - dprev;
        if (!step.allFinite()) { r.finite = false; break; }
        x.boxplus(step);
        r.step_deg.push_back(step.segment<2>(21).norm() / D2R);
        r.th.push_back(Vec2(x.theta[0], x.theta[1]) / D2R);
    }
    Vec25 dtot; x.boxminus(dtot, x0);
    r.final_dth_deg = dtot.segment<2>(21).norm() / D2R;
    return r;
}

int main(int argc, char **argv) {
    ie_set_latitude_deg(49.24);
    const double th_mag_deg = (argc > 1) ? atof(argv[1]) : 0.1;
    const double yaw_err_deg = (argc > 2) ? atof(argv[2]) : 0.03;
    const int n_iter = (argc > 3) ? atoi(argv[3]) : 8;
    const unsigned seed = (argc > 4) ? atoi(argv[4]) : 1;
    std::mt19937_64 rng(seed); std::uniform_real_distribution<double> u(-1, 1); std::normal_distribution<double> nd(0, 1);

    state_ie x0;
    x0.pos = vect3(Vec3::Zero());
    Mat3 RW = ie_exp_so3(Vec3(0.3 * D2R, -0.2 * D2R, 40 * D2R));
    x0.rot = SO3(Eigen::Quaterniond(RW));
    x0.offset_R_L_I = SO3(Eigen::Quaterniond::Identity()); x0.offset_T_L_I = vect3(Vec3::Zero());
    x0.vel = vect3(Vec3(8, 0, 0)); x0.bg = vect3(Vec3::Zero()); x0.ba = vect3(Vec3::Zero());
    double az = 2 * M_PI * 0.5 * (u(rng) + 1);
    Vec2 th0(th_mag_deg * D2R * std::cos(az), th_mag_deg * D2R * std::sin(az));
    x0.theta = vect2(th0); x0.w_E = vect2(Vec2::Zero());

    Vec25 dg = Vec25::Zero();
    dg.segment<3>(0).setConstant(1e-6); dg.segment<3>(3).setConstant(5e-10); dg.segment<3>(6).setConstant(1e-8);
    dg.segment<3>(9).setConstant(1e-8); dg.segment<3>(12).setConstant(1e-4); dg.segment<3>(15).setConstant(1e-10);
    dg.segment<3>(18).setConstant(1e-6); dg.segment<2>(21).setConstant(5e-10); dg.segment<2>(23).setConstant(1e-10);
    Mat25 P0 = dg.asDiagonal();
    auto B = ie_common_mode_B(RW, false, th0);
    const double sc = 3.0 * D2R;
    P0 += sc * sc * B * B.transpose();

    // True state: observable tilt/yaw/pos errors (world frame) + unobservable common-mode shift
    Vec25 dtrue = Vec25::Zero();
    dtrue.segment<3>(0) = Vec3(0.02, -0.01, 0.01);
    Vec3 dphiW(0.01 * D2R, -0.008 * D2R, yaw_err_deg * D2R);
    dtrue.segment<3>(3) = RW.transpose() * dphiW;
    dtrue += B * Vec2(0.15 * D2R, -0.1 * D2R);
    state_ie xt = x0; xt.boxplus(dtrue);
    const Mat3 Rmt = ie_R_theta(xt.theta).transpose() * xt.rot.toRotationMatrix();
    const Vec3 pt(xt.pos[0], xt.pos[1], xt.pos[2]);
    g_pL.clear(); g_nM.clear(); g_d.clear();
    auto add = [&](const Vec3 &pm, const Vec3 &nM) {
        Vec3 pL = Rmt.transpose() * (pm - pt);
        g_pL.push_back(pL); g_nM.push_back(nM); g_d.push_back(-nM.dot(pm) + 0.02 * nd(rng));
    };
    for (int i = 0; i < 600; ++i) add(Vec3(40 * u(rng), 40 * u(rng), -1.8), Vec3(0, 0, 1));          // road
    for (int i = 0; i < 300; ++i) add(Vec3(40 * u(rng), 8.0, 4 * u(rng) + 2), Vec3(0, -1, 0));      // wall L
    for (int i = 0; i < 300; ++i) add(Vec3(40 * u(rng), -9.0, 4 * u(rng) + 2), Vec3(0, 1, 0));      // wall R
    for (int i = 0; i < 100; ++i) add(Vec3(35.0, 8 * u(rng), 4 * u(rng) + 2), Vec3(-1, 0, 0));      // facade

    printf("Theta0=(%.4f,%.4f)deg yaw_err=%.3fdeg sigma_c=3deg n_iter=%d\n", th0(0) / D2R, th0(1) / D2R, yaw_err_deg, n_iter);
    const char *names[6] = {"A moving-G,exp(-dphi)", "B frozen-G,exp(-dphi)", "C frozen-Ptilde,J_r", "D moving-G,J_r", "E moving-G,gauge-T", "E2 frozen-Ptilde,gauge-T"};
    for (int v = 0; v < 6; ++v) {
        Res r = run(v, x0, P0, n_iter);
        printf("%-24s finite=%d final|dTheta|=%.5fdeg steps(deg):", names[v], (int)r.finite, r.final_dth_deg);
        for (size_t k = 0; k < r.step_deg.size(); ++k) printf(" %.2e", r.step_deg[k]);
        printf("\n");
    }
    return 0;
}
