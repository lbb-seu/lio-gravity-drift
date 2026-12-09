// IEV2-A5 verification (synthetic, no data, no GT):
// Frame-1 common/differential cross-covariance P_cd produced by predict_ie alone,
// with the current df_dx_ie (contains -[R^T w_E]x in the rot-rot block, i.e. -[w_E]x dphi_W)
// versus the same F with only that block removed.
#include <cmath>
#include <cstdio>
#include <Eigen/Dense>
#include "use-ikfom.hpp"

using Mat3 = Eigen::Matrix3d;
using Vec3 = Eigen::Vector3d;
using Mat25 = Eigen::Matrix<double, 25, 25>;

static Eigen::Matrix<double, 25, 25> df_dx_noE(state_ie &s, const input_ikfom &in) {
    Eigen::Matrix<double, 25, 25> F = df_dx_ie(s, in);
    F.block<3, 3>(3, 3).setZero();  // drop -[R^T w_E]x  <=>  -[w_E]x dphi_W
    return F;
}

static void dummy_h(state_ie &, esekfom::dyn_share_datastruct<double> &) {}

struct CD { Eigen::Matrix2d Pcc, Pdd, Pcd; };

static CD split(const Mat25 &P, const Mat3 &R) {
    Mat25 Pw = P;
    Pw.block<3, 25>(3, 0) = R * Pw.block<3, 25>(3, 0);
    Pw.block<25, 3>(0, 3) = Pw.block<25, 3>(0, 3) * R.transpose();
    const int id4[4] = {3, 4, 21, 22};
    Eigen::Matrix4d Pt;
    for (int a = 0; a < 4; ++a) for (int b = 0; b < 4; ++b) Pt(a, b) = Pw(id4[a], id4[b]);
    const double s2 = std::sqrt(0.5);
    Eigen::Matrix4d T;
    T << s2, 0, s2, 0,  0, s2, 0, s2,  s2, 0, -s2, 0,  0, s2, 0, -s2;
    Eigen::Matrix4d C = T * Pt * T.transpose();
    return {C.block<2, 2>(0, 0), C.block<2, 2>(2, 2), C.block<2, 2>(0, 2)};
}

int main() {
    const double lat = 49.24;
    ie_set_latitude_deg(lat);
    const double d2r = M_PI / 180.0;
    const Mat3 R0 = ie_exp_so3(Vec3(0.01, -0.02, 0.7));
    state_ie s0;
    s0.rot = SO3(Eigen::Quaterniond(R0));
    s0.w_E = vect2(Eigen::Vector2d::Zero());
    const double sigma_w = ie_sigma_w_e(lat);
    const double var_sens = std::pow(5.0 * d2r / 3600.0, 2);
    const Mat25 P0 = ie_build_init_P(R0, false, 3.0, 0.1, var_sens, var_sens, sigma_w, 0.0, 1.0);

    input_ikfom in;
    const Vec3 wE_w(0.0, 0.0, ie_get_omega_e_z());
    in.gyro = vect3(R0.transpose() * wE_w);
    in.acc = vect3(R0.transpose() * Vec3(0, 0, IE_G_MAG));

    const double dt = 0.0025, T = 0.1;
    Eigen::Matrix<double, 14, 14> Q = Eigen::Matrix<double, 14, 14>::Zero();
    Q.block<3, 3>(0, 0) = 1.9039e-9 / dt * Mat3::Identity();
    Q.block<3, 3>(3, 3) = 0.25 / dt * Mat3::Identity();
    Q.block<3, 3>(6, 6) = Eigen::Vector3d(1.4e-12, 1.4e-12, 3.92e-14).asDiagonal();
    Q.block<3, 3>(6, 6) /= dt;
    Q.block<3, 3>(9, 9) = 3.208e-9 / dt * Mat3::Identity();
    double epsi[25];
    for (double &e : epsi) e = 1e-3;

    for (int variant = 0; variant < 2; ++variant) {
        esekfom::esekf<state_ie, 14, input_ikfom> kf;
        if (variant == 0) kf.init_dyn_share(get_f_ie, df_dx_ie, df_dw_ie, dummy_h, 4, epsi);
        else              kf.init_dyn_share(get_f_ie, df_dx_noE, df_dw_ie, dummy_h, 4, epsi);
        kf.change_x(s0);
        Mat25 Pc = P0; kf.change_P(Pc);
        double t = 0.0, dtt = dt;
        while (t < T - 1e-12) { kf.predict_ie(dtt, Q, in); t += dt; }
        const Mat3 R = kf.get_x().rot.toRotationMatrix();
        CD cd = split(kf.get_P(), R);
        const double anti = 0.5 * (cd.Pcd(1, 0) - cd.Pcd(0, 1));
        const Eigen::Matrix2d reg = cd.Pcd * cd.Pdd.inverse();
        printf("{\"variant\":\"%s\",\"Pcc\":%.4e,\"Pdd\":%.4e,\"Pcd\":[%.4e,%.4e,%.4e,%.4e],"
               "\"Pcd_antisym\":%.4e,\"antisym_over_Pcc_rad\":%.4e,\"pred_OmegaE_sinphi_T\":%.4e,"
               "\"reg_offdiag\":[%.3e,%.3e]}\n",
               variant == 0 ? "with_-[wE]x_dphiW" : "without",
               cd.Pcc(0, 0), cd.Pdd(0, 0), cd.Pcd(0, 0), cd.Pcd(0, 1), cd.Pcd(1, 0), cd.Pcd(1, 1),
               anti, anti / cd.Pcc(0, 0), ie_get_omega_e_z() * T, reg(0, 1), reg(1, 0));
    }
    return 0;
}
