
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
    // Print raw hex of all doubles to verify exact bit-for-bit equality!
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
