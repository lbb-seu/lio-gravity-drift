
#include <cstdio>
#include <cstring>
#include <cstdint>
#include <Eigen/Dense>
#include "use-ikfom.hpp"

static void dump_hex(const void *ptr, size_t nbytes) {
    const uint8_t *b = reinterpret_cast<const uint8_t *>(ptr);
    for (size_t i = 0; i < nbytes; ++i) printf("%02x", b[i]);
}

static void h_orig(state_ikfom &s, esekfom::dyn_share_datastruct<double> &ekfom) {
    ekfom.h_x = Eigen::MatrixXd::Zero(6, 12);
    ekfom.h = Eigen::VectorXd::Zero(6);
    for (int i = 0; i < 6; ++i) {
        ekfom.h_x(i, i % 3) = (i < 3) ? 1.0 : -0.5;
        ekfom.h_x(i, 3 + (i % 3)) = 0.2 * (i + 1);
        ekfom.h(i) = 0.01 * (i - 2.5) - s.pos[i % 3] * 0.1;
    }
    ekfom.valid = true;
}

int main() {
    double epsi[23];
    std::fill(epsi, epsi + 23, 0.001);
    esekfom::esekf<state_ikfom, 12, input_ikfom> kf;
    kf.init_dyn_share(get_f, df_dx, df_dw, h_orig, 4, epsi);
    state_ikfom x = kf.get_x();
    x.grav = S2(Eigen::Vector3d(0.0, 0.0, -9.81));
    kf.change_x(x);
    auto P = kf.get_P();
    P.setIdentity();
    P *= 0.01;
    kf.change_P(P);

    auto Q = process_noise_cov();
    input_ikfom in;
    in.acc = vect3(Eigen::Vector3d(0.1, -0.05, 9.82));
    in.gyro = vect3(Eigen::Vector3d(0.01, -0.02, 0.03));
    double dt = 0.005;
    for (int k = 0; k < 20; ++k) kf.predict(dt, Q, in);
    double solve_t = 0.0;
    kf.update_iterated_dyn_share_modified(0.001, solve_t);

    auto xf = kf.get_x();
    auto Pf = kf.get_P();
    double out[19];
    for (int i = 0; i < 3; ++i) out[i] = xf.pos[i];
    for (int i = 0; i < 4; ++i) out[3 + i] = xf.rot.coeffs()[i];
    for (int i = 0; i < 3; ++i) out[7 + i] = xf.vel[i];
    for (int i = 0; i < 3; ++i) out[10 + i] = xf.bg[i];
    for (int i = 0; i < 3; ++i) out[13 + i] = xf.ba[i];
    for (int i = 0; i < 3; ++i) out[16 + i] = xf.grav[i];
    dump_hex(out, sizeof(out));
    dump_hex(Pf.data(), 23 * 23 * sizeof(double));
    printf("\n");
    return 0;
}
