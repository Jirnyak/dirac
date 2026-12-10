#pragma once
// Packet module `gauss`: a Gaussian with rms widths sx, sy, sz of |Psi|^2 along
// the box axes.

#include "packet.hpp"

namespace dirac {

inline cplx env_gauss(const Grid& g, const double d[3], const double* p) {
    double e = 0.0;
    for (int a = 0; a < 3; ++a) {
        if (g.n[a] > 1) {
            e -= d[a] * d[a] / (4.0 * p[a] * p[a]);
        }
    }
    return cplx{std::exp(e), 0.0};
}
inline const char* check_gauss_env(const Grid& g, const double* p) {
    for (int a = 0; a < 3; ++a) {
        if (g.n[a] > 1 && !(p[a] > 0.0)) return "the width must be positive on every active axis";
    }
    return nullptr;
}

inline constexpr Envelope kEnvGauss = {
    "gauss", "Gaussian with rms widths along the box axes", 3,
    {"sx", "sy", "sz"}, {1.5, 1.5, 1.5}, env_gauss, check_gauss_env};

}  // namespace dirac
