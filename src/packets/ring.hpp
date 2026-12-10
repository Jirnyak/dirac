#pragma once
// Packet module `ring`: a ring current. A round Gaussian of width s in the xy
// plane (sz along z) times (x + i y)^M, or its complex conjugate for M < 0. It
// carries the orbital angular momentum M hbar about the z axis through the
// centre; M = 1 and -1 are the p-like states of a round well.

#include "packet.hpp"

namespace dirac {

inline cplx env_ring(const Grid& g, const double d[3], const double* p) {
    double e = -(d[0] * d[0] + d[1] * d[1]) / (4.0 * p[0] * p[0]);
    if (g.n[2] > 1) {
        e -= d[2] * d[2] / (4.0 * p[1] * p[1]);
    }
    const int M = static_cast<int>(p[2]);
    cplx v{std::exp(e), 0.0};
    for (int k = 0; k < std::abs(M); ++k) {
        v = v * cplx{d[0], M > 0 ? d[1] : -d[1]};
    }
    return v;
}
inline const char* check_ring_env(const Grid& g, const double* p) {
    if (g.n[0] == 1 || g.n[1] == 1) return "a ring current needs the x and y axes";
    if (!(p[0] > 0.0)) return "s must be positive";
    if (g.n[2] > 1 && !(p[1] > 0.0)) return "sz must be positive";
    if (p[2] != std::round(p[2])) return "M must be a whole number";
    return nullptr;
}

inline constexpr Envelope kEnvRing = {
    "ring", "ring current with orbital momentum M about z", 3,
    {"s", "sz", "M"}, {1.0, 1.0, 1.0}, env_ring, check_ring_env};

}  // namespace dirac
