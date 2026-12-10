#pragma once
// Packet module `cigar`: a Gaussian pointing along (ax, ay, az), with rms width
// `along` in that direction and `across` in the two others. The shape to launch
// into a channel that is not parallel to a box axis.

#include "packet.hpp"

namespace dirac {

inline cplx env_cigar(const Grid&, const double d[3], const double* p) {
    const double len = std::sqrt(p[0] * p[0] + p[1] * p[1] + p[2] * p[2]);
    const double s = (d[0] * p[0] + d[1] * p[1] + d[2] * p[2]) / len;
    const double r2 = d[0] * d[0] + d[1] * d[1] + d[2] * d[2] - s * s;
    return cplx{std::exp(-s * s / (4.0 * p[3] * p[3]) - r2 / (4.0 * p[4] * p[4])), 0.0};
}
inline const char* check_cigar_env(const Grid&, const double* p) {
    if (!(p[0] * p[0] + p[1] * p[1] + p[2] * p[2] > 0.0)) return "the direction (ax, ay, az) must be a non-zero vector";
    if (!(p[3] > 0.0 && p[4] > 0.0)) return "along and across must be positive";
    return nullptr;
}

inline constexpr Envelope kEnvCigar = {
    "cigar", "Gaussian elongated along a direction", 5,
    {"ax", "ay", "az", "along", "across"}, {0.0, 0.0, 1.0, 1.5, 0.5}, env_cigar, check_cigar_env};

}  // namespace dirac
