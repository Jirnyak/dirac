#pragma once
// Potential module `helix`: a helical channel,
//   height exp(-d^2 / (2 w^2)),   as a term of V a negative height attracts,
// where d is the distance to the curve that winds around the line through
// (x0, y0, z0) along `axis` with radius R, one turn per |pitch|; the sign of
// pitch is the handedness. The distance is taken across the channel: of a
// displacement in the plane across the axis, the radial part counts fully and
// the part along the azimuth is reduced by 1 / sqrt(1 + (2 pi R / pitch)^2),
// because it runs partly along the channel. The cross-section of the channel
// is then round (exactly so for d small compared with the radius of curvature).

#include "potential.hpp"

namespace dirac {

inline double shape_helix(const Grid& g, const double x[3], const double* p) {
    const int axis = static_cast<int>(p[2]);
    const int u = (axis + 1) % 3, v = (axis + 2) % 3;
    const double q = 2.0 * kPi / p[4];
    const double turn = q * (x[axis] - p[5 + axis]);
    const double cs = std::cos(turn), sn = std::sin(turn);
    const double du = wrap(g, u, x[u] - p[5 + u] - p[3] * cs);
    const double dv = wrap(g, v, x[v] - p[5 + v] - p[3] * sn);
    const double radial = du * cs + dv * sn;
    const double azimuthal = -du * sn + dv * cs;
    const double d2 = radial * radial + azimuthal * azimuthal / (1.0 + p[3] * p[3] * q * q);
    return p[0] * std::exp(-d2 / (2.0 * p[1] * p[1]));
}
inline const char* check_helix(const Grid& g, const double* p) {
    if (!(p[1] > 0.0)) return "w must be positive";
    if (p[2] != 0.0 && p[2] != 1.0 && p[2] != 2.0) return "axis must be x, y or z";
    if (g.n[0] == 1 || g.n[1] == 1 || g.n[2] == 1) return "a helix needs a 3D grid";
    if (p[4] == 0.0) return "pitch must be non-zero";
    {
        const int axis = static_cast<int>(p[2]);
        const double across = std::fmin(g.L[(axis + 1) % 3], g.L[(axis + 2) % 3]);
        if (std::fabs(p[3]) + 2.0 * p[1] > 0.5 * across) return "the helix and its channel do not fit into the box";
    }
    const double turns = g.L[static_cast<int>(p[2])] / std::fabs(p[4]);
    if (std::fabs(turns - std::round(turns)) > 1e-9) {
        return "the box length along the helix must be a whole number of turns";
    }
    return nullptr;
}

inline constexpr PotShape kShapeHelix = {{"helix", "helical channel winding around an axis", 8,
    {"height", "w", "axis", "R", "pitch", "x0", "y0", "z0"}, {0.0, 1.0, 2.0, 1.0, 1.0, 0.0, 0.0, 0.0}},
    shape_helix, check_helix};

}  // namespace dirac
