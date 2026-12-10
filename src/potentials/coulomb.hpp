#pragma once
// Potential module `coulomb`: attraction to a point charge with a softened core,
//   V = -Z / sqrt(d^2 + a^2),  d = distance to (x0, y0, z0).
// For a -> 0 this is the Coulomb potential of a nucleus; unlike the Gaussian
// well its gradient keeps growing towards the centre. The 1/d tail is cut at
// the edge of the periodic box, so keep the state well inside.

#include "potential.hpp"

namespace dirac {

inline double shape_coulomb(const Grid& g, const double x[3], const double* p) {
    double d2 = 0.0;
    for (int d = 0; d < 3; ++d) {
        const double dx = wrap(g, d, x[d] - p[2 + d]);
        d2 += dx * dx;
    }
    return -p[0] / std::sqrt(d2 + p[1] * p[1]);
}
inline const char* check_coulomb(const Grid&, const double* p) {
    return (p[1] > 0.0) ? nullptr : "a must be positive";
}

inline constexpr PotShape kShapeCoulomb = {
    "coulomb", "point charge with a softened core, -Z / sqrt(d^2 + a^2)", 5,
    {"Z", "a", "x0", "y0", "z0"}, {1.0, 0.1, 0.0, 0.0, 0.0}, shape_coulomb, check_coulomb};

}  // namespace dirac
