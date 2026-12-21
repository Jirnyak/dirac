#pragma once
// Potential module `gauss`: a well or a barrier around the point (x0, y0, z0),
//   height exp(-d^2 / (2 w^2)),   d = distance to that point;   as a term of V a
//   negative height attracts.

#include "potential.hpp"

namespace dirac {

inline double shape_gauss(const Grid& g, const double x[3], const double* p) {
    double d2 = 0.0;
    for (int d = 0; d < 3; ++d) {
        const double dx = wrap(g, d, x[d] - p[2 + d]);
        d2 += dx * dx;
    }
    return p[0] * std::exp(-d2 / (2.0 * p[1] * p[1]));
}
inline const char* check_gauss(const Grid&, const double* p) {
    return (p[1] > 0.0) ? nullptr : "w must be positive";
}

inline constexpr PotShape kShapeGauss = {{"gauss", "well or barrier around a point", 5,
    {"height", "w", "x0", "y0", "z0"}, {0.0, 1.0, 0.0, 0.0, 0.0}}, shape_gauss, check_gauss};

}  // namespace dirac
