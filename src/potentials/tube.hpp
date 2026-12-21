#pragma once
// Potential module `tube`: a narrow straight channel,
//   height exp(-d^2 / (2 w^2)),   d = distance to the straight line through
//   (x0, y0, z0) along `axis`;   as a term of V a negative height attracts.

#include "potential.hpp"

namespace dirac {

inline double shape_tube(const Grid& g, const double x[3], const double* p) {
    const int axis = static_cast<int>(p[2]);
    double d2 = 0.0;
    for (int d = 0; d < 3; ++d) {
        if (d != axis) {
            const double dx = wrap(g, d, x[d] - p[3 + d]);
            d2 += dx * dx;
        }
    }
    return p[0] * std::exp(-d2 / (2.0 * p[1] * p[1]));
}
inline const char* check_tube(const Grid&, const double* p) {
    if (!(p[1] > 0.0)) return "w must be positive";
    if (p[2] != 0.0 && p[2] != 1.0 && p[2] != 2.0) return "axis must be x, y or z";
    return nullptr;
}

inline constexpr PotShape kShapeTube = {{"tube", "straight channel along an axis", 6,
    {"height", "w", "axis", "x0", "y0", "z0"}, {0.0, 1.0, 2.0, 0.0, 0.0, 0.0}}, shape_tube, check_tube};

}  // namespace dirac
