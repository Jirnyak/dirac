#pragma once
// Potential module `slab`: a plateau of that height and of thickness len across
// `axis`, centred at s0, with smooth edges of width w:
//   height/2 [tanh((u + len/2)/w) - tanh((u - len/2)/w)],  u = distance to s0.
// As a term of V each edge is a layer of electric field ~ height/w along the
// axis; the two edges have opposite fields, so the slab is a dipole layer pair
// and V stays periodic.

#include "potential.hpp"

namespace dirac {

inline double shape_slab(const Grid& g, const double x[3], const double* p) {
    const int axis = static_cast<int>(p[2]);
    const double u = wrap(g, axis, x[axis] - p[3]);
    return 0.5 * p[0] * (std::tanh((u + 0.5 * p[4]) / p[1]) - std::tanh((u - 0.5 * p[4]) / p[1]));
}
inline const char* check_slab(const Grid& g, const double* p) {
    if (!(p[1] > 0.0)) return "w must be positive";
    if (p[2] != 0.0 && p[2] != 1.0 && p[2] != 2.0) return "axis must be x, y or z";
    if (!(p[4] > 0.0)) return "len must be positive";
    const int axis = static_cast<int>(p[2]);
    if (g.n[axis] == 1) return "the slab axis is switched off";
    if (0.5 * p[4] + 5.0 * p[1] > 0.5 * g.L[axis]) return "the slab and its edges do not fit into the box";
    return nullptr;
}

inline constexpr PotShape kShapeSlab = {{"slab", "plateau across an axis; its edges are layers of axial field", 5,
    {"height", "w", "axis", "s0", "len"}, {0.0, 1.0, 2.0, 0.0, 1.0}}, shape_slab, check_slab};

}  // namespace dirac
