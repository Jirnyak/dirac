#pragma once
// Potential module `uniform`: the same value, `height`, everywhere. As a term of V it is
// only a phase of the whole wave function; as a scalar term it changes the mass,
// as an absorbing term it is a decay at the same rate everywhere.

#include "potential.hpp"

namespace dirac {

inline double shape_uniform(const Grid&, const double*, const double* p) {
    return p[0];
}
inline const char* check_uniform(const Grid&, const double*) {
    return nullptr;
}

inline constexpr PotShape kShapeUniform = {
    {"uniform", "the same value everywhere", 1, {"height"}, {0.0}}, shape_uniform, check_uniform};

}  // namespace dirac
