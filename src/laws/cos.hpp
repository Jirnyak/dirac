#pragma once
// Law `cos`: an oscillation, f = amp cos(omega t + phase).

#include "law.hpp"

#include <cmath>

namespace dirac {

inline double law_cos(double t, const double* p) {
    return p[0] * std::cos(p[1] * t + p[2]);
}

inline const char* check_cos(const double*) {
    return nullptr;
}

inline constexpr Law kLawCos = {
    {"cos", "oscillation, amp cos(omega t + phase)", 3, {"amp", "omega", "phase"}, {0.0, 1.0, 0.0}}, law_cos, check_cos};

}  // namespace dirac
