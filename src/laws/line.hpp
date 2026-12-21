#pragma once
// Law `line`: uniform change, f = rate t. On a position it is uniform motion
// with the velocity `rate`.

#include "law.hpp"

namespace dirac {

inline double law_line(double t, const double* p) {
    return p[0] * t;
}

inline const char* check_line(const double*) {
    return nullptr;
}

inline constexpr Law kLawLine = {{"line", "uniform change, rate t", 1, {"rate"}, {0.0}}, law_line, check_line};

}  // namespace dirac
