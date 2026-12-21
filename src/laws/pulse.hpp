#pragma once
// Law `pulse`: a Gaussian pulse around the moment t0 of duration T,
//   f = amp exp(-(t - t0)^2 / (2 T^2)).

#include "law.hpp"

#include <cmath>

namespace dirac {

inline double law_pulse(double t, const double* p) {
    const double s = (t - p[1]) / p[2];
    return p[0] * std::exp(-0.5 * s * s);
}

inline const char* check_pulse(const double* p) {
    return (p[2] > 0.0) ? nullptr : "T must be positive";
}

inline constexpr Law kLawPulse = {
    {"pulse", "Gaussian pulse around t0 of duration T", 3, {"amp", "t0", "T"}, {0.0, 0.0, 1.0}}, law_pulse, check_pulse};

}  // namespace dirac
