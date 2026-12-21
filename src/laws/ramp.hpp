#pragma once
// Law `ramp`: a smooth switch from 0 to `to`, beginning at t0 and taking the
// time T,
//   f = 0 before t0,   to sin^2(pi (t - t0) / 2T) during it,   to afterwards;
// the rate of change is zero at both ends.

#include "core.hpp"
#include "law.hpp"

namespace dirac {

inline double law_ramp(double t, const double* p) {
    const double s = (t - p[1]) / p[2];
    if (!(s > 0.0)) return 0.0;
    if (s >= 1.0) return p[0];
    const double q = std::sin(0.5 * kPi * s);
    return p[0] * q * q;
}

inline const char* check_ramp(const double* p) {
    return (p[2] > 0.0) ? nullptr : "T must be positive";
}

inline constexpr Law kLawRamp = {
    {"ramp", "smooth switch from 0 to `to`, from t0 on, in the time T", 3, {"to", "t0", "T"}, {0.0, 0.0, 1.0}},
    law_ramp, check_ramp};

}  // namespace dirac
