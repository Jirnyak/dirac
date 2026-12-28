#pragma once
// The Schroedinger equation: the kinetic operator hbar^2 k^2 / 2m and its velocity along n, hbar k.n / m.

#include "../language.hpp"

namespace kernel {

struct Schroedinger {
    double m, hbar;
    KERNEL_HD void at(const double k[kAxes], cplx* out) const {
        double k2 = 0.0;
        for (int d = 0; d < kAxes; ++d) {
            k2 += k[d] * k[d];
        }
        *out = {hbar * hbar * k2 / (2.0 * m), 0.0};
    }
};
KERNEL_FUNCTION(Schroedinger, "schroedinger", "", "m hbar");

struct SchroedingerVelocity {
    double m, hbar, n[kAxes];
    KERNEL_HD void at(const double k[kAxes], cplx* out) const {
        *out = {0.0, 0.0};
        for (int d = 0; d < kAxes; ++d) {
            out->re += hbar * n[d] * k[d] / m;
        }
    }
};
KERNEL_FUNCTION(SchroedingerVelocity, "schroedinger_velocity", "", "m hbar n*=0");

}  // namespace kernel
