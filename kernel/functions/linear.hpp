#pragma once
// a.x: of r a coordinate (it jumps at the seam of the box), of k a momentum over hbar, a velocity, a kinetic operator
// linear in k.

#include "../language.hpp"

namespace kernel {

struct Linear {
    double a[kAxes];
    KERNEL_HD void at(const double x[kAxes], cplx* out) const {
        *out = {0.0, 0.0};
        for (int d = 0; d < kAxes; ++d) {
            out->re += a[d] * x[d];
        }
    }
};
KERNEL_FUNCTION(Linear, "linear", "", "a*=0");

}  // namespace kernel
