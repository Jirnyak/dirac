#pragma once
// sum_d b_d x_d^2: of r the square of a coordinate, of k a kinetic operator hbar^2 k^2 / 2m with a mass for every axis.

#include "../language.hpp"

namespace kernel {

struct Square {
    double b[kAxes];
    KERNEL_HD void at(const double x[kAxes], cplx* out) const {
        *out = {0.0, 0.0};
        for (int d = 0; d < kAxes; ++d) {
            out->re += b[d] * x[d] * x[d];
        }
    }
};
KERNEL_FUNCTION(Square, "square", "", "b*=0");

}  // namespace kernel
