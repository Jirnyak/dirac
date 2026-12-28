#pragma once
// height exp(-sum_d x_d^2 / (2 w_d^2)) e^{i k.x}: a well, a hill, a tube (infinite along an axis whose width is inf) and, with
// a wave vector, a packet; one whose square has the width s is w = s sqrt(2).

#include "../language.hpp"

namespace kernel {

struct Gauss {
    double height, w[kAxes], k[kAxes];
    KERNEL_HD void at(const double x[kAxes], cplx* out) const {
        double e = 0.0, phase = 0.0;
        for (int d = 0; d < kAxes; ++d) {
            e -= x[d] * x[d] / (2.0 * w[d] * w[d]);
            phase += k[d] * x[d];
        }
        *out = height * std::exp(e) * expi(phase);
    }
};
KERNEL_FUNCTION(Gauss, "gauss", "", "height=1 w*=inf k*=0");

}  // namespace kernel
