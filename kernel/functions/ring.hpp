#pragma once
// A ring current in the plane of the axes a and b: height exp(-sum_d x_d^2 / 2 w_d^2) (x_a + i x_b)^M, for M < 0
// (x_a - i x_b)^|M|. Round in its plane it carries the orbital angular momentum M hbar; M is a whole number.

#include "../language.hpp"

namespace kernel {

struct Ring {
    double height, w[kAxes], M, a, b;
    KERNEL_HD void at(const double x[kAxes], cplx* out) const {
        const double u = x[static_cast<int>(a) - 1], v = x[static_cast<int>(b) - 1];
        double e = 0.0;
        for (int d = 0; d < kAxes; ++d) {
            e -= x[d] * x[d] / (2.0 * w[d] * w[d]);
        }
        *out = {height * std::exp(e), 0.0};
        for (int q = 0; q < std::fabs(M); ++q) {
            *out = *out * cplx{u, M > 0 ? v : -v};
        }
    }
};
KERNEL_FUNCTION(Ring, "ring", "", "height=1 w*=inf M=1 a=1 b=2");

}  // namespace kernel
