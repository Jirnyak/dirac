#pragma once
// A plateau of that height and of the length len along the unit vector n, with edges of width w:
// height / 2 [tanh((u + len / 2) / w) - tanh((u - len / 2) / w)], u = n.x.

#include "../language.hpp"

namespace kernel {

struct Slab {
    double height, w, len, n[kAxes];
    KERNEL_HD void at(const double x[kAxes], cplx* out) const {
        double u = 0.0;
        for (int d = 0; d < kAxes; ++d) {
            u += n[d] * x[d];
        }
        *out = {0.5 * height * (std::tanh((u + 0.5 * len) / w) - std::tanh((u - 0.5 * len) / w)), 0.0};
    }
};
KERNEL_FUNCTION(Slab, "slab", "", "height=1 w len n*=0");

}  // namespace kernel
