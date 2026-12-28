#pragma once
// -Z / sqrt(d^2 + a^2): the attraction of a point charge with a softened core. Its tail is cut at the edge of the box.

#include "../language.hpp"

namespace kernel {

struct Coulomb {
    double Z, a;
    KERNEL_HD void at(const double x[kAxes], cplx* out) const {
        double d2 = 0.0;
        for (int d = 0; d < kAxes; ++d) {
            d2 += x[d] * x[d];
        }
        *out = {-Z / std::sqrt(d2 + a * a), 0.0};
    }
};
KERNEL_FUNCTION(Coulomb, "coulomb", "", "Z=1 a");

}  // namespace kernel
