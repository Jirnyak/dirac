#pragma once
// height exp(-u^2 / 2 w^2), u = n.x taken the shortest way round a length L (inf: as it is). With n = (1, -1) it is a force
// between two particles on a line, whose places are the two axes; both axes then have the length L.

#include "../language.hpp"

namespace kernel {

struct Ridge {
    double height, w, L, n[kAxes];
    KERNEL_HD void at(const double x[kAxes], cplx* out) const {
        double u = 0.0;
        for (int d = 0; d < kAxes; ++d) {
            u += n[d] * x[d];
        }
        u = std::remainder(u, L);
        *out = {height * std::exp(-u * u / (2.0 * w * w)), 0.0};
    }
};
KERNEL_FUNCTION(Ridge, "ridge", "", "height=1 w L=inf n*=0");

}  // namespace kernel
