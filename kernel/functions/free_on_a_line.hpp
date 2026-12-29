#pragma once
// The basis of the free solutions of one particle on a line, whose kinetic operator is q sigma_1 + mc2 sigma_3, q = a.k:
// B = (E + mc2 - i q sigma_2) / sqrt(2 E (E + mc2)), E = sqrt(mc2^2 + q^2). Put to an amplitude it makes the state whose first
// amplitude has positive energy, the second negative. For one of several particles a names its axis and the line its digit:
// on=00,02 is the second of two. Where E = 0 every state is a solution, and 1 is written.

#include "../language.hpp"

namespace kernel {

struct FreeOnALine {
    double mc2, a[kAxes];
    KERNEL_HD void at(const double k[kAxes], cplx* out) const {
        double q = 0.0;
        for (int d = 0; d < kAxes; ++d) {
            q += a[d] * k[d];
        }
        const double E = std::sqrt(mc2 * mc2 + q * q), n = std::sqrt(2.0 * E * (E + mc2));
        out[0] = {n > 0.0 ? (E + mc2) / n : 1.0, 0.0};
        out[1] = {0.0, n > 0.0 ? -q / n : 0.0};
    }
};
KERNEL_FUNCTION(FreeOnALine, "free_on_a_line", "0 2", "mc2 a*=0");

}  // namespace kernel
