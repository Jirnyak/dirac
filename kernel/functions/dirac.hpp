#pragma once
// The Dirac equation in space, p = 2: the kinetic operator and the free solutions. x is the wave vector.

#include "../language.hpp"

namespace kernel {

// c hbar alpha.k + (beta - 1) m c^2: the energy is counted from m c^2.
struct Dirac {
    double m, c, hbar;
    KERNEL_HD void at(const double k[kAxes], cplx* out) const {
        const double mc2 = m * c * c;
        out[0] = {-mc2, 0.0};
        out[1] = {mc2, 0.0};
        for (int d = 0; d < 3; ++d) {
            out[2 + d] = {hbar * c * k[d], 0.0};
        }
    }
};
KERNEL_FUNCTION(Dirac, "dirac", "00 30 11 12 13", "m c hbar");

// The basis of the free solutions, U+(k) = (E + m c^2 - beta alpha.q) / sqrt(2 E (E + m c^2)), q = c hbar k: put to
// an amplitude it makes the state whose first two amplitudes have positive energy with spin up and down, the last
// two negative energy. beta alpha_d = i rho_2 sigma_d. Where E = 0 every state is a solution, and 1 is written.
struct FreeSolutions {
    double m, c, hbar;
    KERNEL_HD void at(const double k[kAxes], cplx* out) const {
        const double mc2 = m * c * c, hc = hbar * c;
        const double E = std::sqrt(mc2 * mc2 + hc * hc * (k[0] * k[0] + k[1] * k[1] + k[2] * k[2]));
        const double n = std::sqrt(2.0 * E * (E + mc2));
        out[0] = {n > 0.0 ? (E + mc2) / n : 1.0, 0.0};
        for (int d = 0; d < 3; ++d) {
            out[1 + d] = {0.0, n > 0.0 ? -hc * k[d] / n : 0.0};
        }
    }
};
KERNEL_FUNCTION(FreeSolutions, "free_solutions", "00 21 22 23", "m c hbar");

}  // namespace kernel
