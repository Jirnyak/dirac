#pragma once
// Split-operator step: the time integrator.
//
//   H = T + M,   T   the kinetic operator of the equation   kinetic.hpp, diagonal in k
//                M   the local term                         potential.hpp, a matrix at every r
//
//   Psi(t + dt) = e^{-i M(t + dt) dt/2hbar} F^-1 e^{-i T(k) dt/hbar} F e^{-i M(t) dt/2hbar} Psi(t)
//
// Every factor of the local term takes it as it is at the moment of that factor.
// The factors are here; run_step (run.hpp) puts them together.
//
// The local term is M = V + beta S - i W. With the electrostatic potential V
// alone, e^{-i V dt/2hbar} is a phase at every point. With the scalar part it is
// two phases, of V + S for the upper components and of V - S for the lower
// ones. These factors are unitary and nothing is damped. The absorbing part W
// is the one factor that is not: e^{-W dt/2hbar} takes the wave function away
// where W is positive, and the step returns how much of the norm it took. The
// error of the method is the splitting itself, O(dt^2), and it vanishes when
// the local term is zero.
//
// In double precision a factor is unitary only as far as the numbers it is
// made of have modulus one, and the same numbers are used at every step. They
// are therefore held as Unit (core.hpp): in the phase of V here, in the kernel
// of T (kinetic.hpp) and in the Fourier transform (fft.hpp). The norm then
// follows the rounding of the arithmetic alone: 3e-14 after 2e5 steps of
// configs/barrier.cfg, where the stored cos and sin gave 8e-12, and 1e-13
// after 3.8e6 (docs/theory.tex, Step 16). It is an observable of the run and
// is never rescaled.

#include "core.hpp"
#include "fft.hpp"
#include "kinetic.hpp"
#include "potential.hpp"

namespace dirac {

// KERNEL (pointwise in r): Psi = e^{-i M t/hbar} Psi for the local term
// M = V + beta S - i W. The matrix is diagonal: the upper components have the
// energy V + S, the lower ones V - S, and all four the factor e^{-W t/hbar}.
// The Schroedinger equation has the one local energy V + S.
// Returned is the part of the norm that the absorbing factor took away (zero
// without W). With V alone it is one phase for the four components.
// The energies are counted from `zero`: the phases are those of M - zero.
inline double local_step(const Grid& g, const Params& p, const LocalTerm& M, double zero, double t, Field4& f) {
    const double* V = M.part[kPartV];
    const double* S = M.part[kPartS];
    const double* W = M.part[kPartW];
    const double sign = (p.equation == kDirac) ? -1.0 : 1.0;  // of S in the energy of the lower components
    double lost = 0.0;
    for (long i = 0; i < g.N; ++i) {
        cplx z[4] = {f.c[0][i], f.c[1][i], f.c[2][i], f.c[3][i]};
        const double s = (S != nullptr) ? S[i] : 0.0;
        const Unit upper = unit(expi((zero - (V[i] + s)) * t / p.hbar));
        const Unit lower = (S != nullptr) ? unit(expi((zero - (V[i] + sign * s)) * t / p.hbar)) : upper;
        z[0] = turn(z[0], upper);
        z[1] = turn(z[1], upper);
        z[2] = turn(z[2], lower);
        z[3] = turn(z[3], lower);
        if (W != nullptr) {
            // |Psi|^2 is multiplied by damp^2, with damp as it is stored: what is taken is (1 - damp^2) |Psi|^2.
            // Counted from e^{-2 W t/hbar} itself, it would differ from what the stored factor takes by the
            // rounding of damp, the same at every step: a drift of the norm plus what was counted.
            const double rho = norm2(z[0]) + norm2(z[1]) + norm2(z[2]) + norm2(z[3]);
            const double damp = std::exp(-W[i] * t / p.hbar);
            lost += rho * (1.0 - damp) * (1.0 + damp);
            for (int a = 0; a < 4; ++a) {
                z[a] = damp * z[a];
            }
        }
        for (int a = 0; a < 4; ++a) {
            f.c[a][i] = z[a];
        }
    }
    return lost * g.dV;
}

// The rest energy m c^2, a number, may stand in T or in M: T + M = (T + m c^2) + (M - m c^2).
// It stands in M. The phase of V alone is 1 to the last digits where V is small,
// and a term below the spacing of doubles is not rounded at random: the norm
// follows it (docs/theory.tex, Step 16). With the rest energy in it the phase is
// an angle like any other, and the kernel of T has one factor less.
// The two halves of a step carry unequal shares of it, 2/3 and 4/3 of the mean:
// the second half of a step and the first of the next then never multiply by the
// same factor twice in a row, which the rounding of sum_of_products would show.
constexpr double kRestShare[2] = {2.0 / 3.0, 4.0 / 3.0};

// Psi = e^{-i (T + m c^2) t/hbar} Psi: the motion without the local term, exact whatever t.
inline void free_step(const Grid& g, const Params& p, const Fft& fft, Field4& psi, double t) {
    fft_field4(g, fft, psi, false);
    kinetic_step(g, p, t, psi);
    fft_field4(g, fft, psi, true);
}

}  // namespace dirac
