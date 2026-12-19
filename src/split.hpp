#pragma once
// Split-operator step: the main time integrator.
//
//   H = T + M,   T   the kinetic operator of the equation   kinetic.hpp, diagonal in k
//                M   the local term                         potential.hpp, a matrix at every r
//
//   Psi(t + dt) = e^{-i M dt/2hbar} F^-1 e^{-i T(k) dt/hbar} F e^{-i M dt/2hbar} Psi(t)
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
// follows the rounding of the arithmetic alone: 6e-14 after 2e5 steps of
// configs/barrier.cfg, where the stored cos and sin gave 8e-12, and 7e-13
// after 3.8e6 (docs/theory.tex, Step 16). It is an observable of the run and
// is never rescaled.

#include "core.hpp"
#include "fft.hpp"
#include "kinetic.hpp"
#include "potential.hpp"

namespace dirac {

// KERNEL (pointwise in r): Psi *= exp(-i V t / hbar)
inline void potential_phase(long N, const Params& p, const double* V, double t, Field4& f) {
    for (long i = 0; i < N; ++i) {
        const Unit w = unit(expi(-V[i] * t / p.hbar));
        for (int a = 0; a < 4; ++a) {
            f.c[a][i] = turn(f.c[a][i], w);
        }
    }
}

// KERNEL (pointwise in r): Psi = e^{-i M t/hbar} Psi for the local term
// M = V + beta S - i W. The matrix is diagonal: the upper components have the
// energy V + S, the lower ones V - S, and all four the factor e^{-W t/hbar}.
// The Schroedinger equation has the one local energy V + S.
// Returned is the part of the norm that the absorbing factor took away (zero
// without W). With V alone this is potential_phase.
inline double local_step(const Grid& g, const Params& p, const LocalTerm& M, double t, Field4& f) {
    const double* V = M.part[kPartV];
    const double* S = M.part[kPartS];
    const double* W = M.part[kPartW];
    if (S == nullptr && W == nullptr) {
        potential_phase(g.N, p, V, t, f);
        return 0.0;
    }
    const double sign = (p.equation == kDirac) ? -1.0 : 1.0;  // of S in the energy of the lower components
    double lost = 0.0;
    for (long i = 0; i < g.N; ++i) {
        cplx z[4] = {f.c[0][i], f.c[1][i], f.c[2][i], f.c[3][i]};
        const double s = (S != nullptr) ? S[i] : 0.0;
        const Unit upper = unit(expi(-(V[i] + s) * t / p.hbar));
        const Unit lower = unit(expi(-(V[i] + sign * s) * t / p.hbar));
        z[0] = turn(z[0], upper);
        z[1] = turn(z[1], upper);
        z[2] = turn(z[2], lower);
        z[3] = turn(z[3], lower);
        if (W != nullptr) {
            // |Psi|^2 is multiplied by e^{-2 W t/hbar}: what is taken is -expm1 of that exponent times |Psi|^2
            const double rho = norm2(z[0]) + norm2(z[1]) + norm2(z[2]) + norm2(z[3]);
            lost -= rho * std::expm1(-2.0 * W[i] * t / p.hbar);
            const double damp = std::exp(-W[i] * t / p.hbar);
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

// One time step. Returned is the part of the norm absorbed during it.
inline double split_step(const Grid& g, const Params& p, const Fft& fft, const LocalTerm& M, Field4& psi, double dt) {
    double lost = local_step(g, p, M, 0.5 * dt, psi);
    fft_field4(g, fft, psi, false);
    kinetic_step(g, p, dt, psi);
    fft_field4(g, fft, psi, true);
    lost += local_step(g, p, M, 0.5 * dt, psi);
    return lost;
}

}  // namespace dirac
