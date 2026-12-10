#pragma once
// Split-operator step: the main time integrator.
//
//   H = T + V,   T   the kinetic operator of the equation   kinetic.hpp, diagonal in k
//                V = V(r)                               potential.hpp, a number at every r
//
//   Psi(t + dt) = e^{-i V dt/2hbar} F^-1 e^{-i T(k) dt/hbar} F e^{-i V dt/2hbar} Psi(t)
//
// Every factor is unitary and nothing is damped. The only error of the method
// is the splitting itself, O(dt^2), and it vanishes for V = 0.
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
#include "rhs.hpp"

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

// One time step. st == nullptr: exact derivative (the production setting).
// With a stencil the step solves the same finite-difference equations as the
// RK4 path, so the two integrators can be compared without any grid error.
inline void split_step(const Grid& g, const Params& p, const Fft& fft, const Stencil* st, const double* V,
                       Field4& psi, double dt) {
    potential_phase(g.N, p, V, 0.5 * dt, psi);
    fft_field4(g, fft, psi, false);
    kinetic_step(g, p, st, dt, psi);
    fft_field4(g, fft, psi, true);
    potential_phase(g.N, p, V, 0.5 * dt, psi);
}

}  // namespace dirac
