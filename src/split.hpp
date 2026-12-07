#pragma once
// Split-operator step (the main time integrator) and the exact free evolution.
//
//   H = T + V,   T = c alpha.p + (beta - 1) m c^2   (a 4x4 matrix for every k)
//                V = V(r)                           (a number at every r)
//
//   Psi(t + dt) = e^{-i V dt/2hbar} F^-1 e^{-i T(k) dt/hbar} F e^{-i V dt/2hbar} Psi(t)
//
// Every factor is unitary, so the norm is conserved to rounding and nothing is
// damped. The only error is the splitting itself, O(dt^2), and it vanishes for
// V = 0. The matrix exponential is closed-form: K = c hbar alpha.k + beta m c^2
// satisfies K^2 = E^2 with E = sqrt((c hbar k)^2 + (m c^2)^2), hence
//
//   e^{-i K t/hbar} = cos(E t/hbar) - i sin(E t/hbar) K / E.

#include "core.hpp"
#include "fft.hpp"
#include "rhs.hpp"

namespace dirac {

// (sigma.q) applied to the two-component spinor (a, b).
DIRAC_HD inline void sigma_dot(const double q[3], cplx a, cplx b, cplx& oa, cplx& ob) {
    oa = q[2] * a + cplx{q[0], -q[1]} * b;
    ob = cplx{q[0], q[1]} * a - q[2] * b;
}

// q = c hbar k at Fourier index j. With st == nullptr this is the exact
// derivative (the unpaired Nyquist mode is set to zero); with a stencil it is
// what that finite-difference derivative does, which gives the exact solution
// of the finite-difference equations and is used to test the RK4 path.
DIRAC_HD inline void kinetic_vector(const Grid& g, const Params& p, const Stencil* st,
                                    const int j[3], double q[3]) {
    for (int d = 0; d < 3; ++d) {
        double k = wavenumber(g, d, j[d]);
        if (st != nullptr) {
            k = stencil_symbol(*st, k, g.h[d]);
        } else if (g.n[d] > 1 && 2 * j[d] == g.n[d]) {
            k = 0.0;
        }
        q[d] = p.c * p.hbar * k;
    }
}

// KERNEL (pointwise in k). f holds the Fourier transform of Psi.
inline void free_k_step(const Grid& g, const Params& p, const Stencil* st, double t, Field4& f) {
    const double mc2 = rest_energy(p);
    const cplx phase = expi(mc2 * t / p.hbar);  // energy zero at m c^2
    for (int iz = 0; iz < g.n[2]; ++iz) {
        for (int iy = 0; iy < g.n[1]; ++iy) {
            for (int ix = 0; ix < g.n[0]; ++ix) {
                const long i = ix + g.stride[1] * iy + g.stride[2] * iz;
                const int j[3] = {ix, iy, iz};
                double q[3];
                kinetic_vector(g, p, st, j, q);
                const double E = std::sqrt(q[0] * q[0] + q[1] * q[1] + q[2] * q[2] + mc2 * mc2);
                const double cs = std::cos(E * t / p.hbar);
                const double sn = std::sin(E * t / p.hbar) / E;

                const cplx a = f.c[0][i], b = f.c[1][i], u = f.c[2][i], v = f.c[3][i];
                cplx su, sv, sa, sb;
                sigma_dot(q, u, v, su, sv);  // (sigma.q) lower
                sigma_dot(q, a, b, sa, sb);  // (sigma.q) upper
                const cplx K[4] = {mc2 * a + su, mc2 * b + sv, sa - mc2 * u, sb - mc2 * v};
                const cplx in[4] = {a, b, u, v};
                for (int n = 0; n < 4; ++n) {
                    // cos * psi - i sin/E * K psi
                    const cplx r{cs * in[n].re + sn * K[n].im, cs * in[n].im - sn * K[n].re};
                    f.c[n][i] = phase * r;
                }
            }
        }
    }
}

// KERNEL (pointwise in r): Psi *= exp(-i V t / hbar)
inline void potential_phase(long N, const Params& p, const double* V, double t, Field4& f) {
    for (long i = 0; i < N; ++i) {
        const cplx w = expi(-V[i] * t / p.hbar);
        for (int a = 0; a < 4; ++a) {
            f.c[a][i] = f.c[a][i] * w;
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
    free_k_step(g, p, st, dt, psi);
    fft_field4(g, fft, psi, true);
    potential_phase(g.N, p, V, 0.5 * dt, psi);
}

// Exact evolution over any time t when V = 0.
inline void free_propagate(const Grid& g, const Params& p, const Fft& fft, const Stencil* st,
                           double t, Field4& psi) {
    fft_field4(g, fft, psi, false);
    free_k_step(g, p, st, t, psi);
    fft_field4(g, fft, psi, true);
}

}  // namespace dirac
