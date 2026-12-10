#pragma once
// T: the kinetic operator, the one piece of the Hamiltonian H = T + V that is
// not local in r. It is what tells the equations apart (Params::equation):
//
//   Dirac          T = c alpha.p + (beta - 1) m c^2      (energy counted from m c^2)
//   Schroedinger   T = p^2 / 2m
//
// Either one is diagonal in k, so a time step of T is a pointwise kernel on
// the Fourier transform of Psi (kinetic_step below).
//
// Dirac. T is a 4x4 matrix for every k: on a plane wave exp(i k.r) it acts as
//
//   K(k) - m c^2,   K(k) = c hbar alpha.k + beta m c^2 = [[ m c^2,   sigma.q ],
//                                                         [ sigma.q, -m c^2 ]],   q = c hbar k.
//
// K^2 = E^2 with E = sqrt(q^2 + (m c^2)^2), so its exponential is closed-form:
//
//   e^{-i K t/hbar} = cos(E t/hbar) - i sin(E t/hbar) K / E.
//
// Schroedinger. T is a number for every k, hbar^2 k^2 / 2m = q^2 / 2 m c^2, the
// same for all components: they do not mix, and its exponential is a phase.
//
// What varies from run to run besides the equation are the initial state
// (packet.hpp) and the local term V (potential.hpp). Any external field enters
// as a matrix that is local in r, so it belongs to the local term and leaves
// this file untouched.

#include "core.hpp"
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

// The free solutions of the Dirac equation at one k. K(k) has the eigenvalue
// +E twice and -E twice, and the unitary matrix
//
//   U(k) = (E + m c^2 + beta alpha.q) / sqrt(2E(E + m c^2)),   U K U^+ = beta E
//
// (the free Foldy-Wouthuysen transformation) takes the four components of
// Psi(k) to its amplitudes on those solutions: positive energy with spin up
// and down, then negative energy with spin up and down. The columns of U^+ are
// the solutions themselves, so U^+ takes amplitudes back to components. With
// n = sqrt(2E(E + m c^2)),
//
//   U^+ f = ((E + mc^2) upper - (sigma.q) lower, (E + mc^2) lower + (sigma.q) upper) / n
//   U   f = ((E + mc^2) upper + (sigma.q) lower, (E + mc^2) lower - (sigma.q) upper) / n
//
// KERNEL (pointwise in k): f = U^+ f (to_components), or f = U f.
DIRAC_HD inline void free_solutions(const double q[3], double mc2, bool to_components, cplx f[4]) {
    const double E = std::sqrt(q[0] * q[0] + q[1] * q[1] + q[2] * q[2] + mc2 * mc2);
    const double s = std::sqrt((E + mc2) / (2.0 * E));
    const double t = to_components ? s / (E + mc2) : -(s / (E + mc2));
    const cplx a = f[0], b = f[1], u = f[2], v = f[3];
    cplx sa, sb, su, sv;
    sigma_dot(q, a, b, sa, sb);  // (sigma.q) upper
    sigma_dot(q, u, v, su, sv);  // (sigma.q) lower
    f[0] = s * a - t * su;
    f[1] = s * b - t * sv;
    f[2] = s * u + t * sa;
    f[3] = s * v + t * sb;
}

// Velocity of a packet of wavevector k, the group velocity dE/dp at p = hbar k:
// c^2 p / E for the Dirac equation (positive energy), p / m for Schroedinger's.
inline void group_velocity(const Params& p, const double k[3], double v[3]) {
    const double mc = p.m * p.c;
    const double p2 = p.hbar * p.hbar * (k[0] * k[0] + k[1] * k[1] + k[2] * k[2]);
    const double gamma = (p.equation == kSchroedinger) ? 1.0 : std::sqrt(1.0 + p2 / (mc * mc));  // E / m c^2
    for (int d = 0; d < 3; ++d) {
        v[d] = p.hbar * k[d] / (p.m * gamma);
    }
}

// KERNEL (pointwise in k), Dirac: f = e^{-i T t/hbar} f, where f holds the
// Fourier transform of Psi.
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

// KERNEL (pointwise in k), Schroedinger: f = e^{-i T t/hbar} f.
inline void schroedinger_k_step(const Grid& g, const Params& p, const Stencil* st, double t, Field4& f) {
    const double mc2 = rest_energy(p);
    for (int iz = 0; iz < g.n[2]; ++iz) {
        for (int iy = 0; iy < g.n[1]; ++iy) {
            for (int ix = 0; ix < g.n[0]; ++ix) {
                const long i = ix + g.stride[1] * iy + g.stride[2] * iz;
                const int j[3] = {ix, iy, iz};
                double q[3];
                kinetic_vector(g, p, st, j, q);
                const double T = (q[0] * q[0] + q[1] * q[1] + q[2] * q[2]) / (2.0 * mc2);
                const cplx phase = expi(-T * t / p.hbar);
                for (int n = 0; n < 4; ++n) {
                    f.c[n][i] = phase * f.c[n][i];
                }
            }
        }
    }
}

// The same for the equation named in p.
inline void kinetic_step(const Grid& g, const Params& p, const Stencil* st, double t, Field4& f) {
    if (p.equation == kSchroedinger) {
        schroedinger_k_step(g, p, st, t, f);
    } else {
        free_k_step(g, p, st, t, f);
    }
}

}  // namespace dirac
