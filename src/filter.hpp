#pragma once
// Energy filter: turns a wave packet into a stationary state of the potential
// it sits in, using nothing but the time evolution itself.
//
// Any solution is a sum of stationary states,
//     Psi(t) = sum_j c_j phi_j exp(-i E_j t / hbar).
// Multiply by exp(+i E t / hbar) and integrate over time with a Gaussian window
// of duration tau:
//     Phi = int w(t) exp(+i E t / hbar) Psi(t) dt,   w(t) = exp(-(t - t0)^2 / 2 tau^2).
// Each phi_j comes out with the factor exp(-(E - E_j)^2 tau^2 / 2 hbar^2): what
// survives is the part of Psi whose energy lies within about hbar / tau of E.
// Energies are counted from m c^2, as everywhere in the code.
//
// Use: filter_begin, then filter_add at t = 0, dt, 2 dt, ... up to
// filter_duration(tau) while Psi is being propagated, then filter_end.

#include "core.hpp"

namespace dirac {

struct Filter {
    double E;
    double tau;
};

// The window is cut at four widths on either side (weight exp(-8) there).
inline double filter_duration(double tau) { return 8.0 * tau; }

inline void filter_begin(const Grid& g, Field4& acc) {
    for (int a = 0; a < 4; ++a) {
        std::memset(acc.c[a], 0, static_cast<std::size_t>(g.N) * sizeof(cplx));
    }
}

// KERNEL (pointwise): acc += weight * w(t) exp(i E t / hbar) Psi.
// weight is the quadrature weight of this instant (dt, or dt/2 at the two ends).
inline void filter_add(const Grid& g, const Params& p, const Filter& f, double t, double weight,
                       const Field4& psi, Field4& acc) {
    const double s = (t - 0.5 * filter_duration(f.tau)) / f.tau;
    const cplx w = (weight * std::exp(-0.5 * s * s)) * expi(f.E * t / p.hbar);
    for (int a = 0; a < 4; ++a) {
        for (long i = 0; i < g.N; ++i) {
            acc.c[a][i] = acc.c[a][i] + w * psi.c[a][i];
        }
    }
}

// Psi = acc, normalised to one.
inline void filter_end(const Grid& g, const Field4& acc, Field4& psi) {
    double sum = 0.0;
    for (int a = 0; a < 4; ++a) {
        for (long i = 0; i < g.N; ++i) {
            sum += norm2(acc.c[a][i]);
        }
    }
    const double s = 1.0 / std::sqrt(sum * g.dV);
    for (int a = 0; a < 4; ++a) {
        for (long i = 0; i < g.N; ++i) {
            psi.c[a][i] = s * acc.c[a][i];
        }
    }
}

}  // namespace dirac
