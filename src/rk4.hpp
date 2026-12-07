#pragma once
// Classical fourth-order Runge-Kutta step for dPsi/dt = dirac_rhs(Psi).
//
// RK4 is not unitary. A mode of angular frequency w is multiplied per step by
// a factor of modulus squared 1 - x^6/72 + x^8/576, x = w dt. The fastest
// modes are the negative-energy ones at w ~ 2 m c^2 / hbar, so they are the
// first to be damped; rk4_loss_per_step gives the rate.

#include "core.hpp"
#include "rhs.hpp"

namespace dirac {

struct Rk4Work {
    Field4 acc;
    Field4 tmp;
    Field4 k;
};

inline Rk4Work rk4_alloc(long N) {
    return Rk4Work{field4_alloc(N), field4_alloc(N), field4_alloc(N)};
}

inline void rk4_free(Rk4Work& w) {
    field4_free(w.acc);
    field4_free(w.tmp);
    field4_free(w.k);
}

// Largest |energy| the discretised H can produce: bound on the RK4 frequency.
inline double rk4_energy_bound(const Grid& g, const Params& p, const Stencil& st, double max_abs_V) {
    // maximum of the stencil symbol over k, in units of 1/h
    const double peak = (st.R == 1) ? 1.0 : (st.R == 2) ? 1.3722 : 1.5860;
    double k2 = 0.0;
    for (int d = 0; d < 3; ++d) {
        if (g.n[d] > 1) {
            k2 += (peak / g.h[d]) * (peak / g.h[d]);
        }
    }
    const double mc2 = rest_energy(p);
    return std::sqrt(p.c * p.c * p.hbar * p.hbar * k2 + mc2 * mc2) + mc2 + max_abs_V;
}

// Stable for x = E_bound dt / hbar < 2 sqrt(2).
constexpr double kRk4StabilityLimit = 2.8284271247461903;

// Fraction of the weight of a mode with x = w dt that one step removes.
inline double rk4_loss_per_step(double x) {
    const double x2 = x * x;
    return x2 * x2 * x2 / 72.0 - x2 * x2 * x2 * x2 / 576.0;
}

inline void rk4_step(const Grid& g, const Params& p, const Stencil& st, const double* V,
                     Field4& y, double dt, Rk4Work& w) {
    const long N = g.N;

    dirac_rhs(g, p, st, V, y, w.k);
    for (int a = 0; a < 4; ++a) {
        for (long i = 0; i < N; ++i) {  // KERNEL (pointwise)
            w.acc.c[a][i] = y.c[a][i] + (dt / 6.0) * w.k.c[a][i];
            w.tmp.c[a][i] = y.c[a][i] + (dt / 2.0) * w.k.c[a][i];
        }
    }
    dirac_rhs(g, p, st, V, w.tmp, w.k);
    for (int a = 0; a < 4; ++a) {
        for (long i = 0; i < N; ++i) {  // KERNEL (pointwise)
            w.acc.c[a][i] = w.acc.c[a][i] + (dt / 3.0) * w.k.c[a][i];
            w.tmp.c[a][i] = y.c[a][i] + (dt / 2.0) * w.k.c[a][i];
        }
    }
    dirac_rhs(g, p, st, V, w.tmp, w.k);
    for (int a = 0; a < 4; ++a) {
        for (long i = 0; i < N; ++i) {  // KERNEL (pointwise)
            w.acc.c[a][i] = w.acc.c[a][i] + (dt / 3.0) * w.k.c[a][i];
            w.tmp.c[a][i] = y.c[a][i] + dt * w.k.c[a][i];
        }
    }
    dirac_rhs(g, p, st, V, w.tmp, w.k);
    for (int a = 0; a < 4; ++a) {
        for (long i = 0; i < N; ++i) {  // KERNEL (pointwise)
            y.c[a][i] = w.acc.c[a][i] + (dt / 6.0) * w.k.c[a][i];
        }
    }
}

}  // namespace dirac
