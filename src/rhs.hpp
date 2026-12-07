#pragma once
// Right-hand side of the Dirac equation on the grid.
//
//   i hbar dPsi/dt = H Psi,   H = c alpha.p + beta m c^2 + V(r) - m c^2
//
// The constant -m c^2 only fixes the zero of energy (a global phase).
// With p = -i hbar grad this reads
//
//   dPsi/dt = -c (alpha_x d/dx + alpha_y d/dy + alpha_z d/dz) Psi
//             - (i / hbar) (V + (beta - 1) m c^2) Psi
//
// and in the Dirac-Pauli representation alpha_i = [[0, s_i], [s_i, 0]],
// beta = diag(1, 1, -1, -1) the four rows are written out in dirac_rhs.

#include "core.hpp"

namespace dirac {

// Central finite-difference first derivative of order 2, 4 or 6:
//   f'(x) ~ (1/h) sum_{r=1..R} a[r-1] (f(x + r h) - f(x - r h))
struct Stencil {
    int R;
    double a[3];
};

inline Stencil stencil_make(int order) {
    switch (order) {
        case 2: return {1, {1.0 / 2.0, 0.0, 0.0}};
        case 4: return {2, {2.0 / 3.0, -1.0 / 12.0, 0.0}};
        case 6: return {3, {3.0 / 4.0, -3.0 / 20.0, 1.0 / 60.0}};
        default: fail("stencil: order must be 2, 4 or 6");
    }
}

// What the stencil does to a plane wave: D exp(ikx) = i * symbol * exp(ikx).
// For h -> 0 the symbol tends to k.
DIRAC_HD inline double stencil_symbol(const Stencil& st, double k, double h) {
    double acc = 0.0;
    for (int r = 1; r <= st.R; ++r) {
        acc += 2.0 * st.a[r - 1] * std::sin(static_cast<double>(r) * k * h);
    }
    return acc / h;
}

// KERNEL (one output point reads a small neighbourhood of the input).
// out = dPsi/dt for Psi = in. V has one real value per grid point.
inline void dirac_rhs(const Grid& g, const Params& p, const Stencil& st,
                      const double* V, const Field4& in, Field4& out) {
    const double c = p.c;
    const double inv_hbar = 1.0 / p.hbar;
    const double gap = 2.0 * rest_energy(p);

    for (int iz = 0; iz < g.n[2]; ++iz) {
        for (int iy = 0; iy < g.n[1]; ++iy) {
            for (int ix = 0; ix < g.n[0]; ++ix) {
                const long i = ix + g.stride[1] * iy + g.stride[2] * iz;
                const int j[3] = {ix, iy, iz};

                // d[axis][component] = derivative of that component along that axis
                cplx d[3][4] = {};
                for (int ax = 0; ax < 3; ++ax) {
                    if (g.n[ax] == 1) {
                        continue;
                    }
                    for (int r = 1; r <= st.R; ++r) {
                        int jp = j[ax] + r;
                        if (jp >= g.n[ax]) jp -= g.n[ax];
                        int jm = j[ax] - r;
                        if (jm < 0) jm += g.n[ax];
                        const long ip = i + (jp - j[ax]) * g.stride[ax];
                        const long im = i + (jm - j[ax]) * g.stride[ax];
                        const double w = st.a[r - 1] / g.h[ax];
                        for (int a = 0; a < 4; ++a) {
                            d[ax][a] = d[ax][a] + w * (in.c[a][ip] - in.c[a][im]);
                        }
                    }
                }
                const cplx* dx = d[0];
                const cplx* dy = d[1];
                const cplx* dz = d[2];
                const cplx I{0.0, 1.0};

                // (alpha.grad Psi), row by row
                const cplx t0 = dx[3] - I * dy[3] + dz[2];
                const cplx t1 = dx[2] + I * dy[2] - dz[3];
                const cplx t2 = dx[1] - I * dy[1] + dz[0];
                const cplx t3 = dx[0] + I * dy[0] - dz[1];

                // -(i/hbar) E psi = (E/hbar) * (psi.im, -psi.re)
                const double w_up = V[i] * inv_hbar;
                const double w_lo = (V[i] - gap) * inv_hbar;
                const cplx p0 = in.c[0][i], p1 = in.c[1][i], p2 = in.c[2][i], p3 = in.c[3][i];

                out.c[0][i] = cplx{-c * t0.re + w_up * p0.im, -c * t0.im - w_up * p0.re};
                out.c[1][i] = cplx{-c * t1.re + w_up * p1.im, -c * t1.im - w_up * p1.re};
                out.c[2][i] = cplx{-c * t2.re + w_lo * p2.im, -c * t2.im - w_lo * p2.re};
                out.c[3][i] = cplx{-c * t3.re + w_lo * p3.im, -c * t3.im - w_lo * p3.re};
            }
        }
    }
}

}  // namespace dirac
