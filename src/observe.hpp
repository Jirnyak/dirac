#pragma once
// What is read off the wave function. Everything is a sum over grid points
// of local quadratic forms (a reduction kernel on a GPU).

#include "core.hpp"
#include "fft.hpp"
#include "rhs.hpp"
#include "split.hpp"

namespace dirac {

// Local densities at one point:
//   rho = Psi^+ Psi            probability density
//   j   = Psi^+ alpha Psi      probability current density divided by c
//   s   = Psi^+ Sigma Psi      spin density (in units of hbar/2)
// They obey d(rho)/dt + div(c j) = 0.
struct Local {
    double rho;
    double j[3];
    double s[3];
};

DIRAC_HD inline Local local_densities(cplx p0, cplx p1, cplx p2, cplx p3) {
    const double n0 = norm2(p0), n1 = norm2(p1), n2 = norm2(p2), n3 = norm2(p3);
    const cplx a03 = conj(p0) * p3, a12 = conj(p1) * p2;
    const cplx a02 = conj(p0) * p2, a13 = conj(p1) * p3;
    const cplx a01 = conj(p0) * p1, a23 = conj(p2) * p3;
    Local q;
    q.rho = n0 + n1 + n2 + n3;
    q.j[0] = 2.0 * (a03.re + a12.re);
    q.j[1] = 2.0 * (a03.im - a12.im);
    q.j[2] = 2.0 * (a02.re - a13.re);
    q.s[0] = 2.0 * (a01.re + a23.re);
    q.s[1] = 2.0 * (a01.im + a23.im);
    q.s[2] = n0 - n1 + n2 - n3;
    return q;
}

// Expectation values over the whole box (all except norm are divided by norm).
struct Obs {
    double norm;
    double energy;    // <H> - m c^2, kinetic part taken with the finite-difference stencil
    double pos[3];    // mean position
    double width[3];  // rms width about the mean
    double vel[3];    // <c alpha> = d<r>/dt
    double spin[3];   // <Sigma>
    double lower;     // weight of the two lower components
};

// work: scratch field of the same size as psi.
inline Obs observe(const Grid& g, const Params& p, const Stencil& st, const double* V,
                   const Field4& psi, Field4& work) {
    dirac_rhs(g, p, st, V, psi, work);

    double norm = 0.0, lower = 0.0, im_sum = 0.0;
    double vel[3] = {}, spin[3] = {}, cs[3] = {}, sn[3] = {};
    for (int iz = 0; iz < g.n[2]; ++iz) {
        for (int iy = 0; iy < g.n[1]; ++iy) {
            for (int ix = 0; ix < g.n[0]; ++ix) {
                const long i = ix + g.stride[1] * iy + g.stride[2] * iz;
                const int j[3] = {ix, iy, iz};
                const Local q = local_densities(psi.c[0][i], psi.c[1][i], psi.c[2][i], psi.c[3][i]);
                norm += q.rho;
                lower += norm2(psi.c[2][i]) + norm2(psi.c[3][i]);
                for (int a = 0; a < 4; ++a) {
                    im_sum += (conj(psi.c[a][i]) * work.c[a][i]).im;
                }
                for (int d = 0; d < 3; ++d) {
                    vel[d] += q.j[d];
                    spin[d] += q.s[d];
                    if (g.n[d] > 1) {
                        const double ang = 2.0 * kPi * coord(g, d, j[d]) / g.L[d];
                        cs[d] += q.rho * std::cos(ang);
                        sn[d] += q.rho * std::sin(ang);
                    }
                }
            }
        }
    }

    Obs o{};
    o.norm = norm * g.dV;
    o.lower = lower / norm;
    // H Psi = i hbar dPsi/dt  =>  <H> = -hbar Im <Psi| dPsi/dt>
    o.energy = -p.hbar * im_sum / norm;
    double centre[3] = {};
    for (int d = 0; d < 3; ++d) {
        o.vel[d] = p.c * vel[d] / norm;
        o.spin[d] = spin[d] / norm;
        // angle of the first Fourier moment: a centre that is meaningful on a torus
        centre[d] = (g.n[d] > 1) ? std::atan2(sn[d], cs[d]) * g.L[d] / (2.0 * kPi) : 0.0;
    }

    // mean and variance of the shortest displacement from that centre
    double m1[3] = {}, m2[3] = {};
    for (int iz = 0; iz < g.n[2]; ++iz) {
        for (int iy = 0; iy < g.n[1]; ++iy) {
            for (int ix = 0; ix < g.n[0]; ++ix) {
                const long i = ix + g.stride[1] * iy + g.stride[2] * iz;
                const int j[3] = {ix, iy, iz};
                const double rho = norm2(psi.c[0][i]) + norm2(psi.c[1][i]) + norm2(psi.c[2][i]) + norm2(psi.c[3][i]);
                for (int d = 0; d < 3; ++d) {
                    const double dx = wrap(g, d, coord(g, d, j[d]) - centre[d]);
                    m1[d] += rho * dx;
                    m2[d] += rho * dx * dx;
                }
            }
        }
    }
    for (int d = 0; d < 3; ++d) {
        const double mean = m1[d] / norm;
        o.pos[d] = wrap(g, d, centre[d] + mean);
        o.width[d] = std::sqrt(std::fabs(m2[d] / norm - mean * mean));
    }
    return o;
}

// Weight of the negative-energy solutions of the free Dirac equation in Psi:
//   P_minus = <Psi| (1 - K/E) / 2 |Psi> / <Psi|Psi>,   K = c hbar alpha.k + beta m c^2.
// While it stays negligible the one-electron reading of Psi is safe.
inline double negative_energy_weight(const Grid& g, const Params& p, const Fft& fft,
                                     const Field4& psi, Field4& work) {
    field4_copy(g.N, psi, work);
    fft_field4(g, fft, work, false);
    const double mc2 = rest_energy(p);
    double total = 0.0, signed_sum = 0.0;
    for (int iz = 0; iz < g.n[2]; ++iz) {
        for (int iy = 0; iy < g.n[1]; ++iy) {
            for (int ix = 0; ix < g.n[0]; ++ix) {
                const long i = ix + g.stride[1] * iy + g.stride[2] * iz;
                const int j[3] = {ix, iy, iz};
                double q[3];
                kinetic_vector(g, p, nullptr, j, q);
                const double E = std::sqrt(q[0] * q[0] + q[1] * q[1] + q[2] * q[2] + mc2 * mc2);
                const cplx a = work.c[0][i], b = work.c[1][i], u = work.c[2][i], v = work.c[3][i];
                cplx su, sv;
                sigma_dot(q, u, v, su, sv);
                // Psi^+ K Psi = mc^2 (|upper|^2 - |lower|^2) + 2 Re(upper^+ (sigma.q) lower)
                const double up = norm2(a) + norm2(b);
                const double lo = norm2(u) + norm2(v);
                const double cross = (conj(a) * su).re + (conj(b) * sv).re;
                total += up + lo;
                signed_sum += (mc2 * (up - lo) + 2.0 * cross) / E;
            }
        }
    }
    return 0.5 * (1.0 - signed_sum / total);
}

// A slab lo <= x_axis < hi of the box, used as a detector: how much of the
// electron is inside, with which spin, and the probability current through
// its two faces. Then  d(norm)/dt = flux_lo - flux_hi.
struct Probe {
    int axis;
    double lo, hi;
};

struct ProbeObs {
    double norm;     // probability inside the slab
    double spin[3];  // integral of the spin density inside (not divided by norm)
    double flux_lo;  // current through the lo face, positive along +axis
    double flux_hi;  // current through the hi face, positive along +axis
};

inline ProbeObs observe_probe(const Grid& g, const Params& p, const Probe& pr, const Field4& psi) {
    const int ax = pr.axis;
    if (g.n[ax] == 1) {
        fail("probe: axis is switched off");
    }
    const int n = g.n[ax];
    auto index_of = [&](double x) {
        const int k = static_cast<int>(std::lround((x + 0.5 * g.L[ax]) / g.h[ax]));
        return ((k % n) + n) % n;
    };
    const int jlo = index_of(pr.lo);
    const int jhi = index_of(pr.hi);
    const double dA = g.dV / g.h[ax];

    ProbeObs o{};
    for (int iz = 0; iz < g.n[2]; ++iz) {
        for (int iy = 0; iy < g.n[1]; ++iy) {
            for (int ix = 0; ix < g.n[0]; ++ix) {
                const long i = ix + g.stride[1] * iy + g.stride[2] * iz;
                const int j[3] = {ix, iy, iz};
                const int k = j[ax];
                const Local q = local_densities(psi.c[0][i], psi.c[1][i], psi.c[2][i], psi.c[3][i]);
                // cells jlo .. jhi-1 (cyclic) are inside
                const bool inside = (jlo <= jhi) ? (k >= jlo && k < jhi) : (k >= jlo || k < jhi);
                if (inside) {
                    o.norm += q.rho * g.dV;
                    for (int d = 0; d < 3; ++d) {
                        o.spin[d] += q.s[d] * g.dV;
                    }
                }
                // a face sits half a cell below its index: average the two neighbouring planes
                const double jn = 0.5 * p.c * q.j[ax] * dA;
                if (k == jlo || k == (jlo + n - 1) % n) o.flux_lo += jn;
                if (k == jhi || k == (jhi + n - 1) % n) o.flux_hi += jn;
            }
        }
    }
    return o;
}

}  // namespace dirac
