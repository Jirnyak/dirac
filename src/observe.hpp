#pragma once
// What is read off the wave function. Everything is a sum over grid points
// of local quadratic forms (a reduction kernel on a GPU).

#include "core.hpp"
#include "fft.hpp"
#include "rhs.hpp"
#include "kinetic.hpp"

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
    double potential; // <V>
    double pos[3];    // mean position
    double width[3];  // rms width about the mean
    double vel[3];    // <c alpha> = d<r>/dt
    double spin[3];   // <Sigma>
    double lower;     // weight of the two lower components
};

// Everything here is a sum over grid points; no derivative is involved.
//
// The box is a torus, so "the position" needs a state that stays on one side of
// it. The centre is taken from the first Fourier moment of the density, and
// position and width are the mean and the spread of the shortest displacement
// from that centre. That displacement jumps by L at the point opposite to the
// centre; the grid cell holding that point is counted by wrap_cell.
inline Obs observe(const Grid& g, const Params& p, const double* V, const Field4& psi) {
    double norm = 0.0, lower = 0.0, pot = 0.0;
    double vel[3] = {}, spin[3] = {}, cs[3] = {}, sn[3] = {};
    for (int iz = 0; iz < g.n[2]; ++iz) {
        for (int iy = 0; iy < g.n[1]; ++iy) {
            for (int ix = 0; ix < g.n[0]; ++ix) {
                const long i = ix + g.stride[1] * iy + g.stride[2] * iz;
                const int j[3] = {ix, iy, iz};
                const Local q = local_densities(psi.c[0][i], psi.c[1][i], psi.c[2][i], psi.c[3][i]);
                norm += q.rho;
                lower += norm2(psi.c[2][i]) + norm2(psi.c[3][i]);
                pot += q.rho * V[i];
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
    o.potential = pot / norm;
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
                    m1[d] += rho * wrap_cell(g, d, coord(g, d, j[d]) - centre[d]);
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

// Quantities that are simple in momentum space (one Fourier transform for all).
//
// kinetic: < c alpha.p + (beta - 1) m c^2 >, with the derivative taken exactly.
//   The energy of the state is kinetic + Obs::potential.
//
// p_minus: weight of the negative-energy solutions of the free Dirac equation,
//   P_minus = <Psi| (1 - K/E) / 2 |Psi> / <Psi|Psi>,   K = c hbar alpha.k + beta m c^2.
//   While it stays negligible the one-electron reading of Psi is safe.
//
// mean_spin: the spin in the rest frame of every momentum component,
//   <Psi| U^+ Sigma U |Psi>,  U(k) = (E + m c^2 + beta alpha.q) / sqrt(2E(E + m c^2)),  q = c hbar k
//   (the free Foldy-Wouthuysen transformation). For a free positive-energy
//   packet built on the spinor chi it equals chi^+ sigma chi exactly and does
//   not change in time. The plain <Sigma> does not have this property: it
//   also contains p (p.s) c^2 / E(E + m c^2), which moves its direction
//   whenever the momentum distribution is anisotropic. To ask "did the spin
//   turn" use mean_spin.
//
// soc_factor: < 2 m^2 c^4 / (E (E + m c^2)) >, the factor by which the exact
//   spin-orbit coefficient c^2 / (2 E (E + m c^2)) falls below the Pauli value
//   1 / (4 m^2 c^2) for the momenta present in the state. It is 1 for a slow
//   electron and 2 / (gamma (gamma + 1)) for speed v.
struct KObs {
    double p_minus;
    double mean_spin[3];
    double soc_factor;
    double kinetic;
};

// fk = Fourier transform of psi. Done once per output row and shared by
// observe_k and cross_momentum.
inline void to_momentum(const Grid& g, const Fft& fft, const Field4& psi, Field4& fk) {
    field4_copy(g.N, psi, fk);
    fft_field4(g, fft, fk, false);
}

// work: the Fourier transform of Psi (see to_momentum).
inline KObs observe_k(const Grid& g, const Params& p, const Field4& work) {
    const double mc2 = rest_energy(p);
    double total = 0.0, signed_sum = 0.0, spin[3] = {}, factor = 0.0, kin = 0.0;
    for (int iz = 0; iz < g.n[2]; ++iz) {
        for (int iy = 0; iy < g.n[1]; ++iy) {
            for (int ix = 0; ix < g.n[0]; ++ix) {
                const long i = ix + g.stride[1] * iy + g.stride[2] * iz;
                const int j[3] = {ix, iy, iz};
                double q[3];
                kinetic_vector(g, p, nullptr, j, q);
                const double E = std::sqrt(q[0] * q[0] + q[1] * q[1] + q[2] * q[2] + mc2 * mc2);
                const cplx a = work.c[0][i], b = work.c[1][i], u = work.c[2][i], v = work.c[3][i];
                cplx su, sv, sa, sb;
                sigma_dot(q, u, v, su, sv);  // (sigma.q) lower
                sigma_dot(q, a, b, sa, sb);  // (sigma.q) upper
                // Psi^+ K Psi = mc^2 (|upper|^2 - |lower|^2) + 2 Re(upper^+ (sigma.q) lower)
                const double up = norm2(a) + norm2(b);
                const double lo = norm2(u) + norm2(v);
                const double cross = (conj(a) * su).re + (conj(b) * sv).re;
                total += up + lo;
                factor += (up + lo) * 2.0 * mc2 * mc2 / (E * (E + mc2));
                signed_sum += (mc2 * (up - lo) + 2.0 * cross) / E;
                kin += mc2 * (up - lo) + 2.0 * cross;
                // U Psi = ((E + mc^2) upper + (sigma.q) lower, (E + mc^2) lower - (sigma.q) upper) / n
                const double w = 1.0 / (2.0 * E * (E + mc2));
                const cplx f[4] = {(E + mc2) * a + su, (E + mc2) * b + sv, (E + mc2) * u - sa, (E + mc2) * v - sb};
                const cplx f01 = conj(f[0]) * f[1], f23 = conj(f[2]) * f[3];
                spin[0] += w * 2.0 * (f01.re + f23.re);
                spin[1] += w * 2.0 * (f01.im + f23.im);
                spin[2] += w * (norm2(f[0]) - norm2(f[1]) + norm2(f[2]) - norm2(f[3]));
            }
        }
    }
    KObs o{};
    o.p_minus = 0.5 * (1.0 - signed_sum / total);
    o.soc_factor = factor / total;
    o.kinetic = kin / total - mc2;
    for (int d = 0; d < 3; ++d) {
        o.mean_spin[d] = spin[d] / total;
    }
    return o;
}

// The same from Psi itself; work is scratch.
inline KObs observe_k(const Grid& g, const Params& p, const Fft& fft, const Field4& psi, Field4& work) {
    to_momentum(g, fft, psi, work);
    return observe_k(g, p, work);
}

inline double negative_energy_weight(const Grid& g, const Params& p, const Fft& fft,
                                     const Field4& psi, Field4& work) {
    return observe_k(g, p, fft, psi, work).p_minus;
}

// <Psi| w(r) x p |Psi> / <Psi|Psi> for a real vector field w given on the grid
// as three arrays; p = -i hbar grad, taken exactly (by Fourier transform).
// fk is the Fourier transform of Psi (see to_momentum), df a scratch field.
// Two uses:
//
//   w = r - origin  (position_field)
//       orbital angular momentum L about that point. The Dirac equation
//       conserves neither L nor the spin, only J = L + (hbar/2) Sigma: all of J
//       when V is spherically symmetric about the origin, J_z when V is
//       symmetric about the z axis through it. Any spin gained in such a
//       potential is orbital angular momentum lost.
//
//   w = grad V  (gradient_field)
//       the first-order (Pauli) spin-orbit term is
//       (hbar / 4 m^2 c^2) sigma.(grad V x p) = (hbar/2) sigma.Omega, so
//       Omega = <grad V x p> / (2 m^2 c^2) is the rate at which Pauli theory
//       says the spin turns. Comparing it with the turn actually found shows
//       how far the full equation departs from that first order.
inline void cross_momentum(const Grid& g, const Params& p, const Fft& fft, const Field4& psi,
                           const Field4& fk, const double* const w[3], Field4& df, double out[3]) {
    double m[3][3] = {};  // m[b][c] = sum of w_b Im(Psi^+ d_c Psi)
    for (int c = 0; c < 3; ++c) {
        if (g.n[c] == 1) {
            continue;
        }
        for (int iz = 0; iz < g.n[2]; ++iz) {
            for (int iy = 0; iy < g.n[1]; ++iy) {
                for (int ix = 0; ix < g.n[0]; ++ix) {
                    const long i = ix + g.stride[1] * iy + g.stride[2] * iz;
                    const int j[3] = {ix, iy, iz};
                    const double k = (2 * j[c] == g.n[c]) ? 0.0 : wavenumber(g, c, j[c]);
                    for (int a = 0; a < 4; ++a) {
                        df.c[a][i] = cplx{-k * fk.c[a][i].im, k * fk.c[a][i].re};  // i k F
                    }
                }
            }
        }
        fft_field4(g, fft, df, true);
        for (long i = 0; i < g.N; ++i) {
            double s = 0.0;
            for (int a = 0; a < 4; ++a) {
                s += (conj(psi.c[a][i]) * df.c[a][i]).im;
            }
            for (int b = 0; b < 3; ++b) {
                m[b][c] += w[b][i] * s;
            }
        }
    }
    double norm = 0.0;
    for (int a = 0; a < 4; ++a) {
        for (long i = 0; i < g.N; ++i) {
            norm += norm2(psi.c[a][i]);
        }
    }
    // <w_b p_c> = hbar * sum w_b Im(Psi^+ d_c Psi)
    out[0] = p.hbar * (m[1][2] - m[2][1]) / norm;
    out[1] = p.hbar * (m[2][0] - m[0][2]) / norm;
    out[2] = p.hbar * (m[0][1] - m[1][0]) / norm;
}

// w = r - origin, the shortest way round the periodic box (averaged over the
// grid cell, see wrap_cell). Meaningful for a state that does not reach the
// far side of the box.
inline void position_field(const Grid& g, const double origin[3], double* const w[3]) {
    for (int iz = 0; iz < g.n[2]; ++iz) {
        for (int iy = 0; iy < g.n[1]; ++iy) {
            for (int ix = 0; ix < g.n[0]; ++ix) {
                const long i = ix + g.stride[1] * iy + g.stride[2] * iz;
                const int j[3] = {ix, iy, iz};
                for (int b = 0; b < 3; ++b) {
                    w[b][i] = wrap_cell(g, b, coord(g, b, j[b]) - origin[b]);
                }
            }
        }
    }
}

// w = grad V, by Fourier transform; scratch holds one complex field.
inline void gradient_field(const Grid& g, const Fft& fft, const double* V, cplx* scratch, double* const w[3]) {
    for (int c = 0; c < 3; ++c) {
        for (long i = 0; i < g.N; ++i) {
            scratch[i] = cplx{V[i], 0.0};
        }
        fft_field(g, fft, scratch, false);
        for (int iz = 0; iz < g.n[2]; ++iz) {
            for (int iy = 0; iy < g.n[1]; ++iy) {
                for (int ix = 0; ix < g.n[0]; ++ix) {
                    const long i = ix + g.stride[1] * iy + g.stride[2] * iz;
                    const int j[3] = {ix, iy, iz};
                    const double k = (g.n[c] == 1 || 2 * j[c] == g.n[c]) ? 0.0 : wavenumber(g, c, j[c]);
                    scratch[i] = cplx{-k * scratch[i].im, k * scratch[i].re};
                }
            }
        }
        fft_field(g, fft, scratch, true);
        for (long i = 0; i < g.N; ++i) {
            w[c][i] = scratch[i].re;
        }
    }
}

// Follows a spin through a run. Fed at successive times with the mean spin and
// with the first-order (Pauli) precession rate of the same wave function, it
// accumulates for each axis a
//   turn[a]   the angle by which the spin has turned about that axis: the
//             azimuth of its projection on the plane across the axis, followed
//             continuously (no jumps of 2 pi)
//   first[a]  the time integral of the first-order rate about that axis
// so that turn / first compares the full equation with first-order theory.
// Successive samples must be less than half a turn apart, and close enough in
// time for the trapezoid rule to follow the rate.
struct TurnMeter {
    bool started;
    double t;
    double spin[3];
    double rate[3];
    double turn[3];
    double first[3];
};

inline void turn_add(TurnMeter& m, double t, const double spin[3], const double rate[3]) {
    if (m.started) {
        for (int a = 0; a < 3; ++a) {
            const int u = (a + 1) % 3, v = (a + 2) % 3;
            m.turn[a] += std::atan2(m.spin[u] * spin[v] - m.spin[v] * spin[u],
                                    m.spin[u] * spin[u] + m.spin[v] * spin[v]);
            m.first[a] += 0.5 * (m.rate[a] + rate[a]) * (t - m.t);
        }
    }
    m.started = true;
    m.t = t;
    for (int a = 0; a < 3; ++a) {
        m.spin[a] = spin[a];
        m.rate[a] = rate[a];
    }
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
