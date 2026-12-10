#pragma once
// The initial condition. Host-side setup code.
//
// The equation is of first order in time, so the wave function at t = 0 is all
// the initial data there is: four complex functions of position. A packet is
// one function of position times four numbers,
//
//   Psi_a(r, 0) = f(r) w_a,   a = 1..4,     f(r) = envelope(r - r0) exp(i k0.(r - r0)) / |envelope|
//
// f      where the electron is and how it moves: an envelope (a named shape with
//        named parameters, one module per file in packets/, listed in
//        packets.hpp; a new shape is one file plus one line of that list)
//        centred at r0, carrying the mean momentum hbar k0, normalised to one
//        and of phase zero at r0
// w      the spinor: four complex amplitudes
// basis  what the four amplitudes are amplitudes of
//        components (0)  the components of Psi themselves, as written above.
//                        (1, 0, 0, 0) looks like the non-relativistic electron
//                        with spin up, but with the lower components empty it
//                        contains negative-energy solutions of weight
//                        ~ (hbar / 4 m c sigma)^2 and shows Zitterbewegung.
//        energy (1)      the four free solutions of every momentum hbar k: positive
//                        energy with spin up and down, then negative energy with
//                        spin up and down. In Fourier space
//                            Psi(k) = U^+(k) w f(k),
//                            U^+(k) = (E + m c^2 - beta alpha.q) / sqrt(2E(E + m c^2)),  q = c hbar k,
//                        the unitary matrix that diagonalises the kinetic operator
//                        (the inverse free Foldy-Wouthuysen transformation), so the
//                        momentum distribution |f(k)|^2 is unchanged. (1, 0, 0, 0) is
//                        the electron proper: u(k) = sqrt((E + mc^2) / 2E)
//                        (chi, sigma.q chi / (E + mc^2)), no negative-energy part and
//                        no Zitterbewegung. (0, 0, 1, 0) is a packet of negative energy.
//
// The first two amplitudes are the spin: (1, 0) up, (0, 1) down, (1, 1) along x,
// (1, i) along y; in general (cos(theta/2), sin(theta/2) e^{i phi}) points along
// the direction with polar angle theta and azimuth phi.
//
// The Schroedinger equation has two components, kept in the first two of the
// four; the last two amplitudes must be zero. Its kinetic operator is a number
// for every k, so the two bases coincide.
//
// The equation is linear, so a sum of packets is a wave function too, and the
// run starts from the sum of those it is given, normalised:
//
//   Psi(r, 0) = (packet 1 + packet 2 + ...) / N.
//
// It is one electron, in a superposition of being in each packet, and the
// packets interfere where they overlap. Since each f is normalised, |w|^2 of
// a packet is its weight wherever the packets do not overlap, and the phase of
// w is its phase at its centre; a factor common to all amplitudes does not
// matter. A run of one packet is the case of a single term.

#include "core.hpp"
#include "fft.hpp"
#include "kinetic.hpp"

namespace dirac {

constexpr int kEnvMaxPar = 8;

struct Envelope {
    const char* name;
    const char* what;
    int npar;
    const char* par[kEnvMaxPar];  // parameter names
    double def[kEnvMaxPar];       // default values
    // amplitude at displacement d from the centre (d = 0 on a switched-off axis)
    cplx (*value)(const Grid& g, const double d[3], const double* p);
    // nullptr if the parameters make sense on this grid, otherwise the reason
    const char* (*check)(const Grid& g, const double* p);
};

// ------------------------------------------------------------------- packet

constexpr int kComponents = 0;
constexpr int kEnergy = 1;

struct Packet {
    const Envelope* shape;
    double p[kEnvMaxPar];
    double r0[3];
    double k0[3];
    cplx spinor[4];
    int basis;
};

// A packet of the given shape with default parameters, at the origin, at rest:
// positive energy, spin up.
inline Packet packet_of(const Envelope* shape) {
    Packet pk{};
    pk.shape = shape;
    for (int i = 0; i < shape->npar; ++i) {
        pk.p[i] = shape->def[i];
    }
    pk.spinor[0] = cplx{1.0, 0.0};
    pk.basis = kEnergy;
    return pk;
}

// Sets one shape parameter by name; false if the shape has no such parameter.
inline bool packet_set(Packet& pk, const char* key, double value) {
    for (int i = 0; i < pk.shape->npar; ++i) {
        if (std::strcmp(key, pk.shape->par[i]) == 0) {
            pk.p[i] = value;
            return true;
        }
    }
    return false;
}

// nullptr if the packet can be put on this grid as an initial condition of the
// equation of p, otherwise the reason.
inline const char* packet_check(const Grid& g, const Params& p, const Packet& pk) {
    const char* why = pk.shape->check(g, pk.p);
    if (why != nullptr) {
        return why;
    }
    const cplx* w = pk.spinor;
    if (!(norm2(w[0]) + norm2(w[1]) + norm2(w[2]) + norm2(w[3]) > 0.0)) {
        return "the spinor must have a non-zero amplitude";
    }
    if (p.equation == kSchroedinger && norm2(w[2]) + norm2(w[3]) > 0.0) {
        return "the Schroedinger wave function has two components: the last two amplitudes of the spinor must be zero";
    }
    return nullptr;
}

// Envelope and phase of the packet at grid point j: d is the displacement
// from the centre (the shortest way round the box), the phase k0.d.
inline cplx packet_envelope(const Grid& g, const Packet& pk, const int j[3], double* phase) {
    double d[3];
    double ph = 0.0;
    for (int a = 0; a < 3; ++a) {
        d[a] = wrap(g, a, coord(g, a, j[a]) - pk.r0[a]);
        ph += pk.k0[a] * d[a];
    }
    *phase = ph;
    return pk.shape->value(g, d, pk.p);
}

// psi += f w for one packet, f normalised to one on the grid. False if the
// envelope is zero at every grid point.
inline bool packet_add(const Grid& g, const Packet& pk, Field4& psi) {
    double sum = 0.0;
    double ph = 0.0;
    for (int iz = 0; iz < g.n[2]; ++iz) {
        for (int iy = 0; iy < g.n[1]; ++iy) {
            for (int ix = 0; ix < g.n[0]; ++ix) {
                const int j[3] = {ix, iy, iz};
                sum += norm2(packet_envelope(g, pk, j, &ph));
            }
        }
    }
    if (!(sum > 0.0)) {
        return false;
    }
    const double s = 1.0 / std::sqrt(sum * g.dV);
    for (int iz = 0; iz < g.n[2]; ++iz) {
        for (int iy = 0; iy < g.n[1]; ++iy) {
            for (int ix = 0; ix < g.n[0]; ++ix) {
                const long i = ix + g.stride[1] * iy + g.stride[2] * iz;
                const int j[3] = {ix, iy, iz};
                const cplx e = packet_envelope(g, pk, j, &ph);
                const cplx f = (s * e) * expi(ph);
                for (int a = 0; a < 4; ++a) {
                    psi.c[a][i] = psi.c[a][i] + f * pk.spinor[a];
                }
            }
        }
    }
    return true;
}

// Fills psi with the sum of the packets pk[0 .. npk-1], normalised. Returns
// nullptr, or the reason it cannot be done (psi is then undefined).
//
// U^+(k) is linear, so the packets whose amplitudes are those of the free
// solutions are summed first and their sum is taken to components in one go,
//   Psi(k) = U^+(k) sum_n w_n f_n(k);
// the packets given by components are added to that.
inline const char* packet_fill(const Grid& g, const Params& p, const Fft& fft, const Packet* pk, int npk,
                               Field4& psi) {
    if (npk < 1) {
        return "there is no packet";
    }
    for (int n = 0; n < npk; ++n) {
        const char* why = packet_check(g, p, pk[n]);
        if (why != nullptr) {
            return why;
        }
    }
    for (int a = 0; a < 4; ++a) {
        std::memset(psi.c[a], 0, static_cast<std::size_t>(g.N) * sizeof(cplx));
    }
    const char* zero = "an envelope is zero at every grid point";

    bool energy = false;
    for (int n = 0; n < npk; ++n) {
        if (pk[n].basis == kEnergy && p.equation == kDirac) {
            if (!packet_add(g, pk[n], psi)) return zero;
            energy = true;
        }
    }
    if (energy) {
        const double mc2 = rest_energy(p);
        fft_field4(g, fft, psi, false);
        for (int iz = 0; iz < g.n[2]; ++iz) {
            for (int iy = 0; iy < g.n[1]; ++iy) {
                for (int ix = 0; ix < g.n[0]; ++ix) {
                    const long i = ix + g.stride[1] * iy + g.stride[2] * iz;
                    const int j[3] = {ix, iy, iz};
                    double q[3];
                    kinetic_vector(g, p, nullptr, j, q);
                    cplx f[4] = {psi.c[0][i], psi.c[1][i], psi.c[2][i], psi.c[3][i]};
                    free_solutions(q, mc2, true, f);
                    for (int a = 0; a < 4; ++a) {
                        psi.c[a][i] = f[a];
                    }
                }
            }
        }
        fft_field4(g, fft, psi, true);
    }
    for (int n = 0; n < npk; ++n) {
        if (!(pk[n].basis == kEnergy && p.equation == kDirac)) {
            if (!packet_add(g, pk[n], psi)) return zero;
        }
    }
    return normalize(g, psi) ? nullptr : "the packets cancel: the wave function is zero at every grid point";
}

}  // namespace dirac
