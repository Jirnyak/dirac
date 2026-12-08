#pragma once
// The initial condition. Host-side setup code.
//
// The equation is of first order in time, so the wave function at t = 0 is all
// the initial data there is: four complex functions of position. A run builds
// them as one function of position times four numbers,
//
//   Psi_a(r, 0) = f(r) w_a,   a = 1..4,     f(r) = envelope(r - r0) exp(i k0.(r - r0))
//
// f      where the electron is and how it moves: an envelope (a named shape with
//        named parameters, table kEnvelopes below; a new shape is one function
//        plus one row) centred at r0 and carrying the mean momentum hbar k0
// w      the spinor: four complex amplitudes. Psi is normalised afterwards, so
//        only their ratios matter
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

// ---------------------------------------------------------------- envelopes

// Gaussian with rms widths sx, sy, sz of |Psi|^2 along the box axes.
inline cplx env_gauss(const Grid& g, const double d[3], const double* p) {
    double e = 0.0;
    for (int a = 0; a < 3; ++a) {
        if (g.n[a] > 1) {
            e -= d[a] * d[a] / (4.0 * p[a] * p[a]);
        }
    }
    return cplx{std::exp(e), 0.0};
}
inline const char* check_gauss_env(const Grid& g, const double* p) {
    for (int a = 0; a < 3; ++a) {
        if (g.n[a] > 1 && !(p[a] > 0.0)) return "the width must be positive on every active axis";
    }
    return nullptr;
}

// Cigar pointing along (ax, ay, az): rms width `along` in that direction and
// `across` in the two others. The shape to launch into a channel that is not
// parallel to a box axis.
inline cplx env_cigar(const Grid&, const double d[3], const double* p) {
    const double len = std::sqrt(p[0] * p[0] + p[1] * p[1] + p[2] * p[2]);
    const double s = (d[0] * p[0] + d[1] * p[1] + d[2] * p[2]) / len;
    const double r2 = d[0] * d[0] + d[1] * d[1] + d[2] * d[2] - s * s;
    return cplx{std::exp(-s * s / (4.0 * p[3] * p[3]) - r2 / (4.0 * p[4] * p[4])), 0.0};
}
inline const char* check_cigar_env(const Grid&, const double* p) {
    if (!(p[0] * p[0] + p[1] * p[1] + p[2] * p[2] > 0.0)) return "the direction (ax, ay, az) must be a non-zero vector";
    if (!(p[3] > 0.0 && p[4] > 0.0)) return "along and across must be positive";
    return nullptr;
}

// Ring current: a round Gaussian of width s in the xy plane (sz along z) times
// (x + i y)^M, or its complex conjugate for M < 0. It carries the orbital
// angular momentum M hbar about the z axis through the centre; M = 1 and -1
// are the p-like states of a round well.
inline cplx env_ring(const Grid& g, const double d[3], const double* p) {
    double e = -(d[0] * d[0] + d[1] * d[1]) / (4.0 * p[0] * p[0]);
    if (g.n[2] > 1) {
        e -= d[2] * d[2] / (4.0 * p[1] * p[1]);
    }
    const int M = static_cast<int>(p[2]);
    cplx v{std::exp(e), 0.0};
    for (int k = 0; k < std::abs(M); ++k) {
        v = v * cplx{d[0], M > 0 ? d[1] : -d[1]};
    }
    return v;
}
inline const char* check_ring_env(const Grid& g, const double* p) {
    if (g.n[0] == 1 || g.n[1] == 1) return "a ring current needs the x and y axes";
    if (!(p[0] > 0.0)) return "s must be positive";
    if (g.n[2] > 1 && !(p[1] > 0.0)) return "sz must be positive";
    if (p[2] != std::round(p[2])) return "M must be a whole number";
    return nullptr;
}

inline const Envelope kEnvelopes[] = {
    {"gauss", "Gaussian with rms widths along the box axes", 3,
     {"sx", "sy", "sz"}, {1.5, 1.5, 1.5}, env_gauss, check_gauss_env},
    {"cigar", "Gaussian elongated along a direction", 5,
     {"ax", "ay", "az", "along", "across"}, {0.0, 0.0, 1.0, 1.5, 0.5}, env_cigar, check_cigar_env},
    {"ring", "ring current with orbital momentum M about z", 3,
     {"s", "sz", "M"}, {1.0, 1.0, 1.0}, env_ring, check_ring_env},
};
constexpr int kNumEnvelopes = static_cast<int>(sizeof(kEnvelopes) / sizeof(kEnvelopes[0]));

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

// The envelope of that name, or nullptr.
inline const Envelope* envelope_find(const char* name) {
    for (int s = 0; s < kNumEnvelopes; ++s) {
        if (std::strcmp(name, kEnvelopes[s].name) == 0) {
            return &kEnvelopes[s];
        }
    }
    return nullptr;
}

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

// The same by name; the name must exist.
inline Packet packet_make(const char* name) {
    const Envelope* shape = envelope_find(name);
    if (shape == nullptr) {
        std::fprintf(stderr, "dirac: unknown packet shape '%s'\n", name);
        std::exit(2);
    }
    return packet_of(shape);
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

// Scales Psi to unit norm; false if it is zero everywhere.
inline bool normalize(const Grid& g, Field4& psi) {
    double sum = 0.0;
    for (int a = 0; a < 4; ++a) {
        for (long i = 0; i < g.N; ++i) {
            sum += norm2(psi.c[a][i]);
        }
    }
    if (!(sum > 0.0)) {
        return false;
    }
    const double s = 1.0 / std::sqrt(sum * g.dV);
    for (int a = 0; a < 4; ++a) {
        for (long i = 0; i < g.N; ++i) {
            psi.c[a][i] = s * psi.c[a][i];
        }
    }
    return true;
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

// Fills psi with the packet. Returns nullptr, or the reason it cannot be done
// (psi is then undefined).
inline const char* packet_fill(const Grid& g, const Params& p, const Fft& fft, const Packet& pk, Field4& psi) {
    const char* why = packet_check(g, p, pk);
    if (why != nullptr) {
        return why;
    }

    for (int iz = 0; iz < g.n[2]; ++iz) {
        for (int iy = 0; iy < g.n[1]; ++iy) {
            for (int ix = 0; ix < g.n[0]; ++ix) {
                const long i = ix + g.stride[1] * iy + g.stride[2] * iz;
                const int j[3] = {ix, iy, iz};
                double d[3];
                double ph = 0.0;
                for (int a = 0; a < 3; ++a) {
                    d[a] = wrap(g, a, coord(g, a, j[a]) - pk.r0[a]);
                    ph += pk.k0[a] * d[a];
                }
                const cplx f = pk.shape->value(g, d, pk.p) * expi(ph);
                for (int a = 0; a < 4; ++a) {
                    psi.c[a][i] = f * pk.spinor[a];
                }
            }
        }
    }

    if (pk.basis == kEnergy && p.equation == kDirac) {
        // Psi(k) = U^+(k) w f(k) = ((E + mc^2) upper - (sigma.q) lower, (E + mc^2) lower + (sigma.q) upper) / n
        const double mc2 = rest_energy(p);
        fft_field4(g, fft, psi, false);
        for (int iz = 0; iz < g.n[2]; ++iz) {
            for (int iy = 0; iy < g.n[1]; ++iy) {
                for (int ix = 0; ix < g.n[0]; ++ix) {
                    const long i = ix + g.stride[1] * iy + g.stride[2] * iz;
                    const int j[3] = {ix, iy, iz};
                    double q[3];
                    kinetic_vector(g, p, nullptr, j, q);
                    const double E = std::sqrt(q[0] * q[0] + q[1] * q[1] + q[2] * q[2] + mc2 * mc2);
                    const double s = std::sqrt((E + mc2) / (2.0 * E));
                    const cplx a = psi.c[0][i], b = psi.c[1][i], u = psi.c[2][i], v = psi.c[3][i];
                    cplx sa, sb, su, sv;
                    sigma_dot(q, a, b, sa, sb);  // (sigma.q) upper
                    sigma_dot(q, u, v, su, sv);  // (sigma.q) lower
                    psi.c[0][i] = s * a - (s / (E + mc2)) * su;
                    psi.c[1][i] = s * b - (s / (E + mc2)) * sv;
                    psi.c[2][i] = s * u + (s / (E + mc2)) * sa;
                    psi.c[3][i] = s * v + (s / (E + mc2)) * sb;
                }
            }
        }
        fft_field4(g, fft, psi, true);
    }
    return normalize(g, psi) ? nullptr : "the wave packet is zero at every grid point";
}

// The same for a caller that has no use for a refusal: stops the program.
inline void packet_init(const Grid& g, const Params& p, const Fft& fft, const Packet& pk, Field4& psi) {
    const char* why = packet_fill(g, p, fft, pk, psi);
    if (why != nullptr) {
        std::fprintf(stderr, "dirac: packet '%s': %s\n", pk.shape->name, why);
        std::exit(2);
    }
}

}  // namespace dirac
