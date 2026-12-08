#pragma once
// Initial wave packet. Host-side setup code.
//
//   upper two components = envelope(r - r0) * exp(i k0.(r - r0)) * chi
//
// envelope  a named shape with named parameters (table kEnvelopes below); a new
//           shape is one function plus one row, nothing else changes
// chi       two-component spinor pointing along `spin`
// positive  0 ("naive"): lower components empty. Looks like the non-relativistic
//              electron but contains negative-energy components of weight
//              ~ (hbar / 4 m c sigma)^2: this state shows Zitterbewegung.
//           1: every Fourier component is completed to the positive-energy spinor
//              u(k) = sqrt((E + mc^2) / 2E) (chi, c hbar sigma.k chi / (E + mc^2)).
//              The momentum distribution is unchanged; there is no
//              negative-energy part and no Zitterbewegung.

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

struct Packet {
    const Envelope* shape;
    double p[kEnvMaxPar];
    double r0[3];
    double k0[3];
    double spin[3];
    int positive;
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

// A packet of the given shape with default parameters, at the origin, at rest,
// spin along z, positive-energy.
inline Packet packet_of(const Envelope* shape) {
    Packet pk{};
    pk.shape = shape;
    for (int i = 0; i < shape->npar; ++i) {
        pk.p[i] = shape->def[i];
    }
    pk.spin[2] = 1.0;
    pk.positive = 1;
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

// nullptr if the packet can be put on this grid, otherwise the reason.
inline const char* packet_check(const Grid& g, const Packet& pk) {
    const char* why = pk.shape->check(g, pk.p);
    if (why != nullptr) {
        return why;
    }
    if (!(pk.spin[0] * pk.spin[0] + pk.spin[1] * pk.spin[1] + pk.spin[2] * pk.spin[2] > 0.0)) {
        return "the spin direction must be a non-zero vector";
    }
    return nullptr;
}

// Fills psi with the packet. Returns nullptr, or the reason it cannot be done
// (psi is then undefined).
inline const char* packet_fill(const Grid& g, const Params& p, const Fft& fft, const Packet& pk, Field4& psi) {
    const char* why = packet_check(g, pk);
    if (why != nullptr) {
        return why;
    }
    // spinor with <sigma> along pk.spin
    const double sn = std::sqrt(pk.spin[0] * pk.spin[0] + pk.spin[1] * pk.spin[1] + pk.spin[2] * pk.spin[2]);
    const double theta = std::acos(pk.spin[2] / sn);
    const double phi = std::atan2(pk.spin[1], pk.spin[0]);
    const cplx chi0{std::cos(0.5 * theta), 0.0};
    const cplx chi1 = std::sin(0.5 * theta) * expi(phi);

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
                const cplx env = pk.shape->value(g, d, pk.p) * expi(ph);
                psi.c[0][i] = env * chi0;
                psi.c[1][i] = env * chi1;
                psi.c[2][i] = cplx{0.0, 0.0};
                psi.c[3][i] = cplx{0.0, 0.0};
            }
        }
    }

    if (pk.positive) {
        const double mc2 = rest_energy(p);
        fft_field(g, fft, psi.c[0], false);
        fft_field(g, fft, psi.c[1], false);
        for (int iz = 0; iz < g.n[2]; ++iz) {
            for (int iy = 0; iy < g.n[1]; ++iy) {
                for (int ix = 0; ix < g.n[0]; ++ix) {
                    const long i = ix + g.stride[1] * iy + g.stride[2] * iz;
                    const int j[3] = {ix, iy, iz};
                    double q[3];
                    kinetic_vector(g, p, nullptr, j, q);
                    const double E = std::sqrt(q[0] * q[0] + q[1] * q[1] + q[2] * q[2] + mc2 * mc2);
                    const double s = std::sqrt((E + mc2) / (2.0 * E));
                    const cplx a = psi.c[0][i], b = psi.c[1][i];
                    cplx la, lb;
                    sigma_dot(q, a, b, la, lb);
                    psi.c[0][i] = s * a;
                    psi.c[1][i] = s * b;
                    psi.c[2][i] = (s / (E + mc2)) * la;
                    psi.c[3][i] = (s / (E + mc2)) * lb;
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
