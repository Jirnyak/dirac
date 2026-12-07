#pragma once
// Initial wave packet. Host-side setup code.

#include "core.hpp"
#include "fft.hpp"
#include "split.hpp"

namespace dirac {

// ------------------------------------------------------------ wave packet

// Gaussian packet  g(r) = exp(-sum_d (r_d - r0_d)^2 / (4 sigma_d^2)) exp(i k0.(r - r0))
// with a two-component spinor chi pointing along `spin`.
//
// positive = false ("naive"):  Psi = (g chi, 0).
//     Looks like the non-relativistic electron, but contains negative-energy
//     components of weight ~ (hbar / 4 m c sigma)^2: this state shows Zitterbewegung.
// positive = true:  every Fourier component g(k) chi is completed to the
//     positive-energy spinor  u(k) = sqrt((E + mc^2) / 2E) (chi, c hbar sigma.k chi / (E + mc^2)).
//     The momentum distribution is still |g(k)|^2; there is no negative-energy
//     part and no Zitterbewegung.
//
// If `axis` is a non-zero vector the envelope is instead a cigar pointing along
// it, with rms width `along` in that direction and `across` in the two others
// (sigma is then not used). That is the
// shape to launch into a channel that is not parallel to a box axis.
//
// vortex = M multiplies the envelope by ((x - x0) + i (y - y0))^M (the complex
// conjugate for M < 0): a ring current with orbital angular momentum M hbar
// about the z axis through the centre. With a round Gaussian, M = 1 and -1 are
// the p-like states of a round well.
struct Packet {
    double r0[3];
    double sigma[3];
    double k0[3];
    double spin[3];
    bool positive;
    double axis[3] = {0.0, 0.0, 0.0};
    double along = 0.0;
    double across = 0.0;
    int vortex = 0;
};

inline void normalize(const Grid& g, Field4& psi) {
    double sum = 0.0;
    for (int a = 0; a < 4; ++a) {
        for (long i = 0; i < g.N; ++i) {
            sum += norm2(psi.c[a][i]);
        }
    }
    if (!(sum > 0.0)) {
        fail("the wave packet is identically zero on this grid");
    }
    const double s = 1.0 / std::sqrt(sum * g.dV);
    for (int a = 0; a < 4; ++a) {
        for (long i = 0; i < g.N; ++i) {
            psi.c[a][i] = s * psi.c[a][i];
        }
    }
}

inline void packet_init(const Grid& g, const Params& p, const Fft& fft, const Packet& pk, Field4& psi) {
    // spinor with <sigma> along pk.spin
    const double sn = std::sqrt(pk.spin[0] * pk.spin[0] + pk.spin[1] * pk.spin[1] + pk.spin[2] * pk.spin[2]);
    if (!(sn > 0.0)) {
        fail("packet: spin direction must be a non-zero vector");
    }
    const double theta = std::acos(pk.spin[2] / sn);
    const double phi = std::atan2(pk.spin[1], pk.spin[0]);
    const cplx chi0{std::cos(0.5 * theta), 0.0};
    const cplx chi1 = std::sin(0.5 * theta) * expi(phi);

    const double axis_norm = std::sqrt(pk.axis[0] * pk.axis[0] + pk.axis[1] * pk.axis[1] + pk.axis[2] * pk.axis[2]);
    const bool cigar = axis_norm > 0.0;
    const double axis_len = cigar ? axis_norm : 1.0;
    if (cigar && !(pk.along > 0.0 && pk.across > 0.0)) {
        fail("packet: a cigar needs a positive length and width");
    }
    if (pk.vortex != 0 && (g.n[0] == 1 || g.n[1] == 1)) {
        fail("packet: a ring current (vortex) needs the x and y axes");
    }
    for (int d = 0; d < 3; ++d) {
        const bool used = !cigar && g.n[d] > 1;
        if (used && !(pk.sigma[d] > 0.0)) {
            fail("packet: sigma must be positive on every active axis");
        }
    }

    for (int iz = 0; iz < g.n[2]; ++iz) {
        for (int iy = 0; iy < g.n[1]; ++iy) {
            for (int ix = 0; ix < g.n[0]; ++ix) {
                const long i = ix + g.stride[1] * iy + g.stride[2] * iz;
                const int j[3] = {ix, iy, iz};
                double expo = 0.0;
                double ph = 0.0;
                double s_par = 0.0, dist2 = 0.0;
                double off[3] = {0.0, 0.0, 0.0};
                for (int d = 0; d < 3; ++d) {
                    if (g.n[d] == 1) {
                        continue;
                    }
                    const double dx = wrap(g, d, coord(g, d, j[d]) - pk.r0[d]);
                    ph += pk.k0[d] * dx;
                    off[d] = dx;
                    if (cigar) {
                        s_par += dx * pk.axis[d] / axis_len;
                        dist2 += dx * dx;
                    } else {
                        expo -= dx * dx / (4.0 * pk.sigma[d] * pk.sigma[d]);
                    }
                }
                if (cigar) {
                    expo = -s_par * s_par / (4.0 * pk.along * pk.along)
                           - (dist2 - s_par * s_par) / (4.0 * pk.across * pk.across);
                }
                cplx env = std::exp(expo) * expi(ph);
                for (int m = 0; m < std::abs(pk.vortex); ++m) {
                    env = env * cplx{off[0], pk.vortex > 0 ? off[1] : -off[1]};
                }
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
    normalize(g, psi);
}

}  // namespace dirac
