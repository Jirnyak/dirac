#pragma once
// The bases in which the four amplitudes of the wave function can be read.
//
// Psi is four complex functions, and which four is a choice. A basis is a
// unitary matrix B(k), one for every momentum hbar k:
//
//   phi(k) = B(k) Psi(k),      Psi(k) = B^+(k) phi(k).
//
// The step, the density, the current and the spin know nothing of it. It is a
// way to write a wave function down (the spinor of a packet, packet.hpp) and to
// read one (the weights in a row, the densities in a picture), and both use the
// table below: a packet given by w in a basis has the weights |w_a|^2 / |w|^2 in it.
//
//   components   B = 1: Psi as it is stored. The four are the signs of beta
//                (upper, lower) and of Sigma_z (up, down).
//   energy       B = U(k): the free solutions (kinetic.hpp). The four are the
//                signs of the kinetic operator and of the mean spin along z.
//                They are not the levels of a potential: where one acts, the
//                weights change.
//
// The weights add up to one in every basis, and at every k the four |phi_a(k)|^2
// add up to |Psi(k)|^2. At a point r the four |phi_a(r)|^2 add up to the density of
// Psi only if B does not depend on k; the energy basis moves density by about a
// Compton length.
//
// The kinetic operator of the Schroedinger equation is a number for every k: B = 1
// in both.

#include "core.hpp"
#include "fft.hpp"
#include "kinetic.hpp"

namespace dirac {

struct Basis {
    const char* name;          // the word of the parameter `basis`
    const char* letter;        // its weights are the columns <letter>1..<letter>4
    const char* amplitude[4];  // what each of the four is
    // KERNEL (pointwise in k): f = B^+ f (to_components), or f = B f; nullptr: B = 1
    void (*matrix)(const double q[3], double mc2, bool to_components, cplx f[4]);
};

inline constexpr Basis kBases[] = {
    {"components", "n", {"upper up", "upper down", "lower up", "lower down"}, nullptr},
    {"energy", "e", {"E>0 up", "E>0 down", "E<0 up", "E<0 down"}, free_solutions},
};
constexpr int kNumBases = static_cast<int>(sizeof(kBases) / sizeof(kBases[0]));
constexpr int kComponents = 0;  // where they stand in kBases
constexpr int kEnergy = 1;
constexpr int kNoBasis = -1;    // none was named
static_assert(same_text(kBases[kComponents].name, "components") && same_text(kBases[kEnergy].name, "energy"),
              "kComponents and kEnergy are where the two stand in kBases");

// Whether B = 1 for the equation of p.
inline bool basis_is_one(const Params& p, int basis) {
    return kBases[basis].matrix == nullptr || p.equation == kSchroedinger;
}

// f = B f, or f = B^+ f (to_components), for a wave function on the grid of r.
inline void basis_turn(const Grid& g, const Params& p, const Fft& fft, int basis, bool to_components, Field4& f) {
    if (basis_is_one(p, basis)) {
        return;
    }
    const double mc2 = rest_energy(p);
    fft_field4(g, fft, f, false);
    for (int iz = 0; iz < g.n[2]; ++iz) {
        for (int iy = 0; iy < g.n[1]; ++iy) {
            for (int ix = 0; ix < g.n[0]; ++ix) {
                const long i = ix + g.stride[1] * iy + g.stride[2] * iz;
                const int j[3] = {ix, iy, iz};
                double q[3];
                kinetic_vector(g, p, j, q);
                cplx a[4] = {f.c[0][i], f.c[1][i], f.c[2][i], f.c[3][i]};
                kBases[basis].matrix(q, mc2, to_components, a);
                for (int n = 0; n < 4; ++n) {
                    f.c[n][i] = a[n];
                }
            }
        }
    }
    fft_field4(g, fft, f, true);
}

}  // namespace dirac
