#pragma once
// Split-operator step: the time integrator.
//
//   H = T + M,   T   the kinetic operator of the equation   kinetic.hpp, diagonal in k
//                M   the local term                         potential.hpp, a matrix at every r
//
//   Psi(t + dt) = e^{-i M(t + dt) dt/2hbar} F^-1 e^{-i T(k) dt/hbar} F e^{-i M(t) dt/2hbar} Psi(t)
//
// Every factor of the local term takes it as it is at the moment of that factor.
// The factors are here; run_step (run.hpp) puts them together.
//
// The local term is M = V + beta S - i W. With the electrostatic potential V
// alone, e^{-i V dt/2hbar} is a phase at every point. With the scalar part it is
// two phases, of V + S for the upper components and of V - S for the lower
// ones. These factors are unitary and nothing is damped. The absorbing part W
// is the one factor that is not: e^{-W dt/2hbar} takes the wave function away
// where W is positive, and the step returns how much of the norm it took. The
// error of the method is the splitting itself, O(dt^2), and it vanishes when
// the local term is zero.
//
// In double precision a factor is unitary only as far as the numbers it is
// made of have modulus one, and the same numbers are used at every step. They
// are therefore held as Unit (core.hpp): in the phase of V here, in the kernel
// of T (kinetic.hpp) and in the Fourier transform (fft.hpp). The norm then
// follows the rounding of the arithmetic alone: 2e-14 after 2e5 steps of
// configs/barrier.cfg, where the stored cos and sin gave 8e-12, and 1e-13
// after 3.8e6 (docs/theory.tex, Step 16). It is an observable of the run and
// is never rescaled.

#include "core.hpp"
#include "fft.hpp"
#include "kinetic.hpp"
#include "potential.hpp"

namespace dirac {

// The number u (1 + e), u of modulus one and e the rest of a damping factor, 1 + e = e^{-W t/hbar}, as a
// value and a correction. With 1 + e stored as one double, a part of the last digit is all it can take
// where W is small, and the rounding of its product takes the whole digit or nothing, at every step the
// same. Inside the phase the product is rounded once, at an angle like any other.
DIRAC_HD inline Unit damped(const Unit& u, double e) {
    const Two pr = two_product(u.w.re, e), pi = two_product(u.w.im, e);
    const Two sr = two_sum(u.w.re, pr.hi), si = two_sum(u.w.im, pi.hi);
    return {{sr.hi, si.hi}, {sr.lo + pr.lo + u.lo.re * (1.0 + e), si.lo + pi.lo + u.lo.im * (1.0 + e)}};
}

// KERNEL (pointwise in r): Psi = e^{i turn_by} e^{-i M t/hbar} Psi for the local term
// M = V + beta S - i W. The matrix is diagonal: the upper components have the
// energy V + S, the lower ones V - S, and all four the factor e^{-W t/hbar}.
// The Schroedinger equation has the one local energy V + S.
// Returned is the part of the norm that the absorbing factor took away (zero
// without W). With V alone it is one phase for the four components. The angle
// `turn_by` is the same at every point: see kTurn.
inline double local_step(const Grid& g, const Params& p, const LocalTerm& M, double turn_by, double t, Field4& f) {
    const double* V = M.part[kPartV];
    const double* S = M.part[kPartS];
    const double* W = M.part[kPartW];
    const double sign = (p.equation == kDirac) ? -1.0 : 1.0;  // of S in the energy of the lower components
    double lost = 0.0;
    for (long i = 0; i < g.N; ++i) {
        cplx z[4] = {f.c[0][i], f.c[1][i], f.c[2][i], f.c[3][i]};
        const double s = (S != nullptr) ? S[i] : 0.0;
        Unit upper = unit(expi(turn_by - (V[i] + s) * t / p.hbar));
        Unit lower = (S != nullptr) ? unit(expi(turn_by - (V[i] + sign * s) * t / p.hbar)) : upper;
        if (W != nullptr) {
            const double e = std::expm1(-W[i] * t / p.hbar);  // e^{-W t/hbar} - 1
            lost -= (norm2(z[0]) + norm2(z[1]) + norm2(z[2]) + norm2(z[3])) * e * (2.0 + e);
            upper = damped(upper, e);
            lower = damped(lower, e);
        }
        z[0] = turn(z[0], upper);
        z[1] = turn(z[1], upper);
        z[2] = turn(z[2], lower);
        z[3] = turn(z[3], lower);
        for (int a = 0; a < 4; ++a) {
            f.c[a][i] = z[a];
        }
    }
    return lost * g.dV;
}

// The phase of V is 1 to the last digits where V is small, and a term below the spacing of doubles is not
// rounded at random: the norm follows it (docs/theory.tex, Step 16). The first kick of a step therefore
// turns all of Psi by one radian more and the last one takes it back. The phases are then angles like any
// other, whatever the energies of the run and the length of the step, and no factor meets itself: the last
// kick of a step and the first of the next turn opposite ways.
constexpr double kTurn[2] = {1.0, -1.0};

// The motion without the local term, exact whatever t: e^{-i T t/hbar} Psi, times e^{-i m c^2 t/hbar} for the
// Dirac equation, whose kernel contains the rest energy (kernel_rest). That is a phase common to all of Psi,
// which no observable sees and nothing takes off.
inline void free_step(const Grid& g, const Params& p, const Fft& fft, Field4& psi, double t) {
    fft_field4(g, fft, psi, false);
    kinetic_step(g, p, t, psi);
    fft_field4(g, fft, psi, true);
}

}  // namespace dirac
