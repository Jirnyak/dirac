#pragma once
// A program: a level of the equation near a guess, by inverse iteration. (H - s)^2 x = the last x is solved by conjugate
// gradients, s the guess. It works on function x and needs four more for itself; the fields are those of the time t.
// The core judges what comes out: r = |H x - E x|. It does not say that no level lies nearer to the guess.

#include "../doors.hpp"

namespace kernel {

// False if a door refused; more rounds and turns than these are of no use once r is down to rounding.
inline bool level(Core& c, int x, const int own[4], double guess, double t, int rounds, int turns, double* E, double* r) {
    const Operator H = hamiltonian(c, x);
    const int rest = own[0], along = own[1], once = own[2], twice = own[3];
    const cplx zero{0.0, 0.0}, one{1.0, 0.0}, shift{-guess, 0.0};
    *E = *r = NAN;
    for (int round = 0; round < rounds; ++round) {
        bool ok = apply(c, rest, zero, one, kOne, x, t) && apply(c, along, zero, one, kOne, x, t) && apply(c, x, zero, zero, kOne, x, t);
        double rr = measure(c, kOne, rest, rest, t).re;
        const double enough = 1e-20 * rr;
        for (int q = 0; ok && q < turns && rr > enough; ++q) {
            ok = apply(c, once, zero, one, H, along, t) && apply(c, once, one, shift, kOne, along, t)
                 && apply(c, twice, zero, one, H, once, t) && apply(c, twice, one, shift, kOne, once, t);
            const double step = rr / measure(c, kOne, along, twice, t).re;
            ok = ok && apply(c, x, one, {step, 0.0}, kOne, along, t) && apply(c, rest, one, {-step, 0.0}, kOne, twice, t);
            const double next = measure(c, kOne, rest, rest, t).re;
            ok = ok && apply(c, along, {next / rr, 0.0}, one, kOne, rest, t);
            rr = next;
        }
        const double length = std::sqrt(measure(c, kOne, x, x, t).re);
        if (!ok || !apply(c, x, {1.0 / length, 0.0}, zero, kOne, x, t)) {
            return false;
        }
        *E = measure(c, H, x, x, t).re;
        const cplx d{0.0, -*E};  // of a level: d(psi)/dt = -i E psi / hbar; `claim` takes it times hbar
        *r = claim(c, 1, &x, &one, &d, t);
    }
    return std::isfinite(*r);
}

}  // namespace kernel
