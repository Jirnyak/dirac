#pragma once
// A program: a level of the equation near a guess, by inverse iteration. (H - s)^2 x = the last x is solved by conjugate
// gradients, s the guess. It does not say that no level lies nearer to the guess; more rounds and turns than it takes to
// bring |H x - E x| down to rounding are of no use.

#include "../doors.hpp"

namespace kernel {

struct Level {
    double guess, rounds, turns;
    bool run(Core& c, const Task& w, double* E) const {
        const Operator H = hamiltonian(c, w.x);
        const int x = w.x, rest = w.own[0], along = w.own[1], once = w.own[2], twice = w.own[3];
        const double t = w.t;
        const cplx zero{0.0, 0.0}, one{1.0, 0.0}, shift{-guess, 0.0};
        for (int round = 0; round < rounds; ++round) {
            bool ok = apply(c, rest, zero, one, kOne, x, t) && apply(c, along, zero, one, kOne, x, t) && apply(c, x, zero, zero, kOne, x, t);
            double rr = measure(c, kOne, rest, rest, t).re;
            const double enough = 1e-20 * rr;
            for (int q = 0; ok && q < turns && rr > enough; ++q) {
                ok = w.going(w.who) && apply(c, once, zero, one, H, along, t) && apply(c, once, one, shift, kOne, along, t)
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
        }
        *E = measure(c, H, x, x, t).re;
        return true;
    }
};
KERNEL_PROGRAM(Level, "level", 4, "guess rounds=3 turns=2000");

}  // namespace kernel
