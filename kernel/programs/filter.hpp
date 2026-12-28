#pragma once
// A program: the part of a packet that stands still, by the run itself. A solution is a sum of levels, each turning with its
// own energy; the sum over the time q dt of e^{i E t / hbar} psi(t) under a Gaussian window of the width tau keeps the
// levels within hbar / tau of E and lets the others cancel, by e^{-(E - E_j)^2 tau^2 / 2 hbar^2}. E is the mean energy of
// what is there when a pass begins. The window is cut at four widths on either side. What is left of a level is that of the
// step dt, not of H: |H psi - E psi| falls as dt^2. The fields have to stand still.

#include "../doors.hpp"

namespace kernel {

struct Filter {
    double tau, passes, dt;
    bool run(Core& c, const Task& w, double* E) const {
        const Operator H = hamiltonian(c, w.x);
        const cplx zero{0.0, 0.0}, one{1.0, 0.0};
        const long steps = static_cast<long>(std::ceil(8.0 * tau / dt));
        const int x = w.x, sum = w.own[0];
        for (int pass = 0; pass < passes; ++pass) {
            const double at = measure(c, H, x, x, w.t).re;
            bool ok = apply(c, sum, zero, zero, kOne, x, w.t);
            for (long q = 0; ok && q <= steps; ++q) {
                const double t = static_cast<double>(q) * dt, s = (t - 4.0 * tau) / tau;
                const double weight = (q == 0 || q == steps ? 0.5 : 1.0) * dt * std::exp(-0.5 * s * s);
                ok = w.going(w.who) && apply(c, sum, one, weight * expi(at * t / w.hbar), kOne, x, w.t) && (q == steps || advance(c, &x, 1, q, dt, 1));
            }
            const double length = std::sqrt(measure(c, kOne, sum, sum, w.t).re);
            if (!ok || !apply(c, x, zero, {1.0 / length, 0.0}, kOne, sum, w.t)) {
                return false;
            }
        }
        *E = measure(c, H, x, x, w.t).re;
        return true;
    }
};
KERNEL_PROGRAM(Filter, "filter", 1, "tau passes=2 dt");

}  // namespace kernel
