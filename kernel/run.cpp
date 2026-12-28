// The run of a problem: its programs, the steps, the rows, the passport, what is seen point by point.

#include "text.hpp"

namespace kernel {

// ------------------------------------------------------------- the run

namespace {

struct Runner {
    Setup* s;
    const Watch* w;
    long step;
};
bool going(void* r) {
    const Runner& run = *static_cast<Runner*>(r);
    return run.w->going == nullptr || run.w->going(run.w->who, run.step, run.s->rows * run.s->steps * (run.s->span > 0.0 ? 1 : 0));
}
void say_text(const Watch& w, const char* text) {
    if (w.say != nullptr) {
        w.say(w.who, text);
    }
}
void say(void* r, const char* name, double value) {
    char text[128];
    std::snprintf(text, sizeof text, "%s = %.17g", name, value);
    say_text(*static_cast<Runner*>(r)->w, text);
}

// What a run says about itself, for every function that moves.
struct Passport {
    cplx norm, energy;                      // at the start
    double seam[kAxes], shortest[kAxes];    // the largest share of the norm on the outermost plane of r and of k
};
bool look_at(Setup& s, int n, double t, double* line, Passport& p, cplx& norm, cplx& energy) {
    norm = measure(*s.core, kOne, n, n, t);
    energy = measure(*s.core, s.H[n], n, n, t);
    for (int d = 0; d < kAxes; ++d) {
        for (int space = kR; space <= kK && s.box.n[d] > 1; ++space) {
            int at[kAxes];
            for (int e = 0; e < kAxes; ++e) {
                at[e] = e == d ? kKeep : kSum;
            }
            if (!look(*s.core, kOne, n, n, t, static_cast<Space>(space), at, line)) {
                return false;
            }
            double& most = space == kR ? p.seam[d] : p.shortest[d];
            most = std::fmax(most, line[space == kR ? 0 : s.box.n[d] / 2] / norm.re);
        }
    }
    return std::isfinite(norm.re) && std::isfinite(energy.re);
}

}  // namespace

void phrase_name(const Phrase& f, char out[3 * kKeyLen]) {
    const int n = std::snprintf(out, 3 * kKeyLen, "%s%s%s", f.name, f.basis != nullptr ? " " : "", f.basis != nullptr ? f.basis : "");
    if (f.part > 0) {
        std::snprintf(out + n, static_cast<std::size_t>(3 * kKeyLen - n), " %d", f.part);
    }
}

bool setup_run(Setup& s, const Watch& w) {
    Runner run{&s, &w, 0};
    char text[512];
    s.why[0] = '\0';
    auto refused = [&](const char* about) { return wrong(s, about, refusal(*s.core)); };
    for (int k = 0; k < s.jobs; ++k) {
        const Job& j = s.job[k];
        int own[kMaxSet];
        for (int q = 0; q < j.program->own; ++q) {
            own[q] = s.functions + q;
        }
        const Task task = {j.of, own, s.box.hbar, 0.0, &run, say, going};
        double E = NAN;
        if (!j.program->run(*s.core, task, j.par, &E)) {
            return going(&run) ? refused(j.name) : false;
        }
        if (!std::isnan(E)) {
            const cplx one{1.0, 0.0}, e{E, 0.0};
            const double r = claim(*s.core, j.of, 1, &j.of, &one, &e, 0.0);
            if (!std::isfinite(r)) {
                return refused(j.name);
            }
            std::snprintf(text, sizeof text, "%s: function %d is claimed to be a level, E = %.15g; the core finds |H psi - E psi| = %.2g", j.name, j.of, E, r);
            say_text(w, text);
        }
    }

    int moves[kMaxSet], count = 0, longest = 1;
    for (int n = 0; n < s.functions; ++n) {
        if (s.H[n].n > 0) {
            moves[count++] = n;
        }
    }
    for (int d = 0; d < kAxes; ++d) {
        longest = s.box.n[d] > longest ? s.box.n[d] : longest;
    }
    double* const line = static_cast<double*>(std::malloc(static_cast<std::size_t>(longest) * sizeof(double)));
    Passport* const pass = static_cast<Passport*>(std::calloc(kMaxSet, sizeof(Passport)));
    bool ok = (line != nullptr && pass != nullptr) || wrong(s, "the run", "out of memory");
    cplx norm[kMaxSet] = {}, energy[kMaxSet] = {};
    for (long row = 0; ok && row <= (s.span > 0.0 ? s.rows : 0); ++row) {
        for (long q = 0; ok && row > 0 && q < s.steps; ++q) {
            ok = going(&run) && (count == 0 || advance(*s.core, moves, count, run.step, s.dt, 1) || refused("the run"));
            ++run.step;
        }
        const double t = static_cast<double>(run.step) * s.dt;
        double value[kMaxSees];
        for (int k = 0; ok && k < s.sees; ++k) {
            value[k] = measure(*s.core, s.see[k].O, s.see[k].i, s.see[k].j, t).re;
            ok = std::isfinite(value[k]) || refused(s.see[k].name);
        }
        for (int k = 0; ok && k < count; ++k) {
            ok = look_at(s, moves[k], t, line, pass[k], norm[k], energy[k]) || refused("the run");
            if (row == 0) {
                pass[k].norm = norm[k], pass[k].energy = energy[k];
            }
        }
        ok = ok && w.row(w.who, s, run.step, t, value);
    }
    for (int k = 0; ok && k < count; ++k) {
        std::snprintf(text, sizeof text, "function %d: the norm changed by %+.2e, the energy %.10g by %+.2e", moves[k], norm[k].re - pass[k].norm.re,
                      pass[k].energy.re, energy[k].re - pass[k].energy.re);
        say_text(w, text);
        for (int space = kR; space <= kK; ++space) {
            int n = std::snprintf(text, sizeof text, "function %d: the largest share of it on %s:", moves[k], space == kR ? "the seam of the box, axis by axis" : "the shortest wave of the grid");
            for (int d = 0; d < kAxes; ++d) {
                if (s.box.n[d] > 1) {
                    n += std::snprintf(text + n, sizeof text - static_cast<std::size_t>(n), " %.1e", space == kR ? pass[k].seam[d] : pass[k].shortest[d]);
                }
            }
            say_text(w, text);
        }
    }
    std::free(line);
    std::free(pass);
    return ok;
}

bool maps_write(Setup& s, double t, std::FILE* f) {
    long N = 1;
    double cell = 1.0;
    int at[kAxes];
    for (int d = 0; d < kAxes; ++d) {
        const bool on = s.box.n[d] > 1;
        at[d] = kKeep;
        N *= on ? s.box.n[d] : 1;
        cell *= on ? s.box.L[d] / s.box.n[d] : 1.0;
    }
    double* const all = static_cast<double*>(std::malloc(static_cast<std::size_t>(N) * static_cast<std::size_t>(s.sees + 1) * sizeof(double)));
    if (all == nullptr) {
        return wrong(s, "maps", "out of memory");
    }
    for (int k = 0; k < s.sees; ++k) {
        if (!look(*s.core, s.see[k].O, s.see[k].i, s.see[k].j, t, kR, at, all + k * N)) {
            std::free(all);
            return wrong(s, s.see[k].name, refusal(*s.core));
        }
    }
    const char* comma = "";
    for (int d = 0; d < kAxes; ++d) {
        if (s.box.n[d] > 1) {
            std::fprintf(f, "%sx%d", comma, d + 1);
            comma = ",";
        }
    }
    for (int k = 0; k < s.sees; ++k) {
        char name[3 * kKeyLen];
        phrase_name(s.see[k], name);
        std::fprintf(f, ",%s", name);
    }
    for (long i = 0; i < N; ++i) {
        long rest = i;
        comma = "\n";
        for (int d = 0; d < kAxes; ++d) {
            if (s.box.n[d] > 1) {
                std::fprintf(f, "%s%.10g", comma, -0.5 * s.box.L[d] + static_cast<double>(rest % s.box.n[d]) * (s.box.L[d] / s.box.n[d]));
                rest /= s.box.n[d];
                comma = ",";
            }
        }
        for (int k = 0; k < s.sees; ++k) {
            std::fprintf(f, ",%.10g", all[k * N + i] / cell);
        }
    }
    std::fprintf(f, "\n");
    std::free(all);
    return true;
}

}  // namespace kernel
