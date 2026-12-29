// The run of a problem: its programs, the steps, the rows, the passport, going on where it stopped, what is seen point by point.

#include "keep.hpp"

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
    cplx norm[2], energy[2];                // at the start, and at the last row
    double seam[kAxes], shortest[kAxes];    // the largest share of the norm on the outermost plane of r and of k
};
bool look_at(Setup& s, int n, double t, double* line, Passport& p, long row) {
    const cplx norm = measure(*s.core, kOne, n, n, t), energy = measure(*s.core, s.H[n], n, n, t);
    p.norm[1] = norm, p.energy[1] = energy;
    p.norm[0] = row == 0 ? norm : p.norm[0], p.energy[0] = row == 0 ? energy : p.energy[0];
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

// The programs, before the run. False if one was refused or told to stop.
bool jobs_run(Setup& s, const Watch& w, Runner& run) {
    char text[512];
    const Line* const claims = config_find(s.cfg, "claims");
    bool claimed = false;
    for (int k = 0; k < s.jobs; ++k) {
        const Job& j = s.job[k];
        int own[kMaxSet];
        for (int q = 0; q < j.program->own; ++q) {
            own[q] = s.functions + q;
        }
        const Task task = {j.of, own, s.box.hbar, 0.0, &run, say, going};
        double E = NAN;
        if (!j.program->run(*s.core, task, j.par, &E)) {
            return going(&run) ? wrong(s, j.name, refusal(*s.core)) : false;
        }
        if (!std::isnan(E)) {
            const cplx one{1.0, 0.0}, e{E, 0.0};
            const double r = claim(*s.core, j.of, 1, &j.of, &one, &e, 0.0);
            if (!std::isfinite(r)) {
                return wrong(s, j.name, refusal(*s.core));
            }
            std::snprintf(text, sizeof text, "%s: function %d is claimed to be a level, E = %.15g; the core finds |H psi - E psi| = %.2g", j.name, j.of, E, r);
            say_text(w, text);
            if (claims != nullptr) {
                std::FILE* const f = std::fopen(claims->body, claimed ? "ab" : "wb");
                const bool good = f != nullptr ? claim_write(s, j, E, r, f) : wrong(s, "claims", "cannot open the file ", claims->body);
                if ((f != nullptr && std::fclose(f) != 0) || !good) {
                    return s.why[0] != '\0' ? false : wrong(s, "claims", "the file could not be written");
                }
                claimed = true;
            }
        }
    }
    return claims == nullptr || claimed || wrong(s, "claims", "no program claims anything");
}
void passport_say(const Setup& s, const Watch& w, const Passport& p, int n) {
    char text[512];
    std::snprintf(text, sizeof text, "function %d: the norm changed by %+.2e, the energy %.10g by %+.2e", n, p.norm[1].re - p.norm[0].re, p.energy[0].re,
                  p.energy[1].re - p.energy[0].re);
    say_text(w, text);
    for (int space = kR; space <= kK; ++space) {
        int at = std::snprintf(text, sizeof text, "function %d: the largest share of it on %s:", n, space == kR ? "the seam of the box, axis by axis" : "the shortest wave of the grid");
        for (int d = 0; d < kAxes; ++d) {
            if (s.box.n[d] > 1) {
                at += std::snprintf(text + at, sizeof text - static_cast<std::size_t>(at), " %.1e", space == kR ? p.seam[d] : p.shortest[d]);
            }
        }
        say_text(w, text);
    }
}

// The same problem goes beside the run with a longer step, and the passport says how far its answers were from those of the run.
// Not twice as long: what a step has wrong because it turns the phase of a gap between energies nearly a whole number of times, twice the step
// has wrong as well, by the same amount, and nothing would be seen. Longer by the golden ratio, the number that is farthest from
// all fractions: a step and its partner are never both near such a one. So many steps a row it takes for `steps` of the run.
long fewer(long steps) { return std::lround(static_cast<double>(steps) * 0.5 * (std::sqrt(5.0) - 1.0)); }
// What is said is the change; with the ratio r a step of the second order has 1 / (r^2 - 1) of it wrong, 0.6, and all of it where it
// is the phase.
void doubt_say(const Setup& s, const Watch& w, const double* doubt) {
    char text[512], begin[128];
    const long less = fewer(s.steps);
    if (less == s.steps || s.sees == 0) {
        say_text(w, "the error of the step is not known: a row is one step, or nothing is asked");
        return;
    }
    std::snprintf(begin, sizeof begin, "a step %.3f times as long changes the answers by up to:", static_cast<double>(s.steps) / static_cast<double>(less));
    int at = 0;
    for (int k = 0; k < s.sees;) {
        const Phrase& f = s.see[k];
        double most = 0.0;
        for (; k < s.sees && same(s.see[k].name, f.name) && s.see[k].basis == f.basis; ++k) {
            most = std::fmax(most, doubt[k]);
        }
        if (at > 0 && at + 2 * kKeyLen + 16 > static_cast<int>(sizeof text)) {
            say_text(w, text);
            at = 0;
        }
        at += std::snprintf(text + at, sizeof text - static_cast<std::size_t>(at), "%s %s%s%s %.1e", at == 0 ? begin : ",", f.name,
                            f.basis != nullptr ? " " : "", f.basis != nullptr ? f.basis : "", most);
    }
    say_text(w, text);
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
    int moves[kMaxSet], beside[kMaxSet], count = 0, longest = 1;
    const long less = fewer(s.steps);
    const double longer = s.dt * static_cast<double>(s.steps) / static_cast<double>(less);
    for (int n = 0; n < s.functions; ++n) {
        if (s.H[n].n > 0) {
            beside[count] = s.functions + n;
            moves[count++] = n;
        }
    }
    for (int d = 0; d < kAxes; ++d) {
        longest = s.box.n[d] > longest ? s.box.n[d] : longest;
    }
    // What a run is, between two steps: what it has told, its passport, how far the answers with the longer step have been from
    // it, and psi.
    const bool keeps = config_find(s.cfg, "keep") != nullptr;
    const long rows = s.span > 0.0 ? s.rows : 0, width = static_cast<long>(sizeof(double)) * s.sees, bytes = keeps ? state_out(*s.core, 2 * s.functions, nullptr) : 0;
    double* const line = static_cast<double*>(std::malloc(static_cast<std::size_t>(longest) * sizeof(double)));
    Passport* const pass = static_cast<Passport*>(std::calloc(kMaxSet, sizeof(Passport)));
    double* const told = static_cast<double*>(std::malloc(static_cast<std::size_t>((keeps ? rows + 1 : 1) * width + 1)));
    cplx* const psi = static_cast<cplx*>(std::malloc(static_cast<std::size_t>(bytes + 1)));
    double* const doubt = static_cast<double*>(std::calloc(static_cast<std::size_t>(s.sees + 1), sizeof(double)));
    bool ok = (line != nullptr && pass != nullptr && told != nullptr && psi != nullptr && doubt != nullptr) || wrong(s, "the run", "out of memory");
    constexpr int kPieces = 4;
    auto pieces = [&](long step, Piece piece[kPieces]) {
        piece[0] = {told, (step / s.steps + 1) * width}, piece[1] = {pass, static_cast<long>(kMaxSet * sizeof(Passport))};
        piece[2] = {doubt, width}, piece[3] = {psi, bytes};
        return piece;
    };
    auto keep = [&](long step) {
        Piece piece[kPieces];
        if (keeps) {
            state_out(*s.core, 2 * s.functions, psi);
        }
        const bool written = kept_write(s, step, pieces(step, piece), kPieces);
        s.from = keeps && written ? step : s.from;
        return written;
    };

    long row = 0;  // the next one
    if (ok && s.from < 0) {
        ok = jobs_run(s, w, run);
        for (int n = 0; ok && n < s.functions; ++n) {
            ok = apply(*s.core, s.functions + n, {0.0, 0.0}, {1.0, 0.0}, kOne, n, 0.0) || refused("the run");
        }
    } else if (ok) {
        Piece piece[kPieces];
        ok = kept_read(s, pieces(s.from, piece), kPieces);
        if (ok) {
            state_in(*s.core, 2 * s.functions, psi);
            run.step = s.from;
            std::snprintf(text, sizeof text, "the run goes on from step %ld, t = %.10g, where %.200s has it", s.from, static_cast<double>(s.from) * s.dt, config_find(s.cfg, "keep")->body);
            say_text(w, text);
            if (s.note[0] != '\0') {
                say_text(w, s.note);
            }
        }
        for (; ok && row <= s.from / s.steps; ++row) {  // what it told before, once more
            ok = w.row(w.who, s, row * s.steps, static_cast<double>(row * s.steps) * s.dt, told + row * s.sees);
        }
    }
    for (; ok && row <= rows; ++row) {
        while (ok && run.step < row * s.steps) {
            if (!going(&run)) {
                ok = false;
                keep(run.step);  // between two steps, wherever it is
                break;
            }
            ok = count == 0 || advance(*s.core, moves, count, run.step, s.dt, 1) || refused("the run");
            ++run.step;
            const long before = (run.step - 1) / s.steps * less, in = (run.step - 1) % s.steps;  // of the other: done with the rows before
            if (ok && count > 0 && less < s.steps && (in + 1) * less / s.steps > in * less / s.steps) {
                ok = advance(*s.core, beside, count, before + in * less / s.steps, longer, 1) || refused("the run with a longer step");
            }
        }
        const double t = static_cast<double>(run.step) * s.dt;
        double* const value = told + (keeps ? row * s.sees : 0);
        for (int k = 0; ok && k < s.sees; ++k) {
            value[k] = measure(*s.core, s.see[k].O, s.see[k].i, s.see[k].j, t).re;
            ok = std::isfinite(value[k]) || refused(s.see[k].name);
        }
        for (int k = 0; ok && row > 0 && less < s.steps && k < s.sees; ++k) {
            const Phrase& f = s.see[k];
            const double other = measure(*s.core, f.O, s.functions + f.i.n, s.functions + f.j.n, t).re;  // no column is asked for over time
            doubt[k] = std::fmax(doubt[k], std::fabs(other - value[k]));
            ok = std::isfinite(other) || refused(f.name);
        }
        for (int k = 0; ok && k < count; ++k) {
            ok = look_at(s, moves[k], t, line, pass[k], row) || refused("the run");
        }
        ok = ok && keep(run.step) && w.row(w.who, s, run.step, t, value);
    }
    for (int k = 0; ok && k < count; ++k) {
        passport_say(s, w, pass[k], moves[k]);
    }
    if (ok && count > 0 && rows > 0) {
        doubt_say(s, w, doubt);
    }
    if (!ok && s.why[0] == '\0') {  // told to stop; a program has no steps to go on from
        if (s.from >= 0) {
            std::snprintf(text, sizeof text, "told to stop: %.200s has the run at step %ld, and the same problem goes on from there", config_find(s.cfg, "keep")->body, s.from);
        } else {
            std::snprintf(text, sizeof text, "told to stop: nothing is kept, and the same problem begins again");
        }
        say_text(w, text);
    }
    std::free(line);
    std::free(pass);
    std::free(told);
    std::free(psi);
    std::free(doubt);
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
                std::fprintf(f, "%s%.17g", comma, -0.5 * s.box.L[d] + static_cast<double>(rest % s.box.n[d]) * (s.box.L[d] / s.box.n[d]));
                rest /= s.box.n[d];
                comma = ",";
            }
        }
        for (int k = 0; k < s.sees; ++k) {
            std::fprintf(f, ",%.17g", all[k * N + i] / cell);
        }
    }
    std::fprintf(f, "\n");
    std::free(all);
    return true;
}

}  // namespace kernel
