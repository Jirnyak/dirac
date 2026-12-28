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
        }
    }
    return true;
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
    int moves[kMaxSet], count = 0, longest = 1;
    for (int n = 0; n < s.functions; ++n) {
        if (s.H[n].n > 0) {
            moves[count++] = n;
        }
    }
    for (int d = 0; d < kAxes; ++d) {
        longest = s.box.n[d] > longest ? s.box.n[d] : longest;
    }
    // What a run is, between two steps: what it has told, its passport and psi.
    const bool keeps = config_find(s.cfg, "keep") != nullptr;
    const long rows = s.span > 0.0 ? s.rows : 0, width = static_cast<long>(sizeof(double)) * s.sees, bytes = keeps ? state_out(*s.core, nullptr) : 0;
    double* const line = static_cast<double*>(std::malloc(static_cast<std::size_t>(longest) * sizeof(double)));
    Passport* const pass = static_cast<Passport*>(std::calloc(kMaxSet, sizeof(Passport)));
    double* const told = static_cast<double*>(std::malloc(static_cast<std::size_t>((keeps ? rows + 1 : 1) * width + 1)));
    cplx* const psi = static_cast<cplx*>(std::malloc(static_cast<std::size_t>(bytes + 1)));
    bool ok = (line != nullptr && pass != nullptr && told != nullptr && psi != nullptr) || wrong(s, "the run", "out of memory");
    auto pieces = [&](long step, Piece piece[3]) {
        piece[0] = {told, (step / s.steps + 1) * width}, piece[1] = {pass, static_cast<long>(kMaxSet * sizeof(Passport))}, piece[2] = {psi, bytes};
        return piece;
    };
    auto keep = [&](long step) {
        Piece piece[3];
        if (keeps) {
            state_out(*s.core, psi);
        }
        return kept_write(s, step, pieces(step, piece), 3);
    };

    long row = 0;  // the next one
    if (ok && s.from < 0) {
        ok = jobs_run(s, w, run);
    } else if (ok) {
        Piece piece[3];
        ok = kept_read(s, pieces(s.from, piece), 3);
        if (ok) {
            state_in(*s.core, psi);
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
        }
        const double t = static_cast<double>(run.step) * s.dt;
        double* const value = told + (keeps ? row * s.sees : 0);
        for (int k = 0; ok && k < s.sees; ++k) {
            value[k] = measure(*s.core, s.see[k].O, s.see[k].i, s.see[k].j, t).re;
            ok = std::isfinite(value[k]) || refused(s.see[k].name);
        }
        for (int k = 0; ok && k < count; ++k) {
            ok = look_at(s, moves[k], t, line, pass[k], row) || refused("the run");
        }
        ok = ok && keep(run.step) && w.row(w.who, s, run.step, t, value);
    }
    for (int k = 0; ok && k < count; ++k) {
        passport_say(s, w, pass[k], moves[k]);
    }
    std::free(line);
    std::free(pass);
    std::free(told);
    std::free(psi);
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
