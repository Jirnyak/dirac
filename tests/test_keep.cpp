// A run that is stopped and goes on is the run that was not: its rows, its passport and psi, bit for bit. And what is not
// the same run is refused. One word on the command line picks a problem; the configs are looked for in the folder before it.

#include "../kernel/shell.hpp"

#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <string>
#include <vector>

using namespace kernel;

namespace {

struct Told {
    std::vector<double> rows;
    std::string said;
    std::vector<cplx> psi;
    std::string why;
    bool done;
    long from = -1;    // the step that it says is kept
    std::string last;  // what it said last
    long stop_at;    // the step at which it is told to stop; -1: never
};
bool row(void* who, Setup& s, long step, double t, const double* value) {
    Told& w = *static_cast<Told*>(who);
    w.rows.push_back(static_cast<double>(step)), w.rows.push_back(t);
    w.rows.insert(w.rows.end(), value, value + s.sees);
    return true;
}
bool going(void* who, long step, long) { return static_cast<Told*>(who)->stop_at < 0 || step < static_cast<Told*>(who)->stop_at; }
void say(void* who, const char* text) {
    static_cast<Told*>(who)->last = text;
    if ((std::strncmp(text, "function", 8) == 0 && std::strstr(text, "claimed") == nullptr) || std::strncmp(text, "a step", 6) == 0 || std::strncmp(text, "the error", 9) == 0) {
        static_cast<Told*>(who)->said += std::string(text) + "\n";
    }
}
Told run(const std::string& file, const std::vector<std::string>& lines, long stop_at = -1) {
    static Config c;
    Told w{{}, "", {}, "", false, -1, "", stop_at};
    char why[kWhyLen] = "";
    c = Config{};
    bool ok = config_read(c, file.c_str(), why);
    for (const std::string& l : lines) {
        ok = ok && config_line(c, l.c_str(), "", why);
    }
    Setup* const s = ok ? setup_make(c, nullptr, why) : nullptr;
    if (s == nullptr) {
        w.why = why;
        return w;
    }
    w.done = setup_run(*s, {&w, row, going, say});
    w.why = s->why;
    w.from = s->from;
    w.psi.resize(static_cast<std::size_t>(state_out(*s->core, 2 * s->functions, nullptr)) / sizeof(cplx));
    state_out(*s->core, 2 * s->functions, w.psi.data());
    setup_free(s);
    return w;
}
bool same_bits(const Told& a, const Told& b) {
    return a.done && b.done && a.said == b.said && a.rows.size() == b.rows.size() && a.psi.size() == b.psi.size()
           && std::memcmp(a.rows.data(), b.rows.data(), a.rows.size() * sizeof(double)) == 0
           && std::memcmp(a.psi.data(), b.psi.data(), a.psi.size() * sizeof(cplx)) == 0;
}
int g_failed = 0;
void holds(const char* what, bool ok, const std::string& why = "") {
    std::printf("%s %s   %s\n", ok ? "ok  " : "FAIL", what, why.c_str());
    g_failed += ok ? 0 : 1;
}
long step_in(const std::string& kept) {
    char line[256] = "";
    long step = -1;
    std::FILE* const f = std::fopen(kept.c_str(), "rb");
    for (int k = 0; f != nullptr && k < 2; ++k) {
        if (std::fgets(line, sizeof line, f) == nullptr) break;
    }
    if (f != nullptr) std::fclose(f);
    return std::sscanf(line, "step %ld,", &step) == 1 ? step : -1;
}
std::vector<std::string> with(std::vector<std::string> a, const std::vector<std::string>& b) {
    a.insert(a.end(), b.begin(), b.end());
    return a;
}

// 8 rows of 25 steps, stopped inside a row and at the end of one, and half the span first and then the whole.
void test_problem(const std::string& file, const std::string& name, const std::vector<std::string>& lines) {
    const std::string kept = name + ".kept";
    const std::vector<std::string> keep = {"keep = " + kept};
    const Told whole = run(file, lines);
    holds("the run by itself", whole.done, whole.why);
    const Told unkept = run(file, lines, 37);
    holds("stopped without a file for it: nothing is kept, and it says so", !unkept.done && unkept.from == -1 && unkept.last.find("nothing is kept") != std::string::npos, unkept.last);

    std::remove(kept.c_str());
    const Told first = run(file, with(lines, keep), 37);
    const long at = step_in(kept);
    const Told second = run(file, with(lines, keep), 125);
    holds("kept where it was stopped, inside a row and at the end of one", at == 37 && first.from == 37 && step_in(kept) == 125, std::to_string(at) + " " + std::to_string(step_in(kept)));
    const Told third = run(file, with(lines, keep));
    holds("told to stop at step 37, and it stops", !first.done && first.why.empty() && first.rows.size() < whole.rows.size(), first.why);
    holds("and at 125", !second.done && second.why.empty() && second.rows.size() < whole.rows.size(), second.why);
    holds("three parts are the whole, bit for bit", same_bits(third, whole), third.why);
    holds("over again, it tells what it told", same_bits(run(file, with(lines, keep)), whole));
    holds("with three threads, bit for bit", same_bits(run(file, with(lines, {"threads = 3"})), whole));

    // At once: in the program if there is one, and then there is nothing to go on with; else at the first row.
    std::remove(kept.c_str());
    const Told none = run(file, with(lines, keep), 0);
    const bool nothing = none.last.find("nothing is kept") != std::string::npos;
    holds("stopped at once, it says what the file has", !none.done && none.why.empty() && none.from == step_in(kept) && nothing == (none.from < 0), none.last);

    std::remove(kept.c_str());
    std::vector<std::string> half = lines;
    for (std::string& l : half) {
        if (l.rfind("span = ", 0) == 0) l = "span = " + std::to_string(0.5 * std::strtod(l.c_str() + 7, nullptr));
        if (l == "rows = 8") l = "rows = 4";
    }
    const Told short_one = run(file, with(half, keep)), long_one = run(file, with(lines, keep));
    holds("n steps and n more are 2 n, bit for bit", short_one.done && same_bits(long_one, whole), short_one.why + long_one.why);
    const Told back = run(file, with(half, keep));
    holds("refused: a span shorter than the run", !back.done && back.rows.empty(), back.why);
    std::remove(kept.c_str());
}

// What the passport says of the step, against a run that resolves m c^2. A long step is of the second order: r is the ratio of the
// two steps, and the error is the change over r^2 - 1. At a step that turns the phase of 2 m c^2 twice, where a step twice as
// long is wrong by the same amount, it has to be seen as well.
void test_step(const std::string& file) {
    const std::vector<std::string> lines = {"n = 512", "span = 2", "rows = 2", "packet.x = -4", "see x = x1"};
    static Config c;
    char why[kWhyLen] = "";
    c = Config{};
    bool ok = config_read(c, file.c_str(), why);
    for (const std::string& l : lines) ok = ok && config_line(c, l.c_str(), "", why);
    Setup* const s = setup_make(c, nullptr, why);
    std::size_t x = 0, energy = 0;
    for (int k = 0; k < s->sees; ++k) {
        x = std::strcmp(s->see[k].name, "x") == 0 ? static_cast<std::size_t>(k) + 2 : x;
        energy = std::strcmp(s->see[k].name, "energy") == 0 ? static_cast<std::size_t>(k) + 2 : energy;
    }
    const std::size_t width = static_cast<std::size_t>(s->sees) + 2;
    setup_free(s);
    const Told fine = run(file, with(lines, {"dt = 0.00005", "threads = 4"}));
    const struct {
        const char *name, *dt, *word;
        std::size_t at;
        double least, most;  // of the error over what is said
    } all[] = {{"<x>, a long step", "dt = 0.025", ", x ", x, 0.9 / 1.56, 1.1 / 1.56}, {"<H>, the phase turned twice", "dt = 0.000334560053", ", energy ", energy, 0.5, 1.5}};
    for (const auto& q : all) {
        const Told coarse = run(file, with(lines, {q.dt}));
        double off = 0.0;
        for (std::size_t r = 0; r + width <= fine.rows.size(); r += width) off = std::fmax(off, std::fabs(coarse.rows[r + q.at] - fine.rows[r + q.at]));
        const std::size_t at = coarse.said.find(q.word);
        const double said = at == std::string::npos ? 0.0 : std::strtod(coarse.said.c_str() + at + std::strlen(q.word), nullptr);
        std::printf("     %s: off by %.3e, said is %.3e\n", q.name, off, said);
        holds("the error of the step is what the passport lets expect", said > 0.0 && off / said > q.least && off / said < q.most);
    }
    const Told single = run(file, {"n = 256", "span = 0.01", "rows = 1", "dt = 0.01"});
    holds("a row of one step: not known", single.done && single.said.find("not known") != std::string::npos, single.why);
}

// A phrase is divided by a number, and what the equation is made of is seen by its name, whatever it stands on.
void test_phrases(const std::string& file) {
    static Config c;
    char why[kWhyLen] = "";
    c = Config{};
    bool ok = config_read(c, file.c_str(), why);
    for (const char* l : {"n = 64", "L = 20", "hbar = 0.5", "hill = gauss height=0.6 w=1.5 x=2 on=B1:i,S:3", "see a = 3 hill / 2 / hbar + 1", "see b = 3 hill + 1", "see c = hill / 2i", "see d = -0.5i hill"}) {
        ok = ok && config_line(c, l, "", why);
    }
    Setup* const s = ok ? setup_make(c, nullptr, why) : nullptr;
    holds("a problem", s != nullptr, why);
    if (s == nullptr) return;
    auto answer = [&](const char* name) {
        for (int k = 0; k < s->sees; ++k) {
            if (std::strcmp(s->see[k].name, name) == 0) return measure(*s->core, s->see[k].O, s->see[k].i, s->see[k].j, 0.0);
        }
        return cplx{NAN, NAN};
    };
    holds("3 hill / 2 / hbar is 3 hill where hbar is a half", answer("a").re == answer("b").re && answer("a").re != 1.0);
    holds("hill / 2i is -0.5i hill", answer("c").re == answer("d").re && answer("c").im == answer("d").im);
    const int asked = s->sees, along[kAxes] = {kKeep, kSum, kSum, kSum, kSum, kSum};
    setup_given(*s);
    holds("one function is given, by its name", s->sees == asked + 1 && std::strcmp(s->see[asked].name, "hill") == 0);
    double value[64], off = 0.0;
    const Phrase& f = s->see[asked];
    ok = look(*s->core, f.O, f.i, f.j, 0.0, kR, along, value);
    for (int i = 0; i < 64; ++i) {
        const double x = std::remainder(-10.0 + i * 20.0 / 64 - 2.0, 20.0);  // the shortest way round the box
        off = std::fmax(off, std::fabs(value[i] / (20.0 / 64) - 0.6 * std::exp(-x * x / 4.5)));
    }
    holds("and it is 0.6 exp(-x^2 / 2 w^2)", ok && off < 1e-15, std::to_string(off));
    setup_free(s);
}

void test_refusals(const std::string& file) {
    const std::vector<std::string> lines = {"n = 64", "span = 0.2", "rows = 4", "dt = 0.01", "keep = refused.kept"};
    std::remove("refused.kept");
    holds("a run is kept", run(file, lines).done);
    const auto no = [&](const char* what, const std::vector<std::string>& more) {
        const Told t = run(file, with(lines, more));
        holds(what, !t.done && t.rows.empty() && !t.why.empty(), t.why);
    };
    no("refused: another hill", {"hill.height = 0.7"});
    no("refused: another step", {"dt = 0.005"});
    no("refused: other rows", {"rows = 5"});
    no("refused: one more question", {"see late = x1"});
    no("refused: one line less", {"see density = none"});
    std::FILE* f = std::fopen("refused.law", "w");
    std::fprintf(f, "0 0.5\n1 0.6\n");
    std::fclose(f);
    std::remove("refused.kept");
    holds("a run with a law from a file", run(file, with(lines, {"hill.height = @refused.law"})).done);
    holds("and it goes on", run(file, with(lines, {"hill.height = @refused.law"})).done);
    f = std::fopen("refused.law", "w");
    std::fprintf(f, "0 0.5\n1 0.7\n");
    std::fclose(f);
    no("refused: the same file with other numbers in it", {"hill.height = @refused.law"});
    std::remove("refused.kept");
    run(file, lines);
    f = std::fopen("refused.kept", "r+b");
    std::fseek(f, -3000, SEEK_END);
    const int c = std::fgetc(f);
    std::fseek(f, -3000, SEEK_END);
    std::fputc(c ^ 1, f);
    std::fclose(f);
    no("refused: one bit of the file is another", {});
    f = std::fopen("refused.kept", "wb");
    std::fprintf(f, "something else\n");
    std::fclose(f);
    no("refused: a file that holds no run", {});
    std::remove("refused.kept"), std::remove("refused.law");
}

}  // namespace

int main(int argc, char** argv) {
    if (argc != 3) {
        return 2;
    }
    const std::string at = std::string(argv[1]) + "/", what = argv[2];
    if (what == "refusals") {
        test_refusals(at + "barrier.cfg");
    } else if (what == "phrases") {
        test_phrases(at + "barrier.cfg");
    } else if (what == "step") {
        test_step(at + "barrier.cfg");
    } else {
        const struct {
            const char* name;
            std::vector<std::string> lines;
        } all[] = {{"barrier", {"n = 256", "span = 0.2", "rows = 8", "dt = 0.001"}},  // rows of 0.025, no number of bits
                   {"moving_barrier", {"n = 256", "span = 2", "rows = 8", "dt = 0.01"}},
                   {"absorber", {"n = 256", "span = 2", "rows = 8", "dt = 0.01"}},
                   {"pair_on_a_line", {"n = 32", "span = 0.4", "rows = 8", "dt = 0.002"}},
                   {"well", {"n = 32", "span = 0.2", "rows = 8", "dt = 0.001"}},
                   {"ring_current", {"n = 32", "span = 0.2", "rows = 8", "dt = 0.001"}}};  // a program works before it
        bool found = false;
        for (const auto& p : all) {
            if (what == p.name) {
                found = true;
                test_problem(at + what + ".cfg", what, p.lines);
            }
        }
        g_failed += found ? 0 : 1;
    }
    return g_failed == 0 ? 0 : 1;
}
