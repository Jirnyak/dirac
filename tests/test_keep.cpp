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
    if (std::strncmp(text, "function", 8) == 0 && std::strstr(text, "claimed") == nullptr) {
        static_cast<Told*>(who)->said += std::string(text) + "\n";
    }
}
Told run(const std::string& file, const std::vector<std::string>& lines, long stop_at = -1) {
    static Config c;
    Told w{{}, "", {}, "", false, stop_at};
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
    w.psi.resize(static_cast<std::size_t>(state_out(*s->core, nullptr)) / sizeof(cplx));
    state_out(*s->core, w.psi.data());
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

    std::remove(kept.c_str());
    const Told first = run(file, with(lines, keep), 37);
    const long at = step_in(kept);
    const Told second = run(file, with(lines, keep), 125);
    holds("kept where it was stopped, inside a row and at the end of one", at == 37 && step_in(kept) == 125, std::to_string(at) + " " + std::to_string(step_in(kept)));
    const Told third = run(file, with(lines, keep));
    holds("told to stop at step 37, and it stops", !first.done && first.why.empty() && first.rows.size() < whole.rows.size(), first.why);
    holds("and at 125", !second.done && second.why.empty() && second.rows.size() < whole.rows.size(), second.why);
    holds("three parts are the whole, bit for bit", same_bits(third, whole), third.why);
    holds("over again, it tells what it told", same_bits(run(file, with(lines, keep)), whole));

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
