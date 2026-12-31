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
    int functions = 0;
    for (int k = asked; k < s->sees; ++k) functions += std::strstr(s->see[k].name, " psi") == nullptr ? 1 : 0;
    holds("one function is given, by its name", functions == 1 && std::strcmp(s->see[asked].name, "hill") == 0);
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

// Read in the basis that it is written in, psi at the start is the packet times the column, whichever basis that is.
void test_column(const std::string& file) {
    const cplx column[4] = {{1, 0}, {0, 0.5}, {0, 0}, {-2, 0}};
    const double length = std::sqrt(5.25 * 1.5 * std::sqrt(std::acos(-1.0)));  // the integral of exp(-x^2 / w^2) is w sqrt(pi)
    const int along[kAxes] = {kKeep, kSum, kSum, kSum, kSum, kSum};
    for (const std::string basis : {"energy", "standard", "weyl"}) {
        static Config c;
        char why[kWhyLen] = "";
        c = Config{};
        bool ok = config_read(c, file.c_str(), why);
        for (const std::string& l : {std::string("n = 64"), std::string("L = 20"), std::string("c = 1"), std::string("packet = gauss w=1.5 k=2 x=-1"), std::string("column = 1 0.5i 0 -2"), "psi = " + basis + " packet column"}) {
            ok = ok && config_line(c, l.c_str(), "", why);
        }
        Setup* const s = ok ? setup_make(c, nullptr, why) : nullptr;
        if (s == nullptr) {
            holds(("psi written in " + basis).c_str(), false, why);
            continue;
        }
        const int asked = s->sees;
        setup_given(*s);
        double value[64], off = 0.0;
        int seen = 0;
        for (int k = asked; k < s->sees; ++k) {
            const Phrase& f = s->see[k];
            if (f.basis == nullptr || basis != f.basis) continue;
            ok = ok && look(*s->core, f.O, f.i, f.j, 0.0, kR, along, value);
            ++seen;
            for (int i = 0; i < 64; ++i) {
                const double x = std::remainder(-10.0 + i * 20.0 / 64 + 1.0, 20.0);
                const cplx z = (std::exp(-x * x / 4.5) / length) * (expi(2.0 * x) * column[f.part - 1]);
                off = std::fmax(off, std::fabs(value[i] / (20.0 / 64) - (f.name[0] == 'R' ? z.re : z.im)));
            }
        }
        char far[32];
        std::snprintf(far, sizeof far, "%.1e", off);
        holds(("psi written in " + basis + " and read in it is the packet times the column").c_str(), ok && seen == 8 && off < 24 * 0x1p-52, far);  // four transforms of six levels
        setup_free(s);
    }
}

// A function given point by point is the function: the same run, bit for bit, whatever the order of the lines of its file.
void test_numbers(const std::string& at) {
    const auto write = [](const char* path, const std::string& head, const std::vector<std::string>& body, std::size_t step) {
        std::FILE* const f = std::fopen(path, "w");
        std::fprintf(f, "# a remark\n%s\n\n", head.c_str());
        for (std::size_t i = 0; i < body.size(); ++i) std::fprintf(f, "%s\n", body[i * step % body.size()].c_str());  // step is odd, the lines a power of two
        std::fclose(f);
    };
    const auto text = [](double re, double im = 0.0) {
        char out[80];
        im == 0.0 ? std::snprintf(out, sizeof out, "%.17g", re) : std::snprintf(out, sizeof out, "%.17g%+.17gi", re, im);
        return std::string(out);
    };
    const auto near_by = [](double u, double L) { return u > 0.5 * L ? u - L : u < -0.5 * L ? u + L : u; };  // the shortest way round

    // a well in a plane, with a matrix; the axes have other numbers of points
    std::vector<std::string> body;
    for (int i = 0; i < 32; ++i)
        for (int j = 0; j < 16; ++j) {
            const double x = -8.0 + i * 0.5, y = -6.0 + j * 0.75, u = near_by(x - 1.0, 16.0), v = near_by(y + 2.0, 12.0);
            body.push_back(text(y) + " , " + text(x) + ",7," + text(-2.0 * std::exp(0.0 - u * u / (2.0 * 1.5 * 1.5) - v * v / (2.0 * 1.5 * 1.5))));
        }
    write("numbers.well", "x2, x1, other, the well", body, 77);
    const std::vector<std::string> plane = {"n = 32 16", "L = 16 12", "packet = gauss w=2 k=1,0 x=-4,0", "span = 0.05", "rows = 2", "dt = 0.005"};
    const Told formula = run(at + "well.cfg", with(plane, {"well = gauss height=-2 w=1.5 x=1,-2 on=S,B1"}));
    const Told given = run(at + "well.cfg", with(plane, {"well = @numbers.well column=the_well on=S,B1"}));
    holds("a well in a plane, on two rows of the table", same_bits(given, formula), formula.why + given.why);
    const Told by_lines = run(at + "well.cfg", with(plane, {"well = @numbers.well", "well.on = S,B1", "well.column = the_well"}));
    holds("the same, its rows and its column in lines of their own", same_bits(by_lines, formula), by_lines.why);

    // the kinetic operator over k: five numbers a point
    const double pi = 3.14159265358979323846, c = 10.0;
    body.clear();
    for (int j = -64; j < 64; ++j) {
        const double k = 2.0 * pi * j / 20.0;
        body.push_back(text(k) + "," + text(-c * c) + "," + text(c * c) + "," + text(c * k) + ",0,0");
    }
    write("numbers.eps", "k1,V,S,A1,A2,A3", body, 51);
    const std::vector<std::string> line = {"c = 10", "n = 128", "L = 20", "packet.x = -4", "span = 0.05", "rows = 2", "dt = 0.005"};
    const Told dirac = run(at + "barrier.cfg", line), table = run(at + "barrier.cfg", with(line, {"H = other + hill", "other = @numbers.eps on=V,S,A1,A2,A3"}));
    holds("the kinetic operator over k", same_bits(table, dirac), dirac.why + table.why);

    // a state of four complex numbers a point
    body.clear();
    for (int i = 0; i < 128; ++i) {
        const double x = -10.0 + i * 20.0 / 128, e = std::exp(-x * x / 2.0);
        body.push_back(text(x) + "," + text(e, 0.3 * e) + "," + text(0.0, x * e) + "," + text(-0.25 * e) + "," + text(0.125 * e, -e));
    }
    write("numbers.psi", "x1,a,b,c,d", body, 1);
    const Told state = run(at + "barrier.cfg", with(line, {"start = @numbers.psi on=V,B1,B0,A1", "psi = standard start column", "H = 0", "span = 0"}));
    double off = state.psi.empty() ? 1.0 : 0.0, length = 0.0;
    cplx want[4][128];
    for (int i = 0; i < 128; ++i) {
        const double x = -10.0 + i * 20.0 / 128, e = std::exp(-x * x / 2.0);
        want[0][i] = {e, 0.3 * e}, want[1][i] = {0.0, x * e}, want[2][i] = {-0.25 * e, 0.0}, want[3][i] = {0.125 * e, -e};
        for (const auto& w : want) length += norm2(w[i]) * 20.0 / 128;
    }
    for (int a = 0; a < 4 && !state.psi.empty(); ++a)
        for (int i = 0; i < 128; ++i) off = std::fmax(off, std::sqrt(norm2(state.psi[static_cast<std::size_t>(128 * a + i)] - 1.0 / std::sqrt(length) * want[a][i])));
    holds("a state given by four complex numbers a point", off < 1e-15, state.why + " " + text(off));

    // what a run shows point by point is a file of this kind
    static Config cfg;
    char why[kWhyLen] = "";
    cfg = Config{};
    bool ok = config_read(cfg, (at + "barrier.cfg").c_str(), why);
    for (const std::string& l : with(line, {"span = 0"})) ok = ok && config_line(cfg, l.c_str(), "", why);
    Setup* const s = ok ? setup_make(cfg, nullptr, why) : nullptr;
    if (s != nullptr) {
        setup_given(*s);
        std::FILE* const f = std::fopen("numbers.maps", "w");
        ok = maps_write(*s, 0.0, f);
        std::fclose(f);
        setup_free(s);
    }
    const Told again = run(at + "barrier.cfg", with(line, {"hill = @numbers.maps column=hill"}));
    double most = again.done && ok ? 0.0 : 1.0;
    for (std::size_t i = 0; i < again.psi.size(); ++i) most = std::fmax(most, std::sqrt(norm2(again.psi[i] - dirac.psi[i])));
    holds("a field written by `maps` and read again", most < 1e-15, again.why + " " + text(most));

    const auto no = [&](const char* what, const std::vector<std::string>& more, const char* reason) {
        const Told t = run(at + "barrier.cfg", with(line, more));
        holds(what, !t.done && t.why.find(reason) != std::string::npos, t.why);
    };
    const std::string hill = "hill = @numbers.maps column=hill";
    no("refused: a grid of more points", {hill, "n = 256"}, "not all points");
    no("refused: a grid of fewer points", {hill, "n = 64"}, "given twice");
    no("refused: a shorter box", {hill, "L = 10"}, "outside of the grid");
    no("refused: other axes", {hill, "axes = 2", "n = 128 8"}, "no places along an axis");
    no("refused: a column that is not there", {"hill = @numbers.maps column=hil"}, "no such column: hil");
    no("refused: two columns and no rows", {"hill = @numbers.maps column=hill,density"}, "a row is wanted");
    no("refused: a centre", {hill + " x=1"}, "and no x");
    write("numbers.bad", "x1,hill", {"-10,1", "-9,one"}, 1);
    no("refused: a word for a number, with its line", {"hill = @numbers.bad"}, "line 5");

    // a run that is kept knows the numbers of the file
    std::remove("numbers.kept");
    const std::vector<std::string> keep = {"keep = numbers.kept", "hill = @numbers.one"};
    body.clear();
    for (int i = 0; i < 128; ++i) body.push_back(text(-10.0 + i * 20.0 / 128) + ",0.5");
    write("numbers.one", "x1,hill", body, 1);
    holds("a run with a function from a file is kept", run(at + "barrier.cfg", with(line, keep)).done);
    holds("and it goes on", run(at + "barrier.cfg", with(line, keep)).done);
    body[60] += "1";
    write("numbers.one", "x1,hill", body, 1);
    no("refused: the same file with another number in it", keep, "other numbers in a file");
    for (const char* f : {"numbers.well", "numbers.eps", "numbers.psi", "numbers.maps", "numbers.bad", "numbers.one", "numbers.kept"}) std::remove(f);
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
        test_column(at + "barrier.cfg");
    } else if (what == "numbers") {
        test_numbers(at);
    } else if (what == "step") {
        test_step(at + "barrier.cfg");
    } else {
        const struct {
            const char* name;
            std::vector<std::string> lines;
        } all[] = {{"barrier", {"n = 256", "span = 0.2", "rows = 8", "dt = 0.001"}},  // rows of 0.025, no number of bits
                   {"moving_barrier", {"n = 256", "span = 2", "rows = 8", "dt = 0.01"}},
                   {"absorber", {"n = 256", "span = 2", "rows = 8", "dt = 0.01"}},
                   {"pair_on_a_line", {"n = 32", "span = 40", "rows = 8", "dt = 0.2"}},
                   {"well", {"n = 32", "span = 20", "rows = 8", "dt = 0.1"}},
                   {"ring_current", {"n = 32", "span = 20", "rows = 8", "dt = 0.1"}}};  // a program works before it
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
