// Checks of the kernel (kernel/) against what shares no line with it: the core in src/, products of Pauli matrices in
// extended precision, a dense diagonalisation, exact laws. One word on the command line picks a part. Every line
// prints the measured number beside its limit; where a limit is not obvious, its reason stands above it.

#include "../kernel/modules.hpp"  // before the core: a module that touched more than it may see would not compile
#include "../kernel/core.cpp"

#include "packets.hpp"
#include "params.hpp"
#include "potentials.hpp"
#include "run.hpp"

#include <algorithm>
#include <complex>
#include <cstdio>
#include <vector>

using namespace kernel;

namespace {

constexpr double kInf = INFINITY;
constexpr double kC = 137.035999177;
const cplx kZero{0.0, 0.0}, kUnit{1.0, 0.0};
int g_failed = 0;

// A Gaussian of three axes.
Gauss bell(double height, double wx, double wy, double wz, double kx, double ky, double kz) {
    return {height, {wx, wy, wz, kInf, kInf, kInf}, {kx, ky, kz}};
}

void below(const char* name, double value, double limit) {
    const bool ok = std::isfinite(value) && std::fabs(value) < limit;
    g_failed += ok ? 0 : 1;
    std::printf("  %s %-74s %+.3e  limit %.1e\n", ok ? "ok  " : "FAIL", name, value, limit);
}
void holds(const char* name, bool ok) {
    g_failed += ok ? 0 : 1;
    std::printf("  %s %s\n", ok ? "ok  " : "FAIL", name);
}
void need(const char* why) {
    if (why != nullptr) {
        std::printf("  FAIL %s\n", why);
        std::exit(1);
    }
}
double rnd() {  // deterministic, in (-1, 1)
    static unsigned long long s = 0x9E3779B97F4A7C15ULL;
    s = s * 6364136223846793005ULL + 1442695040888963407ULL;
    return static_cast<double>(s >> 11) / 4503599627370496.0 - 1.0;
}
Core* make(const Box& box) {
    const char* why;
    Core* c = core_make(box, &why);
    need(why);
    return c;
}
template <class M>
Term term(int p, const Function& f, const M& par, const char* on = "", double x = 0, double y = 0, double z = 0, cplx by = kUnit, Space space = kR) {
    Term t;
    need(term_make(t, p, space, f, par, on));
    t.centre[0] = x, t.centre[1] = y, t.centre[2] = z;
    for (int q = 0; q < t.rows; ++q) t.on[q] = by * t.on[q];
    return t;
}
template <class M>
Term wave(int p, const Function& f, const M& par) { return term(p, f, par, "", 0, 0, 0, kUnit, kK); }  // of k
Operator op(const Term& t) { return {1, {{kUnit, 1, {&t}}}}; }
const char* pose(Core& c, const Term& t, int count = 0, const int* which = nullptr) { return kernel::pose(c, Product{kUnit, 1, {&t}}, count, which); }

constexpr cplx kFirst[kMaxD] = {{1.0, 0.0}};  // a column: the rows of a packet make another of it
// psi_n = the packet, turned by the basis if there is one, of norm one.
void start(Core& c, int n, const Term& packet, const Term* basis) {
    if (!apply(c, n, kZero, kUnit, op(packet), kFirst, 0.0)) need(refusal(c));
    if (basis != nullptr && !apply(c, n, kZero, kUnit, op(*basis), n, 0.0)) need(refusal(c));
    if (!apply(c, n, {1.0 / std::sqrt(measure(c, kOne, n, n, 0.0).re), 0.0}, kZero, kOne, n, 0.0)) need(refusal(c));
}
void go(Core& c, long first, double dt, long n) {
    const int f = 0;
    if (!advance(c, &f, 1, first, dt, n)) need(refusal(c));
}

// ------------------------------------------------------------- the factor

// Twice the digits of a double, on any machine (a long double is a double on some): a sum of two doubles.
struct Long {
    double h, l;
};
Long operator+(Long a, Long b) {
    const double s = a.h + b.h, v = s - a.h, e = ((a.h - (s - v)) + (b.h - v)) + a.l + b.l;
    return {s + e, e - ((s + e) - s)};
}
Long operator*(Long a, Long b) {
    const double p = a.h * b.h, e = std::fma(a.h, b.h, -p) + a.h * b.l + a.l * b.h;
    return {p + e, e - ((p + e) - p)};
}
Long operator/(Long a, double b) {
    const double q = a.h / b;
    const Long r = a + Long{-q, 0} * Long{b, 0};
    return Long{q, 0} + Long{r.h / b, 0};
}
struct Wide {
    Long re, im;
};
Wide operator+(Wide a, Wide b) { return {a.re + b.re, a.im + b.im}; }
Wide operator*(Wide a, Wide b) { return {a.re * b.re + Long{-1, 0} * a.im * b.im, a.re * b.im + a.im * b.re}; }
Wide wide(double re, double im) { return {{re, 0}, {im, 0}}; }

// The entry (i, j) of row a, as the product of the entries of its Pauli matrices.
Wide entry(int p, int a, int i, int j) {
    static const double s[4][2][2][2] = {{{{1, 0}, {0, 0}}, {{0, 0}, {1, 0}}}, {{{0, 0}, {1, 0}}, {{1, 0}, {0, 0}}}, {{{0, 0}, {0, -1}}, {{0, 1}, {0, 0}}}, {{{1, 0}, {0, 0}}, {{0, 0}, {-1, 0}}}};
    Wide z = wide(1, 0);
    for (int b = 0; b < p; ++b) {
        const double* const e = s[a >> (2 * b) & 3][i >> b & 1][j >> b & 1];
        z = z * wide(e[0], e[1]);
    }
    return z;
}
// v <- e^{-i M tau} v by Taylor's series, the time cut into short pieces.
void reference(int D, const Wide* M, double tau, Wide* v) {
    double most = 0;
    for (int i = 0; i < D * D; ++i) most = std::max(most, std::hypot(M[i].re.h, M[i].im.h));
    const int pieces = 1 + static_cast<int>(4 * most * D * std::fabs(tau));
    for (int q = 0; q < pieces; ++q) {
        Wide now[kMaxD], next[kMaxD];
        std::copy(v, v + D, now);
        for (int k = 1; k < 30; ++k) {
            const Long by = Long{-tau, 0} / pieces / k;
            for (int i = 0; i < D; ++i) {
                next[i] = wide(0, 0);
                for (int j = 0; j < D; ++j) next[i] = next[i] + M[i * D + j] * now[j];
                next[i] = next[i] * Wide{{0, 0}, by};
            }
            for (int i = 0; i < D; ++i) v[i] = v[i] + (now[i] = next[i]);
        }
    }
}
// The coefficients of the series are (2 - delta_k0) J_k(R): their squares sum to one with the weights of Bessel, J_0^2 + 2 sum J_k^2 = 1,
// whatever R; a table that began too near its end misses it.
void test_series() {
    std::printf("the coefficients of the series, from short steps to very long ones\n");
    Series s{};
    for (const double R : {1e-40, 1e-20, 1e-3, 1.0, 30.0, 1000.0, 30000.0}) {
        if (!series_make(s, R)) need("out of memory");
        Long sum{-1, 0};
        for (int k = 0; k <= s.terms; ++k) sum = sum + Long{k == 0 ? 1.0 : 0.5, 0} * Long{s.c[k].hi, s.c[k].lo} * Long{s.c[k].hi, s.c[k].lo};
        char name[64];
        std::snprintf(name, sizeof name, "R = %g, %d terms: the sum of the squares, less one", R, s.terms + 1);
        below(name, sum.h, 1e-29 * (1 + R));  // every step of the recurrence rounds once
    }
    series_free(s);
}

// Both bodies, and what the second one has to keep before it is rounded: the length. The limit of the error: a sum of
// rounded terms of the size of the result, with an angle rounded once, is right to a few roundings times (1 + angle).
void test_factor() {
    std::printf("the factor against Taylor's series in twice the digits: the series on all 4^p rows, the closed form on rows that fall into sets\n");
    static Rows c;
    static Matrix m;
    for (int p = 0; p <= 3; ++p) {
        const int D = 1 << p, Q = D * D;
        Used use[3] = {{0, {0}}, {1, {0}}, {1, {0}}};  // all; as many as fall into sets; into one set
        Sets sets[3] = {};
        for (int a = 0; a < Q; ++a) use[0].row[use[0].n++] = a;
        for (int k = 1; k < 3; ++k) {
            for (int a = 1; a < Q; ++a) {
                use[k].row[use[k].n++] = a;
                use[k].n -= sets_make(p, use[k], sets[k]) && (k == 1 || sets[k].n == 1) ? 0 : 1;
            }
            sets_make(p, use[k], sets[k]);
        }
        for (int kind = 0; kind < 4; ++kind) {  // the series with real and with complex rows, the closed form on many sets and on one
            const int k = kind < 2 ? 0 : kind - 1;
            double worst = 0.0, length = 0.0;
            for (const double most : {1e-12, 1e-3, 0.1, 1.0, 30.0}) {
                Spinor z{};
                c = Rows{};
                for (int e = 0; e < kBlock; ++e) {
                    for (int u = 0; u < use[k].n; ++u) c.re[use[k].row[u]][e] = most * rnd() / D, c.im[use[k].row[u]][e] = kind == 1 ? 0.1 * most * rnd() / D : 0.0;
                    for (int a = 0; a < D; ++a) z.re[a][e] = rnd(), z.im[a][e] = rnd();
                }
                const Spinor before = z;
                const double tau = 0.7;
                matrix_of(p, use[k], c, m);
                const double reach = matrix_reach(p, m);
                if (kind < 2) {
                    Series s{};
                    if (!series_make(s, reach * tau)) need("out of memory");
                    factor_block(p, use[k], c, s, tau, 0.0, z);
                    series_free(s);
                } else {
                    for (int set = 0; set < sets[k].n; ++set) {
                        Exact b{z, {}};
                        set_turn(p, use[k], sets[k], set, c, tau, b);
                        for (int e = 0; e < kBlock; ++e) {
                            Long sum{0, 0};
                            for (int a = 0; a < D; ++a)
                                for (const Long x : {Long{b.hi.re[a][e], b.lo.re[a][e]}, Long{b.hi.im[a][e], b.lo.im[a][e]}}) sum = sum + x * x;
                            for (int a = 0; a < D; ++a)
                                for (const double x : {z.re[a][e], z.im[a][e]}) sum = sum + Long{-x, 0} * Long{x, 0};
                            length = std::max(length, std::fabs(sum.h));
                        }
                    }
                    if (!factor_closed(p, use[k], sets[k], c, tau, 0.0, z)) need("not a number");
                }
                for (int e = 0; e < kBlock; ++e) {
                    Wide M[kMaxD * kMaxD], v[kMaxD];
                    double off = 0, len = 0;
                    for (int i = 0; i < D * D; ++i) {
                        M[i] = wide(0, 0);
                        for (int a = 0; a < Q; ++a) M[i] = M[i] + entry(p, a, i / D, i % D) * wide(c.re[a][e], c.im[a][e]);
                    }
                    for (int i = 0; i < D; ++i) v[i] = wide(before.re[i][e], before.im[i][e]);
                    reference(D, M, tau, v);
                    for (int i = 0; i < D; ++i) {
                        const Wide d = v[i] + wide(-z.re[i][e], -z.im[i][e]);
                        off += d.re.h * d.re.h + d.im.h * d.im.h, len += v[i].re.h * v[i].re.h + v[i].im.h * v[i].im.h;
                    }
                    worst = std::max(worst, std::sqrt(off / len) / (0x1p-53 * (1.0 + (reach + std::fabs(c.re[0][e])) * tau)));
                }
            }
            char name[96];
            static const char* const what[4] = {"the series", "the series, complex rows", "the closed form, sets", "the closed form, one set"};
            std::snprintf(name, sizeof name, "p = %d, %s: worst error, in roundings times (1 + angle)", p, what[kind]);
            below(name, worst, 10.0);
            if (kind >= 2) below("  the length, before it is rounded", length, D * 0x1p-100);
        }
    }
}

// A field that catches one half of the components and must leave the other alone, however much it catches in one step, and
// a strong mass that is lost slowly: both are e^{number} on every component.
void test_catch() {
    std::printf("a strong field that is not hermitian, in one step\n");
    const int f = 0;
    for (const double W : {1e-3, 1.0, 40.0, 200.0, 3000.0}) {
        for (int mass = 0; mass < 2; ++mass) {
            Core* c = make({{8}, {8}, 2, 1, 1.0});
            const cplx S = mass ? cplx{W, -0.02 * W} : cplx{0.0, -0.5 * W}, V = mass ? cplx{0.0, 0.0} : S;
            need(pose(*c, term(2, kUniform, Uniform{1}, "00", 0, 0, 0, V))), need(pose(*c, term(2, kUniform, Uniform{1}, "30", 0, 0, 0, S)));
            for (long i = 0; i < size(*c); ++i) c->psi[i] = {0.25, 0.1};
            if (!advance(*c, &f, 1, 0, 1.0, 1)) need(refusal(*c));
            double worst = 0.0;
            for (int a = 0; a < 4; ++a) {  // e^{-i (V +- S)}
                const cplx E = a < 2 ? V + S : V - S;
                const double left = std::exp(E.im) * std::hypot(0.25, 0.1), is = std::sqrt(norm2(c->psi[a * c->g.N]));
                worst = std::fmax(worst, left > 1e-300 ? std::fabs(is / left - 1.0) : is);
            }
            char name[80];
            std::snprintf(name, sizeof name, mass ? "S = %g - %g i" : "-%g i (1 + beta) / 2", W, 0.02 * W);
            below(name, worst, 1e-15 * (10 + 4 * W));  // a rounding of the angle W is one of the exponent
            core_free(c);
        }
    }
    // The levels of S stand at the very bound of the matrix, and an imaginary part of 1e-30 of it sends it to the series.
    Core* c = make({{8}, {8}, 2, 1, 1.0});
    need(pose(*c, term(2, kUniform, Uniform{150}, "30", 0, 0, 0, {1.0, 1e-30})));
    const Term flip = term(2, kUniform, Uniform{1}, "10");
    start(*c, 0, term(2, kUniform, Uniform{1}, "00 10"), nullptr);
    if (!advance(*c, &f, 1, 0, 1.0, 1)) need(refusal(*c));
    below("S = 150 by the series: < rho_1 > less cos(2 S)", measure(*c, op(flip), 0, 0, 0.0).re - std::cos(300.0), 1e-13);
    core_free(c);
}

// ------------------------------------------------------------- the norm

// The mean change of the norm a step, in roundings, beyond what the run is meant to lose (a share `loss` a step).
void drift(const char* name, Core& c, double dt, long steps, double loss) {
    const long all = size(c);
    auto norm = [&]() {  // summed without rounding
        Two s{0.0, 0.0};
        for (long i = 0; i < all; ++i) s = s + two_product(c.psi[i].re, c.psi[i].re) + two_product(c.psi[i].im, c.psi[i].im);
        return s;
    };
    Two last = norm();
    double sum = 0.0, square = 0.0;
    for (long q = 0; q < steps; ++q) {
        go(c, q, dt, 1);
        const Two now = norm();
        const double d = ((now - last).hi - last.hi * std::expm1(-loss)) / last.hi / 0x1p-53;
        sum += d;
        square += d * d;
        last = now;
    }
    const double mean = sum / static_cast<double>(steps), rms = std::sqrt(square / static_cast<double>(steps));
    std::printf("       %-66s %+.4f a step, rms %.3f\n", name, mean, rms);
    below("  that mean, in standard errors of a random walk", mean / (rms / std::sqrt(static_cast<double>(steps))), 4.0);
}
void test_norm() {
    std::printf("the norm: a random walk of roundings (2^-53) and no drift\n");
    const Gauss still = bell(1, kInf, kInf, 1.5, 0, 0, 0);
    for (int lossy = 0; lossy < 2; ++lossy) {
        Core* c = make({{1, 1, 64}, {1, 1, 20}, 0, 1, 1.0});
        need(pose(*c, wave(0, kSquare, Square{{0, 0, 1.0 / (2.0 * 1836.15)}})));
        if (lossy) need(pose(*c, term(0, kUniform, Uniform{1.3e-8}, "", 0, 0, 0, {0.0, -1.0})));  // half a step of it is no number of 2^-53
        start(*c, 0, term(0, kGauss, still), nullptr);
        drift(lossy ? "the same, losing 1.3e-8" : "a heavy particle without spin, at rest", *c, lossy ? 1e-3 : 3e-7, 40000, lossy ? 2.6e-11 : 0.0);
        core_free(c);
    }
    Core* turning = make({{64}, {20}, 0, 1, 1.0});  // an angle n at step n would be undone, and every step round the same numbers
    need(pose(*turning, term(0, kUniform, Uniform{1000}, "")));
    start(*turning, 0, term(0, kGauss, bell(1, 1.5, kInf, kInf, 0, 0, 0)), nullptr);
    drift("at rest in a field that turns it by one radian a step", *turning, 1e-3, 40000, 0.0);
    core_free(turning);
    Core* two = make({{8, 8}, {20, 20}, 2, 1, 1.0});  // two particles on a line: two sets of rows
    const Linear one{{10, 0}}, other{{0, 10}};
    need(pose(*two, term(2, kLinear, one, "10", 0, 0, 0, kUnit, kK))), need(pose(*two, term(2, kLinear, other, "01", 0, 0, 0, kUnit, kK)));
    need(pose(*two, term(2, kUniform, Uniform{100}, "30 03", 0, 0, 0, kUnit, kK)));
    start(*two, 0, term(2, kGauss, bell(1, 6, 6, kInf, 0.5, -0.5, 0), "00"), nullptr);
    drift("two particles on a line, free", *two, 1e-3, 40000, 0.0);
    core_free(two);
    const Term basis = wave(2, kFreeSolutions, FreeSolutions{1, 10, 1});
    for (int kind = 0; kind < 3; ++kind) {
        Core* c = make({{1, 1, 64}, {1, 1, 20}, 2, 1, 1.0});
        need(pose(*c, wave(2, kDirac, Dirac{1, 10, 1})));
        if (kind == 1) need(pose(*c, term(2, kGauss, bell(0.3, kInf, kInf, 1.5, 0, 0, 0), "00 01 02 03 10 11 12 13 20 21 22 23 30 31 32 33")));
        if (kind == 2) need(pose(*c, term(2, kUniform, Uniform{2000.0}, "30")));  // every point at the end of the series
        start(*c, 0, term(2, kGauss, still, "00"), &basis);
        drift(kind == 0 ? "Dirac, at rest" : kind == 1 ? "Dirac, a hill on all sixteen rows" : "Dirac, a uniform mass, one radian a kick", *c, 1e-3, 15000, 0.0);
        core_free(c);
    }
}

// ------------------------------------------------------------- the core in src/

// One problem given twice: as options of the console program, and as terms.
struct Case {
    const char* name;
    const char* option[24][2];
    Gauss packet;
    const char* spin;
    double at[3];
    int fields;
    Term field[3];
};
// The limit: two programs that differ by rounding alone part by about a rounding a point times sqrt(steps), 1e-14 to
// 1e-13 here. A term left out or taken at another moment is 1e-6 and more. The grids are fine enough for the shortest
// wave to be empty: src/ gives that wave no momentum, the kernel gives it the one it has.
void against_src(const Case& k) {
    dirac::Config cfg = dirac::config_default();
    static dirac::Run old;
    char why[dirac::kTextLen];
    for (int i = 0; i < 24 && k.option[i][0] != nullptr; ++i) {
        char text[128];
        const char* tok[8];
        int count = 0;
        std::snprintf(text, sizeof text, "%s", k.option[i][1]);
        for (char* w = std::strtok(text, " "); w != nullptr; w = std::strtok(nullptr, " ")) tok[count++] = w;
        need(dirac::config_set(cfg, k.option[i][0], count, tok));
    }
    if (!dirac::run_create(old, cfg, nullptr, why)) need(why);
    const Dirac d{cfg.par.m, cfg.par.c, cfg.par.hbar};
    Core* c = make({{cfg.n[0], cfg.n[1], cfg.n[2]}, {cfg.L[0], cfg.L[1], cfg.L[2]}, 2, 1, d.hbar});
    need(pose(*c, wave(2, kDirac, d)));
    for (int f = 0; f < k.fields; ++f) need(pose(*c, k.field[f]));
    const Term basis = wave(2, kFreeSolutions, FreeSolutions{d.m, d.c, d.hbar});
    start(*c, 0, term(2, kGauss, k.packet, k.spin, k.at[0], k.at[1], k.at[2]), &basis);
    auto distance = [&]() {  // but for a phase common to all: src/ keeps the rest energy in psi
        cplx o{0.0, 0.0};
        double off = 0.0;
        for (int a = 0; a < 4; ++a)
            for (long i = 0; i < c->g.N; ++i) o = o + conj(cplx{old.psi.c[a][i].re, old.psi.c[a][i].im}) * c->psi[a * c->g.N + i];
        o = (1.0 / std::sqrt(norm2(o))) * o;
        for (int a = 0; a < 4; ++a)
            for (long i = 0; i < c->g.N; ++i) off += norm2(c->psi[a * c->g.N + i] - o * cplx{old.psi.c[a][i].re, old.psi.c[a][i].im});
        return std::sqrt(off * c->g.dV);
    };
    char line[128];
    std::snprintf(line, sizeof line, "%s: the start", k.name);
    below(line, distance(), 10.0 * std::sqrt(static_cast<double>(c->g.N)) * 0x1p-53);  // src/ norms psi by a plain sum of N terms
    go(*c, 0, old.dt, old.steps);
    dirac::run_advance(old, old.steps);
    std::snprintf(line, sizeof line, "%s: after %ld steps", k.name, old.steps);
    below(line, distance(), 1e-12);
    dirac::run_destroy(old);
    core_free(c);
}
const double kRoot2 = std::sqrt(2.0);
void test_barrier() {
    against_src({"barrier.cfg", {{"n", "1 1 1024"}, {"L", "1 1 80"}, {"r0", "0 0 -10"}, {"k0", "0 0 1"}, {"basis", "energy"}, {"packet", "gauss wz=1.5"},
                 {"pot", "gauss height=0.6 w=1.5"}, {"span", "0.3"}, {"rows", "3"}, {"dt", "0.0001"}},
                 bell(1, kInf, kInf, 1.5 * kRoot2, 0, 0, 1), "00", {0, 0, -10}, 1, {term(2, kGauss, bell(0.6, kInf, kInf, 1.5, 0, 0, 0), "00")}});
}
void test_klein() {  // the edge twice as wide as in klein.cfg, or the shortest wave is not empty
    against_src({"klein.cfg", {{"n", "1 1 8192"}, {"L", "1 1 8"}, {"r0", "0 0 -1.5"}, {"k0", "0 0 137.035999177"}, {"basis", "energy"},
                 {"packet", "gauss wz=0.2"}, {"pot", "slab height=60000 w=0.004 axis=z s0=1.75 len=3.5"}, {"span", "0.0005"}, {"rows", "2"}},
                 bell(1, kInf, kInf, 0.2 * kRoot2, 0, 0, kC), "00", {0, 0, -1.5}, 1, {term(2, kSlab, Slab{60000, 0.004, 3.5, {0, 0, 1}}, "00", 0, 0, 1.75)}});
}
void test_well() {
    against_src({"well.cfg on a finer grid, spin down", {{"n", "128 128 1"}, {"L", "32 32 1"}, {"c", "10"}, {"r0", "-3 0 0"}, {"k0", "2 0 0"}, {"basis", "energy"},
                 {"spinor", "0 1 0 0"}, {"packet", "gauss wx=1.5 wy=1.5"}, {"pot", "gauss height=-0.1 w=1.5"}, {"span", "0.5"}, {"rows", "1"}},
                 bell(1, 1.5 * kRoot2, 1.5 * kRoot2, kInf, 2, 0, 0), "01", {-3, 0, 0}, 1, {term(2, kGauss, bell(-0.1, 1.5, 1.5, kInf, 0, 0, 0), "00")}});
}
void test_parts() {  // the product of packet and well is narrower than either, and has to be resolved too
    against_src({"three dimensions, V, S and an absorber", {{"n", "64 64 64"}, {"L", "16 16 16"}, {"c", "10"}, {"r0", "1 0 0"}, {"k0", "0 0.3 1"}, {"basis", "energy"},
                 {"packet", "gauss wx=0.7 wy=0.7 wz=0.7"}, {"pot", "gauss height=-3 w=1 x0=1"}, {"scalar", "gauss height=0.5 w=1"},
                 {"absorb", "gauss height=1 w=1 z0=4"}, {"span", "0.008"}, {"rows", "1"}},
                 bell(1, 0.7 * kRoot2, 0.7 * kRoot2, 0.7 * kRoot2, 0, 0.3, 1), "00", {1, 0, 0}, 3,
                 {term(2, kGauss, bell(-3, 1, 1, 1, 0, 0, 0), "00", 1), term(2, kGauss, bell(0.5, 1, 1, 1, 0, 0, 0), "30"),
                  term(2, kGauss, bell(1, 1, 1, 1, 0, 0, 0), "00", 0, 0, 4, {0.0, -1.0})}});
}
void test_moving() {
    static const double t[4] = {-0.1, 0.2, 0.3, 0.6}, z[4] = {3.2, 2.6, 2.4, 1.8};
    Term hill = term(2, kGauss, bell(1, kInf, kInf, 1, 0, 0, 0), "00", 0, 0, 3);
    hill.law[hill.laws++] = {kMaxPar + 2, 4, t, z};
    against_src({"a hill that moves by a law of numbers", {{"n", "1 1 256"}, {"L", "1 1 40"}, {"c", "10"}, {"k0", "0 0 1"}, {"basis", "energy"}, {"packet", "gauss wz=1.5"},
                 {"pot", "gauss height=1 w=1 z0=3"}, {"vary", "z0 line rate=-2"}, {"span", "0.5"}, {"rows", "5"}},
                 bell(1, kInf, kInf, 1.5 * kRoot2, 0, 0, 1), "00", {0, 0, 0}, 1, {hill}});
}

// One problem and the same one turned, x -> y -> z -> x, the spin with it. The axes differ in points, length, width and
// wave number, and the field stands on a scalar, a vector, a spin and an electric row: a direction written into the core
// anywhere would part the two. The limit is that of two runs that differ by rounding.
void test_turned() {
    std::printf("a problem turned about the diagonal of the box gives the run turned\n");
    const Gauss hill = bell(1, 1.1, 1.4, 2.0, 0, 0, 0), pack = bell(1, 1.2, 1.5, 2.2, 0.4, -0.7, 1.1);
    const double by[5] = {-2.0, 0.7, 1.3, 0.9, 0.6}, at[3] = {0.5, -0.3, 1.0};
    const int n[3] = {16, 32, 64}, f = 0;
    const double L[3] = {8, 12, 20};
    const Term whirl = term(2, kUniform, Uniform{0.5}, "00 01 02 03");
    Term turn = whirl;  // (1 - i (sigma_1 + sigma_2 + sigma_3)) / 2, a third of a circle about (1, 1, 1)
    for (int q = 1; q < 4; ++q) turn.on[q] = {0.0, -1.0};
    Core* c[2];
    for (int k = 0; k < 2; ++k) {  // axis d of the first is axis d + k of the second
        auto shift = [&](const double* v, int d) { return v[(d + 3 - k) % 3]; };
        auto turned = [&](Gauss g) {
            const double *const w = g.w, *const q = g.k;
            return bell(g.height, shift(w, 0), shift(w, 1), shift(w, 2), shift(q, 0), shift(q, 1), shift(q, 2));
        };
        Box box{{}, {}, 2, 1, 1.0};
        for (int d = 0; d < 3; ++d) box.n[(d + k) % 3] = n[d], box.L[(d + k) % 3] = L[d];
        c[k] = make(box);
        need(pose(*c[k], wave(2, kDirac, Dirac{1, 5, 1})));
        Term V = term(2, kGauss, turned(hill), k == 0 ? "00 30 11 02 23" : "00 30 12 03 21", shift(at, 0), shift(at, 1), shift(at, 2));
        for (int q = 0; q < V.rows; ++q) V.on[q] = {by[q], 0.0};
        need(pose(*c[k], V));
        start(*c[k], 0, term(2, kGauss, turned(pack), "00"), nullptr);
    }
    if (!apply(*c[1], 0, kZero, kUnit, op(turn), 0, 0.0)) need(refusal(*c[1]));  // the spin of the start
    if (!advance(*c[0], &f, 1, 0, 0.01, 40) || !advance(*c[1], &f, 1, 0, 0.01, 40)) need("a refusal");
    if (!apply(*c[0], 0, kZero, kUnit, op(turn), 0, 0.0)) need(refusal(*c[0]));  // the spin of the end
    double off = 0.0, moved = 0.0;
    for (long i = 0; i < c[0]->g.N; ++i) {
        long j = 0;
        for (int d = 0; d < 3; ++d) j += i / c[0]->g.stride[d] % n[d] * c[1]->g.stride[(d + 1) % 3];
        for (int a = 0; a < 4; ++a) {
            off += norm2(c[0]->psi[a * c[0]->g.N + i] - c[1]->psi[a * c[1]->g.N + j]);
            moved += a >= 2 ? norm2(c[0]->psi[a * c[0]->g.N + i]) : 0.0;
        }
    }
    below("the two runs after 40 steps", std::sqrt(off * c[0]->g.dV), 1e-12);
    holds("the lower components are not empty: the rows did act", moved * c[0]->g.dV > 1e-3);
    core_free(c[0]), core_free(c[1]);
}

// Two particles in a plane, each with two components: one function on a grid of four axes. Without a force between them
// it stays the product of the two runs of one particle.
struct Planar {  // p = 1: c k_1 sigma_1 + c k_2 sigma_2 + m c^2 sigma_3
    double m, c;
    void at(const double k[kAxes], cplx* o) const { o[0] = {c * k[0], 0.0}, o[1] = {c * k[1], 0.0}, o[2] = {m * c * c, 0.0}; }
};
KERNEL_FUNCTION(Planar, "planar", "1 2 3", "m c");
struct PlanarPair {
    double m, c;
    void at(const double k[kAxes], cplx* o) const {
        for (int q = 0; q < 2; ++q) o[3 * q] = {c * k[2 * q], 0.0}, o[3 * q + 1] = {c * k[2 * q + 1], 0.0}, o[3 * q + 2] = {m * c * c, 0.0};
    }
};
KERNEL_FUNCTION(PlanarPair, "planar_pair", "10 20 30 01 02 03", "m c");
struct PairPacket {
    double width, kx, ky, qx, qy;
    void at(const double x[kAxes], cplx* o) const {
        const double r2 = x[0] * x[0] + x[1] * x[1] + x[2] * x[2] + x[3] * x[3];
        *o = std::exp(-r2 / (4 * width * width)) * expi(kx * x[0] + ky * x[1] + qx * x[2] + qy * x[3]);
    }
};
KERNEL_FUNCTION(PairPacket, "pair_packet", "", "width kx ky qx qy");
struct PairWells {
    double first, second, w;
    void at(const double x[kAxes], cplx* o) const {
        *o = {first * std::exp(-(x[0] * x[0] + x[1] * x[1]) / (2 * w * w)) + second * std::exp(-(x[2] * x[2] + x[3] * x[3]) / (2 * w * w)), 0.0};
    }
};
KERNEL_FUNCTION(PairWells, "pair_wells", "", "first second w");

void test_pair() {
    std::printf("four axes: two particles in a plane against the product of two runs\n");
    const double h[2] = {-2.0, 1.5}, k[2][2] = {{0.7, -0.4}, {-0.3, 0.9}};
    Core* one[2];
    for (int q = 0; q < 2; ++q) {
        one[q] = make({{16, 32}, {10, 12}, 1, 1, 1.0});
        need(pose(*one[q], wave(1, kPlanar, Planar{1, 3})));
        need(pose(*one[q], term(1, kPairWells, PairWells{h[q], 0, 1.2}, "0")));
        start(*one[q], 0, term(1, kPairPacket, PairPacket{0.9, k[q][0], k[q][1], 0, 0}, "0"), nullptr);
        go(*one[q], 0, 0.02, 8);
    }
    Core* two = make({{16, 32, 16, 32}, {10, 12, 10, 12}, 2, 1, 1.0});
    need(pose(*two, wave(2, kPlanarPair, PlanarPair{1, 3})));
    need(pose(*two, term(2, kPairWells, PairWells{h[0], h[1], 1.2}, "00")));
    start(*two, 0, term(2, kPairPacket, PairPacket{0.9, k[0][0], k[0][1], k[1][0], k[1][1]}, "00"), nullptr);
    go(*two, 0, 0.02, 8);
    const long M = one[0]->g.N;
    double off = 0.0;
    for (int a = 0; a < 2; ++a)
        for (int b = 0; b < 2; ++b)
            for (long j = 0; j < M; ++j)
                for (long i = 0; i < M; ++i) off += norm2(two->psi[(2 * a + b) * M * M + i + M * j] - one[0]->psi[a * M + i] * one[1]->psi[b * M + j]);
    below("the pair less the product after 8 steps", std::sqrt(off * two->g.dV), 1e-12);
    core_free(one[0]), core_free(one[1]), core_free(two);
}

// ------------------------------------------------------------- order, level, doors

// Blanes and Moan's table of order four with six free factors.
constexpr Table kBM4 = {6, {0.209515106613362, -0.143851773179818, 0.434336666566456, 0.434336666566456, -0.143851773179818, 0.209515106613362},
    {0.0792036964311957, 0.353172906049774, -0.0420650803577195, 0.21937695575349958, -0.0420650803577195, 0.353172906049774, 0.0792036964311957}};

void test_order() {
    std::printf("the order of the step: a hill, a mass and a uniform vector potential that all follow time\n");
    constexpr int kLaw = 4401, kSize = 4 * 128;
    static double t[kLaw], a[kLaw], b[kLaw], k[kLaw];
    for (int i = 0; i < kLaw; ++i) t[i] = (i - 200) * 0.0005, a[i] = 2 * std::sin(3 * t[i]), b[i] = 1.5 + std::cos(4 * t[i]), k[i] = 0.7 * std::sin(5 * t[i] + 0.3);
    Term eps = wave(2, kDirac, Dirac{1, 3, 1}), hill = term(2, kGauss, bell(1.5, kInf, kInf, 1.5, 0, 0, 0), "00"), mass = term(2, kGauss, bell(0.8, kInf, kInf, 2, 0, 0, 0), "30");
    eps.law[eps.laws++] = {kMaxPar + 2, kLaw, t, k};
    hill.law[hill.laws++] = {kMaxPar + 2, kLaw, t, a};
    mass.law[mass.laws++] = {3, kLaw, t, b};
    static cplx end[5][kSize];
    auto run = [&](const Table& table, long steps, cplx* out) {
        Core* c = make({{1, 1, 128}, {1, 1, 32}, 2, 1, 1.0});
        need(pose_step(*c, table)), need(pose(*c, eps)), need(pose(*c, hill)), need(pose(*c, mass));
        start(*c, 0, term(2, kGauss, bell(1, kInf, kInf, 2, 0, 0, 1), "00"), nullptr);
        go(*c, 0, 2.0 / static_cast<double>(steps), steps);
        std::copy(c->psi, c->psi + kSize, out);
        core_free(c);
    };
    auto off = [&](int i) {
        double s = 0;
        for (int q = 0; q < kSize; ++q) s += norm2(end[i][q] - end[0][q]);
        return std::sqrt(s * 0.25);
    };
    run(kBM4, 1600, end[0]), run(kStrang, 200, end[1]), run(kStrang, 400, end[2]), run(kBM4, 100, end[3]), run(kBM4, 200, end[4]);
    std::printf("       errors: Strang %.2e %.2e, Blanes-Moan %.2e %.2e\n", off(1), off(2), off(3), off(4));
    below("Strang: the order, less 2", std::log2(off(1) / off(2)) - 2.0, 0.1);
    below("Blanes-Moan: the order, less 4", std::log2(off(3) / off(4)) - 4.0, 0.1);
}

void test_level() {
    std::printf("a level: found by a program through the doors, judged by the core\n");
    // The levels of this well from a diagonalisation of the whole matrix, two components, 512 points.
    const double dense[2] = {-3.374858, -2.221023}, guess[2] = {-3.4, -2.2};
    Core* c = make({{1, 1, 128}, {1, 1, 40}, 2, 5, 1.0});
    for (int n = 0; n < 5; ++n) need(pose(*c, wave(2, kDirac, Dirac{1, 10, 1}), 1, &n));
    need(pose(*c, term(2, kGauss, bell(-4, kInf, kInf, 1.5, 0, 0, 0), "00")));
    const Term basis = wave(2, kFreeSolutions, FreeSolutions{1, 10, 1});
    for (int q = 0; q < 2; ++q) {
        const int own[4] = {1, 2, 3, 4};
        double E = NAN;
        start(*c, 0, term(2, kGauss, bell(1, kInf, kInf, 1, 0, 0, 0.5), "00"), &basis);
        const Task task = {0, own, 1.0, 0.0, nullptr, nullptr, [](void*) { return true; }};
        if (!Level{guess[q], 3, 2000}.run(*c, task, &E)) need(refusal(*c));
        const int x = 0;
        const cplx e{E, 0.0};
        const double r = claim(*c, 0, 1, &x, &kUnit, &e, 0.0);
        std::printf("       E = %.9f, |H psi - E psi| = %.1e\n", E, r);
        below("the claim: the residual", r, 1e-9);
        below("E against the diagonalisation, known to six digits", E - dense[q], 1e-6);
    }
    core_free(c);
}

// Operators are chains, the last written acts first. The spin of the rest frame is what the basis of the free solutions
// makes of Sigma: of a packet written in that basis it is the spin written in, where < Sigma_z > itself is less.
void test_chain() {
    std::printf("operators as chains of functions of r and of k\n");
    Core* c = make({{32, 1, 64}, {20, 1, 24}, 2, 1, 1.0});
    const FreeSolutions d{1, 2, 1};
    const Term basis = wave(2, kFreeSolutions, d), spin = term(2, kUniform, Uniform{1}, "03"), pack = term(2, kGauss, bell(1, 2, kInf, 1.5, 1.5, 0, 1), "00");
    const Term hill = term(2, kGauss, bell(0.7, 1, kInf, 2, 0.5, 0, 0), "00 11 22", 1, 0, -2, {0.6, 0.8}), eps = wave(2, kDirac, Dirac{1, 2, 1});
    Term back = basis, turned = hill;
    back.adjoint = turned.adjoint = true;
    const Operator whole = {1, {{kUnit, 2, {&basis, &pack}}}}, rest = {1, {{kUnit, 3, {&basis, &spin, &back}}}}, both = {1, {{kUnit, 2, {&hill, &eps}}}},
                   other = {1, {{kUnit, 2, {&eps, &turned}}}};
    if (!apply(*c, 0, kZero, kUnit, whole, kFirst, 0.0)) need(refusal(*c));
    if (!apply(*c, 0, {1.0 / std::sqrt(measure(*c, kOne, 0, 0, 0.0).re), 0.0}, kZero, kOne, 0, 0.0)) need(refusal(*c));
    below("the spin of the rest frame, less one", measure(*c, rest, 0, 0, 0.0).re - 1.0, 1e-14);
    holds("< Sigma_z > itself is less", measure(*c, op(spin), 0, 0, 0.0).re < 0.99);
    const cplx a = measure(*c, both, 0, 0, 0.0), b = measure(*c, other, 0, 0, 0.0);  // <(PQ)^+> is the conjugate of <PQ>
    below("a product and its adjoint", std::sqrt(norm2(a - conj(b)) / norm2(a)), 1e-14);
    static double line[64], plane[64 * 32];
    const int along[kAxes] = {kSum, 0, kKeep}, all[kAxes] = {kKeep, 0, kKeep};
    for (int s = kR; s <= kK; ++s) {
        double sum[2] = {0.0, 0.0}, worst = 0.0;
        if (!look(*c, both, 0, 0, 0.0, static_cast<Space>(s), along, line) || !look(*c, both, 0, 0, 0.0, static_cast<Space>(s), all, plane)) need(refusal(*c));
        for (int k = 0; k < 64; ++k) {
            double row = 0.0;
            for (int i = 0; i < 32; ++i) row += plane[i + 32 * k], sum[1] += plane[i + 32 * k];
            sum[0] += line[k], worst = std::max(worst, std::fabs(row - line[k]));
        }
        below(s == kR ? "the picture over r adds up to the number" : "the picture over k adds up to the number", (sum[0] - a.re) / a.re, 1e-13);
        below("a plane adds up to its line", worst / std::fabs(a.re) + std::fabs(sum[1] - sum[0]) / std::fabs(a.re), 1e-13);
    }
    core_free(c);
}

// What a check with hbar = 1 and one kind of operator does not see.
void test_units() {
    std::printf("units, the order of a product, a vector potential across the line\n");
    Core* c[2];
    double E[2], r[2];
    const int f = 0;
    for (int q = 0; q < 2; ++q) {  // hbar and every energy doubled is the same run: a factor of two is exact
        const double u = q + 1.0;
        c[q] = make({{16, 1, 64}, {9, 1, 20}, 2, 1, u});
        need(pose(*c[q], wave(2, kDirac, Dirac{u, 5, u})));
        need(pose(*c[q], term(2, kGauss, bell(1.5 * u, 1.2, kInf, 1.5, 0, 0, 0), "00 13 02", 0, 0, 1, {1, -0.1})));
        const Term basis = wave(2, kFreeSolutions, FreeSolutions{u, 5, u});
        start(*c[q], 0, term(2, kGauss, bell(1, 1.5, kInf, 1.5, 0, 0, 1), "00"), &basis);
        go(*c[q], 0, 1e-3, 300);
        const cplx e{0.7 * u, 0.0};
        E[q] = measure(*c[q], hamiltonian(*c[q], 0), 0, 0, 0).re / u, r[q] = claim(*c[q], 0, 1, &f, &kUnit, &e, 0) / u;
    }
    holds("hbar and the energies doubled: the same run, energy and claim, bit for bit",
          std::memcmp(c[0]->psi, c[1]->psi, static_cast<std::size_t>(size(*c[0])) * sizeof(cplx)) == 0 && E[0] == E[1] && r[0] == r[1]);
    core_free(c[0]), core_free(c[1]);

    constexpr int n = 16;
    constexpr double L = 7.0, h = L / n;
    Core* s = make({{n}, {L}, 0, 2, 1.0});
    start(*s, 0, term(0, kGauss, bell(1, 0.8, kInf, kInf, 1.3, 0, 0), "", 0.4), nullptr);
    start(*s, 1, term(0, kGauss, bell(1, 1.1, kInf, kInf, -0.6, 0, 0), "", -0.9), nullptr);
    const Term P = term(0, kGauss, bell(1, 1, kInf, kInf, 0.2, 0, 0), "", 0.3), Q = term(0, kGauss, bell(1, 2, kInf, kInf, 0.5, 0, 0), "", 0.7, 0, 0, kUnit, kK);
    auto value = [](const Term& t, double x) {
        const double y[kAxes][kBlock] = {{x}};
        cplx o[1][kBlock];
        t.f->at(y, t.par, o);
        return std::complex<double>(o[0][0].re, o[0][0].im);
    };
    std::complex<double> sum = 0;  // < 0 | P(r) Q(k) | 1 > written out
    for (int i = 0; i < n; ++i)
        for (int j = 0; j < n; ++j)
            for (int q = 0; q < n; ++q) {
                const double k = 2 * kPi * (2 * q < n ? q : q - n) / L;
                const std::complex<double> a(s->psi[i].re, -s->psi[i].im), b(s->psi[n + j].re, s->psi[n + j].im);
                sum += a * value(P, std::remainder(-0.5 * L + i * h - 0.3, L)) * std::polar(h / n, k * (i - j) * h) * value(Q, k - 0.7) * b;
            }
    const cplx z = measure(*s, {1, {{kUnit, 2, {&P, &Q}}}}, 0, 1, 0);
    below("< a | P(r) Q(k) | b > against the sum written out", std::abs(sum - std::complex<double>(z.re, z.im)) / std::abs(sum), 1e-13);
    core_free(s);

    double alpha[2];
    for (int q = 0; q < 2; ++q) {  // A across the line: as the centre of eps, and as a field on the row of alpha_1
        Core* one = make({{1, 1, 64}, {1, 1, 20}, 2, 1, 1.0});
        Term eps = wave(2, kDirac, Dirac{1, 5, 1});
        eps.centre[0] = q == 0 ? 0.3 : 0.0;
        need(pose(*one, eps));
        if (q == 1) need(pose(*one, term(2, kUniform, Uniform{-0.3 * 5}, "11", 0, 0, 0, kUnit, kK)));
        const Term basis = wave(2, kFreeSolutions, FreeSolutions{1, 5, 1}), row = term(2, kUniform, Uniform{1}, "11");
        start(*one, 0, term(2, kGauss, bell(1, kInf, kInf, 1.5, 0, 0, 1), "00"), &basis);
        go(*one, 0, 0.05, 10);
        alpha[q] = measure(*one, op(row), 0, 0, 0).re;
        core_free(one);
    }
    below("a vector potential across the line, posed in two ways", (alpha[0] - alpha[1]) / alpha[1], 1e-12);
    holds("and it does act", std::fabs(alpha[0]) > 1e-3);
}

// Yoshida's table of order four has factors that go back in time, and its clocks leave the step.
// The curve of a law goes through the four nearest numbers, two on either side: for t^4 it is off by the product of the
// distances to the four that it took, for t^3 by nothing.
void test_law() {
    std::printf("the curve through the numbers of a law\n");
    double t[9], cube[9], fourth[9], off[2] = {0.0, 0.0};
    for (int i = 0; i < 9; ++i) t[i] = i + 0.1 * (i % 3), cube[i] = t[i] * t[i] * t[i], fourth[i] = cube[i] * t[i];
    for (int i = 0; i < 8; ++i) {
        const int a = i == 0 ? 0 : i == 7 ? 5 : i - 1;
        const double at = t[i] + 0.3 * (t[i + 1] - t[i]), rest = (at - t[a]) * (at - t[a + 1]) * (at - t[a + 2]) * (at - t[a + 3]);
        off[0] = std::fmax(off[0], std::fabs(law_at({0, 9, t, cube}, at) - at * at * at));
        off[1] = std::fmax(off[1], std::fabs(at * at * at * at - law_at({0, 9, t, fourth}, at) - rest));
    }
    below("a cube, between all numbers", off[0], 1e-12);
    below("a fourth power, less the product of the four distances", off[1], 1e-11);
}

void test_clocks() {
    test_law();
    std::printf("a table whose clocks leave the step\n");
    const double w = 1 / (2 - std::cbrt(2.0)), v = 1 - 2 * w, dt = 0.01, out = (w - 1) * dt;
    const Table yoshida = {3, {w, v, w}, {w / 2, (w + v) / 2, (w + v) / 2, w / 2}};
    const int f = 0;
    static double t[4001], a[4001];
    static cplx end[3][4 * 64];
    auto run = [&](long steps, double step, int numbers, const double* when, const double* what, cplx* to) {
        Core* c = make({{1, 1, 64}, {1, 1, 20}, 2, 1, 1.0});
        Term hill = term(2, kGauss, bell(1, kInf, kInf, 1.5, 0, 0, 0), "00");
        hill.law[hill.laws++] = {0, numbers, when, what};
        need(pose_step(*c, yoshida)), need(pose(*c, wave(2, kDirac, Dirac{1, 3, 1}))), need(pose(*c, hill));
        start(*c, 0, term(2, kGauss, bell(1, kInf, kInf, 1.5, 0, 0, 1), "00"), nullptr);
        const bool ok = advance(*c, &f, 1, 0, step, steps);
        if (to != nullptr) std::copy(c->psi, c->psi + 4 * 64, to);
        core_free(c);
        return ok;
    };
    bool right = true;
    for (const double early : {0.99, 1.01})  // the free clock goes from -out to dt + out
        for (const double late : {0.99, 1.01}) {
            const double when[2] = {-early * out, 1 + late * out}, what[2] = {1, 1};
            right = right && run(100, dt, 2, when, what, nullptr) == (early > 1 && late > 1);
            const double back[2] = {-1 - late * out, early * out};
            right = right && run(100, -dt, 2, back, what, nullptr) == (early > 1 && late > 1);
        }
    holds("a law has to hold every moment that a factor asks for, forwards and backwards", right);
    for (int i = 0; i <= 4000; ++i) t[i] = (i - 500) * 0.0005, a[i] = 2 * std::sin(3 * t[i]);
    const long steps[3] = {3200, 100, 200};
    double off[3] = {};
    for (int i = 0; i < 3; ++i) {
        if (!run(steps[i], 1.0 / static_cast<double>(steps[i]), 4001, t, a, end[i])) need("a refusal");
        for (int q = 0; q < 4 * 64; ++q) off[i] += norm2(end[i][q] - end[0][q]);
    }
    below("the order, less 4", 0.5 * std::log2(off[1] / off[2]) - 4.0, 0.1);
}

void test_named() {
    std::printf("a field acts on the functions it names\n");
    // Two functions, one drawn in and one pushed away by its field, both in a third that names nobody: the two runs apart.
    const Term eps = wave(2, kDirac, Dirac{1, 10, 1}), pack = term(2, kGauss, bell(1, kInf, kInf, 1.5, 0, 0, 1), "00");
    const Term own[2] = {term(2, kGauss, bell(-2, kInf, kInf, 1, 0, 0, 0), "00"), term(2, kGauss, bell(2, kInf, kInf, 1, 0, 0, 0), "00")};
    const Term common = term(2, kGauss, bell(0.5, kInf, kInf, 2, 0, 0, 0), "30");
    const int both[2] = {0, 1}, none = 5;
    Core* c = make({{1, 1, 64}, {1, 1, 20}, 2, 2, 1.0});
    need(pose(*c, common));
    for (int n = 0; n < 2; ++n) need(pose(*c, eps, 1, &n)), need(pose(*c, own[n], 1, &n)), start(*c, n, pack, nullptr);
    if (!advance(*c, both, 2, 0, 1e-3, 200)) need(refusal(*c));
    bool same = true;
    for (int n = 0; n < 2; ++n) {
        Core* one = make({{1, 1, 64}, {1, 1, 20}, 2, 1, 1.0});
        need(pose(*one, eps)), need(pose(*one, common)), need(pose(*one, own[n]));
        start(*one, 0, pack, nullptr);
        go(*one, 0, 1e-3, 200);
        same = same && std::memcmp(one->psi, function(*c, n), static_cast<std::size_t>(size(*c)) * sizeof(cplx)) == 0;
        core_free(one);
    }
    holds("two functions in one run are the two runs, bit for bit", same);
    holds("their fields do differ: <H> parts", std::fabs(measure(*c, hamiltonian(*c, 0), 0, 0, 0).re - measure(*c, hamiltonian(*c, 1), 1, 1, 0).re) > 0.1);
    holds("a function that is not there is refused", pose(*c, common, 1, &none) != nullptr);
    core_free(c);
}

// Two particles on a line, a plane wave for each: the four free states are levels of the sum of the two, with the energies
// +-E1 +-E2, E = sqrt(mc2^2 + q^2).
void test_free() {
    std::printf("the free solutions of one particle on a line, on the digits of either of two\n");
    const double c0 = 7, mc2 = 20, k1 = 2 * kPi * 3 / 10, k2 = -2 * kPi * 5 / 12;
    Core* c = make({{16, 32}, {10, 12}, 2, 1, 1.0});
    const Term first = term(2, kLinear, Linear{{c0}}, "10", 0, 0, 0, kUnit, kK), second = term(2, kLinear, Linear{{0, c0}}, "01", 0, 0, 0, kUnit, kK);
    const Term mass = term(2, kUniform, Uniform{mc2}, "30 03", 0, 0, 0, kUnit, kAny);
    need(pose(*c, first)), need(pose(*c, second)), need(pose(*c, mass));
    const Term free1 = term(2, kFreeOnALine, FreeOnALine{mc2, {c0}}, "00 20", 0, 0, 0, kUnit, kK);
    const Term free2 = term(2, kFreeOnALine, FreeOnALine{mc2, {0, c0}}, "00 02", 0, 0, 0, kUnit, kK);
    const double E1 = std::sqrt(mc2 * mc2 + c0 * c0 * k1 * k1), E2 = std::sqrt(mc2 * mc2 + c0 * c0 * k2 * k2);
    const struct {
        const char *row, *name;
        double E;
    } all[] = {{"00", "+ +", E1 + E2}, {"01", "+ -", E1 - E2}, {"10", "- +", E2 - E1}, {"11", "- -", -E1 - E2}};
    for (const auto& s : all) {
        const Term plane = term(2, kGauss, bell(1, kInf, kInf, kInf, k1, k2, 0), s.row);
        const int zero = 0;
        const cplx E{s.E, 0.0};
        if (!apply(*c, 0, kZero, kUnit, {1, {{kUnit, 3, {&free1, &free2, &plane}}}}, kFirst, 0.0)) need(refusal(*c));
        below(s.name, claim(*c, 0, 1, &zero, &kUnit, &E, 0.0), 1e-12);
    }
    Term t;
    holds("a row for every number, no more and no less", term_make(t, 2, kK, kFreeOnALine, FreeOnALine{mc2, {c0}}, "00") != nullptr && term_make(t, 2, kK, kFreeOnALine, FreeOnALine{mc2, {c0}}, "00 20 02") != nullptr && term_make(t, 1, kK, kFreeOnALine, FreeOnALine{mc2, {c0}}) == nullptr);
    core_free(c);
}

// The bits do not depend on the number of threads: the closed factor, the series with sixteen rows, one with a loss on some of
// them, sums and maps.
void test_threads() {
    std::printf("one thread, three and eight\n");
    std::vector<double> bits[3];
    for (int k = 0; k < 3; ++k) {
        Box box = {{16, 8, 32}, {8, 6, 12}, 2, 1, 1.0};
        box.threads = k == 0 ? 1 : k == 1 ? 3 : 8;
        Core* c = make(box);
        need(pose(*c, wave(2, kDirac, Dirac{1, 5, 1})));
        need(pose(*c, term(2, kGauss, bell(-0.7, 1, 1.2, 1.5, 0, 0, 0), "00 30 11 12 13 20 10 01 02 03 31 32 33 21 22 23", 0.4)));
        need(pose(*c, term(2, kGauss, bell(0.3, 1, 1, 1, 0, 0, 0), "00 30", 0, 1, 0, {0.0, -1.0})));
        start(*c, 0, term(2, kGauss, bell(1, 1, 1, 2, 0, 0.5, 1), "00 01"), nullptr);
        go(*c, 0, 3e-3, 30);
        const Operator H = hamiltonian(*c, 0);
        const cplx E = measure(*c, H, 0, 0, 0.0), e{E.re, 0.0};
        const int zero = 0, plane[kAxes] = {kKeep, kSum, kKeep, 0, 0, 0};
        bits[k].assign(reinterpret_cast<double*>(c->psi), reinterpret_cast<double*>(c->psi + size(*c)));
        bits[k].insert(bits[k].end(), {E.re, E.im, claim(*c, 0, 1, &zero, &kUnit, &e, 0.0)});
        std::vector<double> map(16 * 32);
        if (!look(*c, H, 0, 0, 0.0, kK, plane, map.data())) need(refusal(*c));
        bits[k].insert(bits[k].end(), map.begin(), map.end());
        core_free(c);
    }
    const auto same = [&](int k) { return bits[k].size() == bits[0].size() && std::memcmp(bits[k].data(), bits[0].data(), bits[0].size() * sizeof(double)) == 0; };
    holds("psi, its energy, a claim and a map are the same to the last bit", same(1) && same(2));
    const char* why = nullptr;
    Box none = {{16, 8, 32}, {8, 6, 12}, 2, 1, 1.0};
    none.threads = 0;
    holds("no thread is no run", core_make(none, &why) == nullptr && why != nullptr);
}

// < psi | O | psi > of the numbers psi has, in twice the digits: the transform by its definition, the functions as they are
// given at the points, products of Pauli matrices.
Wide turn_of(long j, long n) {  // e^{-2 pi i j / n}
    const Long pi{3.141592653589793116, 1.2246467991473532e-16};
    j = (j % n + n) % n;
    const double part = -2.0 * static_cast<double>(2 * j > n ? j - n : j) / static_cast<double>(n);  // exact: n is a power of two
    const Long a = pi * Long{part, 0};
    Wide sum = wide(1, 0), next = wide(1, 0);
    for (int k = 1; k < 60; ++k) {
        next = next * Wide{{0, 0}, a};
        next = {next.re / k, next.im / k};
        sum = sum + next;
    }
    return sum;
}
double asked_exactly(const Core& c, const Operator& O) {
    const long N = c.g.N, D = components(c);
    std::vector<Wide> root, start_, f, to(static_cast<std::size_t>(D * N));
    for (long j = 0; j < N; ++j) root.push_back(turn_of(j, N));
    for (long i = 0; i < D * N; ++i) start_.push_back(wide(c.psi[i].re, c.psi[i].im));
    const auto at = [](long i) { return static_cast<std::size_t>(i); };
    auto change = [&](bool back) {
        for (long a = 0; a < D; ++a)
            for (long k = 0; k < N; ++k) {
                Wide sum = wide(0, 0);
                for (long i = 0; i < N; ++i) {
                    const Wide w = root[at(i * k % N)];
                    sum = sum + f[at(a * N + i)] * (back ? Wide{w.re, Long{-1, 0} * w.im} : w);
                }
                to[at(a * N + k)] = back ? Wide{sum.re / static_cast<double>(N), sum.im / static_cast<double>(N)} : sum;
            }
        f = to;
    };
    Long all{0, 0};
    for (int q = 0; q < O.n; ++q) {
        const Product& s = O.s[q];
        Space now = kR;
        f = start_;
        for (int k = s.n - 1; k >= 0; --k) {
            const Term& t = *s.f[k];
            if (t.space != kAny && t.space != now) change(now == kK), now = t.space;
            for (long i = 0; i < N; i += kBlock) {
                cplx v[kMaxFill][kBlock];
                term_at(c.g, t, i, v);
                for (long e = 0; e < kBlock; ++e)
                    for (long a = 0; a < D; ++a) {
                        Wide sum = wide(0, 0);
                        for (int r = 0; r < t.rows; ++r)
                            for (long b = 0; b < D; ++b) sum = sum + entry(c.p, t.row[r], static_cast<int>(a), static_cast<int>(b)) * wide(v[r][e].re, v[r][e].im) * f[at(b * N + i + e)];
                        to[at(a * N + i + e)] = sum;
                    }
            }
            f = to;
        }
        if (now == kK) change(true);
        for (long i = 0; i < D * N; ++i) {
            const Wide z = Wide{start_[at(i)].re, Long{-1, 0} * start_[at(i)].im} * wide(s.by.re, s.by.im) * f[at(i)];
            all = all + z.re;
        }
    }
    return (all * Long{c.g.dV, 0}).h;
}
// Every question to one state is right to a few roundings of what it adds up, and is the same whatever was asked before it.
void test_asked() {
    std::printf("what a state is asked, against twice the digits\n");
    Core* c = make({{128}, {30}, 2, 2, 1.0});
    const Term eps = wave(2, kDirac, Dirac{1, 137.035999177, 1}), hill = term(2, kGauss, bell(0.6, 1.5, kInf, kInf, 0, 0, 0), "00");
    need(pose(*c, eps)), need(pose(*c, hill));
    const Term basis = wave(2, kFreeSolutions, FreeSolutions{1, 137.035999177, 1}), pack = term(2, kGauss, bell(1, 2, kInf, kInf, 1, 0, 0), "00 01", -4);
    start(*c, 0, pack, &basis), start(*c, 1, pack, nullptr);
    go(*c, 0, 1e-3, 3000);
    Term back = basis;
    back.adjoint = true;
    const Term first = term(2, kUniform, Uniform{0.25}, "00 30 03 33", 0, 0, 0, kUnit, kAny), x = term(2, kLinear, Linear{{1}}, "00"), k = term(2, kLinear, Linear{{1}}, "00", 0, 0, 0, kUnit, kK);
    const Term alpha = term(2, kUniform, Uniform{137.035999177}, "11", 0, 0, 0, kUnit, kAny), shape = term(2, kSlab, Slab{1, 0.5, 6, {1}}, "00", 3);
    const struct {
        const char* name;
        Operator O;
        double size;  // of what is added up
    } all[] = {{"1", kOne, 1},
               {"the kinetic operator: energies from m c^2 taken off", op(eps), 137.035999177},
               {"H", hamiltonian(*c, 0), 137.035999177},
               {"the first number in the free basis", {1, {{kUnit, 3, {&basis, &first, &back}}}}, 1},
               {"c alpha", op(alpha), 137.035999177},
               {"x k", {1, {{kUnit, 2, {&x, &k}}}}, 10},
               {"k x", {1, {{kUnit, 2, {&k, &x}}}}, 10},
               {"-2i D eps", {1, {{{0.0, -2.0}, 2, {&shape, &eps}}}}, 274.0}};
    double answer[8];
    for (int q = 0; q < 8; ++q) {
        answer[q] = measure(*c, all[q].O, 0, 0, 0.0).re;
        below(all[q].name, (answer[q] - asked_exactly(*c, all[q].O)) / all[q].size, 32 * 0x1p-53);
    }
    bool same = true;
    for (int q = 7; q >= 0; --q) {
        measure(*c, all[q].O, 1, 0, 0.0);  // another function is there now
        same = same && measure(*c, all[q].O, 0, 0, 0.0).re == answer[q];
    }
    holds("in another order, and with other questions between them, bit for bit", same);
    const cplx before = measure(*c, op(k), 0, 0, 0.0);
    if (!apply(*c, 0, kZero, kUnit, op(term(2, kGauss, bell(1, kInf, kInf, kInf, 2 * kPi / 30, 0, 0), "00")), 0, 0.0)) need(refusal(*c));
    below("a state that was changed is asked anew: < k > has moved by 2 pi / L", measure(*c, op(k), 0, 0, 0.0).re - before.re - 2 * kPi / 30, 1e-13);
    core_free(c);
}

void test_doors() {
    std::printf("the doors refuse what cannot be computed, with a reason, and nothing else\n");
    Core* c = make({{1, 1, 64}, {1, 1, 20}, 2, 2, 1.0});
    const int none = 2, zero = 0;
    const char* why;
    Term t;
    holds("a function that is not there", !advance(*c, &none, 1, 0, 1e-3, 1) && !apply(*c, -1, kUnit, kUnit, kOne, 0, 0) && !std::isfinite(measure(*c, kOne, 0, 2, 0).re));
    const int twice_named[2] = {0, 0};
    holds("a function named twice for one step", !advance(*c, twice_named, 2, 0, 1e-3, 1));
    holds("a term of other matrices, numbers of another function", pose(*c, term(1, kUniform, Uniform{1}, "3")) != nullptr && term_make(t, 2, kR, kDirac, Uniform{1}) != nullptr);
    holds("a grid of 63 points", core_make({{1, 1, 63}, {1, 1, 20}, 2, 1, 1.0}, &why) == nullptr && why != nullptr);
    holds("a row of three digits for two matrices", term_make(t, 2, kR, kUniform, Uniform{1}, "300") != nullptr && term_make(t, 2, kR, kDirac, Dirac{1, 1, 1}, "00") != nullptr);
    need(pose(*c, wave(2, kDirac, Dirac{0, 10, 1})));
    start(*c, 0, term(2, kGauss, bell(1, kInf, kInf, 1.5, 0, 0, 0), "00"), nullptr);
    holds("no refusal: a particle without mass", advance(*c, &zero, 1, 0, 1e-3, 10));
    need(pose(*c, term(2, kGauss, bell(1, kInf, kInf, 1, 0, 0, 0), "00", 0, 0, 0, {0.0, 1.0})));
    holds("no refusal: a field that makes the norm grow", advance(*c, &zero, 1, 0, 1e-3, 10) && measure(*c, kOne, 0, 0, 0).re > 1.0);
    static const double when[2] = {0, 0.1}, what[2] = {1, 2};
    Term late = term(2, kUniform, Uniform{1}, "00");
    late.law[late.laws++] = {0, 2, when, what};
    need(pose(*c, late));
    holds("a law whose numbers end before the run does", advance(*c, &zero, 1, 0, 1e-3, 100) && !advance(*c, &zero, 1, 100, 1e-3, 1));
    holds("the same law asked at a moment that it has, and at one that it has not", std::isfinite(measure(*c, op(late), 0, 0, 0.05).re) && !std::isfinite(measure(*c, op(late), 0, 0, 0.2).re));
    need(pose(*c, term(2, kGauss, bell(1, kInf, kInf, 0, 0, 0, 0), "00")));
    holds("a field that is no number: a width of zero", !advance(*c, &zero, 1, 0, 1e-3, 1) && refusal(*c) != nullptr);
    core_free(c);

    c = make({{1, 1, 64}, {1, 1, 20}, 2, 2, 0.7});
    need(pose(*c, wave(2, kDirac, Dirac{1, 10, 0.7})));
    const Term flat = term(2, kUniform, Uniform{3}, "00");
    need(pose(*c, flat));
    start(*c, 0, flat, nullptr);  // at rest in a uniform field: a level of the energy 3
    const cplx e{3.0, 0.0};
    below("a level, hbar = 0.7: the residual", claim(*c, 0, 1, &zero, &kUnit, &e, 0.0), 1e-13);
    const cplx half{0.5, 0.0}, less{1.5, 0.0};
    below("the same with half the length", claim(*c, 0, 1, &zero, &half, &less, 0.0), 1e-13);
    const cplx far{5.0, 0.0}, near_it{2.5, 0.0};
    below("two away from the level, whatever the length: the residual less 2", std::fabs(claim(*c, 0, 1, &zero, &kUnit, &far, 0.0) - 2.0) + std::fabs(claim(*c, 0, 1, &zero, &half, &near_it, 0.0) - 2.0), 1e-13);
    const int one = 1;
    holds("a claim that is no state", !std::isfinite(claim(*c, 1, 1, &one, &kUnit, &e, 0.0)));
    const double E = measure(*c, hamiltonian(*c, 0), 0, 0, 0).re;
    Term twice = flat;
    twice.law[0] = twice.law[1] = {0, 2, when, what}, twice.laws = 2;
    holds("two laws on one parameter, and the term is not kept", pose(*c, twice) != nullptr && measure(*c, hamiltonian(*c, 0), 0, 0, 0).re == E);
    holds("a step whose parts add up to one half", pose_step(*c, {1, {0.5}, {0.25, 0.25}}) != nullptr && pose_step(*c, kBM4) == nullptr);
    bool all = true;
    twice.laws = 1;
    need(pose(*c, twice));
    for (long n = 1; n < 1000; ++n) all = all && advance(*c, &zero, 1, n - 1, 0.1 / static_cast<double>(n), 1);
    holds("a law that ends with the run, whatever the number of steps", all);
    Core* bad = make({{8}, {8}, 0, 1, 1.0});
    bad->psi[3].re = NAN;
    holds("a number that is none comes with a reason", !std::isfinite(measure(*bad, kOne, 0, 0, 0.0).re) && refusal(*bad) != nullptr);
    core_free(bad);
    c->psi[70].re = NAN;
    holds("a wave function that is no number: a sum, a step, and the run is over", !apply(*c, 1, kUnit, kUnit, kOne, 0, 0.0) && !advance(*c, &zero, 1, 0, 1e-3, 1) && !apply(*c, 1, kZero, kUnit, kOne, 1, 0.0));
    core_free(c);
}

const struct {
    const char* name;
    void (*run)();
} kChecks[] = {{"factor", test_factor}, {"series", test_series}, {"catch", test_catch}, {"norm", test_norm}, {"barrier", test_barrier}, {"klein", test_klein}, {"well", test_well},
               {"parts", test_parts}, {"moving", test_moving}, {"turned", test_turned}, {"pair", test_pair}, {"order", test_order}, {"level", test_level}, {"chain", test_chain}, {"units", test_units}, {"clocks", test_clocks},
               {"named", test_named}, {"free", test_free}, {"threads", test_threads}, {"asked", test_asked}, {"doors", test_doors}};

}  // namespace

int main(int argc, char** argv) {
    bool any = false;
    for (const auto& p : kChecks)
        if (argc < 2 || std::strcmp(argv[1], p.name) == 0) any = true, p.run();
    return any && g_failed == 0 ? 0 : 1;
}
