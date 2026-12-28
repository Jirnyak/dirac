// Checks of the kernel (kernel/) against what shares no line with it: the core in src/, products of Pauli matrices in
// extended precision, a dense diagonalisation, exact laws. One word on the command line picks a part. Every line
// prints the measured number beside its limit; where a limit is not obvious, its reason stands above it.

#include "../kernel/programs/level.hpp"  // before the core: a program that touched more than the doors would not compile
#include "../kernel/core.cpp"
#include "../kernel/functions/dirac.hpp"
#include "../kernel/functions/shapes.hpp"

#include "packets.hpp"
#include "params.hpp"
#include "potentials.hpp"
#include "run.hpp"

#include <algorithm>
#include <complex>
#include <cstdio>

using namespace kernel;
typedef std::complex<long double> wide;

namespace {

constexpr double kInf = INFINITY;
constexpr double kC = 137.035999177;
const cplx kZero{0.0, 0.0}, kUnit{1.0, 0.0};
int g_failed = 0;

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
Term term(int p, const Function& f, const M& par, const char* on = "", double x = 0, double y = 0, double z = 0, cplx by = kUnit) {
    Term t;
    need(term_make(t, p, f, par, on));
    t.centre[0] = x, t.centre[1] = y, t.centre[2] = z;
    for (int q = 0; q < t.rows; ++q) t.on[q] = by * t.on[q];
    return t;
}
Operator in_r(const Term& t) { return {1, {{&t, nullptr}}}; }
Operator in_k(const Term& t) { return {1, {{nullptr, &t}}}; }

// psi_n = the packet, turned by the basis if there is one, of norm one.
void start(Core& c, int n, const Term& packet, const Term* basis) {
    if (!apply(c, n, kZero, kUnit, in_r(packet), kConstant, 0.0)) need(refusal(c));
    if (basis != nullptr && !apply(c, n, kZero, kUnit, in_k(*basis), n, 0.0)) need(refusal(c));
    if (!apply(c, n, {1.0 / std::sqrt(measure(c, kOne, n, n, 0.0).re), 0.0}, kZero, kOne, n, 0.0)) need(refusal(c));
}
void go(Core& c, double t, double dt, long n) {
    const int f = 0;
    if (!advance(c, &f, 1, t, dt, n)) need(refusal(c));
}

// ------------------------------------------------------------- the factor

// The entry (i, j) of row a, as the product of the entries of its Pauli matrices.
wide entry(int p, int a, int i, int j) {
    static const wide s[4][2][2] = {{{1, 0}, {0, 1}}, {{0, 1}, {1, 0}}, {{0, wide(0, -1)}, {wide(0, 1), 0}}, {{1, 0}, {0, -1}}};
    wide z = 1;
    for (int b = 0; b < p; ++b) z *= s[a >> (2 * b) & 3][i >> b & 1][j >> b & 1];
    return z;
}
// v <- e^{-i M tau} v by Taylor's series in extended precision, the time cut into short pieces.
void reference(int D, const wide* M, double tau, wide* v) {
    long double most = 0;
    for (int i = 0; i < D * D; ++i) most = std::max(most, std::abs(M[i]));
    const int pieces = 1 + static_cast<int>(4 * most * D * std::fabs(static_cast<long double>(tau)));
    for (int q = 0; q < pieces; ++q) {
        wide now[kMaxD], next[kMaxD];
        std::copy(v, v + D, now);
        for (int k = 1; k < 26; ++k) {
            for (int i = 0; i < D; ++i) {
                next[i] = 0;
                for (int j = 0; j < D; ++j) next[i] += M[i * D + j] * now[j];
                next[i] *= wide(0, -static_cast<long double>(tau) / pieces / k);
            }
            for (int i = 0; i < D; ++i) v[i] += now[i] = next[i];
        }
    }
}
// The limit: a sum of rounded terms of the size of the result, with an angle rounded once, is right to a few roundings
// times (1 + angle).
void test_factor() {
    std::printf("the factor against Taylor's series in extended precision, all 4^p rows, random\n");
    static Rows c;
    static Matrix m;
    for (int p = 0; p <= 3; ++p) {
        const int D = 1 << p, Q = D * D;
        Used all{};
        for (int a = 0; a < Q; ++a) all.row[all.n++] = a;
        for (int loss = 0; loss < 2; ++loss) {
            double worst = 0.0;
            for (const double most : {1e-12, 1e-3, 0.1, 1.0, 30.0}) {
                Spinor z{};
                for (int e = 0; e < kBlock; ++e) {
                    for (int a = 0; a < Q; ++a) c.re[a][e] = most * rnd() / D, c.im[a][e] = loss ? 0.1 * most * rnd() / D : 0.0;
                    for (int a = 0; a < D; ++a) z.re[a][e] = rnd(), z.im[a][e] = rnd();
                }
                const Spinor before = z;
                const double tau = 0.7;
                matrix_of(p, all, 1, c, m);
                const double reach = matrix_reach(p, m);
                Series s{};
                if (!series_make(s, reach * tau)) need("out of memory");
                factor_block(p, all, c, s, tau, 0.0, z);
                series_free(s);
                for (int e = 0; e < kBlock; ++e) {
                    wide M[kMaxD * kMaxD] = {}, v[kMaxD];
                    long double off = 0, len = 0;
                    for (int a = 0; a < Q; ++a)
                        for (int i = 0; i < D; ++i)
                            for (int j = 0; j < D; ++j) M[i * D + j] += entry(p, a, i, j) * wide(c.re[a][e], c.im[a][e]);
                    for (int i = 0; i < D; ++i) v[i] = wide(before.re[i][e], before.im[i][e]);
                    reference(D, M, tau, v);
                    for (int i = 0; i < D; ++i) off += std::norm(v[i] - wide(z.re[i][e], z.im[i][e])), len += std::norm(v[i]);
                    worst = std::max(worst, static_cast<double>(std::sqrt(off / len)) / (0x1p-53 * (1.0 + (reach + std::fabs(c.re[0][e])) * tau)));
                }
            }
            char name[96];
            std::snprintf(name, sizeof name, "p = %d%s: worst error, in roundings times (1 + angle)", p, loss ? ", complex rows" : "");
            below(name, worst, 10.0);
        }
    }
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
        go(c, static_cast<double>(q) * dt, dt, 1);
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
    const Gauss still{1, kInf, kInf, 1.5, 0, 0, 0};
    for (int lossy = 0; lossy < 2; ++lossy) {
        Core* c = make({{1, 1, 64}, {1, 1, 20}, 0, 1, 1.0});
        need(pose_kinetic(*c, 0, term(0, kSquare, Square{1.0 / (2.0 * 1836.15)})));
        if (lossy) need(pose_field(*c, term(0, kUniform, Uniform{1e-8}, "", 0, 0, 0, {0.0, -1.0})));
        start(*c, 0, term(0, kGauss, still), nullptr);
        drift(lossy ? "the same, losing 1e-8 (src/: +86 standard errors)" : "a heavy particle without spin, at rest", *c, lossy ? 1e-3 : 3e-7,
              40000, lossy ? 2e-11 : 0.0);
        core_free(c);
    }
    const Term basis = term(2, kFreeSolutions, FreeSolutions{1, 10, 1});
    for (int kind = 0; kind < 3; ++kind) {
        Core* c = make({{1, 1, 64}, {1, 1, 20}, 2, 1, 1.0});
        need(pose_kinetic(*c, 0, term(2, kDirac, Dirac{1, 10, 1})));
        if (kind == 1) need(pose_field(*c, term(2, kGauss, Gauss{0.3, kInf, kInf, 1.5, 0, 0, 0}, "00 01 02 03 10 11 12 13 20 21 22 23 30 31 32 33")));
        if (kind == 2) need(pose_field(*c, term(2, kUniform, Uniform{2000.0}, "30")));  // every point at the end of the series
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
    need(pose_kinetic(*c, 0, term(2, kDirac, d)));
    for (int f = 0; f < k.fields; ++f) need(pose_field(*c, k.field[f]));
    const Term basis = term(2, kFreeSolutions, FreeSolutions{d.m, d.c, d.hbar});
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
    go(*c, 0.0, old.dt, old.steps);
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
                 {1, kInf, kInf, 1.5 * kRoot2, 0, 0, 1}, "00", {0, 0, -10}, 1, {term(2, kGauss, Gauss{0.6, kInf, kInf, 1.5, 0, 0, 0}, "00")}});
}
void test_klein() {  // the edge twice as wide as in klein.cfg, or the shortest wave is not empty
    against_src({"klein.cfg", {{"n", "1 1 8192"}, {"L", "1 1 8"}, {"r0", "0 0 -1.5"}, {"k0", "0 0 137.035999177"}, {"basis", "energy"},
                 {"packet", "gauss wz=0.2"}, {"pot", "slab height=60000 w=0.004 axis=z s0=1.75 len=3.5"}, {"span", "0.0005"}, {"rows", "2"}},
                 {1, kInf, kInf, 0.2 * kRoot2, 0, 0, kC}, "00", {0, 0, -1.5}, 1, {term(2, kSlab, Slab{60000, 0.004, 3.5, 0, 0, 1}, "00", 0, 0, 1.75)}});
}
void test_well() {
    against_src({"well.cfg on a finer grid, spin down", {{"n", "128 128 1"}, {"L", "32 32 1"}, {"c", "10"}, {"r0", "-3 0 0"}, {"k0", "2 0 0"}, {"basis", "energy"},
                 {"spinor", "0 1 0 0"}, {"packet", "gauss wx=1.5 wy=1.5"}, {"pot", "gauss height=-0.1 w=1.5"}, {"span", "0.5"}, {"rows", "1"}},
                 {1, 1.5 * kRoot2, 1.5 * kRoot2, kInf, 2, 0, 0}, "01", {-3, 0, 0}, 1, {term(2, kGauss, Gauss{-0.1, 1.5, 1.5, kInf, 0, 0, 0}, "00")}});
}
void test_parts() {  // the product of packet and well is narrower than either, and has to be resolved too
    against_src({"three dimensions, V, S and an absorber", {{"n", "64 64 64"}, {"L", "16 16 16"}, {"c", "10"}, {"r0", "1 0 0"}, {"k0", "0 0.3 1"}, {"basis", "energy"},
                 {"packet", "gauss wx=0.7 wy=0.7 wz=0.7"}, {"pot", "gauss height=-3 w=1 x0=1"}, {"scalar", "gauss height=0.5 w=1"},
                 {"absorb", "gauss height=1 w=1 z0=4"}, {"span", "0.008"}, {"rows", "1"}},
                 {1, 0.7 * kRoot2, 0.7 * kRoot2, 0.7 * kRoot2, 0, 0.3, 1}, "00", {1, 0, 0}, 3,
                 {term(2, kGauss, Gauss{-3, 1, 1, 1, 0, 0, 0}, "00", 1), term(2, kGauss, Gauss{0.5, 1, 1, 1, 0, 0, 0}, "30"),
                  term(2, kGauss, Gauss{1, 1, 1, 1, 0, 0, 0}, "00", 0, 0, 4, {0.0, -1.0})}});
}
void test_moving() {
    static const double t[4] = {-0.1, 0.2, 0.3, 0.6}, z[4] = {3.2, 2.6, 2.4, 1.8};
    Term hill = term(2, kGauss, Gauss{1, kInf, kInf, 1, 0, 0, 0}, "00", 0, 0, 3);
    hill.law[hill.laws++] = {kMaxPar + 2, 4, t, z};
    against_src({"a hill that moves by a law of numbers", {{"n", "1 1 256"}, {"L", "1 1 40"}, {"c", "10"}, {"k0", "0 0 1"}, {"basis", "energy"}, {"packet", "gauss wz=1.5"},
                 {"pot", "gauss height=1 w=1 z0=3"}, {"vary", "z0 line rate=-2"}, {"span", "0.5"}, {"rows", "5"}},
                 {1, kInf, kInf, 1.5 * kRoot2, 0, 0, 1}, "00", {0, 0, 0}, 1, {hill}});
}

// One problem and the same one turned, x -> y -> z -> x, the spin with it. The axes differ in points, length, width and
// wave number, and the field stands on a scalar, a vector, a spin and an electric row: a direction written into the core
// anywhere would part the two. The limit is that of two runs that differ by rounding.
void test_turned() {
    std::printf("a problem turned about the diagonal of the box gives the run turned\n");
    const Gauss hill{1, 1.1, 1.4, 2.0, 0, 0, 0}, pack{1, 1.2, 1.5, 2.2, 0.4, -0.7, 1.1};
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
            const double w[3] = {g.wx, g.wy, g.wz}, q[3] = {g.kx, g.ky, g.kz};
            return Gauss{g.height, shift(w, 0), shift(w, 1), shift(w, 2), shift(q, 0), shift(q, 1), shift(q, 2)};
        };
        Box box{{}, {}, 2, 1, 1.0};
        for (int d = 0; d < 3; ++d) box.n[(d + k) % 3] = n[d], box.L[(d + k) % 3] = L[d];
        c[k] = make(box);
        need(pose_kinetic(*c[k], 0, term(2, kDirac, Dirac{1, 5, 1})));
        Term V = term(2, kGauss, turned(hill), k == 0 ? "00 30 11 02 23" : "00 30 12 03 21", shift(at, 0), shift(at, 1), shift(at, 2));
        for (int q = 0; q < V.rows; ++q) V.on[q] = {by[q], 0.0};
        need(pose_field(*c[k], V));
        start(*c[k], 0, term(2, kGauss, turned(pack), "00"), nullptr);
    }
    if (!apply(*c[1], 0, kZero, kUnit, in_r(turn), 0, 0.0)) need(refusal(*c[1]));  // the spin of the start
    if (!advance(*c[0], &f, 1, 0.0, 0.01, 40) || !advance(*c[1], &f, 1, 0.0, 0.01, 40)) need("a refusal");
    if (!apply(*c[0], 0, kZero, kUnit, in_r(turn), 0, 0.0)) need(refusal(*c[0]));  // the spin of the end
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
        need(pose_kinetic(*one[q], 0, term(1, kPlanar, Planar{1, 3})));
        need(pose_field(*one[q], term(1, kPairWells, PairWells{h[q], 0, 1.2}, "0")));
        start(*one[q], 0, term(1, kPairPacket, PairPacket{0.9, k[q][0], k[q][1], 0, 0}, "0"), nullptr);
        go(*one[q], 0.0, 0.02, 8);
    }
    Core* two = make({{16, 32, 16, 32}, {10, 12, 10, 12}, 2, 1, 1.0});
    need(pose_kinetic(*two, 0, term(2, kPlanarPair, PlanarPair{1, 3})));
    need(pose_field(*two, term(2, kPairWells, PairWells{h[0], h[1], 1.2}, "00")));
    start(*two, 0, term(2, kPairPacket, PairPacket{0.9, k[0][0], k[0][1], k[1][0], k[1][1]}, "00"), nullptr);
    go(*two, 0.0, 0.02, 8);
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
    Term eps = term(2, kDirac, Dirac{1, 3, 1}), hill = term(2, kGauss, Gauss{1.5, kInf, kInf, 1.5, 0, 0, 0}, "00"), mass = term(2, kGauss, Gauss{0.8, kInf, kInf, 2, 0, 0, 0}, "30");
    eps.law[eps.laws++] = {kMaxPar + 2, kLaw, t, k};
    hill.law[hill.laws++] = {kMaxPar + 2, kLaw, t, a};
    mass.law[mass.laws++] = {3, kLaw, t, b};
    static cplx end[5][kSize];
    auto run = [&](const Table& table, long steps, cplx* out) {
        Core* c = make({{1, 1, 128}, {1, 1, 32}, 2, 1, 1.0});
        need(pose_step(*c, table)), need(pose_kinetic(*c, 0, eps)), need(pose_field(*c, hill)), need(pose_field(*c, mass));
        start(*c, 0, term(2, kGauss, Gauss{1, kInf, kInf, 2, 0, 0, 1}, "00"), nullptr);
        go(*c, 0.0, 2.0 / static_cast<double>(steps), steps);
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
    for (int n = 0; n < 5; ++n) need(pose_kinetic(*c, n, term(2, kDirac, Dirac{1, 10, 1})));
    need(pose_field(*c, term(2, kGauss, Gauss{-4, kInf, kInf, 1.5, 0, 0, 0}, "00")));
    const Term basis = term(2, kFreeSolutions, FreeSolutions{1, 10, 1});
    for (int q = 0; q < 2; ++q) {
        const int own[4] = {1, 2, 3, 4};
        double E, r;
        start(*c, 0, term(2, kGauss, Gauss{1, kInf, kInf, 1, 0, 0, 0.5}, "00"), &basis);
        if (!level(*c, 0, own, guess[q], 0.0, 3, 2000, &E, &r)) need(refusal(*c));
        std::printf("       E = %.9f, |H psi - E psi| = %.1e\n", E, r);
        below("the claim: the residual", r, 1e-9);
        below("E against the diagonalisation, known to six digits", E - dense[q], 1e-6);
    }
    core_free(c);
}

void test_named() {
    std::printf("a field acts on the functions it names\n");
    // Two functions, one drawn in and one pushed away by its field, both in a third that names nobody: the two runs apart.
    const Term eps = term(2, kDirac, Dirac{1, 10, 1}), pack = term(2, kGauss, Gauss{1, kInf, kInf, 1.5, 0, 0, 1}, "00");
    const Term own[2] = {term(2, kGauss, Gauss{-2, kInf, kInf, 1, 0, 0, 0}, "00"), term(2, kGauss, Gauss{2, kInf, kInf, 1, 0, 0, 0}, "00")};
    const Term common = term(2, kGauss, Gauss{0.5, kInf, kInf, 2, 0, 0, 0}, "30");
    const int both[2] = {0, 1}, none = 5;
    Core* c = make({{1, 1, 64}, {1, 1, 20}, 2, 2, 1.0});
    need(pose_field(*c, common));
    for (int n = 0; n < 2; ++n) need(pose_kinetic(*c, n, eps)), need(pose_field(*c, own[n], 1, &n)), start(*c, n, pack, nullptr);
    if (!advance(*c, both, 2, 0.0, 1e-3, 200)) need(refusal(*c));
    bool same = true;
    for (int n = 0; n < 2; ++n) {
        Core* one = make({{1, 1, 64}, {1, 1, 20}, 2, 1, 1.0});
        need(pose_kinetic(*one, 0, eps)), need(pose_field(*one, common)), need(pose_field(*one, own[n]));
        start(*one, 0, pack, nullptr);
        go(*one, 0.0, 1e-3, 200);
        same = same && std::memcmp(one->psi, function(*c, n), static_cast<std::size_t>(size(*c)) * sizeof(cplx)) == 0;
        core_free(one);
    }
    holds("two functions in one run are the two runs, bit for bit", same);
    holds("their fields do differ: <H> parts", std::fabs(measure(*c, hamiltonian(*c, 0), 0, 0, 0).re - measure(*c, hamiltonian(*c, 1), 1, 1, 0).re) > 0.1);
    holds("a function that is not there is refused", pose_field(*c, common, 1, &none) != nullptr);
    core_free(c);
}

void test_doors() {
    std::printf("the doors refuse what cannot be computed, with a reason, and nothing else\n");
    Core* c = make({{1, 1, 64}, {1, 1, 20}, 2, 2, 1.0});
    const int none = 2, zero = 0;
    const char* why;
    Term t;
    holds("a function that is not there", !advance(*c, &none, 1, 0, 1e-3, 1) && !apply(*c, kConstant, kUnit, kUnit, kOne, 0, 0) && !std::isfinite(measure(*c, kOne, 0, 2, 0).re));
    holds("a function without a kinetic operator", !advance(*c, &zero, 1, 0, 1e-3, 1));
    holds("a grid of 63 points", core_make({{1, 1, 63}, {1, 1, 20}, 2, 1, 1.0}, &why) == nullptr && why != nullptr);
    holds("a row of three digits for two matrices", term_make(t, 2, kUniform, Uniform{1}, "300") != nullptr && term_make(t, 2, kDirac, Dirac{1, 1, 1}, "00") != nullptr);
    need(pose_kinetic(*c, 0, term(2, kDirac, Dirac{0, 10, 1})));
    start(*c, 0, term(2, kGauss, Gauss{1, kInf, kInf, 1.5, 0, 0, 0}, "00"), nullptr);
    holds("no refusal: a particle without mass", advance(*c, &zero, 1, 0, 1e-3, 10));
    need(pose_field(*c, term(2, kGauss, Gauss{1, kInf, kInf, 1, 0, 0, 0}, "00", 0, 0, 0, {0.0, 1.0})));
    holds("no refusal: a field that makes the norm grow", advance(*c, &zero, 1, 0, 1e-3, 10) && measure(*c, kOne, 0, 0, 0).re > 1.0);
    static const double when[2] = {0, 0.1}, what[2] = {1, 2};
    Term late = term(2, kUniform, Uniform{1}, "00");
    late.law[late.laws++] = {0, 2, when, what};
    need(pose_field(*c, late));
    holds("a law whose numbers end before the run does", advance(*c, &zero, 1, 0, 1e-3, 100) && !advance(*c, &zero, 1, 0.1, 1e-3, 1));
    need(pose_field(*c, term(2, kGauss, Gauss{1, kInf, kInf, 0, 0, 0, 0}, "00")));
    holds("a field that is no number: a width of zero", !advance(*c, &zero, 1, 0, 1e-3, 1) && refusal(*c) != nullptr);
    core_free(c);
}

const struct {
    const char* name;
    void (*run)();
} kChecks[] = {{"factor", test_factor}, {"norm", test_norm}, {"barrier", test_barrier}, {"klein", test_klein}, {"well", test_well},
               {"parts", test_parts}, {"moving", test_moving}, {"turned", test_turned}, {"pair", test_pair}, {"order", test_order}, {"level", test_level}, {"named", test_named}, {"doors", test_doors}};

}  // namespace

int main(int argc, char** argv) {
    bool any = false;
    for (const auto& p : kChecks)
        if (argc < 2 || std::strcmp(argv[1], p.name) == 0) any = true, p.run();
    return any && g_failed == 0 ? 0 : 1;
}
