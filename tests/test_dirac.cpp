// Checks of the simulator against references that do not share its code:
// explicit 4x4 matrices, closed-form sums over the momentum distribution,
// a Taylor-series matrix exponential, and two integrators against each other.
// Every line prints the measured number next to its limit.

#include "core.hpp"
#include "fft.hpp"
#include "filter.hpp"
#include "packets.hpp"
#include "observe.hpp"
#include "params.hpp"
#include "potentials.hpp"
#include "rhs.hpp"
#include "rk4.hpp"
#include "run.hpp"
#include "split.hpp"

#include <complex>
#include <initializer_list>

using namespace dirac;
typedef std::complex<double> zc;

namespace {

int g_checks = 0;
int g_failed = 0;

void report(bool ok, const char* name, double value, const char* rel, double limit) {
    ++g_checks;
    if (!ok) ++g_failed;
    std::printf("  %s %-66s %+.6e %s %.3e\n", ok ? "ok  " : "FAIL", name, value, rel, limit);
}
void below(const char* name, double value, double limit) {
    report(std::isfinite(value) && std::fabs(value) < limit, name, value, "|.| <", limit);
}
void between(const char* name, double value, double lo, double hi) {
    report(std::isfinite(value) && value > lo && value < hi, name, value, "in", lo);
    std::printf("       %-66s %14s .. %.3e\n", "", "", hi);
}
void section(const char* title) { std::printf("\n%s\n", title); }

zc Z(cplx a) { return zc(a.re, a.im); }

double rnd() {  // deterministic numbers in (-1, 1)
    static unsigned long long s = 0x9E3779B97F4A7C15ULL;
    s = s * 6364136223846793005ULL + 1442695040888963407ULL;
    return static_cast<double>(s >> 11) / 4503599627370496.0 - 1.0;
}

void fill_random(const Grid& g, Field4& f) {
    for (int a = 0; a < 4; ++a)
        for (long i = 0; i < g.N; ++i) f.c[a][i] = cplx{rnd(), rnd()};
}

double l2_diff(const Grid& g, const Field4& a, const Field4& b) {
    double s = 0.0;
    for (int c = 0; c < 4; ++c)
        for (long i = 0; i < g.N; ++i) s += norm2(a.c[c][i] - b.c[c][i]);
    return std::sqrt(s * g.dV);
}

// ------------------------------------------------- reference 4x4 matrices

struct Mat4 {
    zc m[4][4];
};
Mat4 A[3], B, S[3], One;  // alpha_i, beta, Sigma_i, identity

void build_matrices() {
    const zc I(0.0, 1.0);
    const zc pauli[3][2][2] = {{{0.0, 1.0}, {1.0, 0.0}}, {{0.0, -I}, {I, 0.0}}, {{1.0, 0.0}, {0.0, -1.0}}};
    for (int d = 0; d < 3; ++d)
        for (int r = 0; r < 2; ++r)
            for (int c = 0; c < 2; ++c) {
                A[d].m[r][c + 2] = pauli[d][r][c];
                A[d].m[r + 2][c] = pauli[d][r][c];
                S[d].m[r][c] = pauli[d][r][c];
                S[d].m[r + 2][c + 2] = pauli[d][r][c];
            }
    for (int r = 0; r < 4; ++r) {
        One.m[r][r] = 1.0;
        B.m[r][r] = (r < 2) ? 1.0 : -1.0;
    }
}
Mat4 mul(const Mat4& a, const Mat4& b) {
    Mat4 r;
    for (int i = 0; i < 4; ++i)
        for (int j = 0; j < 4; ++j)
            for (int k = 0; k < 4; ++k) r.m[i][j] += a.m[i][k] * b.m[k][j];
    return r;
}
// largest entry of  a b + b a - 2 s 1
double anticommutator_defect(const Mat4& a, const Mat4& b, double s) {
    const Mat4 ab = mul(a, b), ba = mul(b, a);
    double worst = 0.0;
    for (int i = 0; i < 4; ++i)
        for (int j = 0; j < 4; ++j)
            worst = std::fmax(worst, std::abs(ab.m[i][j] + ba.m[i][j] - 2.0 * s * One.m[i][j]));
    return worst;
}
void apply(const Mat4& M, const zc in[4], zc out[4]) {
    for (int i = 0; i < 4; ++i) {
        out[i] = 0.0;
        for (int k = 0; k < 4; ++k) out[i] += M.m[i][k] * in[k];
    }
}
zc expect(const Mat4& M, const zc psi[4]) {
    zc t[4];
    apply(M, psi, t);
    zc s = 0.0;
    for (int i = 0; i < 4; ++i) s += std::conj(psi[i]) * t[i];
    return s;
}

// Textbook difference quotients, written independently of stencil_make().
zc ref_derivative(const Grid& g, const cplx* f, const int j[3], int ax, int order) {
    auto at = [&](int s) {
        int k[3] = {j[0], j[1], j[2]};
        k[ax] = ((k[ax] + s) % g.n[ax] + g.n[ax]) % g.n[ax];
        return Z(f[k[0] + g.stride[1] * k[1] + g.stride[2] * k[2]]);
    };
    const double h = g.h[ax];
    if (order == 2) return (at(1) - at(-1)) / (2.0 * h);
    if (order == 4) return (-at(2) + 8.0 * at(1) - 8.0 * at(-1) + at(-2)) / (12.0 * h);
    return (at(3) - 9.0 * at(2) + 45.0 * at(1) - 45.0 * at(-1) + 9.0 * at(-2) - at(-3)) / (60.0 * h);
}

// c hbar k at a Fourier index, written independently of kinetic_vector().
void ref_q(const Grid& g, const Params& p, const int j[3], double q[3]) {
    for (int d = 0; d < 3; ++d) {
        int mode = (j[d] <= g.n[d] / 2) ? j[d] : j[d] - g.n[d];
        if (g.n[d] > 1 && 2 * j[d] == g.n[d]) mode = 0;
        q[d] = (g.n[d] > 1) ? p.c * p.hbar * 2.0 * kPi * mode / g.L[d] : 0.0;
    }
}

// Average of fn(q, E) over the momentum distribution of psi.
template <class F>
double k_average(const Grid& g, const Params& p, const Fft& fft, const Field4& psi, Field4& work, F fn) {
    field4_copy(g.N, psi, work);
    fft_field4(g, fft, work, false);
    const double mc2 = rest_energy(p);
    double num = 0.0, den = 0.0;
    for (int iz = 0; iz < g.n[2]; ++iz)
        for (int iy = 0; iy < g.n[1]; ++iy)
            for (int ix = 0; ix < g.n[0]; ++ix) {
                const long i = ix + g.stride[1] * iy + g.stride[2] * iz;
                const int j[3] = {ix, iy, iz};
                double q[3];
                ref_q(g, p, j, q);
                const double E = std::sqrt(q[0] * q[0] + q[1] * q[1] + q[2] * q[2] + mc2 * mc2);
                const double w = norm2(work.c[0][i]) + norm2(work.c[1][i]) + norm2(work.c[2][i]) + norm2(work.c[3][i]);
                num += w * fn(q, E);
                den += w;
            }
    return num / den;
}

struct Sim {  // everything one run needs, allocated once
    Grid g;
    Params p;
    Fft fft;
    Field4 psi, work;
    Rk4Work rk;
    double* V;
};
Sim sim_make(int nx, int ny, int nz, double Lx, double Ly, double Lz, Params p) {
    const int n[3] = {nx, ny, nz};
    const double L[3] = {Lx, Ly, Lz};
    Sim s{};
    s.g = grid_make(n, L);
    s.p = p;
    s.fft = fft_alloc(s.g);
    s.psi = field4_alloc(s.g.N);
    s.work = field4_alloc(s.g.N);
    s.rk = rk4_alloc(s.g.N);
    s.V = static_cast<double*>(std::calloc(static_cast<std::size_t>(s.g.N), sizeof(double)));
    return s;
}
void sim_free(Sim& s) {
    std::free(s.V);
    rk4_free(s.rk);
    field4_free(s.work);
    field4_free(s.psi);
    fft_free(s.fft);
}
// energy counted from m c^2: exact kinetic part plus <V>
double energy(Sim& s) {
    return observe_k(s.g, s.p, s.fft, s.psi, s.work).kinetic + observe(s.g, s.V, s.psi).potential;
}

const Params kReal = {1.0, 1.0, kSpeedOfLightAu};

// The engine refuses with a reason; a test has no use for a refusal and stops.
Packet packet_make(const char* name) {
    const Envelope* shape = envelope_find(name);
    if (shape == nullptr) {
        std::printf("test: unknown packet shape '%s'\n", name);
        std::exit(1);
    }
    return packet_of(shape);
}
void packet_init(const Grid& g, const Params& p, const Fft& fft, const Packet& pk, Field4& psi) {
    const char* why = packet_fill(g, p, fft, &pk, 1, psi);
    if (why != nullptr) {
        std::printf("test: packet '%s': %s\n", pk.shape->name, why);
        std::exit(1);
    }
}
// Exact evolution over any time t when V = 0: one kinetic step of length t.
void free_propagate(const Grid& g, const Params& p, const Fft& fft, double t, Field4& psi) {
    fft_field4(g, fft, psi, false);
    kinetic_step(g, p, t, psi);
    fft_field4(g, fft, psi, true);
}
// The weight of the negative-energy solutions alone.
double negative_energy_weight(const Grid& g, const Params& p, const Fft& fft, const Field4& psi, Field4& work) {
    return observe_k(g, p, fft, psi, work).p_minus;
}

// The finite-difference equations that the RK4 path integrates, solved exactly
// in time. A stencil turns a plane wave exp(ikx) into i * symbol(k) times
// itself, so those equations are diagonal in k like the exact ones, with the
// symbol in place of k:
//
//   f(k) -> e^{-i (K - m c^2) t / hbar} f(k),   K = c hbar alpha.symbol + beta m c^2,
//   e^{-i K t / hbar} = cos(E t / hbar) - i sin(E t / hbar) K / E.
//
// Written here with plain cos and sin, apart from the kernel of the engine:
// it is what RK4 is measured against, and the engine has no use for it.
void fd_k_step(const Grid& g, const Params& p, const Stencil& st, double t, Field4& f) {
    const double mc2 = rest_energy(p);
    const cplx phase = expi(mc2 * t / p.hbar);
    for (int iz = 0; iz < g.n[2]; ++iz)
        for (int iy = 0; iy < g.n[1]; ++iy)
            for (int ix = 0; ix < g.n[0]; ++ix) {
                const long i = ix + g.stride[1] * iy + g.stride[2] * iz;
                const int j[3] = {ix, iy, iz};
                double q[3];
                for (int d = 0; d < 3; ++d) q[d] = p.c * p.hbar * stencil_symbol(st, wavenumber(g, d, j[d]), g.h[d]);
                const double E = std::sqrt(q[0] * q[0] + q[1] * q[1] + q[2] * q[2] + mc2 * mc2);
                const double cs = std::cos(E * t / p.hbar);
                const double sn = std::sin(E * t / p.hbar) / E;
                const cplx a = f.c[0][i], b = f.c[1][i], u = f.c[2][i], v = f.c[3][i];
                cplx su, sv, sa, sb;
                sigma_dot(q, u, v, su, sv);  // (sigma.q) lower
                sigma_dot(q, a, b, sa, sb);  // (sigma.q) upper
                const cplx K[4] = {mc2 * a + su, mc2 * b + sv, sa - mc2 * u, sb - mc2 * v};
                const cplx in[4] = {a, b, u, v};
                for (int n = 0; n < 4; ++n) {
                    f.c[n][i] = phase * cplx{cs * in[n].re + sn * K[n].im, cs * in[n].im - sn * K[n].re};
                }
            }
}
// For V = 0, over any time t.
void fd_propagate(const Grid& g, const Params& p, const Fft& fft, const Stencil& st, double t, Field4& psi) {
    fft_field4(g, fft, psi, false);
    fd_k_step(g, p, st, t, psi);
    fft_field4(g, fft, psi, true);
}
// With a potential: one step of the split operator on those equations.
void fd_split_step(const Grid& g, const Params& p, const Fft& fft, const Stencil& st, const double* V, Field4& psi, double dt) {
    potential_phase(g.N, p, V, 0.5 * dt, psi);
    fd_propagate(g, p, fft, st, dt, psi);
    potential_phase(g.N, p, V, 0.5 * dt, psi);
}
// A configuration as config_write writes it, in a string (empty if it cannot be had).
void config_text(const Config& c, char* out, std::size_t cap) {
    out[0] = '\0';
    std::FILE* f = std::tmpfile();
    if (f == nullptr) return;
    config_write(f, c, "");
    std::rewind(f);
    out[std::fread(out, 1, cap - 1, f)] = '\0';
    std::fclose(f);
}
PotTerm pot_term(const char* name) {
    const PotShape* shape = shape_find(name);
    if (shape == nullptr) {
        std::printf("test: unknown potential shape '%s'\n", name);
        std::exit(1);
    }
    return pot_term_of(shape);
}
void potential_init(const Grid& g, const PotTerm& t, double* V) {
    const char* why = potential_add(g, t, 0.0, V);
    if (why != nullptr) {
        std::printf("test: potential '%s': %s\n", t.shape->name, why);
        std::exit(1);
    }
}

// A potential term built by name, the way the command line builds it.
struct KV {
    const char* key;
    double value;
};
PotTerm term(const char* shape, std::initializer_list<KV> kv) {
    PotTerm t = pot_term(shape);
    for (const KV& e : kv) {
        if (!pot_set(t, e.key, e.value)) {
            std::printf("test: shape %s has no parameter %s\n", shape, e.key);
            std::exit(1);
        }
    }
    return t;
}

// The spinor of a spin pointing along `dir` (any length): the first two
// amplitudes are (cos(theta/2), sin(theta/2) e^{i phi}), the last two are zero.
void point_spin(Packet& pk, const double (&dir)[3]) {
    const double len = std::sqrt(dir[0] * dir[0] + dir[1] * dir[1] + dir[2] * dir[2]);
    const double theta = std::acos(dir[2] / len), phi = std::atan2(dir[1], dir[0]);
    pk.spinor[0] = cplx{std::cos(0.5 * theta), 0.0};
    pk.spinor[1] = std::sin(0.5 * theta) * expi(phi);
    pk.spinor[2] = pk.spinor[3] = cplx{0.0, 0.0};
}

// Packets built by shape, the way a config file builds them. `positive`: the
// amplitudes are those of the free solutions (basis = energy), otherwise the
// components themselves.
Packet gauss(const double (&r0)[3], const double (&sigma)[3], const double (&k0)[3], const double (&spin)[3],
             bool positive) {
    Packet pk = packet_make("gauss");
    for (int d = 0; d < 3; ++d) {
        pk.p[d] = sigma[d];
        pk.r0[d] = r0[d];
        pk.k0[d] = k0[d];
    }
    point_spin(pk, spin);
    pk.basis = positive ? kEnergy : kComponents;
    return pk;
}
Packet ring(double s, int M, const double (&spin)[3], bool positive) {
    Packet pk = packet_make("ring");
    packet_set(pk, "s", s);
    packet_set(pk, "M", M);
    point_spin(pk, spin);
    pk.basis = positive ? kEnergy : kComponents;
    return pk;
}

// ================================================================ algebra

void test_algebra() {
    section("1. Algebra: the hand-written kernels against explicit 4x4 matrices");
    build_matrices();

    double worst = 0.0;
    for (int i = 0; i < 3; ++i) {
        for (int j = 0; j < 3; ++j) worst = std::fmax(worst, anticommutator_defect(A[i], A[j], i == j ? 1.0 : 0.0));
        worst = std::fmax(worst, anticommutator_defect(A[i], B, 0.0));
    }
    worst = std::fmax(worst, anticommutator_defect(B, B, 1.0));
    below("reference alpha, beta obey the Clifford relations", worst, 1e-15);

    // local densities
    worst = 0.0;
    for (int trial = 0; trial < 200; ++trial) {
        cplx s[4];
        zc z[4];
        for (int a = 0; a < 4; ++a) {
            s[a] = cplx{rnd(), rnd()};
            z[a] = Z(s[a]);
        }
        const Local q = local_densities(s[0], s[1], s[2], s[3]);
        worst = std::fmax(worst, std::abs(q.rho - expect(One, z)));
        for (int d = 0; d < 3; ++d) {
            worst = std::fmax(worst, std::abs(q.j[d] - expect(A[d], z)));
            worst = std::fmax(worst, std::abs(q.s[d] - expect(S[d], z)));
        }
    }
    below("rho, current, spin density = Psi^+ M Psi", worst, 1e-13);

    // right-hand side on a random 3D field with a random potential
    Sim s = sim_make(8, 16, 8, 5.0, 9.0, 7.0, Params{0.7, 1.3, 3.0});
    Field4 out = field4_alloc(s.g.N);
    fill_random(s.g, s.psi);
    for (long i = 0; i < s.g.N; ++i) s.V[i] = 2.0 * rnd();
    const double mc2 = rest_energy(s.p);
    for (int order = 2; order <= 6; order += 2) {
        dirac_rhs(s.g, s.p, stencil_make(order), s.V, s.psi, out);
        worst = 0.0;
        for (int iz = 0; iz < s.g.n[2]; ++iz)
            for (int iy = 0; iy < s.g.n[1]; ++iy)
                for (int ix = 0; ix < s.g.n[0]; ++ix) {
                    const long i = ix + s.g.stride[1] * iy + s.g.stride[2] * iz;
                    const int j[3] = {ix, iy, iz};
                    zc psi[4], ref[4], t[4];
                    for (int a = 0; a < 4; ++a) psi[a] = Z(s.psi.c[a][i]);
                    apply(B, psi, t);  // (V + (beta - 1) m c^2) psi
                    for (int a = 0; a < 4; ++a)
                        ref[a] = -zc(0.0, 1.0) / s.p.hbar * (s.V[i] * psi[a] + mc2 * (t[a] - psi[a]));
                    for (int d = 0; d < 3; ++d) {
                        zc grad[4];
                        for (int a = 0; a < 4; ++a) grad[a] = ref_derivative(s.g, s.psi.c[a], j, d, order);
                        apply(A[d], grad, t);
                        for (int a = 0; a < 4; ++a) ref[a] -= s.p.c * t[a];
                    }
                    for (int a = 0; a < 4; ++a) worst = std::fmax(worst, std::abs(Z(out.c[a][i]) - ref[a]));
                }
        char name[96];
        std::snprintf(name, sizeof name, "dirac_rhs = -c alpha.grad - (i/hbar)(V + (beta-1)mc^2), order %d", order);
        below(name, worst, 1e-11);
    }

    // free propagator against a Taylor series of exp(-i (K - mc^2) t / hbar)
    fill_random(s.g, s.psi);
    field4_copy(s.g.N, s.psi, out);
    const double t = 0.05;
    free_k_step(s.g, s.p, t, out);
    worst = 0.0;
    for (int iz = 0; iz < s.g.n[2]; ++iz)
        for (int iy = 0; iy < s.g.n[1]; ++iy)
            for (int ix = 0; ix < s.g.n[0]; ++ix) {
                const long i = ix + s.g.stride[1] * iy + s.g.stride[2] * iz;
                const int j[3] = {ix, iy, iz};
                double q[3];
                ref_q(s.g, s.p, j, q);
                Mat4 K;
                for (int r = 0; r < 4; ++r)
                    for (int c = 0; c < 4; ++c)
                        K.m[r][c] = q[0] * A[0].m[r][c] + q[1] * A[1].m[r][c] + q[2] * A[2].m[r][c]
                                    + mc2 * (B.m[r][c] - One.m[r][c]);
                zc term[4], sum[4], tmp[4];
                for (int a = 0; a < 4; ++a) sum[a] = term[a] = Z(s.psi.c[a][i]);
                for (int n = 1; n < 80; ++n) {
                    apply(K, term, tmp);
                    for (int a = 0; a < 4; ++a) {
                        term[a] = tmp[a] * zc(0.0, -t / s.p.hbar) / static_cast<double>(n);
                        sum[a] += term[a];
                    }
                }
                for (int a = 0; a < 4; ++a) worst = std::fmax(worst, std::abs(Z(out.c[a][i]) - sum[a]));
            }
    below("free_k_step = exp(-i (c hbar alpha.k + (beta-1)mc^2) t/hbar)", worst, 1e-12);

    field4_free(out);
    sim_free(s);
}

// ============================================================ stencil, FFT

void test_discretisation() {
    section("2. Discretisation: stencil accuracy and Fourier conventions");
    for (int order = 2; order <= 6; order += 2) {
        const Stencil st = stencil_make(order);
        const double e1 = std::fabs(stencil_symbol(st, 1.0, 0.2) - 1.0);
        const double e2 = std::fabs(stencil_symbol(st, 1.0, 0.1) - 1.0);
        char name[96];
        std::snprintf(name, sizeof name, "order-%d stencil: error falls by 2^%d when h halves", order, order);
        const double expect_ratio = std::pow(2.0, order);
        between(name, e1 / e2, 0.93 * expect_ratio, 1.03 * expect_ratio);
    }

    // a single plane wave must land on its own Fourier index
    Sim s = sim_make(8, 16, 8, 3.0, 4.0, 5.0, kReal);
    const int mode[3] = {2, 5, 7};  // 7 is -1 on an 8-point axis
    for (int iz = 0; iz < 8; ++iz)
        for (int iy = 0; iy < 16; ++iy)
            for (int ix = 0; ix < 8; ++ix) {
                const double ph = 2.0 * kPi * (mode[0] * ix / 8.0 + mode[1] * iy / 16.0 + mode[2] * iz / 8.0);
                s.psi.c[0][ix + 8 * iy + 128 * iz] = expi(ph);
            }
    fft_field(s.g, s.fft, s.psi.c[0], false);
    const long hit = mode[0] + 8 * mode[1] + 128 * mode[2];
    double leak = 0.0;
    for (long i = 0; i < s.g.N; ++i)
        if (i != hit) leak = std::fmax(leak, std::sqrt(norm2(s.psi.c[0][i])));
    below("plane wave: amplitude at its index minus N", s.psi.c[0][hit].re - static_cast<double>(s.g.N), 1e-9);
    below("plane wave: leakage to other indices", leak, 1e-9);

    fill_random(s.g, s.psi);
    field4_copy(s.g.N, s.psi, s.work);
    double r2 = 0.0, k2 = 0.0;
    for (long i = 0; i < s.g.N; ++i) r2 += norm2(s.work.c[1][i]);
    fft_field(s.g, s.fft, s.work.c[1], false);
    for (long i = 0; i < s.g.N; ++i) k2 += norm2(s.work.c[1][i]);
    fft_field(s.g, s.fft, s.work.c[1], true);
    double worst = 0.0;
    for (long i = 0; i < s.g.N; ++i) worst = std::fmax(worst, std::sqrt(norm2(s.work.c[1][i] - s.psi.c[1][i])));
    below("FFT forward + inverse returns the field", worst, 1e-13);
    below("Parseval: sum |F|^2 / N - sum |f|^2 (relative)", k2 / static_cast<double>(s.g.N) / r2 - 1.0, 1e-13);
    sim_free(s);
}

// ====================================================== RK4 on a free packet

// RK4 with finite differences against the exact solution of the same
// finite-difference equations (fd_propagate).
// The error must be the one RK4 theory gives: only the negative-energy part
// (amplitude sqrt(P_minus), frequency ~ 2mc^2/hbar) is fast, and each step
// shifts its phase by x^5/120 with x = 2 m c^2 dt / hbar.
struct Rk4Error {
    double measured;
    double predicted;
};
Rk4Error rk4_error(Sim& s, const Packet& pk, int order, double x, int steps) {
    const Stencil st = stencil_make(order);
    const double dt = x * s.p.hbar / (2.0 * rest_energy(s.p));
    packet_init(s.g, s.p, s.fft, pk, s.psi);
    const double pm = negative_energy_weight(s.g, s.p, s.fft, s.psi, s.work);
    field4_copy(s.g.N, s.psi, s.work);
    for (int n = 0; n < steps; ++n) rk4_step(s.g, s.p, st, s.V, s.psi, dt, s.rk);
    fd_propagate(s.g, s.p, s.fft, st, dt * steps, s.work);
    return {l2_diff(s.g, s.psi, s.work), std::sqrt(pm) * steps * std::pow(x, 5) / 120.0};
}

void test_rk4_free() {
    section("3. RK4 + finite differences against the exact finite-difference solution");
    {
        Sim s = sim_make(1, 1, 256, 1, 1, 40.0, kReal);
        const Packet pk = gauss({0, 0, 0}, {1, 1, 1.5}, {0, 0, 0}, {0, 0, 1}, false);
        const Rk4Error e1 = rk4_error(s, pk, 6, 0.2, 200);
        const Rk4Error e2 = rk4_error(s, pk, 6, 0.1, 400);
        std::printf("       1D, c = 137.036: error %.3e, predicted %.3e\n", e2.measured, e2.predicted);
        between("1D, naive packet, x = 0.1: error / predicted", e2.measured / e2.predicted, 0.9, 1.1);
        between("1D: error falls by 2^4 when dt halves", e1.measured / e2.measured, 15.0, 17.0);
        sim_free(s);
    }
    {
        Sim s = sim_make(32, 32, 1, 16.0, 16.0, 1, Params{1.0, 1.0, 10.0});
        const Packet pk = gauss({1, -2, 0}, {1.2, 1.2, 1}, {1.5, -1.0, 0}, {1, 0, 1}, false);
        const Rk4Error e = rk4_error(s, pk, 4, 0.05, 200);
        std::printf("       2D, c = 10: error %.3e, predicted %.3e\n", e.measured, e.predicted);
        between("2D, oblique naive packet, tilted spin: error / predicted", e.measured / e.predicted, 0.8, 1.25);
        sim_free(s);
    }
    {
        Sim s = sim_make(16, 16, 16, 12.0, 12.0, 12.0, Params{1.0, 1.0, 10.0});
        const Packet pk = gauss({0, 1, -1}, {1.2, 1.2, 1.2}, {1.0, 0.5, -0.7}, {1, 1, 0}, false);
        const Rk4Error e = rk4_error(s, pk, 6, 0.05, 200);
        std::printf("       3D, c = 10: error %.3e, predicted %.3e\n", e.measured, e.predicted);
        between("3D, oblique naive packet, spin (1,1,0): error / predicted", e.measured / e.predicted, 0.8, 1.25);
        sim_free(s);
    }
}

// =================================================== free positive packets

void test_free_packet() {
    section("4. Free positive-energy packet at c = 137.036 (exact evolution)");
    {
        Sim s = sim_make(1, 1, 1024, 1, 1, 160.0, kReal);
        const double sigma = 1.5, T = 8.0;
        const Packet pk = gauss({0, 0, 0}, {1, 1, sigma}, {0, 0, 0}, {0, 0, 1}, true);
        packet_init(s.g, s.p, s.fft, pk, s.psi);
        const Obs o0 = observe(s.g, s.V, s.psi);
        const double vg2 = k_average(s.g, s.p, s.fft, s.psi, s.work, [&](const double* q, double E) {
            const double v = s.p.c * q[2] / E;
            return v * v;
        });
        below("standing: negative-energy weight P_minus",
              negative_energy_weight(s.g, s.p, s.fft, s.psi, s.work), 1e-14);
        free_propagate(s.g, s.p, s.fft, T, s.psi);
        const Obs o1 = observe(s.g, s.V, s.psi);
        below("standing: mean velocity stays zero", observe_k(s.g, s.p, s.fft, s.psi, s.work).vel[2], 1e-11);
        below("standing: centre stays at z = 0", o1.pos[2], 1e-9);
        below("standing: <Sigma_z> - 1", o1.spin[2] - 1.0, 1e-12);
        // exact law for a packet at rest: width^2(T) = width^2(0) + T^2 <v_group^2>
        below("standing: width^2(T) - width^2(0) - T^2 <v_g^2>  (relative)",
              (o1.width[2] * o1.width[2] - o0.width[2] * o0.width[2]) / (T * T * vg2) - 1.0, 1e-9);
        const double w_schr = sigma * std::sqrt(1.0 + std::pow(s.p.hbar * T / (2.0 * s.p.m * sigma * sigma), 2));
        std::printf("       width(T): Dirac %.9f, Schrodinger formula %.9f\n", o1.width[2], w_schr);
        between("standing: Dirac width / Schrodinger width - 1", o1.width[2] / w_schr - 1.0, -1e-4, 0.0);
        sim_free(s);
    }
    for (int strong = 0; strong < 2; ++strong) {
        // moving packet: weakly relativistic (c = 137, k0 = 2) and strongly (c = 10, p = 2 m c)
        const Params p = strong ? Params{1.0, 1.0, 10.0} : kReal;
        const double k0 = strong ? 20.0 : 2.0;
        const double T = strong ? 4.0 : 10.0;
        Sim s = sim_make(1, 1, 2048, 1, 1, 160.0, p);
        const Packet pk = gauss({0, 0, -30.0}, {1, 1, 1.5}, {0, 0, k0}, {0, 0, 1}, true);
        packet_init(s.g, s.p, s.fft, pk, s.psi);
        const Obs o0 = observe(s.g, s.V, s.psi);
        const double v0 = observe_k(s.g, s.p, s.fft, s.psi, s.work).vel[2];
        const double vg = k_average(s.g, s.p, s.fft, s.psi, s.work,
                                    [&](const double* q, double E) { return s.p.c * q[2] / E; });
        free_propagate(s.g, s.p, s.fft, T, s.psi);
        const Obs o1 = observe(s.g, s.V, s.psi);
        const double v1 = observe_k(s.g, s.p, s.fft, s.psi, s.work).vel[2];
        std::printf("       c = %.3f: <v> = %.6f = %.4f c\n", p.c, v0, v0 / p.c);
        below(strong ? "moving, p = 2mc: <c alpha_z> - <c^2 p / E>" : "moving, k0 = 2: <c alpha_z> - <c^2 p / E>",
              v0 - vg, 1e-10);
        below("        displacement - <v> T", wrap(s.g, 2, o1.pos[2] - o0.pos[2]) - vg * T, 1e-8);
        between("        <v> / c", v1 / p.c, 0.0, 1.0);
        sim_free(s);
    }
    {
        // motion along x with spin along z: the Dirac spin is reduced to <m c^2 / E>
        Sim s = sim_make(1024, 1, 1, 80.0, 1, 1, Params{1.0, 1.0, 10.0});
        const Packet pk = gauss({0, 0, 0}, {1.5, 1, 1}, {20.0, 0, 0}, {0, 0, 1}, true);
        packet_init(s.g, s.p, s.fft, pk, s.psi);
        const double ref = k_average(s.g, s.p, s.fft, s.psi, s.work,
                                     [&](const double*, double E) { return rest_energy(s.p) / E; });
        const Obs o0 = observe(s.g, s.V, s.psi);
        free_propagate(s.g, s.p, s.fft, 1.0, s.psi);
        const Obs o1 = observe(s.g, s.V, s.psi);
        std::printf("       <Sigma_z> = %.6f for p = 2mc across the spin\n", o0.spin[2]);
        below("transverse spin: <Sigma_z> - <m c^2 / E>", o0.spin[2] - ref, 1e-11);
        below("transverse spin: constant in time", o1.spin[2] - o0.spin[2], 1e-12);
        sim_free(s);
    }
    {
        // Mean spin (rest-frame spin of every momentum component) against <Sigma>,
        // strongly relativistic 3D packet with oblique momentum and tilted spin.
        const Params p = {1.0, 1.0, 5.0};
        Sim s = sim_make(32, 32, 32, 16.0, 16.0, 16.0, p);
        const double dir[3] = {1.0 / std::sqrt(6.0), 2.0 / std::sqrt(6.0), -1.0 / std::sqrt(6.0)};
        Packet pk = gauss({0, 0, 0}, {1.0, 0.8, 1.2}, {2.0, -1.0, 1.5}, {1, 2, -1}, true);
        packet_init(s.g, s.p, s.fft, pk, s.psi);
        const KObs k0 = observe_k(s.g, s.p, s.fft, s.psi, s.work);
        const Obs o0 = observe(s.g, s.V, s.psi);
        free_propagate(s.g, s.p, s.fft, 0.7, s.psi);
        const KObs k1 = observe_k(s.g, s.p, s.fft, s.psi, s.work);
        double off = 0.0, drift = 0.0, sigma_off = 0.0;
        for (int d = 0; d < 3; ++d) {
            off = std::fmax(off, std::fabs(k0.mean_spin[d] - dir[d]));
            drift = std::fmax(drift, std::fabs(k1.mean_spin[d] - k0.mean_spin[d]));
            sigma_off = std::fmax(sigma_off, std::fabs(o0.spin[d] - dir[d]));
        }
        std::printf("       spin direction (%.4f, %.4f, %.4f), <Sigma> = (%.4f, %.4f, %.4f)\n",
                    dir[0], dir[1], dir[2], o0.spin[0], o0.spin[1], o0.spin[2]);
        below("positive-energy packet: mean spin - spin direction", off, 1e-12);
        below("        mean spin constant in free flight", drift, 1e-12);
        between("        while <Sigma> is off that direction by", sigma_off, 0.02, 1.0);

        // naive packet: mean spin = < ((E + mc^2)^2 s + 2 q (q.s) - q^2 s) / 2E(E + mc^2) >
        pk.basis = kComponents;
        packet_init(s.g, s.p, s.fft, pk, s.psi);
        const KObs kn = observe_k(s.g, s.p, s.fft, s.psi, s.work);
        const double mc2 = rest_energy(p);
        double worst = 0.0;
        for (int d = 0; d < 3; ++d) {
            const double ref = k_average(s.g, s.p, s.fft, s.psi, s.work, [&](const double* q, double E) {
                const double qs = q[0] * dir[0] + q[1] * dir[1] + q[2] * dir[2];
                const double q2 = q[0] * q[0] + q[1] * q[1] + q[2] * q[2];
                return ((E + mc2) * (E + mc2) * dir[d] + 2.0 * q[d] * qs - q2 * dir[d]) / (2.0 * E * (E + mc2));
            });
            worst = std::fmax(worst, std::fabs(kn.mean_spin[d] - ref));
        }
        below("naive packet: mean spin - closed form", worst, 1e-12);
        const double kf = k_average(s.g, s.p, s.fft, s.psi, s.work, [&](const double*, double E) {
            return 2.0 * mc2 * mc2 / (E * (E + mc2));
        });
        std::printf("       relativistic spin-orbit factor of this packet: %.4f\n", kn.soc_factor);
        below("soc_factor - < 2 m^2 c^4 / E(E + mc^2) >", kn.soc_factor - kf, 1e-13);
        sim_free(s);
    }
}

// ============================================================ Zitterbewegung

void test_zitterbewegung() {
    section("5. Negative-energy sector and Zitterbewegung at c = 137.036");
    const Params p = kReal;
    const double mc2 = rest_energy(p);
    const double sigma = 1.5;
    const double T_zb = kPi * p.hbar / mc2;
    const Stencil st = stencil_make(6);
    Sim s = sim_make(1, 1, 256, 1, 1, 40.0, p);
    Field4 psi0 = field4_alloc(s.g.N);

    // naive packet at rest
    const Packet rest = gauss({0, 0, 0}, {1, 1, sigma}, {0, 0, 0}, {0, 0, 1}, false);
    packet_init(s.g, s.p, s.fft, rest, psi0);
    const double pm_ref = k_average(s.g, s.p, s.fft, psi0, s.work,
                                    [&](const double*, double E) { return (E - mc2) / (2.0 * E); });
    const double pm0 = negative_energy_weight(s.g, s.p, s.fft, psi0, s.work);
    const double compton = p.hbar / (p.m * p.c);
    std::printf("       P_minus = %.6e, (Compton length / 4 sigma)^2 = %.6e, ZB period = %.4e\n",
                pm0, std::pow(compton / (4.0 * sigma), 2), T_zb);
    below("naive packet: P_minus - <(E - mc^2) / 2E>  (relative)", pm0 / pm_ref - 1.0, 1e-9);
    below("naive packet: P_minus / (Compton / 4 sigma)^2 - 1", pm0 / std::pow(compton / (4.0 * sigma), 2) - 1.0, 1e-4);

    // lower-component weight must follow  < (q/E)^2 sin^2(E t / hbar) >
    auto lower_ref = [&](double t) {
        return k_average(s.g, s.p, s.fft, psi0, s.work, [&](const double* q, double E) {
            const double sn = std::sin(E * t / p.hbar);
            return q[2] * q[2] / (E * E) * sn * sn;
        });
    };
    const int per_period = 64, periods = 3;
    {
        field4_copy(s.g.N, psi0, s.psi);
        const double dt = T_zb / per_period;
        double worst = 0.0, peak = 0.0;
        for (int n = 1; n <= per_period * periods; ++n) {
            split_step(s.g, s.p, s.fft, local_of(s.V), s.psi, dt);
            const Obs o = observe(s.g, s.V, s.psi);
            const double ref = lower_ref(dt * n);
            worst = std::fmax(worst, std::fabs(o.lower - ref));
            peak = std::fmax(peak, ref);
        }
        const Obs o = observe(s.g, s.V, s.psi);
        std::printf("       lower-component weight oscillates between 0 and %.6e\n", peak);
        below("split: lower weight vs closed form, 3 periods (relative to peak)", worst / peak, 1e-9);
        below("split: norm - 1", o.norm - 1.0, 1e-12);
        below("split: P_minus conserved (relative)",
              negative_energy_weight(s.g, s.p, s.fft, s.psi, s.work) / pm0 - 1.0, 1e-9);
    }
    {
        field4_copy(s.g.N, psi0, s.psi);
        const double dt = T_zb / per_period;  // x = 2 mc^2 dt / hbar = 2 pi / 64 ~ 0.098
        double worst = 0.0, peak = 0.0;
        for (int n = 1; n <= per_period * periods; ++n) {
            rk4_step(s.g, s.p, st, s.V, s.psi, dt, s.rk);
            const Obs o = observe(s.g, s.V, s.psi);
            const double ref = lower_ref(dt * n);
            worst = std::fmax(worst, std::fabs(o.lower - ref));
            peak = std::fmax(peak, ref);
        }
        below("rk4, x = 0.1: lower weight vs closed form (relative to peak)", worst / peak, 1e-4);
    }
    {
        // RK4 near its stability limit removes the negative-energy part at the predicted rate
        field4_copy(s.g.N, psi0, s.psi);
        const double x = 0.7, dt = x * p.hbar / (2.0 * mc2);
        const int steps = 600;
        for (int n = 0; n < steps; ++n) rk4_step(s.g, s.p, st, s.V, s.psi, dt, s.rk);
        const double kept = negative_energy_weight(s.g, s.p, s.fft, s.psi, s.work) / pm0;
        const double predicted = std::pow(1.0 - rk4_loss_per_step(x), steps);
        std::printf("       rk4 at x = 0.7, 600 steps: P_minus kept %.4f, predicted %.4f\n", kept, predicted);
        below("rk4, x = 0.7: damping of P_minus vs (1 - x^6/72 + x^8/576)^n", kept / predicted - 1.0, 0.02);
    }

    // velocity of a naive packet: forward part and the part across the spin
    //   <v>(t) = c < 2 sin^2(Et/hbar) mc^2 q / E^2 + sin(2Et/hbar) (q x s) / E >
    for (int along_x = 0; along_x < 2; ++along_x) {
        Sim m = along_x ? sim_make(256, 1, 1, 40.0, 1, 1, p) : sim_make(1, 1, 256, 1, 1, 40.0, p);
        const int ax = along_x ? 0 : 2;
        Packet pk = gauss({0, 0, 0}, {sigma, 1, sigma}, {0, 0, 0}, {0, 0, 1}, false);
        pk.k0[ax] = 2.0;
        packet_init(m.g, m.p, m.fft, pk, m.psi);
        field4_copy(m.g.N, m.psi, psi0);
        const double dt = T_zb / per_period;
        double worst_par = 0.0, worst_perp = 0.0, peak_par = 0.0, peak_perp = 0.0;
        for (int n = 1; n <= per_period * periods; ++n) {
            split_step(m.g, m.p, m.fft, local_of(m.V), m.psi, dt);
            const KObs o = observe_k(m.g, m.p, m.fft, m.psi, m.work);
            const double t = dt * n;
            const double par = k_average(m.g, m.p, m.fft, psi0, m.work, [&](const double* q, double E) {
                const double sn = std::sin(E * t / p.hbar);
                return p.c * 2.0 * sn * sn * mc2 * q[ax] / (E * E);
            });
            // (q x s)_y with s = z:  -q_x
            const double perp = k_average(m.g, m.p, m.fft, psi0, m.work, [&](const double* q, double E) {
                return -p.c * std::sin(2.0 * E * t / p.hbar) * q[0] / E;
            });
            worst_par = std::fmax(worst_par, std::fabs(o.vel[ax] - par));
            worst_perp = std::fmax(worst_perp, std::fabs(o.vel[1] - perp));
            peak_par = std::fmax(peak_par, std::fabs(par));
            peak_perp = std::fmax(peak_perp, std::fabs(perp));
        }
        if (!along_x) {
            std::printf("       motion along the spin: <v_z> oscillates up to %.4f (group velocity ~ 2)\n", peak_par);
            below("ZB along the motion, spin parallel (relative to peak)", worst_par / peak_par, 1e-9);
            below("        no velocity across the motion", worst_perp, 1e-12);
        } else {
            std::printf("       motion across the spin: <v_y> oscillates with amplitude %.4f\n", peak_perp);
            below("ZB along the motion, spin perpendicular (relative to peak)", worst_par / peak_par, 1e-9);
            below("ZB across the motion: <v_y> = -c <sin(2Et) q_x / E> (rel. to peak)", worst_perp / peak_perp, 1e-9);
        }
        sim_free(m);
    }
    field4_free(psi0);
    sim_free(s);
}

// ================================================================ potential

void run_split(Sim& s, double dt, long steps) {
    for (long n = 0; n < steps; ++n) split_step(s.g, s.p, s.fft, local_of(s.V), s.psi, dt);
}

// Split-operator and RK4 solving the same finite-difference equations: the
// only difference left is the time stepping, so it must vanish as dt^2 (the
// order of the splitting) down to the RK4 error. s.work receives the RK4 state.
void same_equations(Sim& s, const Packet& pk, double T, long split_steps, double d[2]) {
    const Stencil st = stencil_make(6);
    double vmax = 0.0;
    for (long i = 0; i < s.g.N; ++i) vmax = std::fmax(vmax, std::fabs(s.V[i]));
    packet_init(s.g, s.p, s.fft, pk, s.psi);
    const long steps = static_cast<long>(std::ceil(T / (0.1 * s.p.hbar / rk4_energy_bound(s.g, s.p, st, vmax))));
    for (long n = 0; n < steps; ++n) rk4_step(s.g, s.p, st, s.V, s.psi, T / static_cast<double>(steps), s.rk);
    field4_copy(s.g.N, s.psi, s.work);
    for (int k = 0; k < 2; ++k) {
        const long n = split_steps << k;
        packet_init(s.g, s.p, s.fft, pk, s.psi);
        for (long m = 0; m < n; ++m) fd_split_step(s.g, s.p, s.fft, st, s.V, s.psi, T / static_cast<double>(n));
        d[k] = l2_diff(s.g, s.psi, s.work);
    }
}

void test_potential() {
    section("6. Scattering by a barrier in 1D, c = 10: split-operator against RK4");
    const Params p = {1.0, 1.0, 10.0};
    const Packet pk = gauss({0, 0, -6.0}, {1, 1, 1.0}, {0, 0, 2.0}, {0, 0, 1}, true);
    const PotTerm pot = term("gauss", {{"V0", 1.5}, {"w", 0.7}});
    const double T = 5.0;
    const Stencil st = stencil_make(6);

    {
        Sim s = sim_make(1, 1, 256, 1, 1, 32.0, p);
        potential_init(s.g, pot, s.V);
        double d[2];
        same_equations(s, pk, T, 2000, d);
        std::printf("       same equations: |split - rk4| = %.3e (2000 steps), %.3e (4000 steps)\n", d[0], d[1]);
        below("same finite-difference equations: |split - rk4|, 4000 steps", d[1], 1e-5);
        between("        falls by 2^2 when the split step halves", d[0] / d[1], 3.8, 4.2);
        sim_free(s);
    }

    double diff[2] = {};
    for (int fine = 0; fine < 2; ++fine) {
        Sim s = sim_make(1, 1, fine ? 512 : 256, 1, 1, 32.0, p);
        Field4 a = field4_alloc(s.g.N), b = field4_alloc(s.g.N);
        potential_init(s.g, pot, s.V);

        if (fine) {
            // convergence of the splitting itself
            const long n0 = 1000;
            packet_init(s.g, s.p, s.fft, pk, s.psi);
            const double e0 = energy(s);
            run_split(s, T / n0, n0);
            field4_copy(s.g.N, s.psi, a);
            packet_init(s.g, s.p, s.fft, pk, s.psi);
            run_split(s, T / (2 * n0), 2 * n0);
            field4_copy(s.g.N, s.psi, b);
            const double d1 = l2_diff(s.g, a, b);
            packet_init(s.g, s.p, s.fft, pk, s.psi);
            run_split(s, T / (4 * n0), 4 * n0);
            const double d2 = l2_diff(s.g, b, s.psi);
            const Obs o1 = observe(s.g, s.V, s.psi);
            between("split: error falls by 2^2 when dt halves", d1 / d2, 3.7, 4.3);
            below("split: norm - 1 after 4000 steps", o1.norm - 1.0, 1e-11);
            below("split: energy drift (relative)", energy(s) / e0 - 1.0, 1e-5);
            below("split: P_minus after the collision",
                  negative_energy_weight(s.g, s.p, s.fft, s.psi, s.work), 1e-6);
        }

        // reference: split with a step small enough not to matter here
        packet_init(s.g, s.p, s.fft, pk, s.psi);
        run_split(s, T / 16000, 16000);
        field4_copy(s.g.N, s.psi, a);

        packet_init(s.g, s.p, s.fft, pk, s.psi);
        const double dt = 0.1 * p.hbar / rk4_energy_bound(s.g, s.p, st, 1.5);
        const long steps = static_cast<long>(std::ceil(T / dt));
        for (long n = 0; n < steps; ++n) rk4_step(s.g, s.p, st, s.V, s.psi, T / static_cast<double>(steps), s.rk);
        diff[fine] = l2_diff(s.g, s.psi, a);

        if (fine) {
            const Obs o = observe(s.g, s.V, s.psi);
            below("rk4, x = 0.1: norm - 1", o.norm - 1.0, 1e-9);
        }
        field4_free(a);
        field4_free(b);
        sim_free(s);
    }
    // exact derivative against sixth-order stencil: the two answers approach each other as h^6
    below("exact-derivative split - rk4 (order 6, N = 512), L2 distance", diff[1], 2e-5);
    between("        falls by ~2^6 when the grid is refined", diff[0] / diff[1], 50.0, 75.0);
}

// Continuity: the time integral of the current through the detector faces must
// equal the probability that arrived inside. Returns the mismatch; the faces
// are interpolated between grid planes, so it is O(h^2).
double probe_mismatch(int nz, const Params& p, double* transmitted) {
    Sim s = sim_make(1, 1, nz, 1, 1, 32.0, p);
    const Packet pk = gauss({0, 0, -6.0}, {1, 1, 1.0}, {0, 0, 2.0}, {0, 0, 1}, true);
    const PotTerm pot = term("gauss", {{"V0", 1.5}, {"w", 0.7}});
    const Probe probe = {2, 3.0, 14.0};
    potential_init(s.g, pot, s.V);
    packet_init(s.g, s.p, s.fft, pk, s.psi);

    double* jn = static_cast<double*>(std::calloc(static_cast<std::size_t>(s.g.N), sizeof(double)));
    const long steps = 8000;
    const double dt = 5.0 / static_cast<double>(steps);
    current_density(s.g, s.p, s.fft, s.psi, probe.axis, s.work, jn);
    ProbeObs q = observe_probe(s.g, probe, s.psi, jn);
    const double n_start = q.norm;
    double charge = 0.0, prev = q.flux_lo - q.flux_hi;
    for (long n = 0; n < steps; ++n) {
        split_step(s.g, s.p, s.fft, local_of(s.V), s.psi, dt);
        current_density(s.g, s.p, s.fft, s.psi, probe.axis, s.work, jn);
        q = observe_probe(s.g, probe, s.psi, jn);
        const double now = q.flux_lo - q.flux_hi;
        charge += 0.5 * dt * (prev + now);  // trapezoid in time
        prev = now;
    }
    *transmitted = q.norm - n_start;
    std::free(jn);
    sim_free(s);
    return charge - (q.norm - n_start);
}

void test_probe() {
    section("7. Detector: current through a plane against the probability that arrived");
    double t_coarse = 0.0, t_fine = 0.0;
    const Params p = {1.0, 1.0, 10.0};
    const double e_coarse = probe_mismatch(256, p, &t_coarse);
    const double e_fine = probe_mismatch(512, p, &t_fine);
    std::printf("       transmitted probability %.6f\n", t_fine);
    between("part of the packet is transmitted, part reflected", t_fine, 0.05, 0.95);
    below("integral of (flux_lo - flux_hi) dt - probability arrived, N = 512", e_fine, 3e-5);
    between("that mismatch falls by 2^2 when the grid is refined", e_coarse / e_fine, 3.5, 4.5);
}

// ============================================================== spin physics

void test_spin_symmetry_1d() {
    section("8. 1D: spin up and spin down are two copies of the same motion");
    const Params p = {1.0, 1.0, 10.0};
    Sim up = sim_make(1, 1, 256, 1, 1, 32.0, p), dn = sim_make(1, 1, 256, 1, 1, 32.0, p);
    const PotTerm pot = term("gauss", {{"V0", -1.0}, {"w", 1.0}});
    potential_init(up.g, pot, up.V);
    potential_init(dn.g, pot, dn.V);
    Packet pk = gauss({0, 0, -6.0}, {1, 1, 1.0}, {0, 0, 2.0}, {0, 0, 1}, true);
    packet_init(up.g, p, up.fft, pk, up.psi);
    point_spin(pk, {0, 0, -1});
    packet_init(dn.g, p, dn.fft, pk, dn.psi);
    run_split(up, 0.005, 800);
    run_split(dn, 0.005, 800);
    double worst = 0.0;
    for (long i = 0; i < up.g.N; ++i) {
        const Local a = local_densities(up.psi.c[0][i], up.psi.c[1][i], up.psi.c[2][i], up.psi.c[3][i]);
        const Local b = local_densities(dn.psi.c[0][i], dn.psi.c[1][i], dn.psi.c[2][i], dn.psi.c[3][i]);
        worst = std::fmax(worst, std::fabs(a.rho - b.rho));
    }
    const Obs ou = observe(up.g, up.V, up.psi);
    const Obs od = observe(dn.g, dn.V, dn.psi);
    below("rho_up(z) - rho_down(z) after scattering by a well", worst, 1e-13);
    below("<Sigma_z> - 1 for spin up", ou.spin[2] - 1.0, 1e-12);
    below("<Sigma_z> + 1 for spin down", od.spin[2] + 1.0, 1e-12);
    sim_free(up);
    sim_free(dn);
}

// The same comparison in 2D and 3D, with the spin tilted and the motion
// oblique so that all four components and all alpha matrices take part.
void test_cross_check_multi_d() {
    section("9. 2D and 3D with a potential: split-operator against RK4, same equations");
    const Params p = {1.0, 1.0, 10.0};
    {
        Sim s = sim_make(64, 64, 1, 16.0, 16.0, 1, p);
        const PotTerm pot = term("gauss", {{"V0", -1.0}, {"w", 1.2}, {"x0", 1.0}, {"y0", 0.5}});
        const Packet pk = gauss({-2.0, 0, 0}, {1.5, 1.5, 1}, {0.6, -0.3, 0}, {1, 0, 1}, true);
        potential_init(s.g, pot, s.V);
        double d[2];
        same_equations(s, pk, 1.0, 500, d);
        std::printf("       2D: |split - rk4| = %.3e (500 steps), %.3e (1000 steps)\n", d[0], d[1]);
        below("2D, round well: |split - rk4|, 1000 steps", d[1], 1e-5);
        between("        falls by 2^2 when the split step halves", d[0] / d[1], 3.8, 4.2);
        sim_free(s);
    }
    {
        Sim s = sim_make(16, 16, 32, 8.0, 8.0, 16.0, p);
        const PotTerm pot = term("helix", {{"V0", -1.0}, {"w", 1.0}, {"R", 1.5}, {"pitch", 16.0}});
        const Packet pk = gauss({1.5, 0, -3.0}, {1.0, 1.0, 1.5}, {0.2, -0.3, 1.0}, {1, 1, 0}, true);
        potential_init(s.g, pot, s.V);
        double d[2];
        same_equations(s, pk, 1.0, 500, d);
        std::printf("       3D: |split - rk4| = %.3e (500 steps), %.3e (1000 steps)\n", d[0], d[1]);
        below("3D, helical channel: |split - rk4|, 1000 steps", d[1], 1e-5);
        between("        falls by 2^2 when the split step halves", d[0] / d[1], 3.8, 4.2);
        sim_free(s);
    }
}

// A packet flying along x past a round well in the xy plane. Nothing in the
// code mentions spin-orbit coupling, yet spin up and spin down are pushed to
// opposite sides. First order in V and in 1/c^2, with the density of the free
// Gaussian packet (width s(t), centre x0 + v t):
//
//   <y>     = -kappa p0 s_z,   kappa = c^2 hbar / (2 E0 (E0 + m c^2)) -> hbar / (4 m^2 c^2)
//             a moving spinning packet sits off its own axis
//   dp_y/dt = -<dV/dy> = kappa p0 s_z <d^2V/dy^2>
//             so the ordinary force on the shifted density is the spin-orbit force
//   <v_y>   = c^2 p_y / E0 + 2 kappa s_z <dV/dx>
//
// which is what the Pauli term (hbar / 4 m^2 c^2) sigma.(grad V x p) predicts.
const double kSocV0 = -0.1, kSocW = 1.5, kSocS0 = 1.5, kSocX0 = -6.0, kSocK0 = 2.0, kSocT = 6.0;

double soc_theory(double c) {
    const double mc2 = c * c, E0 = std::sqrt(c * c * kSocK0 * kSocK0 + mc2 * mc2);
    const double v = c * c * kSocK0 / E0, kappa = c * c / (2.0 * E0 * (E0 + mc2));
    auto spread = [&](double t) { return kSocW * kSocW + kSocS0 * kSocS0 * (1.0 + std::pow(t / (2.0 * kSocS0 * kSocS0), 2)); };
    double py = 0.0;
    const int M = 20000;
    for (int i = 0; i < M; ++i) {
        const double t = (i + 0.5) * kSocT / M, a = spread(t), xc = kSocX0 + v * t;
        const double d2y = -kSocV0 * kSocW * kSocW / (a * a) * std::exp(-xc * xc / (2.0 * a));
        py += kappa * kSocK0 * d2y * kSocT / M;
    }
    const double a = spread(kSocT), xc = kSocX0 + v * kSocT;
    const double dxV = -kSocV0 * xc * kSocW * kSocW / (a * a) * std::exp(-xc * xc / (2.0 * a));
    return c * c * py / E0 + 2.0 * kappa * dxV;
}

// phase = 2 m c^2 dt / hbar, the quantity the split step has to keep small
double soc_run(double c, double spin, double phase, Field4* keep) {
    const Params p = {1.0, 1.0, c};
    Sim s = sim_make(64, 32, 1, 32.0, 16.0, 1, p);
    const PotTerm pot = term("gauss", {{"V0", kSocV0}, {"w", kSocW}});
    const Packet pk = gauss({kSocX0, 0, 0}, {kSocS0, kSocS0, 1}, {kSocK0, 0, 0}, {0, 0, spin}, true);
    potential_init(s.g, pot, s.V);
    packet_init(s.g, s.p, s.fft, pk, s.psi);
    const long steps = static_cast<long>(std::ceil(kSocT / (phase * p.hbar / (2.0 * rest_energy(p)))));
    run_split(s, kSocT / static_cast<double>(steps), steps);
    const double vy = observe_k(s.g, s.p, s.fft, s.psi, s.work).vel[1];
    if (keep != nullptr) {
        *keep = field4_alloc(s.g.N);
        field4_copy(s.g.N, s.psi, *keep);
    }
    sim_free(s);
    return vy;
}

void test_spin_orbit_2d() {
    section("10. 2D: spin-orbit deflection straight from the Dirac equation");
    {
        // Exact for a free packet in a box much wider than the packet:
        //   <r> - r0 = -< c hbar (s x q) / (2 E (E + m c^2)) >,   (s x q)_y = q_x for s along z
        const Params p = {1.0, 1.0, 10.0};
        Sim s = sim_make(64, 64, 1, 32.0, 32.0, 1, p);
        const Packet pk = gauss({kSocX0, 0, 0}, {kSocS0, kSocS0, 1}, {kSocK0, 0, 0}, {0, 0, 1}, true);
        packet_init(s.g, s.p, s.fft, pk, s.psi);
        const Obs o = observe(s.g, s.V, s.psi);
        const double ref = k_average(s.g, s.p, s.fft, s.psi, s.work, [&](const double* q, double E) {
            return -p.hbar * p.c * q[0] / (2.0 * E * (E + rest_energy(p)));
        });
        std::printf("       c = 10, spin up moving along +x: <y> = %+.6e,  -hbar p / 4 m^2 c^2 = %+.6e\n",
                    o.pos[1], -kSocK0 / (4.0 * 100.0));
        below("sideways shift of a moving packet: <y> - closed form", o.pos[1] - ref, 1e-12);
        sim_free(s);
    }
    {
        // The same packet, wider across, in a box so narrow in y that its tail
        // reaches the far side: there the periodic coordinate jumps by L. A plain
        // sum over grid points would add  -+ L rho(far point) h / 2  to <y>, with
        // the sign of the tiny offset of the centre - that is, of the spin - and
        // of the size of the shift itself. Counting the cell that holds the far
        // point by the shares of its two sides (wrap_cell) leaves the closed form:
        // what remains is the departure of the density from a constant within
        // that one cell, smaller by (h / width)^2.
        const Params p = {1.0, 1.0, 10.0};
        Sim s = sim_make(64, 32, 1, 32.0, 16.0, 1, p);
        const double wide = 2.4;
        const Packet pk = gauss({kSocX0, 0, 0}, {kSocS0, wide, 1}, {kSocK0, 0, 0}, {0, 0, 1}, true);
        packet_init(s.g, s.p, s.fft, pk, s.psi);
        const Obs o = observe(s.g, s.V, s.psi);
        const double ref = k_average(s.g, s.p, s.fft, s.psi, s.work, [&](const double* q, double E) {
            return -p.hbar * p.c * q[0] / (2.0 * E * (E + rest_energy(p)));
        });
        // linear density at the far point, L/2 from the centre (the packet is laid on the
        // torus by the shortest displacement: one Gaussian, not a sum of images)
        const double far = std::exp(-s.g.L[1] * s.g.L[1] / (8.0 * wide * wide)) / (std::sqrt(2.0 * kPi) * wide);
        const double jump = 0.5 * s.g.L[1] * far * s.g.h[1];
        std::printf("       tail at the far side of the box: closed form %+.6e, jump term %.3e, <y> off by %+.3e\n",
                    ref, jump, o.pos[1] - ref);
        below("its <y> - closed form, in units of the jump term", (o.pos[1] - ref) / jump,
              (s.g.h[1] / wide) * (s.g.h[1] / wide));
        sim_free(s);
    }
    Field4 up{}, dn{};
    const double v_up = soc_run(10.0, +1.0, 0.2, &up);
    const double v_dn = soc_run(10.0, -1.0, 0.2, &dn);

    // mirror y -> -y turns spin up into spin down
    const int nx = 64, ny = 32;
    double worst = 0.0, cross = 0.0;
    for (int iy = 0; iy < ny; ++iy)
        for (int ix = 0; ix < nx; ++ix) {
            const long i = ix + nx * iy, m = ix + nx * ((ny - iy) % ny);
            const Local a = local_densities(up.c[0][i], up.c[1][i], up.c[2][i], up.c[3][i]);
            const Local b = local_densities(dn.c[0][m], dn.c[1][m], dn.c[2][m], dn.c[3][m]);
            worst = std::fmax(worst, std::fabs(a.rho - b.rho));
            cross += norm2(up.c[1][i]) + norm2(up.c[2][i]);
        }
    below("rho_up(x, y) - rho_down(x, -y)", worst, 1e-12);
    below("<v_y> up + <v_y> down", v_up + v_dn, 1e-11);
    below("spin-up packet never leaks into the other two components", cross, 1e-28);

    const double v_coarse = soc_run(10.0, +1.0, 0.4, nullptr);
    below("split step: <v_y> at 2mc^2 dt = 0.4 against 0.2 (relative)", v_coarse / v_up - 1.0, 5e-3);

    const double v20 = soc_run(20.0, +1.0, 0.4, nullptr);
    const double th10 = soc_theory(10.0), th20 = soc_theory(20.0);
    std::printf("       <v_y> after the well:  c = 10: %+.5e (theory %+.5e)   c = 20: %+.5e (theory %+.5e)\n",
                v_up, th10, v20, th20);
    between("c = 10: <v_y> / first-order spin-orbit theory", v_up / th10, 0.95, 1.05);
    between("c = 20: <v_y> / first-order spin-orbit theory", v20 / th20, 0.95, 1.05);
    between("<v_y>(c = 10) / <v_y>(c = 20): the effect falls as 1/c^2", v_up / v20, 3.7, 4.1);
    field4_free(up);
    field4_free(dn);
}

// ================================================================ potentials

void test_helix_geometry() {
    section("11. Potentials: helix geometry and handedness, sum of named terms");
    const int n[3] = {32, 32, 32};
    const double L[3] = {16.0, 16.0, 16.0};
    const Grid g = grid_make(n, L);
    double* Vr = static_cast<double*>(std::calloc(static_cast<std::size_t>(g.N), sizeof(double)));
    double* Vl = static_cast<double*>(std::calloc(static_cast<std::size_t>(g.N), sizeof(double)));
    PotTerm pot = term("helix", {{"V0", -1.0}, {"w", 0.8}, {"R", 3.0}, {"pitch", 16.0}});
    potential_init(g, pot, Vr);
    pot_set(pot, "pitch", -16.0);
    potential_init(g, pot, Vl);

    double worst_track = 0.0, worst_mirror = 0.0;
    for (int iz = 0; iz < 32; ++iz) {
        long best = 0;
        for (int iy = 0; iy < 32; ++iy)
            for (int ix = 0; ix < 32; ++ix) {
                const long i = ix + 32 * iy + 1024 * iz;
                if (Vr[i] < Vr[best + 1024 * iz]) best = ix + 32 * iy;
                // mirror y -> -y maps the right-handed helix onto the left-handed one
                const long m = ix + 32 * ((32 - iy) % 32) + 1024 * iz;
                worst_mirror = std::fmax(worst_mirror, std::fabs(Vr[i] - Vl[m]));
            }
        const double turn = 2.0 * kPi * coord(g, 2, iz) / 16.0;
        const double dx = coord(g, 0, static_cast<int>(best % 32)) - 3.0 * std::cos(turn);
        const double dy = coord(g, 1, static_cast<int>(best / 32)) - 3.0 * std::sin(turn);
        worst_track = std::fmax(worst_track, std::sqrt(dx * dx + dy * dy));
    }
    below("deepest point of every z-slice sits on the helix (grid spacing 0.5)", worst_track, 0.5);
    below("V_right(x, y, z) - V_left(x, -y, z)", worst_mirror, 1e-14);

    // terms add up, and a tube along z is the same at every z
    double* Vs = static_cast<double*>(std::calloc(static_cast<std::size_t>(g.N), sizeof(double)));
    double* Vt = static_cast<double*>(std::calloc(static_cast<std::size_t>(g.N), sizeof(double)));
    const PotTerm well = term("gauss", {{"V0", 0.7}, {"w", 1.1}, {"x0", 2.0}, {"z0", -3.0}});
    const PotTerm tube = term("tube", {{"V0", -2.0}, {"w", 1.3}, {"axis", 2.0}, {"x0", 1.0}, {"y0", -1.0}});
    potential_init(g, pot, Vs);  // the left-handed helix from above
    potential_init(g, well, Vs);
    potential_init(g, tube, Vs);
    potential_init(g, tube, Vt);
    double worst_sum = 0.0, worst_tube = 0.0;
    for (int iz = 0; iz < 32; ++iz)
        for (int iy = 0; iy < 32; ++iy)
            for (int ix = 0; ix < 32; ++ix) {
                const long i = ix + 32 * iy + 1024 * iz;
                const double x[3] = {coord(g, 0, ix), coord(g, 1, iy), coord(g, 2, iz)};
                const double dx = wrap(g, 0, x[0] - 2.0), dy = wrap(g, 1, x[1]), dz = wrap(g, 2, x[2] + 3.0);
                const double ref_well = 0.7 * std::exp(-(dx * dx + dy * dy + dz * dz) / (2.0 * 1.1 * 1.1));
                worst_sum = std::fmax(worst_sum, std::fabs(Vs[i] - (Vl[i] + ref_well + Vt[i])));
                worst_tube = std::fmax(worst_tube, std::fabs(Vt[i] - Vt[ix + 32 * iy]));
            }
    below("three terms add up to helix + explicit Gaussian + tube", worst_sum, 1e-14);
    below("tube along z does not depend on z", worst_tube, 1e-15);

    // slab across z: flat top V0 tanh(len / 2w) at its centre, nothing far away, same at every (x, y)
    std::memset(Vt, 0, static_cast<std::size_t>(g.N) * sizeof(double));
    potential_init(g, term("slab", {{"V0", 0.5}, {"w", 0.4}, {"s0", 1.0}, {"len", 6.0}}), Vt);
    double worst_slab = 0.0;
    for (long i = 0; i < g.N; ++i) worst_slab = std::fmax(worst_slab, std::fabs(Vt[i] - Vt[(i / 1024) * 1024]));
    below("slab across z does not depend on x, y", worst_slab, 1e-15);
    below("slab: value at its centre - V0 tanh(len / 2w)", Vt[1024 * 18] - 0.5 * std::tanh(6.0 / 0.8), 1e-15);
    below("slab: value at the middle of an edge - V0 / 2", Vt[1024 * 24] - 0.25 * std::tanh(6.0 / 0.4), 1e-15);
    below("slab: value on the far side of the box", Vt[1024 * 2], 1e-9);

    // soft-core Coulomb: -Z/a at the centre, -Z / sqrt(d^2 + a^2) elsewhere
    std::memset(Vt, 0, static_cast<std::size_t>(g.N) * sizeof(double));
    potential_init(g, term("coulomb", {{"Z", 3.0}, {"a", 0.25}, {"x0", 1.0}}), Vt);
    below("coulomb: value at the centre + Z/a", Vt[18 + 32 * 16 + 1024 * 16] + 3.0 / 0.25, 1e-13);
    below("coulomb: value at distance 5 along y + Z / sqrt(25 + a^2)",
          Vt[18 + 32 * 26 + 1024 * 16] + 3.0 / std::sqrt(25.0 + 0.0625), 1e-13);
    PotTerm probe = pot_term("tube");
    report(!pot_set(probe, "pitch", 1.0) && pot_set(probe, "w", 2.0) && probe.p[1] == 2.0,
           "a parameter is set by name; a name the shape lacks is refused", 1.0, "==", 1.0);
    std::free(Vs);
    std::free(Vt);
    std::free(Vr);
    std::free(Vl);
}

// ========================================================= angular momentum

// The two vector fields of cross_momentum for one simulation: position about
// `origin` and grad V. Second scratch field for the Fourier derivative.
struct Vectors {
    double* a[6];
    Field4 scratch;
    const double* pos[3];
    const double* grad[3];
};
Vectors vectors_make(Sim& s, const double origin[3]) {
    Vectors v{};
    for (int k = 0; k < 6; ++k) v.a[k] = static_cast<double*>(std::calloc(static_cast<std::size_t>(s.g.N), sizeof(double)));
    v.scratch = field4_alloc(s.g.N);
    double* const pw[3] = {v.a[0], v.a[1], v.a[2]};
    double* const gw[3] = {v.a[3], v.a[4], v.a[5]};
    position_field(s.g, origin, pw);
    gradient_field(s.g, s.fft, s.V, v.scratch.c[0], gw);
    for (int d = 0; d < 3; ++d) {
        v.pos[d] = v.a[d];
        v.grad[d] = v.a[3 + d];
    }
    return v;
}
void vectors_free(Vectors& v) {
    for (int k = 0; k < 6; ++k) std::free(v.a[k]);
    field4_free(v.scratch);
}
void orbital(Sim& s, Vectors& v, double L[3]) {
    to_momentum(s.g, s.fft, s.psi, s.work);
    cross_momentum(s.g, s.p, s.fft, s.psi, s.work, v.pos, v.scratch, L);
}
// spin precession rate of first-order theory, <grad V x p> / 2 m^2 c^2
void pauli_rate(Sim& s, Vectors& v, double om[3]) {
    to_momentum(s.g, s.fft, s.psi, s.work);
    cross_momentum(s.g, s.p, s.fft, s.psi, s.work, v.grad, v.scratch, om);
    for (int d = 0; d < 3; ++d) om[d] /= 2.0 * s.p.m * s.p.m * s.p.c * s.p.c;
}

void test_angular_momentum() {
    section("12. Orbital angular momentum, J = L + Sigma/2, and the Pauli spin-orbit field");
    const double zero[3] = {0, 0, 0};
    {
        // ring-current packets carry L_z = M; a displaced moving Gaussian carries r0 x k0
        Sim s = sim_make(64, 64, 1, 16.0, 16.0, 1, Params{1.0, 1.0, 10.0});
        Vectors v = vectors_make(s, zero);
        Packet pk = ring(1.0, 1, {0, 0, 1}, false);
        double L[3];
        packet_init(s.g, s.p, s.fft, pk, s.psi);
        orbital(s, v, L);
        below("ring-current packet M = 1: L_z - 1", L[2] - 1.0, 1e-10);
        packet_set(pk, "M", -2.0);
        packet_init(s.g, s.p, s.fft, pk, s.psi);
        orbital(s, v, L);
        below("ring-current packet M = -2: L_z + 2", L[2] + 2.0, 1e-10);
        vectors_free(v);
        sim_free(s);
    }
    {
        Sim s = sim_make(32, 32, 32, 16.0, 16.0, 16.0, Params{1.0, 1.0, 5.0});
        Vectors v = vectors_make(s, zero);
        const Packet pk = gauss({1.0, -2.0, 0.5}, {0.7, 0.7, 0.7}, {0.5, 1.0, -0.7}, {1, 2, -1}, false);
        packet_init(s.g, s.p, s.fft, pk, s.psi);
        double L0[3], L1[3];
        orbital(s, v, L0);
        const double ref[3] = {0.9, 0.95, 2.0};  // r0 x k0
        double worst = 0.0;
        for (int d = 0; d < 3; ++d) worst = std::fmax(worst, std::fabs(L0[d] - ref[d]));
        below("displaced moving Gaussian: L - r0 x hbar k0", worst, 1e-10);

        // free flight of a naive packet: the spin oscillates (Zitterbewegung), J does not move
        const Obs o0 = observe(s.g, s.V, s.psi);
        free_propagate(s.g, s.p, s.fft, 0.15, s.psi);
        const Obs o1 = observe(s.g, s.V, s.psi);
        orbital(s, v, L1);
        double dj = 0.0, ds = 0.0;
        for (int d = 0; d < 3; ++d) {
            dj = std::fmax(dj, std::fabs((L1[d] + 0.5 * o1.spin[d]) - (L0[d] + 0.5 * o0.spin[d])));
            ds = std::fmax(ds, std::fabs(o1.spin[d] - o0.spin[d]));
        }
        std::printf("       free naive packet, c = 5: <Sigma> changed by %.3e\n", ds);
        between("free flight: the spin does change", ds, 1e-3, 1.0);
        below("free flight: J = L + Sigma/2 does not", dj, 1e-10);
        vectors_free(v);
        sim_free(s);
    }
    {
        // packet passing a round well off-centre: orbital momentum goes into spin, J_z stays.
        // The box must hold the whole scattered wave: L weighs the far tails with their distance.
        Sim s = sim_make(128, 128, 1, 40.0, 40.0, 1, Params{1.0, 1.0, 10.0});
        potential_init(s.g, term("gauss", {{"V0", -1.0}, {"w", 1.5}}), s.V);
        Vectors v = vectors_make(s, zero);
        const Packet pk = gauss({-5.0, 1.5, 0}, {1.2, 1.2, 1}, {2.0, 0, 0}, {0, 0, 1}, true);
        packet_init(s.g, s.p, s.fft, pk, s.psi);
        double L0[3], L1[3];
        orbital(s, v, L0);
        const Obs o0 = observe(s.g, s.V, s.psi);
        run_split(s, 0.002, 1000);  // t = 2: the packet is on top of the well
        orbital(s, v, L1);
        const Obs o1 = observe(s.g, s.V, s.psi);
        std::printf("       round well, c = 10: L_z %.6f -> %.6f, Sigma_z/2 %.6f -> %.6f\n",
                    L0[2], L1[2], 0.5 * o0.spin[2], 0.5 * o1.spin[2]);
        between("round well: orbital momentum changes, |dL_z|", std::fabs(L1[2] - L0[2]), 1e-3, 1.0);
        below("round well: J_z = L_z + Sigma_z/2 conserved", (L1[2] + 0.5 * o1.spin[2]) - (L0[2] + 0.5 * o0.spin[2]), 1e-8);
        vectors_free(v);
        sim_free(s);
    }
    {
        // p-like state (ring current M = 1) in a round Gaussian well.
        // grad V x p = (V'/r) L, so with L_z = hbar and the density r^2 exp(-r^2/2 s^2):
        //   Omega_z = -V0 w^2 hbar / ((w^2 + s^2)^2 2 m^2 c^2)
        const double V0 = -4.0, w = 1.5, sg = 1.5 / std::sqrt(6.0), c = 20.0;
        Sim s = sim_make(64, 64, 1, 16.0, 16.0, 1, Params{1.0, 1.0, c});
        potential_init(s.g, term("gauss", {{"V0", V0}, {"w", w}}), s.V);
        Vectors v = vectors_make(s, zero);
        Packet pk = ring(sg, 1, {1, 0, 0}, false);
        packet_init(s.g, s.p, s.fft, pk, s.psi);
        double om[3];
        pauli_rate(s, v, om);
        const double ref = -V0 * w * w / (std::pow(w * w + sg * sg, 2) * 2.0 * c * c);
        below("p-like state in a round well: Pauli rate - closed form (relative)", om[2] / ref - 1.0, 1e-9);

        // the same state, positive-energy, spin in the plane: the spin must turn about z
        // at the Pauli rate while the well is far from relativistic (v^2/c^2 ~ 0.7 %)
        pk.basis = kEnergy;
        packet_init(s.g, s.p, s.fft, pk, s.psi);
        const long steps = 6000, every = 50;
        const double dt = 3.0 / static_cast<double>(steps);
        TurnMeter meter{};
        for (long n = 0; n <= steps; ++n) {
            if (n % every == 0) {
                pauli_rate(s, v, om);
                turn_add(meter, dt * static_cast<double>(n), observe_k(s.g, s.p, s.fft, s.psi, s.work).mean_spin, om);
            }
            if (n < steps) split_step(s.g, s.p, s.fft, local_of(s.V), s.psi, dt);
        }
        std::printf("       spin turned by %.6e rad, first-order theory %.6e rad\n", meter.turn[2], meter.first[2]);
        between("ring current in a shallow well, c = 20: turn / first order", meter.turn[2] / meter.first[2], 0.97, 1.03);
        vectors_free(v);
        sim_free(s);
    }
    {
        // the turn meter on a known motion: a tilted spin precessing about z at the rate
        // 0.3 + 0.2 t for 20 time units (9.2 turns in all), then the same about x
        TurnMeter mz{}, mx{};
        for (int n = 0; n <= 400; ++n) {
            const double t = 0.05 * n, angle = 0.3 * t + 0.1 * t * t;
            const double sz[3] = {0.8 * std::cos(angle), 0.8 * std::sin(angle), 0.6};
            const double rz[3] = {0.0, 0.0, 0.3 + 0.2 * t};
            const double sx[3] = {0.6, 0.8 * std::cos(angle), 0.8 * std::sin(angle)};
            const double rx[3] = {0.3 + 0.2 * t, 0.0, 0.0};
            turn_add(mz, t, sz, rz);
            turn_add(mx, t, sx, rx);
        }
        below("turn meter: angle about z followed through 9 turns", mz.turn[2] - 46.0, 1e-11);
        below("turn meter: integral of the rate about z", mz.first[2] - 46.0, 1e-11);
        below("turn meter: the same about x", std::fabs(mx.turn[0] - 46.0) + std::fabs(mx.first[0] - 46.0), 1e-11);
    }
}


// ===================================================== energy, stationary states

cplx overlap(const Grid& g, const Field4& a, const Field4& b) {
    cplx s{0.0, 0.0};
    for (int c = 0; c < 4; ++c)
        for (long i = 0; i < g.N; ++i) s = s + conj(a.c[c][i]) * b.c[c][i];
    return g.dV * s;
}

void test_energy_and_filter() {
    section("13. Energy and stationary states");
    {
        // kinetic energy of a free packet and potential energy of a Gaussian in a Gaussian well
        const Params p = {1.0, 1.0, 10.0};
        Sim s = sim_make(64, 64, 1, 24.0, 24.0, 1, p);
        const double V0 = -2.0, w = 1.5, sx = 1.2, sy = 0.9, x0 = 0.5, y0 = -0.3;
        potential_init(s.g, term("gauss", {{"V0", V0}, {"w", w}}), s.V);
        const Packet pk = gauss({x0, y0, 0}, {sx, sy, 1}, {1.5, -0.5, 0}, {0, 0, 1}, true);
        packet_init(s.g, s.p, s.fft, pk, s.psi);
        const double mc2 = rest_energy(p);
        const double kin = k_average(s.g, s.p, s.fft, s.psi, s.work, [&](const double*, double E) { return E - mc2; });
        below("kinetic energy - < E - mc^2 >", observe_k(s.g, s.p, s.fft, s.psi, s.work).kinetic - kin, 1e-12);
        {
            Packet naive = pk;
            naive.basis = kComponents;
            packet_init(s.g, s.p, s.fft, naive, s.psi);
            const double ax = w * w + sx * sx, ay = w * w + sy * sy;
            const double ref = V0 * w * w / std::sqrt(ax * ay) * std::exp(-x0 * x0 / (2.0 * ax) - y0 * y0 / (2.0 * ay));
            below("potential energy of a Gaussian packet in a Gaussian well - closed form",
                  observe(s.g, s.V, s.psi).potential - ref, 1e-10);
        }
        sim_free(s);
    }
    {
        // Energy filter: a ring-current packet in a round well is not stationary; its
        // filtered part must be. For a stationary state |<Psi(0)|Psi(t)>| = 1 at all times.
        const Params p = {1.0, 1.0, 5.0};
        Sim s = sim_make(64, 64, 1, 16.0, 16.0, 1, p);
        Field4 acc = field4_alloc(s.g.N), start = field4_alloc(s.g.N);
        potential_init(s.g, term("gauss", {{"V0", -9.0}, {"w", 1.0}}), s.V);
        const double sg = 1.0 / std::sqrt(6.0);
        Packet pk = ring(sg, 1, {0, 0, 1}, true);
        packet_init(s.g, s.p, s.fft, pk, s.psi);
        const double dt = 0.4 * p.hbar / (2.0 * rest_energy(p) + 9.0);

        field4_copy(s.g.N, s.psi, start);
        const double w0 = observe(s.g, s.V, s.psi).width[0];
        run_split(s, dt, 450);
        const double raw_defect = 1.0 - std::sqrt(norm2(overlap(s.g, start, s.psi)));
        const double raw_width = observe(s.g, s.V, s.psi).width[0] / w0 - 1.0;

        field4_copy(s.g.N, start, s.psi);
        double e_pass[2] = {};
        for (int pass = 0; pass < 2; ++pass) {
            const Filter flt = {energy(s), 1.5};
            const long n = static_cast<long>(std::ceil(filter_duration(flt.tau) / dt));
            filter_begin(s.g, acc);
            for (long k = 0; k <= n; ++k) {
                filter_add(s.g, s.p, flt, dt * static_cast<double>(k), (k == 0 || k == n) ? 0.5 * dt : dt, s.psi, acc);
                if (k < n) split_step(s.g, s.p, s.fft, local_of(s.V), s.psi, dt);
            }
            filter_end(s.g, acc, s.psi);
            e_pass[pass] = energy(s);
        }
        field4_copy(s.g.N, s.psi, start);
        const double w1 = observe(s.g, s.V, s.psi).width[0];
        run_split(s, dt, 450);
        const double defect = 1.0 - std::sqrt(norm2(overlap(s.g, start, s.psi)));
        const double width = observe(s.g, s.V, s.psi).width[0] / w1 - 1.0;
        std::printf("       energy after pass 1: %.8f, after pass 2: %.8f\n", e_pass[0], e_pass[1]);
        std::printf("       1 - |<Psi(0)|Psi(t)>|: packet %.3e, filtered %.3e\n", raw_defect, defect);
        between("the packet itself is not stationary: 1 - |overlap|", raw_defect, 1e-3, 1.0);
        below("filtered state: 1 - |<Psi(0)|Psi(t)>| after the same time", defect, 1e-7);
        below("filtered state: relative change of its width", width, 1e-6);
        between("        against the packet's", std::fabs(raw_width), 1e-3, 10.0);
        below("energy settled between the two passes", e_pass[1] - e_pass[0], 1e-3);
        field4_free(acc);
        field4_free(start);
        sim_free(s);
    }
}


// ====================================================== the initial condition

// Psi_a(r, 0) = f(r) w_a: the four amplitudes w, read as the components of Psi
// or as the amplitudes of the free solutions. References: the amplitudes
// themselves, the explicit Sigma matrices, sums over the momentum distribution.
// Average of fn(k) over a Gaussian momentum distribution of mean k0 and rms
// width sk, by quadrature (independent of the grid and of the FFT).
template <class Fn>
double gauss_average(double k0, double sk, Fn fn) {
    double num = 0.0, den = 0.0;
    for (int i = -20000; i <= 20000; ++i) {
        const double k = k0 + 12.0 * sk * i / 20000.0;
        const double w = std::exp(-0.5 * (k - k0) * (k - k0) / (sk * sk));
        num += w * fn(k);
        den += w;
    }
    return num / den;
}

void test_initial_condition() {
    section("14. The initial condition: four amplitudes, as components and as free solutions");
    {
        // how a complex amplitude is written in a config file
        const struct {
            const char* text;
            double re, im;
        } good[] = {{"1", 1, 0},       {"-0.5", -0.5, 0}, {"i", 0, 1},          {"-i", 0, -1},
                    {"+i", 0, 1},      {"2i", 0, 2},      {"1+2i", 1, 2},       {"0.5-i", 0.5, -1},
                    {"1+i", 1, 1},     {"-2.5i", 0, -2.5}, {"-3e-1+2.5e2i", -0.3, 250}, {"1e2-1e-2i", 100, -0.01}};
        const char* bad[] = {"", "x", "+", "1+", "1+2", "2i3", "1 +i", "i1", "1+2j", "1+2i+3"};
        double worst = 0.0;
        for (const auto& e : good) {
            cplx z{9.0, 9.0};
            worst = std::fmax(worst, parse_complex(e.text, z) ? std::fabs(z.re - e.re) + std::fabs(z.im - e.im) : 1.0);
            char text[64];
            complex_format(cplx{e.re, e.im}, text, sizeof text);  // and back through the writer
            worst = std::fmax(worst, parse_complex(text, z) ? std::fabs(z.re - e.re) + std::fabs(z.im - e.im) : 1.0);
        }
        int accepted = 0;
        for (const char* text : bad) {
            cplx z{};
            accepted += parse_complex(text, z) ? 1 : 0;
        }
        below("complex amplitudes 1, -i, 2i, 1+2i, 0.5-i, ...: read value - written value", worst, 1e-15);
        below("malformed amplitudes accepted (of 10)", accepted, 0.5);
    }

    const Params p = {1.0, 1.0, 5.0};  // strongly relativistic: p ~ m c
    Sim s = sim_make(32, 32, 32, 16.0, 16.0, 16.0, p);
    Packet pk = gauss({0.5, -1.0, 0.25}, {1.0, 0.8, 1.2}, {2.0, -1.0, 1.5}, {0, 0, 1}, false);
    zc w[4];
    double w2 = 0.0;
    for (int a = 0; a < 4; ++a) {
        pk.spinor[a] = cplx{rnd(), rnd()};
        w[a] = Z(pk.spinor[a]);
        w2 += std::norm(w[a]);
    }
    {
        // basis = components: every component is the same function of position times its amplitude
        packet_init(s.g, s.p, s.fft, pk, s.psi);
        double worst = 0.0, scale = 0.0;
        for (long i = 0; i < s.g.N; ++i) {
            for (int a = 1; a < 4; ++a) {
                worst = std::fmax(worst, std::abs(Z(s.psi.c[a][i]) * w[0] - Z(s.psi.c[0][i]) * w[a]));
            }
            scale = std::fmax(scale, std::abs(Z(s.psi.c[0][i])));
        }
        const Obs o = observe(s.g, s.V, s.psi);
        double part = 0.0;
        for (int a = 0; a < 4; ++a) part = std::fmax(part, std::fabs(o.comp[a] - std::norm(w[a]) / w2));
        // the weights are sums over N = 32768 points: rounding of at most N eps = 7e-12
        below("components: Psi_a(r) w_1 - Psi_1(r) w_a at every point (relative)", worst / scale, 1e-14);
        below("components: weight of component a - |w_a|^2 / |w|^2", part, 1e-11);
        below("        the four weights add up to 1", o.comp[0] + o.comp[1] + o.comp[2] + o.comp[3] - 1.0, 1e-11);
    }
    {
        // basis = energy: the same four numbers are amplitudes of the free solutions,
        // (E > 0, up), (E > 0, down), (E < 0, up), (E < 0, down), for every momentum
        const double e_mean = k_average(s.g, s.p, s.fft, s.psi, s.work, [](const double*, double E) { return E; });
        pk.basis = kEnergy;
        packet_init(s.g, s.p, s.fft, pk, s.psi);
        const KObs k = observe_k(s.g, s.p, s.fft, s.psi, s.work);
        const double minus = (std::norm(w[2]) + std::norm(w[3])) / w2;
        double spin = 0.0;
        for (int d = 0; d < 3; ++d) spin = std::fmax(spin, std::fabs(k.mean_spin[d] - expect(S[d], w).real() / w2));
        const double e_now = k_average(s.g, s.p, s.fft, s.psi, s.work, [](const double*, double E) { return E; });
        std::printf("       random amplitudes: weight of negative energies %.6f, <E> = %.6f m c^2\n",
                    minus, e_mean / rest_energy(p));
        below("energy: P_minus - (|w_3|^2 + |w_4|^2) / |w|^2", k.p_minus - minus, 1e-13);
        below("energy: mean spin - w^+ Sigma w / |w|^2", spin, 1e-12);
        below("energy: momentum distribution unchanged, <E> relative", e_now / e_mean - 1.0, 1e-13);
        below("energy: kinetic - ((1 - 2 P_minus) <E> - m c^2), relative",
              (k.kinetic - ((1.0 - 2.0 * minus) * e_mean - rest_energy(p))) / e_mean, 1e-13);

        // the two pure cases: an electron, and a packet of negative energy that moves against its momentum
        for (int negative = 0; negative < 2; ++negative) {
            for (int a = 0; a < 4; ++a) pk.spinor[a] = cplx{0.0, 0.0};
            pk.spinor[negative ? 2 : 0] = cplx{0.6, 0.0};
            pk.spinor[negative ? 3 : 1] = cplx{0.0, 0.8};  // spin along (0, 0.96, -0.28)
            packet_init(s.g, s.p, s.fft, pk, s.psi);
            const KObs kp = observe_k(s.g, s.p, s.fft, s.psi, s.work);
            double worst = 0.0;
            for (int d = 0; d < 3; ++d) {
                const double vg = k_average(s.g, s.p, s.fft, s.psi, s.work,
                                            [&](const double* q, double E) { return s.p.c * q[d] / E; });
                worst = std::fmax(worst, std::fabs(kp.vel[d] - (negative ? -vg : vg)));
            }
            if (negative) {
                std::printf("       negative energy: <v> = (%.4f, %.4f, %.4f) for k0 = (2, -1, 1.5)\n",
                            kp.vel[0], kp.vel[1], kp.vel[2]);
                below("w = (0, 0, a, b): P_minus - 1", kp.p_minus - 1.0, 1e-13);
                below("        <v> + <c^2 p / E>", worst, 1e-12);
            } else {
                below("w = (a, b, 0, 0): P_minus", kp.p_minus, 1e-13);
                below("        <v> - <c^2 p / E>", worst, 1e-12);
            }
            below("        mean spin - (0, 0.96, -0.28)",
                  std::fabs(kp.mean_spin[0]) + std::fabs(kp.mean_spin[1] - 0.96) + std::fabs(kp.mean_spin[2] + 0.28), 1e-12);
        }
    }
    sim_free(s);
    {
        // One dimension along z: the four equations fall apart into the pairs
        // (psi1, psi3) and (psi2, psi4). An electron with spin up never
        // populates psi2 and psi4, whatever the potential does.
        const Params p1 = {1.0, 1.0, 10.0};
        Sim m = sim_make(1, 1, 256, 1, 1, 32.0, p1);
        potential_init(m.g, term("gauss", {{"V0", 1.5}, {"w", 0.7}}), m.V);
        packet_init(m.g, m.p, m.fft, gauss({0, 0, -6.0}, {1, 1, 1.0}, {0, 0, 2.0}, {0, 0, 1}, true), m.psi);
        const Obs o0 = observe(m.g, m.V, m.psi);
        // the lower part of the free positive-energy spinor: |sigma.q|^2 / 2E(E + mc^2) = (E - mc^2) / 2E
        const double small = k_average(m.g, m.p, m.fft, m.psi, m.work,
                                       [&](const double*, double E) { return (E - rest_energy(p1)) / (2.0 * E); });
        run_split(m, 0.005, 1000);
        const Obs o1 = observe(m.g, m.V, m.psi);
        std::printf("       weights (n1, n2, n3, n4): start (%.6f, %g, %.3e, %g), end (%.6f, %g, %.3e, %g)\n",
                    o0.comp[0], o0.comp[1], o0.comp[2], o0.comp[3], o1.comp[0], o1.comp[1], o1.comp[2], o1.comp[3]);
        below("1D, spin up: weight of psi3 at the start - <(E - m c^2) / 2E>", o0.comp[2] - small, 1e-14);
        below("        after the barrier: weight of psi2 and psi4", o1.comp[1] + o1.comp[3], 1e-300);
        sim_free(m);
    }
    {
        // what cannot be an initial condition is refused with a reason
        Sim m = sim_make(1, 1, 64, 1, 1, 32.0, Params{1.0, 1.0, 10.0});
        Packet q = packet_make("gauss");
        q.spinor[0] = cplx{0.0, 0.0};
        below("a spinor of four zeros is refused", packet_fill(m.g, m.p, m.fft, &q, 1, m.psi) != nullptr ? 0.0 : 1.0, 0.5);
        q.spinor[2] = cplx{1.0, 0.0};
        below("        (0, 0, 1, 0) is accepted by the Dirac equation",
              packet_fill(m.g, m.p, m.fft, &q, 1, m.psi) == nullptr ? 0.0 : 1.0, 0.5);
        m.p.equation = kSchroedinger;
        below("        and refused by the Schroedinger equation, which has two components",
              packet_fill(m.g, m.p, m.fft, &q, 1, m.psi) != nullptr ? 0.0 : 1.0, 0.5);
        sim_free(m);
    }
    {
        // 1D, spin along the motion: the free solutions are Psi(k) = f(k) (cos t, sin t)
        // on (psi1, psi3) with tan 2t = hbar k / m c, so the position variance of the
        // density is that of f plus <(dt/dk)^2> = (hbar / 2 m c)^2 <(m c^2 / E)^4>;
        // read as components it is that of f alone.
        const Params p1 = {1.0, 1.0, 1.0};
        const double sigma = 1.0, k0 = 1.0, mc2 = rest_energy(p1);
        Sim m = sim_make(1, 1, 1024, 1, 1, 80.0, p1);
        const double lc = p1.hbar / (p1.m * p1.c);
        const double add = 0.25 * lc * lc * gauss_average(k0, 1.0 / (2.0 * sigma), [&](double k) {
            const double r = mc2 / std::sqrt(p1.c * p1.c * k * k + mc2 * mc2);
            return r * r * r * r;
        });
        packet_init(m.g, m.p, m.fft, gauss({0, 0, 0}, {1, 1, sigma}, {0, 0, k0}, {0, 0, 1}, true), m.psi);
        const double w_energy = observe(m.g, m.V, m.psi).width[2];
        packet_init(m.g, m.p, m.fft, gauss({0, 0, 0}, {1, 1, sigma}, {0, 0, k0}, {0, 0, 1}, false), m.psi);
        const double w_comp = observe(m.g, m.V, m.psi).width[2];
        std::printf("       c = 1, k0 = 1, sigma = 1: rms width %.10f (free solutions), %.10f (components)\n", w_energy, w_comp);
        below("free solutions: width^2 - (sigma^2 + (lambda_C/2)^2 <(m c^2/E)^4>)", w_energy * w_energy - sigma * sigma - add, 1e-12);
        below("        components: width - sigma", w_comp - sigma, 1e-12);
        sim_free(m);
    }
}

// ============================================================= Schroedinger

// The Schroedinger equation i hbar dpsi/dt = (p^2 / 2m + V) psi on the grid,
// packet and potential of the Dirac runs. References: the closed-form Gaussian
// packet, the order of the splitting, continuity, and the Dirac equation
// itself, which must approach it as 1 / c^2.

// The free Gaussian packet in closed form:
//   psi(z, t) = (2 pi s^2)^(-1/4) (1 + i tau)^(-1/2)
//               exp(-(z - z0 - v t)^2 / (4 s^2 (1 + i tau)) + i k0 (z - z0 - v t / 2)),
//   tau = hbar t / (2 m s^2),  v = hbar k0 / m.
zc gauss_packet(const Params& p, double sigma, double z0, double k0, double z, double t) {
    const zc one_itau(1.0, p.hbar * t / (2.0 * p.m * sigma * sigma));
    const double v = p.hbar * k0 / p.m, d = z - z0 - v * t;
    return std::pow(2.0 * kPi * sigma * sigma, -0.25) / std::sqrt(one_itau)
           * std::exp(-d * d / (4.0 * sigma * sigma * one_itau) + zc(0.0, k0 * (z - z0 - 0.5 * v * t)));
}

// Barrier of section 6 met by the packet of section 6; returns the mean
// position at the end, and the probability found beyond the barrier.
double barrier_run(const Params& p, long steps, double* beyond, Field4* keep) {
    Sim s = sim_make(1, 1, 256, 1, 1, 32.0, p);
    potential_init(s.g, term("gauss", {{"V0", 1.5}, {"w", 0.7}}), s.V);
    packet_init(s.g, s.p, s.fft, gauss({0, 0, -6.0}, {1, 1, 1.0}, {0, 0, 2.0}, {0, 0, 1}, true), s.psi);
    run_split(s, 5.0 / static_cast<double>(steps), steps);
    double right = 0.0;
    for (int iz = s.g.n[2] / 2; iz < s.g.n[2]; ++iz) {
        right += (norm2(s.psi.c[0][iz]) + norm2(s.psi.c[1][iz]) + norm2(s.psi.c[2][iz]) + norm2(s.psi.c[3][iz])) * s.g.dV;
    }
    if (beyond != nullptr) *beyond = right;
    if (keep != nullptr) field4_copy(s.g.N, s.psi, *keep);
    const double z = observe(s.g, s.V, s.psi).pos[2];
    sim_free(s);
    return z;
}

void test_schroedinger() {
    section("15. The Schroedinger equation on the same grid, packet and potential");
    {
        // free packet against the closed form, with hbar and m different from 1
        const Params p = {0.7, 1.3, 10.0, kSchroedinger};
        const double sigma = 1.5, z0 = -30.0, k0 = 2.0, T = 8.0;
        Sim s = sim_make(1, 1, 2048, 1, 1, 160.0, p);
        const Packet pk = gauss({0, 0, z0}, {1, 1, sigma}, {0, 0, k0}, {0, 0, 1}, true);
        packet_init(s.g, s.p, s.fft, pk, s.psi);
        const KObs k0obs = observe_k(s.g, s.p, s.fft, s.psi, s.work);
        free_propagate(s.g, s.p, s.fft, T, s.psi);
        double diff = 0.0;
        for (int iz = 0; iz < s.g.n[2]; ++iz) {
            diff += std::norm(Z(s.psi.c[0][iz]) - gauss_packet(p, sigma, z0, k0, coord(s.g, 2, iz), T)) * s.g.dV;
        }
        const Obs o = observe(s.g, s.V, s.psi);
        const double tau = p.hbar * T / (2.0 * p.m * sigma * sigma);
        std::printf("       after T = %.0f: centre %.6f, width %.6f (started at %.0f with %.1f)\n",
                    T, o.pos[2], o.width[2], z0, sigma);
        below("free packet: |psi - closed form|, L2", std::sqrt(diff), 1e-11);
        below("        centre - (z0 + hbar k0 T / m)", o.pos[2] - (z0 + p.hbar * k0 * T / p.m), 1e-10);
        below("        width - sigma sqrt(1 + tau^2)", o.width[2] - sigma * std::sqrt(1.0 + tau * tau), 1e-10);
        below("        <v> - hbar k0 / m", k0obs.vel[2] - p.hbar * k0 / p.m, 1e-12);
        below("        kinetic - (hbar^2 k0^2 / 2m + hbar^2 / 8 m sigma^2)",
              k0obs.kinetic - (p.hbar * p.hbar * k0 * k0 / (2.0 * p.m) + p.hbar * p.hbar / (8.0 * p.m * sigma * sigma)), 1e-12);
        below("        norm - 1", o.norm - 1.0, 1e-12);
        below("        lower components stay empty", o.lower, 1e-300);

        // c is not in the equation: the same run with another c
        Field4 other = field4_alloc(s.g.N);
        field4_copy(s.g.N, s.psi, other);
        s.p.c = 137.0;
        packet_init(s.g, s.p, s.fft, pk, s.psi);
        free_propagate(s.g, s.p, s.fft, T, s.psi);
        below("        the same with c = 137 instead of 10: L2 distance", l2_diff(s.g, s.psi, other), 1e-12);
        field4_free(other);
        sim_free(s);
    }
    {
        // group velocity of the two equations against the slope of E(p), by difference quotient
        const double k[3] = {0.0, 0.0, 7.0};
        const double h = 1e-4;
        double worst = 0.0;
        for (int eq = 0; eq < 2; ++eq) {
            const Params p = {0.7, 1.3, 10.0, eq};
            auto energy_of = [&](double kz) {
                const double mom = p.hbar * kz;
                return eq == kSchroedinger ? mom * mom / (2.0 * p.m)
                                           : std::sqrt(p.c * p.c * mom * mom + std::pow(rest_energy(p), 2));
            };
            double v[3];
            group_velocity(p, k, v);
            worst = std::fmax(worst, std::fabs(v[2] - (energy_of(k[2] + h) - energy_of(k[2] - h)) / (2.0 * h * p.hbar)));
        }
        below("group velocity - dE/dp, both equations (difference quotient)", worst, 1e-8);
    }
    {
        // with a potential: the splitting is of second order and conserves the energy to that order
        const Params p = {1.0, 1.0, 10.0, kSchroedinger};
        Sim s = sim_make(1, 1, 256, 1, 1, 32.0, p);
        Field4 a = field4_alloc(s.g.N), b = field4_alloc(s.g.N), c = field4_alloc(s.g.N);
        barrier_run(p, 1000, nullptr, &a);
        barrier_run(p, 2000, nullptr, &b);
        double beyond = 0.0;
        barrier_run(p, 4000, &beyond, &c);
        between("barrier: error falls by 2^2 when dt halves", l2_diff(s.g, a, b) / l2_diff(s.g, b, c), 3.9, 4.1);
        between("        part of the packet passes", beyond, 0.05, 0.95);
        potential_init(s.g, term("gauss", {{"V0", 1.5}, {"w", 0.7}}), s.V);
        const Packet pk = gauss({0, 0, -6.0}, {1, 1, 1.0}, {0, 0, 2.0}, {0, 0, 1}, true);
        double drift[2];
        for (int fine = 0; fine < 2; ++fine) {
            packet_init(s.g, s.p, s.fft, pk, s.psi);
            const double e0 = energy(s);
            double worst = 0.0;
            for (int n = 0; n < 50; ++n) {
                run_split(s, 5.0 / (fine ? 4000.0 : 2000.0), fine ? 80 : 40);
                worst = std::fmax(worst, std::fabs(energy(s) - e0));
            }
            drift[fine] = worst;
            if (fine) below("        norm - 1 after 4000 steps", observe(s.g, s.V, s.psi).norm - 1.0, 1e-11);
        }
        std::printf("       largest |E(t) - E(0)|: %.3e (2000 steps), %.3e (4000 steps)\n", drift[0], drift[1]);
        between("        the energy error falls by 2^2 when dt halves", drift[0] / drift[1], 3.8, 4.2);
        field4_free(a);
        field4_free(b);
        field4_free(c);
        sim_free(s);
    }
    {
        // continuity with the Schroedinger current (hbar / m) Im psi^+ grad psi
        double t_coarse = 0.0, t_fine = 0.0;
        const Params p = {1.0, 1.0, 10.0, kSchroedinger};
        const double e_coarse = probe_mismatch(256, p, &t_coarse);
        const double e_fine = probe_mismatch(512, p, &t_fine);
        below("detector: integral of (flux_lo - flux_hi) dt - probability arrived, N = 512", e_fine, 3e-5);
        between("        that mismatch falls by 2^2 when the grid is refined", e_coarse / e_fine, 3.5, 4.5);
    }
    {
        // the integral of the current density is the mean velocity, for either
        // equation: a sum over positions against a sum over momenta
        double worst[2] = {};
        for (int eq = 0; eq < 2; ++eq) {
            const Params p = {1.0, 1.0, 10.0, eq};
            Sim s = sim_make(64, 32, 1, 32.0, 16.0, 1, p);
            double* j = static_cast<double*>(std::calloc(static_cast<std::size_t>(s.g.N), sizeof(double)));
            potential_init(s.g, term("gauss", {{"V0", -1.0}, {"w", 1.2}, {"x0", 1.0}, {"y0", 0.5}}), s.V);
            packet_init(s.g, s.p, s.fft, gauss({-4.0, 1.0, 0}, {1.5, 1.2, 1}, {1.6, -0.7, 0}, {1, 0, 1}, true), s.psi);
            run_split(s, 0.002, 500);
            const KObs k = observe_k(s.g, s.p, s.fft, s.psi, s.work);
            for (int d = 0; d < 3; ++d) {
                current_density(s.g, s.p, s.fft, s.psi, d, s.work, j);
                double sum = 0.0;
                for (long i = 0; i < s.g.N; ++i) sum += j[i];
                worst[eq] = std::fmax(worst[eq], std::fabs(sum * s.g.dV - k.vel[d]));
            }
            std::free(j);
            sim_free(s);
        }
        below("integral of the current density - <v>, Dirac (c alpha)", worst[kDirac], 1e-12);
        below("integral of the current density - <v>, Schroedinger (p / m)", worst[kSchroedinger], 1e-12);
    }
    {
        // What the two currents differ by. An electron at rest with spin up:
        // the Schroedinger current vanishes, the Dirac current circulates
        // about the spin. To lowest order in 1/c it is the current of the spin
        // magnetisation, j = curl of (hbar / 2m) Psi^+ sigma Psi; for the Gaussian
        // rho = exp(-r^2 / 2 s^2) / (2 pi s^2) that is j_x = -(hbar / 2m) (y / s^2) rho.
        // The next order is (hbar / m c s)^2 = 1 / 900 at c = 20, so the
        // departure must fall by 4 (1 +- 0.02) from c = 20 to c = 40.
        const double sigma = 1.5;
        double off[3] = {};
        for (int n = 0; n < 3; ++n) {
            const Params p = {1.0, 1.0, n == 1 ? 40.0 : 20.0, n == 2 ? kSchroedinger : kDirac};
            Sim s = sim_make(64, 64, 1, 24.0, 24.0, 1, p);
            double* j = static_cast<double*>(std::calloc(static_cast<std::size_t>(s.g.N), sizeof(double)));
            packet_init(s.g, s.p, s.fft, gauss({0, 0, 0}, {sigma, sigma, 1}, {0, 0, 0}, {0, 0, 1}, true), s.psi);
            current_density(s.g, s.p, s.fft, s.psi, 0, s.work, j);
            double worst = 0.0, peak = 0.0;
            for (int iy = 0; iy < s.g.n[1]; ++iy)
                for (int ix = 0; ix < s.g.n[0]; ++ix) {
                    const double x = coord(s.g, 0, ix), y = coord(s.g, 1, iy);
                    const double rho = std::exp(-(x * x + y * y) / (2.0 * sigma * sigma)) / (2.0 * kPi * sigma * sigma);
                    const double ref = (n == 2) ? 0.0 : -(p.hbar / (2.0 * p.m)) * (y / (sigma * sigma)) * rho;
                    worst = std::fmax(worst, std::fabs(j[ix + s.g.stride[1] * iy] - ref));
                    peak = std::fmax(peak, std::fabs(-(p.hbar / (2.0 * p.m)) * (y / (sigma * sigma)) * rho));
                }
            off[n] = worst / peak;
            std::free(j);
            sim_free(s);
        }
        std::printf("       Dirac current of a packet at rest - curl (hbar/2m) rho s, relative: %.3e (c = 20), %.3e (c = 40)\n",
                    off[0], off[1]);
        between("at rest, spin up: the Dirac current is the spin current; departure falls as 1/c^2",
                off[0] / off[1], 3.92, 4.08);
        below("        the Schroedinger current of the same packet (relative to that)", off[2], 1e-14);
    }
    {
        // the spin does nothing: the well of section 10, which deflects the two
        // spins of the Dirac electron to opposite sides
        const double vy_dirac = soc_run(10.0, +1.0, 0.1, nullptr) - soc_run(10.0, -1.0, 0.1, nullptr);
        double vy[2] = {}, turn = 0.0;
        for (int down = 0; down < 2; ++down) {
            const Params p = {1.0, 1.0, 10.0, kSchroedinger};
            Sim s = sim_make(64, 32, 1, 32.0, 16.0, 1, p);
            potential_init(s.g, term("gauss", {{"V0", kSocV0}, {"w", kSocW}}), s.V);
            Packet pk = gauss({kSocX0, 0, 0}, {kSocS0, kSocS0, 1}, {kSocK0, 0, 0}, {0, 0, 1}, true);
            if (down) point_spin(pk, {0.48, -0.6, -0.64});  // a tilted spin, mostly down
            packet_init(s.g, s.p, s.fft, pk, s.psi);
            const KObs k0obs = observe_k(s.g, s.p, s.fft, s.psi, s.work);
            run_split(s, kSocT / 600.0, 600);
            const KObs k1 = observe_k(s.g, s.p, s.fft, s.psi, s.work);
            vy[down] = k1.vel[1];
            for (int d = 0; d < 3; ++d) turn = std::fmax(turn, std::fabs(k1.mean_spin[d] - k0obs.mean_spin[d]));
            sim_free(s);
        }
        std::printf("       v_y(spin up) - v_y(spin down): Dirac %.3e, Schroedinger %.3e\n", vy_dirac, vy[0] - vy[1]);
        below("2D well: v_y(up) - v_y(other spin)", vy[0] - vy[1], 1e-13);
        below("        the mean spin does not move", turn, 1e-13);
        between("        while the Dirac equation gives v_y(up) - v_y(down)", std::fabs(vy_dirac), 1e-5, 1e-2);
    }
    {
        // The Dirac equation approaches it as 1 / c^2. Same grid, packet,
        // barrier and time step; D(c) = Dirac - Schroedinger for the mean
        // position and for the probability beyond the barrier. With
        // D = a / c^2 + b / c^4 the ratio D(c) / D(2c) is 4 (1 + 3b / 4a c^2).
        // b / a is of the order of the squared momentum, k0^2 = 4; allowing
        // twice that either way the ratio lies within 4 (1 +- 6 / c^2).
        const long steps = 80000;  // (2 m c^2 + max V) dt / hbar = 0.2 at c = 40
        double beyond_s = 0.0;
        const double z_s = barrier_run(Params{1.0, 1.0, 10.0, kSchroedinger}, steps, &beyond_s, nullptr);
        double dz[3], db[3];
        for (int n = 0; n < 3; ++n) {
            const double c = 10.0 * (1 << n);
            double beyond = 0.0;
            dz[n] = barrier_run(Params{1.0, 1.0, c}, steps, &beyond, nullptr) - z_s;
            db[n] = beyond - beyond_s;
            std::printf("       c = %2.0f: Dirac - Schroedinger: <z> %+.4e (x c^2 = %+.3f), beyond the barrier %+.4e\n",
                        c, dz[n], dz[n] * c * c, db[n]);
        }
        between("<z>: D(10) / D(20)", dz[0] / dz[1], 3.76, 4.24);
        between("<z>: D(20) / D(40)", dz[1] / dz[2], 3.94, 4.06);
        between("probability beyond the barrier: D(10) / D(20)", db[0] / db[1], 3.76, 4.24);
        between("probability beyond the barrier: D(20) / D(40)", db[1] / db[2], 3.94, 4.06);
    }
}

void test_sum_of_packets() {
    section("16. A sum of packets: one electron in a superposition");
    {
        // Schroedinger: two packets running into each other, against the sum of
        // the two closed forms; at the end they overlap and interfere.
        const Params p = {0.7, 1.3, 10.0, kSchroedinger};
        const double sigma = 1.5, z0 = 12.0, k0 = 2.0, T = 11.0;
        const zc a(1.0, 0.0), b(0.0, 0.5);
        Sim s = sim_make(1, 1, 2048, 1, 1, 160.0, p);
        Packet pk[2] = {gauss({0, 0, -z0}, {1, 1, sigma}, {0, 0, k0}, {0, 0, 1}, true),
                        gauss({0, 0, z0}, {1, 1, sigma}, {0, 0, -k0}, {0, 0, 1}, true)};
        pk[0].spinor[0] = cplx{a.real(), a.imag()};
        pk[1].spinor[0] = cplx{b.real(), b.imag()};
        const char* why = packet_fill(s.g, s.p, s.fft, pk, 2, s.psi);
        free_propagate(s.g, s.p, s.fft, T, s.psi);
        double norm = 0.0, cross = 0.0, diff = 0.0;
        for (int iz = 0; iz < s.g.n[2]; ++iz) {
            const double z = coord(s.g, 2, iz);
            const zc fa = a * gauss_packet(p, sigma, -z0, k0, z, T), fb = b * gauss_packet(p, sigma, z0, -k0, z, T);
            norm += std::norm(fa + fb) * s.g.dV;
            cross += std::fabs(2.0 * std::real(std::conj(fa) * fb)) * s.g.dV;
        }
        for (int iz = 0; iz < s.g.n[2]; ++iz) {
            const double z = coord(s.g, 2, iz);
            const zc ref = (a * gauss_packet(p, sigma, -z0, k0, z, T) + b * gauss_packet(p, sigma, z0, -k0, z, T))
                           / std::sqrt(norm);
            diff += std::norm(Z(s.psi.c[0][iz]) - ref) * s.g.dV;
        }
        std::printf("       at T = %.0f the interference term carries %.3f of the density\n", T, cross / norm);
        below("two packets, amplitudes 1 and 0.5i: refused?", why == nullptr ? 0.0 : 1.0, 0.5);
        below("        |psi - (a psi_a + b psi_b) / N|, L2, against the closed forms", std::sqrt(diff), 1e-12);
        between("        the state tested interferes: |2 Re psi_a* psi_b| / |psi|^2", cross / norm, 0.1, 1.0);
        sim_free(s);
    }
    {
        // Dirac: weight 1 of an electron with spin up (free solutions) at z = -10,
        // weight 3 of a packet with spin down and empty lower components at
        // z = +10. In 1D along z the two spins do not mix, so every quantity
        // below is the weighted sum of the two, with no cross terms.
        const Params p = {1.0, 1.0, 10.0};
        const double sigma = 1.5, sk = 1.0 / (2.0 * sigma), mc2 = rest_energy(p);
        Sim s = sim_make(1, 1, 1024, 1, 1, 80.0, p);
        Packet pk[2] = {gauss({0, 0, -10.0}, {1, 1, sigma}, {0, 0, 1.0}, {0, 0, 1}, true),
                        gauss({0, 0, 10.0}, {1, 1, sigma}, {0, 0, -1.0}, {0, 0, -1}, false)};
        for (int c = 0; c < 4; ++c) pk[1].spinor[c] = std::sqrt(3.0) * pk[1].spinor[c];
        const char* why = packet_fill(s.g, s.p, s.fft, pk, 2, s.psi);
        double left = 0.0;
        for (int iz = 0; iz < s.g.n[2]; ++iz) {
            if (coord(s.g, 2, iz) < 0.0) {
                for (int c = 0; c < 4; ++c) left += norm2(s.psi.c[c][iz]) * s.g.dV;
            }
        }
        const KObs k = observe_k(s.g, s.p, s.fft, s.psi, s.work);
        auto E = [&](double kz) { return std::sqrt(p.c * p.c * kz * kz + mc2 * mc2); };
        const double pm_b = gauss_average(-1.0, sk, [&](double kz) { return (E(kz) - mc2) / (2.0 * E(kz)); });
        const double t_a = gauss_average(1.0, sk, [&](double kz) { return E(kz) - mc2; });
        below("weights 1 and 3, energy and components basis: refused?", why == nullptr ? 0.0 : 1.0, 0.5);
        below("        probability at z < 0 - 1/4", left - 0.25, 1e-10);  // tails across z = 0: ~3e-12
        below("        mean spin - (1 - 3) / 4", k.mean_spin[2] + 0.5, 1e-14);
        below("        P_minus - (3/4) <(E - m c^2) / 2E> of the second", k.p_minus - 0.75 * pm_b, 1e-12);
        below("        kinetic - (1/4) <E - m c^2> of the first (the second has none)", k.kinetic - 0.25 * t_a, 1e-12);
        sim_free(s);
    }
    {
        // The equation is linear: the run of a sum is the sum of the runs. 2D,
        // a well, one packet of free solutions and one of components.
        const Params p = {1.0, 1.0, 5.0};
        const int steps = 50;
        const double dt = 0.01;
        Sim s = sim_make(64, 64, 1, 16.0, 16.0, 1, p);
        potential_init(s.g, term("gauss", {{"V0", -3.0}, {"w", 1.0}}), s.V);
        Packet pk[2] = {gauss({-3.0, 0, 0}, {1.0, 1.2, 1}, {1.0, 0.5, 0}, {1, 0, 0}, true),
                        gauss({3.0, 1.0, 0}, {0.8, 0.8, 1}, {-1.0, 0, 0}, {0, 0, 1}, false)};
        pk[1].spinor[1] = cplx{1.0, 1.0};
        pk[1].spinor[2] = cplx{0.3, 0.0};
        double len[2];
        for (int n = 0; n < 2; ++n) {
            len[n] = 0.0;
            for (int c = 0; c < 4; ++c) len[n] += norm2(pk[n].spinor[c]);
            len[n] = std::sqrt(len[n]);
        }
        Field4 one[2] = {field4_alloc(s.g.N), field4_alloc(s.g.N)};
        for (int n = 0; n < 2; ++n) {
            packet_init(s.g, s.p, s.fft, pk[n], one[n]);
            for (int k = 0; k < steps; ++k) split_step(s.g, s.p, s.fft, local_of(s.V), one[n], dt);
        }
        packet_fill(s.g, s.p, s.fft, pk, 2, s.psi);
        for (int k = 0; k < steps; ++k) split_step(s.g, s.p, s.fft, local_of(s.V), s.psi, dt);
        for (int c = 0; c < 4; ++c) {
            for (long i = 0; i < s.g.N; ++i) one[0].c[c][i] = len[0] * one[0].c[c][i] + len[1] * one[1].c[c][i];
        }
        normalize(s.g, one[0]);
        below("2D well: run of the sum - sum of the runs (|w| each, normalised), L2", l2_diff(s.g, s.psi, one[0]), 1e-12);
        field4_free(one[0]);
        field4_free(one[1]);
        sim_free(s);
    }
    {
        // `plus` in the grammar: each packet keeps its own lines, the lines
        // that follow describe the last one, and a written config reads back.
        Config c = config_default();
        const char* lines[][5] = {{"packet", "gauss", "sz=1", nullptr},  {"r0", "0", "0", "-5", nullptr},
                                  {"plus", "ring", "s=0.5", nullptr},    {"r0", "1", "2", "3", nullptr},
                                  {"spinor", "0", "i", "0", "0"},        {"plus", "gauss", nullptr},
                                  {"basis", "components", nullptr}};
        int refused = 0;
        for (const auto& l : lines) {
            int ntok = 0;
            while (ntok < 4 && l[1 + ntok] != nullptr) ++ntok;
            refused += config_set(c, l[0], ntok, l + 1) != nullptr ? 1 : 0;
        }
        const bool fields = c.npacket == 3 && c.packet[0].r0[2] == -5.0 && c.packet[0].p[2] == 1.0
                            && c.packet[1].shape == envelope_find("ring") && c.packet[1].r0[1] == 2.0
                            && c.packet[1].spinor[1].im == 1.0 && c.packet[1].spinor[0].re == 0.0
                            && c.packet[0].basis == kEnergy && c.packet[2].basis == kComponents
                            && c.packet[2].r0[2] == 0.0;
        char path[] = "/tmp/dirac_test_XXXXXX";
        const int fd = mkstemp(path);
        std::FILE* f = (fd >= 0) ? fdopen(fd, "w") : nullptr;
        char diff[kTextLen] = "unwritten";
        if (f != nullptr) {
            config_write(f, c, "");
            std::fclose(f);
            Config back = config_default();
            char why[kTextLen];
            if (config_read_file(back, path, why)) {
                static char wrote[8192], reread[8192];
                config_text(c, wrote, sizeof wrote);
                config_text(back, reread, sizeof reread);
                const bool same = wrote[0] != '\0' && std::strcmp(wrote, reread) == 0;
                std::snprintf(diff, sizeof diff, "%s", same ? "" : "the configuration read back is written differently");
            } else {
                std::snprintf(diff, sizeof diff, "%s", why);
            }
            std::remove(path);
        }
        const char* none[] = {"none"};
        refused += config_set(c, "plus", 1, none) != nullptr ? 1 : 0;
        below("plus: lines refused (of 8)", refused, 0.5);
        below("        each packet holds what its own lines set", fields ? 0.0 : 1.0, 0.5);
        if (diff[0] != '\0') std::printf("       differs after reading back: %s\n", diff);
        below("        three packets written and read back: differences", diff[0] == '\0' ? 0.0 : 1.0, 0.5);
        below("        plus = none keeps the first packet only", c.npacket == 1 && c.packet[0].r0[2] == -5.0 ? 0.0 : 1.0, 0.5);
    }
}

// ================================================================= rounding

const double kU = 1.1102230246251565e-16;  // 2^-53: the rounding of one operation, relative

// sum of |Psi|^2 over the grid without rounding (to 1e-30), as hi + lo
Two norm_exact(const Grid& g, const Field4& f) {
    Two s{0.0, 0.0};
    for (int c = 0; c < 4; ++c) {
        for (long i = 0; i < g.N; ++i) {
            for (const double x : {f.c[c][i].re, f.c[c][i].im}) {
                const Two p = two_product(x, x);
                const Two t = two_sum(s.hi, p.hi);
                s = two_sum(t.hi, s.lo + t.lo + p.lo);
            }
        }
    }
    return s;
}
// a / b - 1 for two such sums close to each other
double ratio_minus_one(Two a, Two b) { return ((a.hi - b.hi) + (a.lo - b.lo)) / b.hi; }

// |z|^2 - 1 without rounding, for z = (x.hi + x.lo, y.hi + y.lo) close to the unit circle
double modulus_defect(Two x, Two y) {
    const Two a = two_product(x.hi, x.hi), b = two_product(y.hi, y.hi), s = two_sum(a.hi, b.hi);
    return (s.hi - 1.0) + (s.lo + a.lo + b.lo + 2.0 * (x.hi * x.lo + y.hi * y.lo) + x.lo * x.lo + y.lo * y.lo);
}

// The change of the norm made by each of `steps` steps of the split operator:
// mean and root mean square, in units of u.
struct Wander {
    double mean, rms;
};
Wander norm_wander(Sim& s, double dt, long steps) {
    double sum = 0.0, sq = 0.0;
    Two before = norm_exact(s.g, s.psi);
    for (long n = 0; n < steps; ++n) {
        split_step(s.g, s.p, s.fft, local_of(s.V), s.psi, dt);
        const Two after = norm_exact(s.g, s.psi);
        const double d = ratio_minus_one(after, before);
        sum += d;
        sq += d * d;
        before = after;
    }
    const double n = static_cast<double>(steps);
    return {sum / n / kU, std::sqrt(sq / n) / kU};
}
// What a step may do to the norm, and what it may not. Every factor of a step
// (two phases of V, two factors of the kernel of T, 2 log2 N stages of the two
// Fourier transforms) is a multiplication or a sum whose rounding moves the
// norm by at most 2u, which bounds the change of one step. The changes of
// successive steps have no reason to agree in sign: if they are independent
// with zero mean, their mean over n steps is rms / sqrt(n) times a standard
// normal number. Six of those is the limit taken here (a larger mean has the
// chance 2e-9). A stored factor of modulus 1 + d/2 instead adds d to every
// step: a mean of the order of the rms itself, sqrt(n) standard errors.
void check_wander(const char* what, Sim& s, double dt, long steps) {
    const Wander w = norm_wander(s, dt, steps);
    char name[128];
    int stages = 0;
    for (int d = 0; d < 3; ++d) {
        for (int n = s.g.n[d]; n > 1; n /= 2) ++stages;
    }
    std::snprintf(name, sizeof name, "%s: rms change of the norm per step, in u", what);
    below(name, w.rms, 2.0 * (4.0 + 2.0 * stages));
    std::snprintf(name, sizeof name, "        mean change over %ld steps, in standard errors", steps);
    below(name, w.mean * std::sqrt(static_cast<double>(steps)) / w.rms, 6.0);
    std::printf("       mean %+.4f u per step, rms %.3f u\n", w.mean, w.rms);
}

void test_rounding() {
    section("17. Rounding: factors of modulus one, and the norm");
    {
        // cos and sin as stored do not lie on the unit circle: c^2 + s^2 = 1 + d with
        // |d| <= 4u when each is within one unit of its last digit. Unit brings the
        // modulus to 1 - 3 d^2 / 4; the sum that measures it is itself good to 6 u^2.
        double worst = 0.0, worst_unit = 0.0;
        for (int n = 0; n < 10000; ++n) {
            const Unit w = unit(expi(4.0 * rnd()));
            worst = std::fmax(worst, std::fabs(modulus_defect({w.w.re, 0.0}, {w.w.im, 0.0})));
            worst_unit = std::fmax(worst_unit, std::fabs(modulus_defect(two_sum(w.w.re, w.lo.re), two_sum(w.w.im, w.lo.im))));
        }
        between("largest |c^2 + s^2 - 1| of cos and sin over 10^4 angles, in u", worst / kU, 1.0, 4.0);
        below("        the same of the Unit made of them, in u^2", worst_unit / (kU * kU), 16.0);
    }
    {
        // One rotation repeated: z -> z w, a million times. With the stored pair, and
        // every product taken without rounding, |z|^2 moves by d per step, in a
        // straight line: n d. With the Unit it stays within the rounding of the n
        // results, each at most 2u and of either sign: 6 standard errors is 12 u sqrt(n).
        const long n = 1000000;
        const double limit = 12.0 * std::sqrt(static_cast<double>(n));
        double least_drift = 1e300, worst_plain = 0.0, worst_unit = 0.0;
        for (const double theta : {0.3, 1.0, 2.0, 2.5, 3.7}) {
            const Unit w = unit(expi(theta));
            const double d = modulus_defect({w.w.re, 0.0}, {w.w.im, 0.0});
            cplx a{0.6, 0.8}, b{0.6, 0.8};
            for (long k = 0; k < n; ++k) {
                a = cplx{sum_of_products(a.re, w.w.re, -a.im, w.w.im, 0.0), sum_of_products(a.re, w.w.im, a.im, w.w.re, 0.0)};
                b = turn(b, w);
            }
            const double drift = static_cast<double>(n) * d;
            least_drift = std::fmin(least_drift, std::fabs(drift));
            worst_plain = std::fmax(worst_plain, std::fabs(modulus_defect({a.re, 0.0}, {a.im, 0.0}) - drift));
            worst_unit = std::fmax(worst_unit, std::fabs(modulus_defect({b.re, 0.0}, {b.im, 0.0})));
        }
        std::printf("       five angles, 10^6 rotations each: the stored pairs predict a drift of at least %.0f u\n", least_drift / kU);
        below("stored pair: |z|^2 - 1 - n d, in u", worst_plain / kU, limit);
        below("Unit: |z|^2 - 1, in u", worst_unit / kU, limit);
    }
    {
        // the factors of the Fourier transform: the quarter turn is -i exactly. The
        // others agree with cos and sin taken directly as far as two roundings of
        // an angle (up to pi u for the direct one, pi u / 4 here) and four of cos
        // and sin (u each) allow: 6u.
        const int n = 1024;
        double worst = 0.0;
        for (int j = 0; j < n / 2; ++j) {
            const cplx w = root_of_unity(j, n), ref = expi(-2.0 * kPi * j / n);
            worst = std::fmax(worst, std::fmax(std::fabs(w.re - ref.re), std::fabs(w.im - ref.im)));
        }
        const cplx one = root_of_unity(0, n), quarter = root_of_unity(n / 4, n);
        below("exp(-2 pi i j / n) by eighths of the circle - cos and sin taken directly, in u", worst / kU, 6.0);
        below("        j = 0 is 1 and j = n/4 is -i, exactly",
              std::fabs(one.re - 1.0) + std::fabs(one.im) + std::fabs(quarter.re) + std::fabs(quarter.im + 1.0), 1e-300);

        // one transform of a random field keeps the norm (times N): each of its
        // log2 N stages moves it by at most 2u
        Sim s = sim_make(1, 1, n, 1, 1, 10.0, kReal);
        fill_random(s.g, s.psi);
        const Two before = norm_exact(s.g, s.psi);
        fft_field4(s.g, s.fft, s.psi, false);
        const Two after = norm_exact(s.g, s.psi);
        below("Fourier transform of a random field: sum |F|^2 / (N sum |f|^2) - 1, in u",
              ratio_minus_one(after, {before.hi * n, before.lo * n}) / kU, 2.0 * 10.0);
        sim_free(s);
    }
    {
        // the step itself: a free packet, a packet meeting a barrier of compact
        // support (both equations), and a packet crossing a slab in two dimensions
        const Params p = {1.0, 1.0, 10.0};
        const Packet pk = gauss({0, 0, -8.0}, {1, 1, 1.0}, {0, 0, 2.0}, {0, 0, 1}, true);
        const PotTerm wall = term("slab", {{"V0", 1.5}, {"w", 0.3}, {"axis", 2}, {"s0", 0.0}, {"len", 2.0}});
        {
            Sim s = sim_make(1, 1, 256, 1, 1, 40.0, p);
            packet_init(s.g, s.p, s.fft, pk, s.psi);
            check_wander("free packet, 1D", s, 1e-3, 8000);
            potential_init(s.g, wall, s.V);
            packet_init(s.g, s.p, s.fft, pk, s.psi);
            check_wander("packet and barrier, 1D", s, 1e-3, 8000);
            s.p.equation = kSchroedinger;
            packet_init(s.g, s.p, s.fft, pk, s.psi);
            check_wander("the same by the Schroedinger equation", s, 1e-3, 8000);
            sim_free(s);
        }
        {
            Sim s = sim_make(64, 64, 1, 32.0, 32.0, 1, p);
            potential_init(s.g, term("slab", {{"V0", 1.5}, {"w", 0.5}, {"axis", 0}, {"s0", 0.0}, {"len", 3.0}}), s.V);
            packet_init(s.g, s.p, s.fft, gauss({-7.0, 1.0, 0}, {1.5, 1.5, 1}, {2.0, 0.5, 0}, {0, 0, 1}, true), s.psi);
            check_wander("packet and slab, 2D", s, 1e-3, 4000);
            sim_free(s);
        }
    }
    {
        // the kinetic energy at the physical c: <T> is 0.5 while m c^2 is 18779, and
        // E - m c^2 = q^2 / (E + m c^2) is taken without the subtraction on both
        // sides. A sum of N terms with cancellation by a factor 3 is good to 3 N u.
        Sim s = sim_make(1, 1, 1024, 1, 1, 80.0, kReal);
        packet_init(s.g, s.p, s.fft, gauss({0, 0, -10.0}, {1, 1, 1.5}, {0, 0, 1.0}, {0, 0, 1}, true), s.psi);
        const double mc2 = rest_energy(kReal);
        const double ref = k_average(s.g, s.p, s.fft, s.psi, s.work, [&](const double* q, double E) {
            return (q[0] * q[0] + q[1] * q[1] + q[2] * q[2]) / (E + mc2);
        });
        const double kin = observe_k(s.g, s.p, s.fft, s.psi, s.work).kinetic;
        std::printf("       <T> = %.15f at m c^2 = %.3f\n", kin, mc2);
        below("kinetic energy at c = 137: <T> / < q^2 / (E + m c^2) > - 1, in u", (kin / ref - 1.0) / kU, 3.0 * 1024.0);
        sim_free(s);
    }
}

// ================================================= potential varying in time

Config config_of(std::initializer_list<std::initializer_list<const char*>> lines) {
    Config c = config_default();
    for (const auto& l : lines) {
        const char* tok[16];
        int ntok = 0;
        const char* name = nullptr;
        for (const char* word : l) {
            if (name == nullptr) name = word;
            else if (ntok < 16) tok[ntok++] = word;
        }
        const char* why = config_set(c, name, ntok, tok);
        if (why != nullptr) {
            std::printf("test: %s: %s\n", name, why);
            std::exit(1);
        }
    }
    return c;
}

// The run of a configuration at its end.
void run_to_end(Run& r, const Config& c) {
    char why[kTextLen];
    if (!run_create(r, c, nullptr, why)) {
        std::printf("test: %s\n", why);
        std::exit(1);
    }
    run_prepare(r, kNoLimit, nullptr);
    run_advance(r, r.steps);
}

void test_time_dependent_potential() {
    section("18. A potential that varies in time: its parameters follow laws of time");
    {
        // A uniform potential V(t) commutes with everything, so the state is the free
        // one times exp(-i theta), theta = (1/hbar) * integral of V dt. The step takes V
        // at its middle, so theta is that integral by the midpoint rule: a sum the test
        // makes itself. Dirac equation, c = 10; 100 steps of 0.02.
        Config free = config_of({{"n", "1", "1", "256"}, {"L", "1", "1", "40"}, {"c", "10"}, {"k0", "0", "0", "1"},
                                 {"packet", "gauss", "sz=1"}, {"span", "2"}, {"rows", "4"}, {"dt", "0.02"}});
        Config with = free;
        const double V0 = 0.3, amp = 0.5, omega = 3.0, phase = 0.4;
        with.pot[0] = pot_term_of(&kShapeUniform);
        with.pot[0].p[0] = V0;
        with.pot[0].vary[0] = Vary{0, law_find("cos"), {amp, omega, phase}};
        with.pot[0].nvary = 1;
        with.npot = 1;
        Run a, b;
        run_to_end(a, free);
        run_to_end(b, with);
        const double T = b.dt * static_cast<double>(b.steps);
        double theta = 0.0;
        for (long s = 0; s < b.steps; ++s) {
            theta += (V0 + amp * std::cos(omega * (static_cast<double>(s) + 0.5) * b.dt + phase)) * b.dt;
        }
        zc overlap = 0.0;
        double dist = 0.0;
        const cplx turn_back = expi(theta);
        for (int c = 0; c < 4; ++c) {
            for (long i = 0; i < a.g.N; ++i) {
                overlap += std::conj(Z(a.psi.c[c][i])) * Z(b.psi.c[c][i]) * a.g.dV;
                dist += norm2(b.psi.c[c][i] * turn_back - a.psi.c[c][i]) * a.g.dV;
            }
        }
        // a step is two transforms of log2 N stages, each a complex multiplication and an
        // addition (4 u), the kernel of T (8 u) and two phases (2 u each)
        const double per_step = (8.0 * std::log2(256.0) + 12.0) * kU;
        below("uniform V(t), Dirac: |Psi - Psi_free exp(-i sum V(t_mid) dt)|", std::sqrt(dist), static_cast<double>(b.steps) * per_step);
        // the midpoint rule: sum - integral = -(dt^2/24) [V'(T) - V'(0)], and the next
        // term of that expansion is smaller by (7/240) (omega dt)^2 = 1.05e-4
        const double exact = V0 * T + amp / omega * (std::sin(omega * T + phase) - std::sin(phase));
        const double slope = -amp * omega * (std::sin(omega * T + phase) - std::sin(phase));
        const double predicted = -b.dt * b.dt / 24.0 * slope;
        const double next = 7.0 / 240.0 * (omega * b.dt) * (omega * b.dt);
        std::printf("       phase of the overlap %.12f, integral of V dt %.12f, midpoint rule off by %.3e\n", -std::arg(overlap),
                    exact, predicted);
        between("        its phase - integral of V dt, over -(dt^2/24)[V'(T) - V'(0)]", (-std::arg(overlap) - exact) / predicted,
                1.0 - 2.0 * next, 1.0 + 2.0 * next);
        // the row of observables takes V at its own moment
        double row[kNumColumns];
        run_sample(b, row);
        int cpot = 0;
        for (int k = 0; k < kNumColumns; ++k) {
            if (std::strcmp(kColumns[k], "potential") == 0) cpot = k;
        }
        below("        <V> in the last row - V(T), a sum of N equal terms", row[cpot] - (V0 + amp * std::cos(omega * T + phase)),
              256.0 * kU * (V0 + amp));
        run_destroy(a);
        run_destroy(b);
    }
    {
        // Galilean invariance of the Schroedinger equation. A packet with the wavevector
        // k0 meeting a barrier at rest, and the same packet at rest met by the barrier
        // moving at -v, v = hbar k0 / m, are one experiment: the density of the second is
        // that of the first moved by -v t. On the periodic grid this is exact if k0 is a
        // wavevector of the grid, the shift at the end a whole number of cells and the
        // barrier smooth on the scale of a cell. What is left is the splitting, of second
        // order in dt: against the first experiment made with a step 64 times shorter,
        // the distance of the second falls by 4 when its step is halved; the next term of
        // the expansion is smaller by (E dt / hbar)^2, 2e-3 at E = 3.4, the kinetic
        // energy three widths above the mean momentum, and dt = 0.0125.
        const int n = 512, cells = 112;
        const double L = 40.0, h = L / n;
        const double k0 = 2.0 * kPi * 7.0 / L;  // v = 1.0996
        const double T = static_cast<double>(cells) * h / k0;
        char sk0[32], sT[32], rate[48], sdt[32];
        std::snprintf(sk0, sizeof sk0, "%.17g", k0);
        std::snprintf(sT, sizeof sT, "%.17g", T);
        std::snprintf(rate, sizeof rate, "rate=%.17g", -k0);
        auto density = [&](bool moving, double dt, double* rho) {
            std::snprintf(sdt, sizeof sdt, "%.17g", dt);
            Config c = config_of({{"n", "1", "1", "512"}, {"L", "1", "1", "40"}, {"equation", "schroedinger"},
                                  {"r0", "0", "0", "-6"}, {"k0", "0", "0", moving ? "0" : sk0}, {"packet", "gauss", "sz=1"},
                                  {"pot", "gauss", "V0=0.6", "w=0.5"}, {"span", sT}, {"rows", "1"}, {"dt", sdt}});
            if (moving) {
                const char* law[] = {"z0", "line", rate};
                if (config_set(c, "vary", 3, law) != nullptr) std::exit(1);
            }
            Run r;
            run_to_end(r, c);
            for (int i = 0; i < n; ++i) {
                // the barrier moving at -v leaves the packet v T = `cells` cells behind
                const int from = moving ? i : (i + cells) % n;
                rho[i] = norm2(r.psi.c[0][from]) + norm2(r.psi.c[1][from]);
            }
            run_destroy(r);
        };
        static double ref[512], rho[512];
        const double dt0 = T / 640.0;  // 0.0124
        density(false, dt0 / 64.0, ref);
        double err[3];
        for (int level = 0; level < 3; ++level) {
            density(true, dt0 / static_cast<double>(1 << level), rho);
            err[level] = 0.0;
            for (int i = 0; i < n; ++i) err[level] = std::fmax(err[level], std::fabs(rho[i] - ref[i]));
        }
        double transmitted = 0.0;
        for (int i = 0; i < n; ++i) {
            if (-0.5 * L + i * h > -static_cast<double>(cells) * h) transmitted += rho[i] * h;
        }
        std::printf("       moving barrier, Schroedinger: v = %.4f, T = %.4f, passed %.4f; largest difference of the densities"
                    " %.3e, %.3e, %.3e\n", k0, T, transmitted, err[0], err[1], err[2]);
        between("moving barrier against the barrier at rest: error(dt) / error(dt/2)", err[0] / err[1], 3.8, 4.2);
        between("        error(dt/2) / error(dt/4)", err[1] / err[2], 3.8, 4.2);
    }
    {
        // `vary` in the grammar: the laws belong to the term above them, a written
        // config reads back, and what cannot be meant is refused with the reason.
        Config c = config_of({{"pot", "slab", "V0=0.6", "s0=2"}, {"vary", "s0", "line", "rate=-1"},
                              {"vary", "V0", "cos", "amp=0.1", "omega=2"}, {"pot", "gauss", "V0=1"},
                              {"vary", "w", "ramp", "to=1", "T=3"}});
        const bool fields = c.npot == 2 && c.pot[0].nvary == 2 && c.pot[1].nvary == 1
                            && c.pot[0].vary[0].par == 3 && c.pot[0].vary[0].law == law_find("line") && c.pot[0].vary[0].p[0] == -1.0
                            && c.pot[0].vary[1].par == 0 && c.pot[0].vary[1].p[1] == 2.0 && c.pot[0].vary[1].p[2] == 0.0
                            && c.pot[1].vary[0].par == 1 && c.pot[1].vary[0].law == law_find("ramp") && c.pot[1].vary[0].p[2] == 3.0;
        below("vary: each term holds the laws written under it", fields ? 0.0 : 1.0, 0.5);
        double p[kPotMaxPar];
        pot_at(c.pot[0], 1.5, p);
        below("        the parameters at t = 1.5: s0 - (2 - 1.5), V0 - (0.6 + 0.1 cos 3)",
              std::fabs(p[3] - 0.5) + std::fabs(p[0] - (0.6 + 0.1 * std::cos(3.0))), 4.0 * kU);
        char path[] = "/tmp/dirac_test_XXXXXX";
        const int fd = mkstemp(path);
        std::FILE* f = (fd >= 0) ? fdopen(fd, "w") : nullptr;
        bool same = false;
        if (f != nullptr) {
            config_write(f, c, "");
            std::fclose(f);
            Config back = config_default();
            char why[kTextLen];
            static char wrote[8192], reread[8192];
            if (config_read_file(back, path, why)) {
                config_text(c, wrote, sizeof wrote);
                config_text(back, reread, sizeof reread);
                same = wrote[0] != '\0' && std::strcmp(wrote, reread) == 0 && back.pot[0].nvary == 2 && back.pot[1].nvary == 1;
            }
            std::remove(path);
        }
        below("        two terms with three laws written and read back: differences", same ? 0.0 : 1.0, 0.5);

        int refused = 0;
        Config d = c;
        const char* no_par[] = {"x0", "line"};
        const char* no_law[] = {"s0", "wave"};
        const char* no_key[] = {"w", "line", "speed=1"};
        const char* one[] = {"w", "line"};
        refused += config_set(d, "vary", 2, no_par) != nullptr ? 0 : 1;  // the term above is the gauss: x0 exists
        d = c;
        d.npot = 1;  // the slab is the last term now, and has no x0
        refused += config_set(d, "vary", 2, no_par) != nullptr ? 1 : 0;
        refused += config_set(d, "vary", 2, no_law) != nullptr ? 1 : 0;
        refused += config_set(d, "vary", 3, no_key) != nullptr ? 1 : 0;
        refused += (config_set(d, "vary", 2, one) == nullptr && config_set(d, "vary", 2, one) == nullptr
                    && config_set(d, "vary", 2, one) != nullptr) ? 1 : 0;  // four laws on a term, not five
        Config none = config_default();
        refused += config_set(none, "vary", 2, one) != nullptr ? 1 : 0;  // no term above it
        below("        6 cases right: x0 taken by the gauss; refused: x0 of the slab, an unknown law, its unknown parameter, a fifth law, no term",
              6.0 - refused, 0.5);
        const char* forget[] = {"none"};
        config_set(c, "vary", 1, forget);
        below("        vary = none forgets the laws of the last term only", c.pot[1].nvary == 0 && c.pot[0].nvary == 2 ? 0.0 : 1.0, 0.5);

        // what a run cannot do with a potential that varies, and a term that stops making sense on the way
        char why[kTextLen];
        Config bad = config_of({{"n", "1", "1", "64"}, {"L", "1", "1", "20"}, {"c", "10"}, {"pot", "slab", "V0=0.1", "w=0.5"},
                                {"vary", "s0", "line", "rate=1"}, {"span", "1"}, {"rows", "2"}});
        Config rk = bad;
        rk.stepper = kRk4;
        Config filtered = bad;
        filtered.filter_tau = 1.0;
        Config shrinking = bad;
        shrinking.pot[0].vary[0] = Vary{1, law_find("line"), {-1.0}};  // w(t) = 0.5 - t reaches zero at t = 0.5
        Run r;
        const bool at_time = !run_create(r, shrinking, nullptr, why) && std::strstr(why, "at t = ") != nullptr
                             && std::strstr(why, "w must be positive") != nullptr;
        char w1[kTextLen], w2[kTextLen];
        below("        refused: rk4, the energy filter, a width that reaches zero during the run (of 3)",
              3.0 - (config_check(rk, w1) ? 0 : 1) - (config_check(filtered, w2) ? 0 : 1) - (at_time ? 1 : 0), 0.5);
        below("        the same configuration with the split operator and no filter runs", config_check(bad, w1) ? 0.0 : 1.0, 0.5);
    }
}

// ============================================== the parts of the local term

// The density of the state a configuration reaches at its end, on a line of n points.
void density_at_end(const Config& c, int n, double* rho) {
    Run r;
    run_to_end(r, c);
    for (int i = 0; i < n; ++i) {
        rho[i] = norm2(r.psi.c[0][i]) + norm2(r.psi.c[1][i]) + norm2(r.psi.c[2][i]) + norm2(r.psi.c[3][i]);
    }
    run_destroy(r);
}

double largest_difference(const double* a, const double* b, int n) {
    double worst = 0.0;
    for (int i = 0; i < n; ++i) worst = std::fmax(worst, std::fabs(a[i] - b[i]));
    return worst;
}

int column(const char* name) {
    for (int k = 0; k < kNumColumns; ++k) {
        if (std::strcmp(kColumns[k], name) == 0) return k;
    }
    std::printf("test: no column '%s'\n", name);
    std::exit(1);
}

void test_local_term() {
    section("19. The local term V + beta S - i W: electrostatic, scalar and absorbing parts");
    {
        // The kernel against explicit matrices: at 64 points with random V, S and
        // W >= 0, exp(-i M t/hbar) Psi by the Taylor series of the 4x4 matrix M.
        const Params p = {1.0, 1.0, 10.0};
        const int n[3] = {1, 1, 64};
        const double L[3] = {1.0, 1.0, 8.0};
        const Grid g = grid_make(n, L);
        Field4 psi = field4_alloc(g.N), out = field4_alloc(g.N);
        static double part[kNumParts][64];
        LocalTerm M{};
        for (int k = 0; k < kNumParts; ++k) {
            for (int i = 0; i < 64; ++i) {
                part[k][i] = (k == kPartW) ? std::fabs(2.0 * rnd()) : 3.0 * rnd();
            }
            M.part[k] = part[k];
        }
        fill_random(g, psi);
        field4_copy(g.N, psi, out);
        const double t = 0.07;
        const double lost = local_step(g, p, M, t, out);
        double worst = 0.0, went = 0.0;
        for (int i = 0; i < 64; ++i) {
            Mat4 K;
            for (int r = 0; r < 4; ++r)
                for (int c = 0; c < 4; ++c)
                    K.m[r][c] = zc(part[kPartV][i], -part[kPartW][i]) * One.m[r][c] + part[kPartS][i] * B.m[r][c];
            zc term[4], sum[4], tmp[4];
            for (int a = 0; a < 4; ++a) sum[a] = term[a] = Z(psi.c[a][i]);
            for (int k = 1; k < 80; ++k) {
                apply(K, term, tmp);
                for (int a = 0; a < 4; ++a) {
                    term[a] = tmp[a] * zc(0.0, -t / p.hbar) / static_cast<double>(k);
                    sum[a] += term[a];
                }
            }
            for (int a = 0; a < 4; ++a) {
                worst = std::fmax(worst, std::abs(Z(out.c[a][i]) - sum[a]));
                went += (norm2(psi.c[a][i]) - norm2(out.c[a][i])) * g.dV;
            }
        }
        below("local_step = exp(-i (V + beta S - i W) t/hbar), 64 random points", worst, 1e-13);
        below("        the norm it reports as absorbed - the norm that went", lost - went, 1e-13);

        // the special cases are the kernel that was there before, to the last bit
        Field4 a = field4_alloc(g.N), b = field4_alloc(g.N);
        field4_copy(g.N, psi, a);
        field4_copy(g.N, psi, b);
        local_step(g, p, local_of(part[kPartV]), t, a);
        potential_phase(g.N, p, part[kPartV], t, b);
        bool same = true;
        for (int c = 0; c < 4; ++c) same = same && std::memcmp(a.c[c], b.c[c], 64 * sizeof(cplx)) == 0;
        below("        V alone: bits that differ from potential_phase", same ? 0.0 : 1.0, 0.5);
        // Schroedinger: the local energy is V + S
        Params ps = p;
        ps.equation = kSchroedinger;
        LocalTerm VS = local_of(part[kPartV]);
        VS.part[kPartS] = part[kPartS];
        static double sum_vs[64];
        for (int i = 0; i < 64; ++i) sum_vs[i] = part[kPartV][i] + part[kPartS][i];
        field4_copy(g.N, psi, a);
        field4_copy(g.N, psi, b);
        local_step(g, ps, VS, t, a);
        potential_phase(g.N, ps, sum_vs, t, b);
        same = true;
        for (int c = 0; c < 4; ++c) same = same && std::memcmp(a.c[c], b.c[c], 64 * sizeof(cplx)) == 0;
        below("        Schroedinger, V and S: bits that differ from the phase of V + S", same ? 0.0 : 1.0, 0.5);
        field4_free(a);
        field4_free(b);
        field4_free(psi);
        field4_free(out);
    }
    {
        // A scalar potential that is the same everywhere is a change of the mass:
        // beta (m c^2 + S) = beta m' c^2 with m' = m + S / c^2 (and the zero of energy
        // moved by S, a phase). So a run with it is the free run of the heavier
        // electron, which the kinetic step makes exactly. What is left is the
        // splitting, of second order: the next term is smaller by
        // (2 m c^2 dt/hbar)^2 = 1e-2 at dt = 5e-4.
        static double ref[256], rho[256];
        Config exact = config_of({{"n", "1", "1", "256"}, {"L", "1", "1", "40"}, {"c", "10"}, {"basis", "components"},
                                  {"k0", "0", "0", "1"}, {"packet", "gauss", "sz=1"}, {"span", "1"}, {"rows", "1"}});
        exact.par.m = 1.3;  // m + S / c^2 with S = 30
        density_at_end(exact, 256, ref);
        double err[3];
        for (int level = 0; level < 3; ++level) {
            char sdt[32];
            std::snprintf(sdt, sizeof sdt, "%.17g", 5e-4 / static_cast<double>(1 << level));
            const Config c = config_of({{"n", "1", "1", "256"}, {"L", "1", "1", "40"}, {"c", "10"}, {"basis", "components"},
                                        {"k0", "0", "0", "1"}, {"packet", "gauss", "sz=1"}, {"scalar", "uniform", "V0=30"},
                                        {"span", "1"}, {"rows", "1"}, {"dt", sdt}});
            density_at_end(c, 256, rho);
            err[level] = largest_difference(rho, ref, 256);
        }
        std::printf("       uniform S = 30 against the mass 1.3: largest difference of the densities %.3e, %.3e, %.3e\n", err[0], err[1],
                    err[2]);
        between("scalar part, uniform: a heavier free electron; error(dt) / error(dt/2)", err[0] / err[1], 3.8, 4.2);
        between("        error(dt/2) / error(dt/4)", err[1] / err[2], 3.8, 4.2);
    }
    {
        // A scalar potential that is the same everywhere and varies in time, on a
        // state that is the same everywhere (k = 0). There the kinetic operator is
        // (beta - 1) m c^2 and commutes with beta S(t), so against the free run the
        // upper components turn by -theta and the lower ones by +theta,
        // theta = (1/hbar) * integral of S dt by the midpoint rule of the step.
        Config free = config_of({{"n", "1", "1", "64"}, {"L", "1", "1", "20"}, {"c", "10"}, {"basis", "components"},
                                 {"packet", "gauss", "sz=1"}, {"span", "1"}, {"rows", "2"}, {"dt", "0.01"}});
        Config with = free;
        const char* term[] = {"uniform", "V0=2"};
        const char* law[] = {"V0", "cos", "amp=1.5", "omega=4", "phase=0.3"};
        config_set(with, "scalar", 2, term);
        config_set(with, "vary", 5, law);
        Run a, b;
        char why[kTextLen];
        if (!run_create(a, free, nullptr, why) || !run_create(b, with, nullptr, why)) std::exit(1);
        const cplx amplitude[4] = {{0.5, 0.1}, {-0.2, 0.3}, {0.4, -0.3}, {0.1, 0.6}};
        for (Run* r : {&a, &b}) {
            for (int c = 0; c < 4; ++c) {
                for (long i = 0; i < r->g.N; ++i) r->psi.c[c][i] = amplitude[c];
            }
            normalize(r->g, r->psi);
            run_advance(*r, r->steps);
        }
        double theta = 0.0;
        for (long s = 0; s < b.steps; ++s) {
            theta += (2.0 + 1.5 * std::cos(4.0 * (static_cast<double>(s) + 0.5) * b.dt + 0.3)) * b.dt;
        }
        double dist = 0.0;
        for (int c = 0; c < 4; ++c) {
            const cplx back = expi(c < 2 ? theta : -theta);
            for (long i = 0; i < a.g.N; ++i) dist += norm2(b.psi.c[c][i] * back - a.psi.c[c][i]) * a.g.dV;
        }
        // a step is two transforms of log2 N stages, each a complex multiplication and an
        // addition (4 u), the kernel of T (8 u) and two phases (2 u each)
        below("uniform S(t), Dirac, a state at rest: |Psi - Psi_free exp(-+ i sum S(t_mid) dt)|", std::sqrt(dist),
              static_cast<double>(b.steps) * (8.0 * std::log2(64.0) + 12.0) * kU);
        run_destroy(a);
        run_destroy(b);
    }
    {
        // An absorbing potential that is the same everywhere commutes with the rest: the
        // norm is exp(-(2/hbar) * integral of W dt), with the integral by the midpoint
        // rule as the step takes it. What the step counts as absorbed is the rest.
        Config c = config_of({{"n", "1", "1", "256"}, {"L", "1", "1", "40"}, {"c", "10"}, {"k0", "0", "0", "1"},
                              {"packet", "gauss", "sz=1"}, {"absorb", "uniform", "V0=0.3"},
                              {"vary", "V0", "cos", "amp=0.2", "omega=3"}, {"span", "2"}, {"rows", "4"}, {"dt", "0.01"}});
        Run r;
        run_to_end(r, c);
        double sum = 0.0;
        for (long s = 0; s < r.steps; ++s) {
            sum += (0.3 + 0.2 * std::cos(3.0 * (static_cast<double>(s) + 0.5) * r.dt)) * r.dt;
        }
        double row[kNumColumns];
        run_sample(r, row);
        const double norm = row[column("norm")], absorbed = row[column("absorbed")];
        // a step multiplies the norm by two factors exp(-W dt), each good to 2 u, and by the
        // unitary rest, good to 4 u; the absorbed part is a sum of 256 terms at every half-step
        const double bound = (static_cast<double>(r.steps) * 8.0 + 256.0) * kU;
        std::printf("       norm %.15f, absorbed %.15f\n", norm, absorbed);
        below("uniform W(t), Dirac: norm / exp(-2 sum W(t_mid) dt) - 1", norm / std::exp(-2.0 * sum) - 1.0, bound);
        below("        norm + absorbed - 1", norm + absorbed - 1.0, bound);
        run_destroy(r);
    }
    {
        // The energy <T> + <V + beta S> of a run through a well of V and a hill of S: the
        // equation conserves it and the step keeps it to dt^2 - if the mean of the scalar
        // part were taken wrongly, it would change by the size of the hill as the packet
        // crosses it.
        double change[2] = {0.0, 0.0};
        double norm = 0.0;
        for (int level = 0; level < 2; ++level) {
            char sdt[32];
            std::snprintf(sdt, sizeof sdt, "%.17g", 5e-4 / static_cast<double>(1 << level));
            const Config c = config_of({{"n", "1", "1", "256"}, {"L", "1", "1", "40"}, {"c", "10"}, {"r0", "0", "0", "-6"},
                                        {"k0", "0", "0", "2"}, {"packet", "gauss", "sz=1"}, {"pot", "gauss", "V0=-0.5", "w=1", "z0=-2"},
                                        {"scalar", "gauss", "V0=1.5", "w=1", "z0=2"}, {"span", "5"}, {"rows", "50"}, {"dt", sdt}});
            Run r;
            char why[kTextLen];
            if (!run_create(r, c, nullptr, why)) std::exit(1);
            run_prepare(r, kNoLimit, nullptr);
            double row[kNumColumns], first = 0.0;
            const int ce = column("energy"), cn = column("norm");
            for (int k = 0; k <= 50; ++k) {
                run_sample(r, row);
                if (k == 0) first = row[ce];
                change[level] = std::fmax(change[level], std::fabs(row[ce] - first));
                norm = row[cn];
                if (k < 50) run_advance(r, run_steps_to_row(r));
            }
            run_destroy(r);
        }
        std::printf("       largest |E(t) - E(0)| while the packet crosses a well of V and a hill of S: %.3e, %.3e\n", change[0],
                    change[1]);
        between("V and S together: the change of the energy, dt against dt/2", change[0] / change[1], 3.8, 4.2);
        below("        norm - 1 at the end (20000 steps)", norm - 1.0, 20000.0 * 4.0 * kU);
    }
    {
        // The Schroedinger equation has one local energy: a scalar term is a term of V,
        // also when it moves.
        Run a, b;
        const std::initializer_list<const char*> base[] = {{"n", "1", "1", "128"}, {"L", "1", "1", "40"}, {"equation", "schroedinger"},
                                                           {"k0", "0", "0", "1"}, {"packet", "gauss", "sz=1"}, {"span", "1"},
                                                           {"rows", "2"}, {"dt", "0.01"}};
        Config ca = config_default(), cb = config_default();
        for (const auto& l : base) {
            const char* tok[8];
            int ntok = 0;
            const char* name = nullptr;
            for (const char* word : l) {
                if (name == nullptr) name = word;
                else tok[ntok++] = word;
            }
            config_set(ca, name, ntok, tok);
            config_set(cb, name, ntok, tok);
        }
        const char* hill[] = {"gauss", "V0=0.7", "w=1", "z0=2"};
        const char* moves[] = {"z0", "line", "rate=-1"};
        config_set(ca, "pot", 4, hill);
        config_set(cb, "scalar", 4, hill);
        config_set(ca, "vary", 3, moves);
        config_set(cb, "vary", 3, moves);
        run_to_end(a, ca);
        run_to_end(b, cb);
        bool same = true;
        for (int c = 0; c < 4; ++c) same = same && std::memcmp(a.psi.c[c], b.psi.c[c], 128 * sizeof(cplx)) == 0;
        double ra[kNumColumns], rb[kNumColumns];
        run_sample(a, ra);
        run_sample(b, rb);
        below("Schroedinger: a moving scalar term against the same term of V, bits that differ",
              same && ra[column("energy")] == rb[column("energy")] ? 0.0 : 1.0, 0.5);
        run_destroy(a);
        run_destroy(b);
    }
    {
        // The grammar: a term goes to the part its line names, each part has its own
        // `none`, a written config reads back, and what cannot be done is refused.
        Config c = config_of({{"pot", "gauss", "V0=1"}, {"scalar", "slab", "V0=2"}, {"vary", "s0", "line", "rate=1"},
                              {"absorb", "slab", "V0=3", "s0=10"}, {"pot", "tube", "V0=-1"}});
        const bool parts = c.npot == 4 && c.pot[0].part == kPartV && c.pot[1].part == kPartS && c.pot[1].nvary == 1
                           && c.pot[2].part == kPartW && c.pot[2].nvary == 0 && c.pot[3].part == kPartV;
        below("pot, scalar, absorb: each term in its part, the law on the term above it", parts ? 0.0 : 1.0, 0.5);
        char path[] = "/tmp/dirac_test_XXXXXX";
        const int fd = mkstemp(path);
        std::FILE* f = (fd >= 0) ? fdopen(fd, "w") : nullptr;
        bool same = false;
        if (f != nullptr) {
            config_write(f, c, "");
            std::fclose(f);
            Config back = config_default();
            char why[kTextLen];
            static char wrote[8192], reread[8192];
            if (config_read_file(back, path, why)) {
                config_text(c, wrote, sizeof wrote);
                config_text(back, reread, sizeof reread);
                same = wrote[0] != '\0' && std::strcmp(wrote, reread) == 0 && back.npot == 4 && back.pot[2].part == kPartW;
            }
            std::remove(path);
        }
        below("        four terms of three kinds written and read back: differences", same ? 0.0 : 1.0, 0.5);
        const char* none[] = {"none"};
        config_set(c, "pot", 1, none);
        below("        pot = none forgets the terms of V and no others",
              c.npot == 2 && c.pot[0].part == kPartS && c.pot[1].part == kPartW ? 0.0 : 1.0, 0.5);

        char why[kTextLen];
        Config base = config_of({{"n", "1", "1", "64"}, {"L", "1", "1", "20"}, {"c", "10"}, {"span", "0.1"}, {"rows", "2"}});
        const char* hill[] = {"gauss", "V0=1", "w=1"};
        const char* pit[] = {"gauss", "V0=-1", "w=1"};
        Config rk = base;
        config_set(rk, "scalar", 3, hill);
        rk.stepper = kRk4;
        Config filt = base;
        config_set(filt, "absorb", 3, hill);
        filt.filter_tau = 1.0;
        Config gain = base;
        config_set(gain, "absorb", 3, pit);
        Run r;
        const bool negative = config_check(gain, why) && !run_create(r, gain, nullptr, why) && std::strstr(why, "negative") != nullptr;
        char w1[kTextLen], w3[kTextLen];
        below("        refused: rk4 with a scalar term, the energy filter with an absorber, W < 0 (of 3)",
              3.0 - (config_check(rk, w1) ? 0 : 1) - (config_check(filt, w3) ? 0 : 1) - (negative ? 1 : 0), 0.5);
    }
}

}  // namespace

int main() {
    test_algebra();
    test_discretisation();
    test_rk4_free();
    test_free_packet();
    test_zitterbewegung();
    test_potential();
    test_probe();
    test_spin_symmetry_1d();
    test_cross_check_multi_d();
    test_spin_orbit_2d();
    test_helix_geometry();
    test_angular_momentum();
    test_energy_and_filter();
    test_initial_condition();
    test_schroedinger();
    test_sum_of_packets();
    test_rounding();
    test_time_dependent_potential();
    test_local_term();
    std::printf("\n%s: %d of %d checks passed\n", g_failed == 0 ? "PASS" : "FAIL", g_checks - g_failed, g_checks);
    return g_failed == 0 ? 0 : 1;
}
