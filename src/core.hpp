#pragma once
// Basic data of the simulator: complex number, physical parameters,
// periodic Cartesian grid and the four-component wave function.

#include <cmath>
#include <cstddef>
#include <cstdio>
#include <cstdlib>
#include <cstring>

#ifdef __CUDACC__
#define DIRAC_HD __host__ __device__
#else
#define DIRAC_HD
#endif

namespace dirac {

constexpr double kPi = 3.14159265358979323846;

// How a program stops: the reason to standard error, exit code 2. Nothing in the
// engine calls it: an engine function that cannot do what it is asked says so in
// what it returns, and the program decides (run.hpp).
[[noreturn]] inline void fail(const char* msg) {
    std::fprintf(stderr, "dirac: %s\n", msg);
    std::exit(2);
}

// Whether two texts are the same. The compiler can evaluate it, so a rule about
// names can be a static_assert where the names stand.
constexpr bool same_text(const char* a, const char* b) {
    while (*a != '\0' && *a == *b) {
        ++a;
        ++b;
    }
    return *a == *b;
}

// ---------------------------------------------------------------- complex

struct cplx {
    double re, im;
};

DIRAC_HD inline cplx operator+(cplx a, cplx b) { return {a.re + b.re, a.im + b.im}; }
DIRAC_HD inline cplx operator-(cplx a, cplx b) { return {a.re - b.re, a.im - b.im}; }
DIRAC_HD inline cplx operator*(cplx a, cplx b) {
    return {a.re * b.re - a.im * b.im, a.re * b.im + a.im * b.re};
}
DIRAC_HD inline cplx operator*(double s, cplx a) { return {s * a.re, s * a.im}; }
DIRAC_HD inline cplx conj(cplx a) { return {a.re, -a.im}; }
DIRAC_HD inline double norm2(cplx a) { return a.re * a.re + a.im * a.im; }
DIRAC_HD inline cplx expi(double t) { return {std::cos(t), std::sin(t)}; }

// ------------------------------------------------- numbers of modulus one
//
// A time step multiplies Psi by complex numbers w = e^{i theta} whose modulus
// has to be 1: that is what makes the step unitary and keeps the norm of Psi.
// Double precision does not have such numbers. cos and sin are rounded one by
// one, and apart from 1, -1, i, -i no pair of doubles (c, s) has c^2 + s^2 = 1.
// The stored pair has
//
//   c^2 + s^2 = 1 + d,   |d| <= 2 u,   u = 2^-53 = 1.1e-16.
//
// A run uses the same stored factors at every step, so the same d acts every
// time: the norm leaves 1 along a straight line, by a fixed fraction of u per
// step, and never comes back (docs/theory.tex, Step 16, the norm in double
// precision).
//
// Unit holds the factor as two doubles, w and a correction lo = -w d / 2, so
// that |w + lo|^2 = 1 - 3 d^2 / 4: one to 1e-32. d is found without rounding,
// since the rounding error of a sum or of a product of two doubles is a double
// itself and can be computed (two_sum, two_product). What the library's cos and
// sin leave behind is then an error of the angle, of order u, and never one of
// the modulus, whichever library or machine computed them.
//
// The functions below rely on IEEE arithmetic carried out as written: no
// -ffast-math. std::fma is one instruction on arm64 and on x86-64 built with
// FMA; without it the library computes it, correctly but slowly.

// A number as the sum of two doubles, hi + lo, with lo below the last digit of hi.
struct Two {
    double hi, lo;
};

// a + b = hi + lo exactly (Knuth).
DIRAC_HD inline Two two_sum(double a, double b) {
    const double s = a + b;
    const double bb = s - a;
    return {s, (a - (s - bb)) + (b - bb)};
}

// a b = hi + lo exactly (the fused multiply-add returns the rounding error).
DIRAC_HD inline Two two_product(double a, double b) {
    const double p = a * b;
    return {p, std::fma(a, b, -p)};
}

// x c + y s + t, where t is a correction far below the two products. Two fused
// multiply-adds: y s + t is rounded, x c is added to it without being rounded
// first, and the sum is rounded. Neither rounding has a bias, but the order
// matters: t has to go with the smaller product. The other one may lie on the
// lattice of doubles exactly (c = 1 to the last digit, in the far tail of a
// potential), and t, below half its spacing, would then be rounded away at
// every step.
DIRAC_HD inline double sum_of_products(double x, double c, double y, double s, double t) {
    return std::fma(x, c, std::fma(y, s, t));
}

struct Unit {
    cplx w;   // the factor as cos and sin give it
    cplx lo;  // what brings its modulus to one
};

// w is e^{i theta} as computed: cos and sin of theta, each within a few u.
DIRAC_HD inline Unit unit(cplx w) {
    const Two a = two_product(w.re, w.re);
    const Two b = two_product(w.im, w.im);
    const Two s = two_sum(a.hi, b.hi);
    const double r = 0.5 * ((1.0 - s.hi) - (s.lo + a.lo + b.lo));  // -d / 2, exact to the last digit
    return {w, {r * w.re, r * w.im}};
}

DIRAC_HD inline Unit conj(const Unit& u) { return {conj(u.w), conj(u.lo)}; }

// z (w + lo): multiplication of z by a number of modulus one.
DIRAC_HD inline cplx turn(cplx z, const Unit& u) {
    const double tr = z.re * u.lo.re - z.im * u.lo.im;
    const double ti = z.re * u.lo.im + z.im * u.lo.re;
    return {sum_of_products(z.re, u.w.re, -z.im, u.w.im, tr), sum_of_products(z.im, u.w.re, z.re, u.w.im, ti)};
}

// ------------------------------------------------------------- parameters

// The equation of motion, i hbar dPsi/dt = (T + V) Psi. The equations differ
// in the kinetic operator T alone (kinetic.hpp); the grid, the potential, the
// initial wave function and the time stepping are shared.
constexpr int kDirac = 0;         // T = c alpha.p + (beta - 1) m c^2, four components
constexpr int kSchroedinger = 1;  // T = p^2 / 2m, the same for every component

// Units are whatever makes hbar, m and c consistent.
// Atomic units: hbar = m = 1, c = 137.035999177.
struct Params {
    double hbar;
    double m;
    double c;
    int equation = kDirac;
};

constexpr double kSpeedOfLightAu = 137.035999177;

// m c^2. A particle without mass is the limit m -> 0 and not a case of its own: at
// k = 0 the energy E = m c^2 divides itself, and the quotient has a limit where 0 / 0
// has none. The number stands for zero: its square is still a double, and it is
// lost in every sum with a wave vector or a potential.
DIRAC_HD inline double rest_energy(const Params& p) { return std::fmax(p.m * p.c * p.c, 1e-150); }

// ------------------------------------------------------------------- grid

// Periodic box (torus). Axis d has n[d] points spaced h[d] over length L[d];
// n[d] = 1 switches the axis off, so 1D and 2D are the same code as 3D.
// Point (ix, iy, iz) is stored at ix + n[0] * (iy + n[1] * iz).
struct Grid {
    int n[3];
    double L[3];
    double h[3];
    long stride[3];
    long N;     // total number of points
    double dV;  // volume element over the active axes
};

// nullptr if a grid can be made of these numbers, otherwise the reason.
inline const char* grid_check(const int n[3], const double L[3]) {
    for (int d = 0; d < 3; ++d) {
        const bool pow2 = n[d] > 0 && (n[d] & (n[d] - 1)) == 0;
        if (n[d] != 1 && (n[d] < 8 || !pow2)) {
            return "grid: every axis needs n = 1 (axis off) or a power of two >= 8";
        }
        if (n[d] > 1 && !(L[d] > 0.0)) {
            return "grid: box length of an active axis must be positive";
        }
    }
    return nullptr;
}

// The grid of numbers that grid_check has passed.
inline Grid grid_make(const int n[3], const double L[3]) {
    Grid g{};
    g.N = 1;
    g.dV = 1.0;
    for (int d = 0; d < 3; ++d) {
        g.n[d] = n[d];
        g.L[d] = n[d] > 1 ? L[d] : 1.0;
        g.h[d] = g.L[d] / static_cast<double>(n[d]);
        g.stride[d] = g.N;
        g.N *= n[d];
        if (n[d] > 1) {
            g.dV *= g.h[d];
        }
    }
    return g;
}

// Coordinate of grid index j on axis d, in [-L/2, L/2); 0 on a switched-off axis.
DIRAC_HD inline double coord(const Grid& g, int d, int j) {
    return g.n[d] > 1 ? -0.5 * g.L[d] + static_cast<double>(j) * g.h[d] : 0.0;
}

// Shortest signed displacement on the torus; 0 on a switched-off axis.
DIRAC_HD inline double wrap(const Grid& g, int d, double x) {
    return g.n[d] > 1 ? std::remainder(x, g.L[d]) : 0.0;
}

// The same averaged over the grid cell (x - h/2, x + h/2). It differs from
// wrap only in the one cell that holds the far point of the torus, where the
// displacement jumps by L: there the two sides of the jump count by their
// shares of the cell. A sum over grid points of (density) x (this) is the
// integral for a density constant within each cell; unlike the sum with wrap,
// it does not jump by L x (density at the far point) x h when the centre moves
// past a grid point.
DIRAC_HD inline double wrap_cell(const Grid& g, int d, double x) {
    if (g.n[d] == 1) {
        return 0.0;
    }
    const double s = std::remainder(x, g.L[d]);
    const double beyond = (std::fabs(s) + 0.5 * g.h[d] - 0.5 * g.L[d]) / g.h[d];  // share of the cell past the far point
    return beyond > 0.0 ? s - std::copysign(g.L[d] * beyond, s) : s;
}

// Wavenumber of Fourier index j on axis d (standard FFT ordering): a derivative
// along the axis multiplies that Fourier component by i times it. The Nyquist
// mode of an axis, j = n / 2, has no partner of opposite sign, and its
// wavenumber is zero; so is that of a switched-off axis.
DIRAC_HD inline double wavenumber(const Grid& g, int d, int j) {
    if (g.n[d] == 1 || 2 * j == g.n[d]) {
        return 0.0;
    }
    const int mode = (j < g.n[d] / 2) ? j : j - g.n[d];
    return 2.0 * kPi * static_cast<double>(mode) / g.L[d];
}

// ------------------------------------------------------------------ field

// Four complex components over the grid, each one contiguous array
// (the layout an FFT library and a GPU kernel both want).
// Dirac-Pauli representation: c[0], c[1] upper (spin up, down), c[2], c[3] lower.
struct Field4 {
    cplx* c[4];
};

// Zeroed; the four pointers are nullptr if the memory could not be had.
inline Field4 field4_alloc(long N) {
    cplx* base = static_cast<cplx*>(std::calloc(static_cast<std::size_t>(4 * N), sizeof(cplx)));
    Field4 f{};
    for (int a = 0; base != nullptr && a < 4; ++a) {
        f.c[a] = base + a * N;
    }
    return f;
}

inline void field4_free(Field4& f) {
    std::free(f.c[0]);
    f = Field4{};
}

inline void field4_copy(long N, const Field4& src, Field4& dst) {
    for (int a = 0; a < 4; ++a) {
        std::memcpy(dst.c[a], src.c[a], static_cast<std::size_t>(N) * sizeof(cplx));
    }
}

// Scales Psi to unit norm; false if it is zero everywhere.
inline bool normalize(const Grid& g, Field4& psi) {
    double sum = 0.0;
    for (int a = 0; a < 4; ++a) {
        for (long i = 0; i < g.N; ++i) {
            sum += norm2(psi.c[a][i]);
        }
    }
    if (!(sum > 0.0)) {
        return false;
    }
    const double s = 1.0 / std::sqrt(sum * g.dV);
    for (int a = 0; a < 4; ++a) {
        for (long i = 0; i < g.N; ++i) {
            psi.c[a][i] = s * psi.c[a][i];
        }
    }
    return true;
}

}  // namespace dirac
