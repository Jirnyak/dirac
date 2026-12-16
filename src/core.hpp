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

// pi as a double-double: kPi is pi rounded, kPiLo what is left of it. The
// angles of the Fourier factors are formed from the pair (core.hpp, fft.hpp).
constexpr double kPiLo = 1.2246467991473531772e-16;

[[noreturn]] inline void fail(const char* msg) {
    std::fprintf(stderr, "dirac: %s\n", msg);
    std::exit(2);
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

// x c + y s + t rounded once: the two products and their sum are taken
// without rounding, t is a term far below them. Rounding the products one
// after the other instead leaves a bias that the norm follows.
DIRAC_HD inline double sum_of_products(double x, double c, double y, double s, double t) {
    const Two p = two_product(x, c);
    const Two q = two_product(y, s);
    const Two h = two_sum(p.hi, q.hi);
    return h.hi + (h.lo + p.lo + q.lo + t);
}

// ------------------------------------------- double-double: Two as a number
//
// A phase factor has to be one to far below u when the angle itself is far
// below u: cos of such an angle is 1.0 and the angle is gone. Two doubles per
// component carry it: the pair holds products exactly (two_product) and sums
// to u^2, one rounding past the head.

// a + b with |a| >= |b| (Dekker): the sum and what it rounded away, without
// the branches of two_sum.
DIRAC_HD inline Two quick_two_sum(double a, double b) {
    const double s = a + b;
    return {s, b - (s - a)};
}

// Three terms in decreasing order of size as one number (Dekker's
// renormalization).
DIRAC_HD inline Two dd_renorm3(double a, double b, double c) {
    const Two s = two_sum(a, b);
    const Two t = two_sum(s.lo, c);
    const Two u = two_sum(s.hi, t.hi);
    return {u.hi, u.lo + t.lo};
}

DIRAC_HD inline Two dd_add(Two a, Two b) {
    const Two s = two_sum(a.hi, b.hi);
    const Two t = two_sum(a.lo, b.lo);
    const Two u = two_sum(s.lo, t.hi);
    const Two v = two_sum(u.lo, t.lo);
    const Two w = two_sum(s.hi, u.hi);
    return {w.hi, w.lo + v.lo};
}

DIRAC_HD inline Two dd_mul_d(Two a, double b) {
    const Two p = two_product(a.hi, b);
    return two_sum(p.hi, p.lo + a.lo * b);
}

DIRAC_HD inline Two dd_mul(Two a, Two b) {
    const Two p = two_product(a.hi, b.hi);
    const double corr = (a.hi * b.lo + a.lo * b.hi) + a.lo * b.lo;  // below p by u
    return two_sum(p.hi, p.lo + corr);
}

DIRAC_HD inline Two dd_div(Two a, Two b) {
    const double q1 = a.hi / b.hi;
    const Two qb = dd_mul_d(b, q1);
    const Two r = dd_add(a, {-qb.hi, -qb.lo});  // a - q1 b, to u^2
    return two_sum(q1, (r.hi + r.lo) / b.hi);   // q2 below q1 by u
}

// cos and sin of an angle held as Two, each returned as Two. What the
// library's cos and sin of the head leave is a defect of the modulus, taken
// here without rounding (d below) and divided out; the tail of the angle is
// folded into the lo parts, where it survives: cos of an angle below one ulp
// of 1.0 is 1.0, and the angle would be gone from the head.
DIRAC_HD inline void dd_sincos(Two t, Two& C, Two& S) {
    const double ch = std::cos(t.hi), sh = std::sin(t.hi);
    const Two a = two_product(ch, ch);
    const Two b = two_product(sh, sh);
    const Two h = two_sum(a.hi, b.hi);
    const Two d = dd_renorm3(h.hi - 1.0, h.lo, a.lo + b.lo);  // the defect of the stored pair, to u^2
    const double gh = -0.5 * d.hi;                            // (1 + d)^-1/2 - 1
    const double gl = -0.5 * d.lo + 0.375 * d.hi * d.hi;
    const Two cr = two_product(ch, gh);  // cos (1 + gh + gl), taken exactly
    const Two sr = two_product(sh, gh);
    const Two cc = quick_two_sum(ch, cr.hi);
    const Two ss = quick_two_sum(sh, sr.hi);
    // the tail of the angle, where it survives: cos(th + tl) = cos th - sin th tl - ...,
    // sin(th + tl) = sin th + cos th tl + ..., the squares of tl dropped (below u^2)
    const Two ct = two_sum(cr.lo + ch * gl, -sh * t.lo);
    const Two st = two_sum(sr.lo + sh * gl, ch * t.lo);
    const Two cu = two_sum(cc.lo, ct.hi);
    const Two su = two_sum(ss.lo, st.hi);
    C = {cc.hi, cu.hi + (cu.lo + ct.lo)};
    S = {ss.hi, su.hi + (su.lo + st.lo)};
}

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
// Unit holds the factor in double-double: each component as Two, and the
// angle itself as Two (dd_sincos). The modulus comes out one to ~1e-32, and
// an angle below one ulp of 1.0 keeps its phase in the lo parts: exp(i phi)
// with phi ~ 1e-20 is stored as (1, phi) and not as (1, 0). What the library's
// cos and sin leave is then an error of the angle, of order u, and never one
// of the modulus, whichever library or machine computed them.
//
// The functions below rely on IEEE arithmetic carried out as written: no
// -ffast-math. std::fma is one instruction on arm64 and on x86-64 built with
// FMA; without it the library computes it, correctly but slowly.

// A factor of modulus one: e^{i theta}, each component a Two.
struct Unit {
    Two re, im;
};

// e^{i t} for an angle held as Two.
DIRAC_HD inline Unit unit_angle(Two t) {
    Unit u;
    dd_sincos(t, u.re, u.im);
    return u;
}

DIRAC_HD inline Unit conj(const Unit& u) { return {u.re, {-u.im.hi, -u.im.lo}}; }

// z (u.re + i u.im): every product taken without rounding and every sum
// folded but the last, so that what is left is one rounding of the result.
// A factor of modulus 1 + d would add d to every step; one of modulus
// 1 + 1e-32 leaves only the rounding of the arithmetic, which does not agree
// in sign from step to step.
DIRAC_HD inline cplx turn(cplx z, const Unit& u) {
    const Two a = dd_mul_d(u.re, z.re);
    const Two b = dd_mul_d(u.im, z.im);
    const Two c = dd_mul_d(u.im, z.re);
    const Two e = dd_mul_d(u.re, z.im);
    const Two re = dd_add(a, {-b.hi, -b.lo});
    const Two im = dd_add(c, e);
    return {re.hi + re.lo, im.hi + im.lo};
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

DIRAC_HD inline double rest_energy(const Params& p) { return p.m * p.c * p.c; }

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

inline Grid grid_make(const int n[3], const double L[3]) {
    const char* why = grid_check(n, L);
    if (why != nullptr) {
        fail(why);
    }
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

// Wavenumber of Fourier index j on axis d (standard FFT ordering).
DIRAC_HD inline double wavenumber(const Grid& g, int d, int j) {
    if (g.n[d] == 1) {
        return 0.0;
    }
    const int mode = (j <= g.n[d] / 2) ? j : j - g.n[d];
    return 2.0 * kPi * static_cast<double>(mode) / g.L[d];
}

// ------------------------------------------------------------------ field

// Four complex components over the grid, each one contiguous array
// (the layout an FFT library and a GPU kernel both want).
// Dirac-Pauli representation: c[0], c[1] upper (spin up, down), c[2], c[3] lower.
struct Field4 {
    cplx* c[4];
};

inline Field4 field4_alloc(long N) {
    cplx* base = static_cast<cplx*>(std::calloc(static_cast<std::size_t>(4 * N), sizeof(cplx)));
    if (base == nullptr) {
        fail("out of memory");
    }
    Field4 f{};
    for (int a = 0; a < 4; ++a) {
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
