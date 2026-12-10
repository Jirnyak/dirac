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
