#pragma once
// The doors of the machine: the only code that knows on what it runs. Memory, a loop over the points, a sum over them,
// the Fourier transform. This is the body for one processor.

#include "doors.hpp"
#include "factor.hpp"

namespace kernel {

// A periodic box: axis d has n[d] points, a power of two, over the length L[d]; with 1 point, or left at 0, it is off.
// The dimension of a run is the number of axes that are on, and no axis is unlike another.
// Point (i0, i1, ..) is stored at i0 + n[0] (i1 + n[1] (i2 + ..)), in r and in k alike.
struct Grid {
    int n[kAxes];
    double L[kAxes], h[kAxes];
    long stride[kAxes], N;
    double dV;
};
// nullptr, or the reason why there is no such grid.
inline const char* grid_make(Grid& g, const int n[kAxes], const double L[kAxes]) {
    g = Grid{};
    g.N = 1;
    g.dV = 1.0;
    for (int d = 0; d < kAxes; ++d) {
        if (n[d] != 0 && n[d] != 1 && (n[d] < 8 || (n[d] & (n[d] - 1)) != 0)) {
            return "grid: an axis has 1 point (it is off) or a power of two, 8 or more";
        }
        if (n[d] > 1 && !(L[d] > 0.0 && std::isfinite(L[d]))) {
            return "grid: the length of an axis must be positive";
        }
        if (static_cast<double>(g.N) * n[d] > 0x1p62) {
            return "grid: too many points";
        }
        g.n[d] = n[d] > 1 ? n[d] : 1;
        g.L[d] = n[d] > 1 ? L[d] : 1.0;
        g.h[d] = g.L[d] / g.n[d];
        g.stride[d] = g.N;
        g.N *= g.n[d];
        g.dV *= n[d] > 1 ? g.h[d] : 1.0;
    }
    return g.N >= kBlock ? nullptr : "grid: every axis is off";
}

// The places of the points of the block at i less the centre: in r the shortest way round the box, in k the plain
// difference. The wave numbers are -n/2 .. n/2 - 1 times 2 pi / L, with no exception. Along an axis of one point nothing
// changes: the place is 0, and the wave vector 0 less the centre, which a vector potential across the axes in use may be.
KERNEL_HD inline void place(const Grid& g, Space s, long i, const double centre[kAxes], double x[kAxes][kBlock]) {
    for (int d = 0; d < kAxes; ++d) {
        if (g.n[d] == 1) {
            for (int e = 0; e < kBlock; ++e) {
                x[d][e] = s == kR ? 0.0 : -centre[d];
            }
            continue;
        }
        const double c = s == kR ? std::remainder(centre[d], g.L[d]) : centre[d], half = 0.5 * g.L[d];
        for (int e = 0; e < kBlock; ++e) {
            const long j = ((i + e) / g.stride[d]) & (g.n[d] - 1);  // n is a power of two
            const double wave = 2.0 * kPi * static_cast<double>(2 * j < g.n[d] ? j : j - g.n[d]) / g.L[d] - c;
            const double here = -half + static_cast<double>(j) * g.h[d] - c;
            x[d][e] = s == kK ? wave : here > half ? here - g.L[d] : here < -half ? here + g.L[d] : here;
        }
    }
}

inline void* take(std::size_t bytes) { return std::calloc(bytes, 1); }  // zeroed; nullptr if it cannot be had

// f(i) for the first point i of every block of kBlock points; it writes at the points of its own block only.
template <class F>
inline void loop(long N, F f) {
    for (long i = 0; i < N; i += kBlock) {
        f(i);
    }
}

// M sums over all points. f(i, out) gives what the block at i adds. The sum is a tree, halves of halves, so its bits
// do not depend on how the grid is cut into parts.
template <int M, class F>
inline void sum(long from, long N, F f, double out[M]) {
    if (N == kBlock) {
        f(from, out);
        return;
    }
    double b[M] = {};
    sum<M>(from, N / 2, f, out);
    sum<M>(from + N / 2, N / 2, f, b);
    for (int m = 0; m < M; ++m) {
        out[m] += b[m];
    }
}

// ------------------------------------------------------------- the transform
//
//   forward  F(k) = sum_r f(r) e^{-i k.r},   back  f(r) = 1/N sum_k F(k) e^{+i k.r}
//
// Its factors are of modulus one to 1e-32 as every factor is: with a transform that keeps them as cos and sin the norm
// drifts by about one rounding a step. A product with one is rounded twice and not once, the correction first: that much
// does not drift, and it is a sixth of the time of a step.

struct Fourier {
    Unit* w[kAxes];  // w[d][j] = e^{-2 pi i j / n[d]}, j < n[d] / 2
};

// cos and sin are taken of angles of the first eighth of the circle, the rest by exchange and by a quarter turn: the
// quarter turn is then -i exactly, and no factor adds a term below the last digit.
inline cplx root_of_unity(int j, int n) {
    const int quarter = n / 4, r = j % quarter;
    const bool past = 2 * r > quarter;
    const double a = 2.0 * kPi * (past ? quarter - r : r) / n;
    const double c = past ? std::sin(a) : std::cos(a), s = past ? std::cos(a) : std::sin(a);
    return j < quarter ? cplx{c, -s} : cplx{0.0 - s, -c};
}
inline void fourier_free(Fourier& f) {
    for (int d = 0; d < kAxes; ++d) {
        std::free(f.w[d]);
        f.w[d] = nullptr;
    }
}
inline bool fourier_make(Fourier& f, const Grid& g) {
    f = Fourier{};
    for (int d = 0; d < kAxes; ++d) {
        const int half = g.n[d] / 2;
        if (half == 0) {
            continue;
        }
        f.w[d] = static_cast<Unit*>(take(static_cast<std::size_t>(half) * sizeof(Unit)));
        if (f.w[d] == nullptr) {
            fourier_free(f);
            return false;
        }
        for (int j = 0; j < half; ++j) {
            f.w[d][j] = unit(root_of_unity(j, g.n[d]));
        }
    }
    return true;
}

// `count` neighbouring lines of n points, `stride` apart, in place.
inline void fourier_lines(cplx* a, int n, long stride, long count, const Unit* w, bool back) {
    for (int i = 1, j = 0; i < n; ++i) {
        int bit = n >> 1;
        for (; (j & bit) != 0; bit >>= 1) {
            j ^= bit;
        }
        j ^= bit;
        for (long c = 0; i < j && c < count; ++c) {
            const cplx t = a[i * stride + c];
            a[i * stride + c] = a[j * stride + c];
            a[j * stride + c] = t;
        }
    }
    for (long len = 2; len <= n; len *= 2) {
        for (long s = 0; s < n; s += len) {
            for (long k = 0; k < len / 2; ++k) {
                const Unit u = back ? conj(w[k * (n / len)]) : w[k * (n / len)];
                cplx* const x = a + (s + k) * stride;
                cplx* const y = x + len / 2 * stride;
                for (long c = 0; c < count; ++c) {
                    const cplx z = y[c], p = x[c];
                    const cplx v = {std::fma(z.re, u.w.re, std::fma(-z.im, u.w.im, z.re * u.lo.re - z.im * u.lo.im)),
                                    std::fma(z.im, u.w.re, std::fma(z.re, u.w.im, z.re * u.lo.im + z.im * u.lo.re))};
                    x[c] = p + v;
                    y[c] = p - v;
                }
            }
        }
    }
}
inline void transform(const Grid& g, const Fourier& f, cplx* a, bool back) {
    for (int d = 0; d < kAxes; ++d) {
        const long run = g.stride[d], count = run < g.n[0] ? run : g.n[0];
        for (long b = 0; g.n[d] > 1 && b < g.N; b += run * g.n[d]) {
            for (long l = 0; l < run; l += count) {
                fourier_lines(a + b + l, g.n[d], run, count, f.w[d], back);
            }
        }
    }
    const double s = 1.0 / static_cast<double>(g.N);  // a power of two: exact
    for (long i = 0; back && i < g.N; ++i) {
        a[i] = s * a[i];
    }
}

}  // namespace kernel
