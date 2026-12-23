#pragma once
// Fourier transform of one complex field over the active axes of the grid.
// Host reference implementation (radix 2), and the reference for the norm: a
// library transform (cuFFT on a GPU) keeps its factors to itself, so they
// cannot be held as Unit, and with it the norm drifts again by a fraction of
// 1e-16 per step. Which transform a GPU port uses is decided at the port.
//
//   forward:  F[k] = sum_r f[r] exp(-i k.r)          (no factor)
//   inverse:  f[r] = (1/N) sum_k F[k] exp(+i k.r)

#include "core.hpp"

namespace dirac {

// The transform is a sequence of stages, each of which multiplies half of the
// values by a factor exp(-2 pi i j / n) and then takes sums and differences.
// With factors of modulus one every stage keeps the norm (times 2), so the
// factors are held as Unit (core.hpp).

struct Fft {
    Unit* tw[3];  // tw[d][j] = exp(-2 pi i j / n[d]),  j < n[d] / 2
};

// exp(-2 pi i j / n) for 0 <= j < n / 2, n a multiple of 8. cos and sin are
// taken of an angle of the first eighth of the circle only; the rest follows
// by exchanging them and by a quarter turn. The quarter turn then comes out
// as -i exactly. Taken directly, cos of the rounded pi / 2 is 6e-17 and not 0:
// a factor (6e-17, -1), which adds to every value it multiplies a term below
// the spacing of doubles; the rounding of such a term is not random, and the
// norm follows the phase of the wave function through it.
inline cplx root_of_unity(int j, int n) {
    const int quarter = n / 4;
    const int r = j % quarter;
    const bool past = 2 * r > quarter;  // beyond pi / 4: the angle counted back from pi / 2
    const double a = 2.0 * kPi * static_cast<double>(past ? quarter - r : r) / static_cast<double>(n);
    const double c = past ? std::sin(a) : std::cos(a);
    const double s = past ? std::cos(a) : std::sin(a);
    return (j < quarter) ? cplx{c, -s} : cplx{0.0 - s, -c};
}

// The factors of every active axis; tw[d] of such an axis is nullptr if the
// memory could not be had.
inline Fft fft_alloc(const Grid& g) {
    Fft f{};
    for (int d = 0; d < 3; ++d) {
        const int half = g.n[d] / 2;
        if (half == 0) {
            continue;
        }
        f.tw[d] = static_cast<Unit*>(std::calloc(static_cast<std::size_t>(half), sizeof(Unit)));
        for (int j = 0; f.tw[d] != nullptr && j < half; ++j) {
            f.tw[d][j] = unit(root_of_unity(j, g.n[d]));
        }
    }
    return f;
}

inline void fft_free(Fft& f) {
    for (int d = 0; d < 3; ++d) {
        std::free(f.tw[d]);
        f.tw[d] = nullptr;
    }
}

// In-place transform of `count` neighbouring lines of n points each; the first
// is a[0], a[stride], a[2 stride], ..., the next begins at a[1]. The loop over
// the lines is the innermost one, so memory is walked in the order it is stored.
inline void fft_lines(cplx* a, int n, long stride, long count, const Unit* tw, bool inverse) {
    for (int i = 1, j = 0; i < n; ++i) {
        int bit = n >> 1;
        for (; j & bit; bit >>= 1) {
            j ^= bit;
        }
        j ^= bit;
        for (long c = 0; i < j && c < count; ++c) {
            const cplx t = a[i * stride + c];
            a[i * stride + c] = a[j * stride + c];
            a[j * stride + c] = t;
        }
    }
    for (int len = 2; len <= n; len <<= 1) {
        const int half = len >> 1;
        const int step = n / len;
        for (int s = 0; s < n; s += len) {
            for (int k = 0; k < half; ++k) {
                const Unit w = inverse ? conj(tw[k * step]) : tw[k * step];
                cplx* const x = a + (s + k) * stride;
                cplx* const y = a + (s + k + half) * stride;
                for (long c = 0; c < count; ++c) {
                    const cplx u = x[c];
                    const cplx v = turn(y[c], w);
                    x[c] = u + v;
                    y[c] = u - v;
                }
            }
        }
    }
}

inline void fft_field(const Grid& g, const Fft& fft, cplx* f, bool inverse) {
    for (int d = 0; d < 3; ++d) {
        if (g.n[d] == 1) {
            continue;
        }
        const long run = g.stride[d];                     // lines along d that are neighbours in memory
        const long count = (run < g.n[0]) ? run : g.n[0];  // taken together: one row of the grid
        for (long block = 0; block < g.N; block += run * g.n[d]) {
            for (long l = 0; l < run; l += count) {
                fft_lines(f + block + l, g.n[d], run, count, fft.tw[d], inverse);
            }
        }
    }
    if (inverse) {
        const double s = 1.0 / static_cast<double>(g.N);
        for (long i = 0; i < g.N; ++i) {
            f[i] = s * f[i];
        }
    }
}

inline void fft_field4(const Grid& g, const Fft& fft, Field4& f, bool inverse) {
    for (int a = 0; a < 4; ++a) {
        fft_field(g, fft, f.c[a], inverse);
    }
}

}  // namespace dirac
