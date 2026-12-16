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

// exp(-2 pi i j / n) for 0 <= j < n / 2, n a multiple of 8, as a Unit of
// double-double parts (core.hpp). The angle is taken of the first eighth of
// the circle only; the rest follows by exchanging cos and sin and by a
// quarter turn, exactly as before. The quarter turn then comes out as -i
// exactly. Taken directly, cos of the rounded pi / 2 is 6e-17 and not 0: a
// factor (6e-17, -1), which adds to every value it multiplies a term below
// the spacing of doubles; the rounding of such a term is not random, and the
// norm follows the phase of the wave function through it.
//
// The angle 2 pi m / n is a Two to the last digit: n is a power of two, so
// kPi / n and its doubling are exact, two_product holds 2 m (kPi / n) without
// rounding, and the lo part takes in the tail of pi itself (kPiLo, the part
// of pi the double kPi leaves behind).
inline Unit root_of_unity(int j, int n) {
    const int quarter = n / 4;
    const int r = j % quarter;
    const bool past = 2 * r > quarter;  // beyond pi / 4: the angle counted back from pi / 2
    const int m = past ? quarter - r : r;
    const Two p = two_product(2.0 * static_cast<double>(m), kPi / static_cast<double>(n));
    const Two a{p.hi, p.lo + (2.0 * kPiLo / static_cast<double>(n)) * static_cast<double>(m)};
    Two C, S;
    dd_sincos(a, C, S);
    const Two c = past ? S : C;  // cos of the angle of the factor
    const Two s = past ? C : S;  // sin of it
    return (j < quarter) ? Unit{c, {-s.hi, -s.lo}} : Unit{{-s.hi, -s.lo}, {-c.hi, -c.lo}};
}

inline Fft fft_alloc(const Grid& g) {
    Fft f{};
    for (int d = 0; d < 3; ++d) {
        const int half = g.n[d] / 2;
        if (half == 0) {
            continue;
        }
        f.tw[d] = static_cast<Unit*>(std::calloc(static_cast<std::size_t>(half), sizeof(Unit)));
        if (f.tw[d] == nullptr) {
            fail("out of memory");
        }
        for (int j = 0; j < half; ++j) {
            f.tw[d][j] = root_of_unity(j, g.n[d]);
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

// In-place transform of n points a[0], a[stride], a[2 stride], ...
inline void fft_line(cplx* a, int n, long stride, const Unit* tw, bool inverse) {
    for (int i = 1, j = 0; i < n; ++i) {
        int bit = n >> 1;
        for (; j & bit; bit >>= 1) {
            j ^= bit;
        }
        j ^= bit;
        if (i < j) {
            const cplx t = a[i * stride];
            a[i * stride] = a[j * stride];
            a[j * stride] = t;
        }
    }
    for (int len = 2; len <= n; len <<= 1) {
        const int half = len >> 1;
        const int step = n / len;
        for (int s = 0; s < n; s += len) {
            for (int k = 0; k < half; ++k) {
                const Unit w = inverse ? conj(tw[k * step]) : tw[k * step];
                const cplx u = a[(s + k) * stride];
                const cplx v = turn(a[(s + k + half) * stride], w);
                a[(s + k) * stride] = u + v;
                a[(s + k + half) * stride] = u - v;
            }
        }
    }
}

inline void fft_field(const Grid& g, const Fft& fft, cplx* f, bool inverse) {
    for (int d = 0; d < 3; ++d) {
        if (g.n[d] == 1) {
            continue;
        }
        for (int iz = 0; iz < g.n[2]; ++iz) {
            for (int iy = 0; iy < g.n[1]; ++iy) {
                for (int ix = 0; ix < g.n[0]; ++ix) {
                    const int j[3] = {ix, iy, iz};
                    if (j[d] != 0) {
                        continue;  // one call per line along axis d
                    }
                    const long i = ix + g.stride[1] * iy + g.stride[2] * iz;
                    fft_line(f + i, g.n[d], g.stride[d], fft.tw[d], inverse);
                }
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
