#pragma once
// Fourier transform of one complex field over the active axes of the grid.
// Host reference implementation (radix 2); on a GPU this block is cuFFT.
//
//   forward:  F[k] = sum_r f[r] exp(-i k.r)          (no factor)
//   inverse:  f[r] = (1/N) sum_k F[k] exp(+i k.r)

#include "core.hpp"

namespace dirac {

struct Fft {
    cplx* tw[3];  // tw[d][j] = exp(-2 pi i j / n[d]),  j < n[d] / 2
};

inline Fft fft_alloc(const Grid& g) {
    Fft f{};
    for (int d = 0; d < 3; ++d) {
        const int half = g.n[d] / 2;
        if (half == 0) {
            continue;
        }
        f.tw[d] = static_cast<cplx*>(std::calloc(static_cast<std::size_t>(half), sizeof(cplx)));
        if (f.tw[d] == nullptr) {
            fail("out of memory");
        }
        for (int j = 0; j < half; ++j) {
            f.tw[d][j] = expi(-2.0 * kPi * static_cast<double>(j) / static_cast<double>(g.n[d]));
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
inline void fft_line(cplx* a, int n, long stride, const cplx* tw, bool inverse) {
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
                const cplx w = inverse ? conj(tw[k * step]) : tw[k * step];
                const cplx u = a[(s + k) * stride];
                const cplx v = a[(s + k + half) * stride] * w;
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
