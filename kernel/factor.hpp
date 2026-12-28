#pragma once
// The exact factor: psi <- e^{i angle} e^{-i M tau} psi at every point by itself, M any matrix of 2^p rows given by its
// coefficients on the table. One text for every p; the points are taken in blocks, and the loop over a block is the
// innermost one.
//
// The norm. Double precision has no complex numbers of modulus one, and a factor used at every step repeats its own
// error at every step: the norm then leaves 1 along a straight line. So a factor is computed to the end as values and
// corrections, to about 1e-31, and rounded once, when psi is stored. What is left is a random walk. The functions rely
// on IEEE arithmetic carried out as written: no -ffast-math, no contraction by the compiler (-ffp-contract=off).

#include "language.hpp"

#include <cstdlib>

namespace kernel {

constexpr double kPi = 3.14159265358979323846;
constexpr int kMaxP = 4;             // Pauli matrices in a product
constexpr int kMaxD = 1 << kMaxP;    // components
constexpr int kMaxQ = kMaxD * kMaxD; // rows of the table
constexpr int kBlock = 8;            // points taken together

// ------------------------------------------------------------- a number as value and correction

struct Two {
    double hi, lo;
};
KERNEL_HD inline Two two_sum(double a, double b) {  // a + b = hi + lo exactly
    const double s = a + b, bb = s - a;
    return {s, (a - (s - bb)) + (b - bb)};
}
KERNEL_HD inline Two two_product(double a, double b) {  // a b = hi + lo exactly
    const double p = a * b;
    return {p, std::fma(a, b, -p)};
}
inline Two near(double a, double b) {  // the same as two_sum for |b| << |a|
    const double s = a + b;
    return {s, b - (s - a)};
}
inline Two operator+(Two a, Two b) {
    const Two s = two_sum(a.hi, b.hi);
    return near(s.hi, s.lo + a.lo + b.lo);
}
inline Two operator-(Two a, Two b) { return a + Two{-b.hi, -b.lo}; }
inline Two operator*(Two a, Two b) {
    const Two p = two_product(a.hi, b.hi);
    return near(p.hi, p.lo + (a.hi * b.lo + a.lo * b.hi));
}
inline Two operator/(Two a, Two b) {
    const double q = a.hi / b.hi;
    const Two r = a - Two{q, 0.0} * b;
    return near(q, r.hi / b.hi);
}

// A complex number of modulus one: cos and sin as the library gives them, and what brings the modulus to one, to 1e-32.
struct Unit {
    cplx w, lo;
};
KERNEL_HD inline Unit unit(cplx w) {
    const Two a = two_product(w.re, w.re), b = two_product(w.im, w.im), s = two_sum(a.hi, b.hi);
    const double r = 0.5 * ((1.0 - s.hi) - (s.lo + a.lo + b.lo));
    return {w, {r * w.re, r * w.im}};
}
KERNEL_HD inline Unit conj(const Unit& u) { return {conj(u.w), conj(u.lo)}; }

// The number u e^{loss}. The rest e^{loss} - 1 goes into value and correction, so that a loss below the last digit of
// one is not rounded away or up at every step the same.
KERNEL_HD inline Unit scaled(const Unit& u, double loss) {
    const double e = std::expm1(loss);
    const Two pr = two_product(u.w.re, e), pi = two_product(u.w.im, e);
    const Two sr = two_sum(u.w.re, pr.hi), si = two_sum(u.w.im, pi.hi);
    return {{sr.hi, si.hi}, {sr.lo + pr.lo + u.lo.re * (1.0 + e), si.lo + pi.lo + u.lo.im * (1.0 + e)}};
}

// a c + b s + rest, rounded once.
KERNEL_HD inline double round_once(double a, double c, double b, double s, double rest) {
    const Two x = two_product(a, c), y = two_product(b, s), h = two_sum(x.hi, y.hi);
    return h.hi + (h.lo + (x.lo + y.lo + rest));
}

// ------------------------------------------------------------- the table

// The digits of row a, base 4, the first matrix of the product the highest: digit 0 the unit, 1 2 3 Pauli's.
// Every row has one entry in every line: line i, column i ^ flip.
struct Row {
    int flip, sign;  // sign: the bits of i that change the sign of the entry
    int turn;        // the entry is (-i)^turn times that sign
};
KERNEL_HD inline Row row_make(int p, int a) {
    Row r{0, 0, 0};
    for (int b = 0; b < p; ++b) {
        const int digit = a >> (2 * b) & 3;
        r.flip |= (digit == 1 || digit == 2) ? 1 << b : 0;
        r.sign |= (digit == 2 || digit == 3) ? 1 << b : 0;
        r.turn += digit == 2 ? 1 : 0;
    }
    return r;
}
KERNEL_HD inline bool odd(int bits) {
    bits ^= bits >> 2;
    bits ^= bits >> 1;
    return (bits & 1) != 0;
}
KERNEL_HD inline cplx row_entry(const Row& r, int i) {  // of line i, in the column i ^ r.flip
    const cplx by[4] = {{1.0, 0.0}, {0.0, -1.0}, {-1.0, 0.0}, {0.0, 1.0}};
    const cplx z = by[r.turn & 3];
    return odd(i & r.sign) ? cplx{-z.re, -z.im} : z;
}
// The number of the row written as a string of p digits, -1 if it is none.
inline int row_number(const char* s, int p) {
    int a = 0, n = 0;
    for (; *s >= '0' && *s <= '3'; ++s, ++n) {
        a = 4 * a + (*s - '0');
    }
    return n == p && (*s == '\0' || *s == ' ') ? a : -1;
}

// ------------------------------------------------------------- the series

// e^{-i x} = sum_k (2 - delta_k0) (-i)^k J_k(R) T_k(x / R) for |x| <= R (Chebyshev). `reach` is R; the coefficients
// come from the recurrence of J_k taken downwards. The sum ends where what is left is below the last digit of a value
// and its correction.
constexpr double kLast = 0x1p-106;

struct Series {
    double reach;
    int terms;     // of the sum beyond the first
    Two* c;
    long room;
};
inline void series_free(Series& s) {
    std::free(s.c);
    s = Series{};
}
// False if the memory could not be had.
inline bool series_make(Series& s, double reach) {
    s.reach = reach;
    const double R = std::fmax(reach, 1e-30);
    const long last = static_cast<long>(R + 40.0 + 12.0 * std::cbrt(R));
    if (last + 2 > s.room) {
        std::free(s.c);
        s.c = static_cast<Two*>(std::malloc(static_cast<std::size_t>(last + 2) * sizeof(Two)));
        s.room = s.c != nullptr ? last + 2 : 0;
        if (s.c == nullptr) {
            return false;
        }
    }
    if (!(reach > 0.0)) {  // the matrix is a number, and the phase holds it
        s.c[0] = {1.0, 0.0};
        s.terms = 0;
        return true;
    }
    s.c[last + 1] = {0.0, 0.0};
    s.c[last] = {1e-280, 0.0};
    for (long k = last; k >= 1; --k) {
        s.c[k - 1] = Two{2.0 * static_cast<double>(k), 0.0} / Two{R, 0.0} * s.c[k] - s.c[k + 1];
        if (std::fabs(s.c[k - 1].hi) > 1e200) {
            for (long q = k - 1; q <= last; ++q) {
                s.c[q] = {s.c[q].hi * 0x1p-700, s.c[q].lo * 0x1p-700};
            }
        }
    }
    Two sum = s.c[0];  // J_0 + 2 J_2 + 2 J_4 + ... = 1
    for (long k = 2; k <= last; k += 2) {
        sum = sum + Two{2.0 * s.c[k].hi, 2.0 * s.c[k].lo};
    }
    for (long k = 0; k <= last; ++k) {
        const Two j = s.c[k] / sum;
        s.c[k] = k == 0 ? j : Two{2.0 * j.hi, 2.0 * j.lo};
    }
    long n = last;
    for (double tail = 0.0; n > 0; --n) {
        tail += std::fabs(s.c[n].hi);
        if (tail > kLast) {
            break;
        }
    }
    s.terms = static_cast<int>(n);
    return true;
}

// ------------------------------------------------------------- the factor on a block

// The coefficients of a matrix at the points of a block, row by row.
struct Rows {
    double re[kMaxQ][kBlock], im[kMaxQ][kBlock];
};
// Its entries, by the columns that are in use: entry [f][i] stands in line i, column i ^ flip[f].
struct Matrix {
    int n, flip[kMaxD];
    double re[kMaxD][kMaxD][kBlock], im[kMaxD][kMaxD][kBlock];
};
struct Spinor {
    double re[kMaxD][kBlock], im[kMaxD][kBlock];
};
struct Exact {  // the same as values and corrections
    Spinor hi, lo;
};

// The rows that are in use, the unit row first: the others are zero everywhere and cost nothing.
struct Used {
    int n, row[kMaxQ];
};

// The matrix made of the rows of the list from `first` on: 0 all of them, 1 without the unit row.
inline void matrix_of(int p, const Used& use, int first, const Rows& c, Matrix& m) {
    const int D = 1 << p;
    m.n = 0;
    for (int u = first; u < use.n; ++u) {
        const Row r = row_make(p, use.row[u]);
        int f = 0;
        while (f < m.n && m.flip[f] != r.flip) {
            ++f;
        }
        if (f == m.n) {
            m.flip[m.n++] = r.flip;
            std::memset(m.re[f], 0, sizeof m.re[f]);
            std::memset(m.im[f], 0, sizeof m.im[f]);
        }
        const double* const cr = c.re[use.row[u]];
        const double* const ci = c.im[use.row[u]];
        for (int i = 0; i < D; ++i) {
            const cplx z = row_entry(r, i);
            for (int e = 0; e < kBlock; ++e) {
                m.re[f][i][e] += z.re * cr[e] - z.im * ci[e];
                m.im[f][i][e] += z.re * ci[e] + z.im * cr[e];
            }
        }
    }
}

// A bound of the largest level of the matrix over the block: the largest sum of the moduli of a line.
inline double matrix_reach(int p, const Matrix& m) {
    const int D = 1 << p;
    double most = 0.0;
    for (int e = 0; e < kBlock; ++e) {
        for (int i = 0; i < D; ++i) {
            double sum = 0.0;
            for (int f = 0; f < m.n; ++f) {
                sum += std::sqrt(m.re[f][i][e] * m.re[f][i][e] + m.im[f][i][e] * m.im[f][i][e]);
            }
            most = std::fmax(most, sum);
        }
    }
    return most;
}

// s <- s + a b, for a value and its correction; b comes with a correction of its own.
KERNEL_HD inline void add_product(double& hi, double& lo, double a, double b, double b_lo) {
    const Two x = two_product(a, b), s = two_sum(hi, x.hi);
    hi = s.hi;
    lo += s.lo + (x.lo + a * b_lo);
}

// psi <- e^{i angle} e^{-i M tau} psi on a block. s is the series for |tau| (the bound of M without its unit row).
inline void factor_block(int p, const Used& use, const Rows& c, const Series& s, double tau, double angle, Spinor& z) {
    const int D = 1 << p;
    Exact b1{}, b2{};  // b_{k+1} and b_{k+2} of the recurrence that sums the series from its end
    if (s.terms > 0) {
        Matrix m;
        matrix_of(p, use, 1, c, m);
        for (int f = 0; f < m.n; ++f) {
            for (int i = 0; i < D; ++i) {
                for (int e = 0; e < kBlock; ++e) {  // X = M tau / R
                    m.re[f][i][e] *= tau / s.reach;
                    m.im[f][i][e] *= tau / s.reach;
                }
            }
        }
        for (int k = s.terms; k >= 0; --k) {  // b_k = c_k z - 2 i X b_{k+1} + b_{k+2}, and the sum is c_0 z - i X b_1 + b_2
            const double twice = k > 0 ? 2.0 : 1.0;
            Exact b;
            for (int i = 0; i < D; ++i) {
                double *const re = b.hi.re[i], *const im = b.hi.im[i], *const rl = b.lo.re[i], *const il = b.lo.im[i];
                for (int e = 0; e < kBlock; ++e) {
                    re[e] = b2.hi.re[i][e], rl[e] = b2.lo.re[i][e];
                    im[e] = b2.hi.im[i][e], il[e] = b2.lo.im[i][e];
                    add_product(re[e], rl[e], z.re[i][e], s.c[k].hi, s.c[k].lo);
                    add_product(im[e], il[e], z.im[i][e], s.c[k].hi, s.c[k].lo);
                }
                for (int f = 0; f < m.n; ++f) {
                    const int j = i ^ m.flip[f];
                    const double *const xr = m.re[f][i], *const xi = m.im[f][i];
                    const double *const br = b1.hi.re[j], *const bi = b1.hi.im[j], *const cr = b1.lo.re[j], *const ci = b1.lo.im[j];
                    for (int e = 0; e < kBlock; ++e) {
                        add_product(re[e], rl[e], twice * xr[e], bi[e], ci[e]);
                        add_product(re[e], rl[e], twice * xi[e], br[e], cr[e]);
                        add_product(im[e], il[e], -twice * xr[e], br[e], cr[e]);
                        add_product(im[e], il[e], twice * xi[e], bi[e], ci[e]);
                    }
                }
            }
            b2 = b1;
            b1 = b;
        }
    } else {
        b1.hi = z;
    }
    // The part on the unit row is a phase, and a loss. It joins last, and the product is rounded once.
    for (int e = 0; e < kBlock; ++e) {
        const Unit w = scaled(unit(expi(angle - c.re[0][e] * tau)), c.im[0][e] * tau);
        for (int i = 0; i < D; ++i) {
            const double x = b1.hi.re[i][e], y = b1.hi.im[i][e], xl = b1.lo.re[i][e], yl = b1.lo.im[i][e];
            z.re[i][e] = round_once(x, w.w.re, -y, w.w.im, x * w.lo.re - y * w.lo.im + (xl * w.w.re - yl * w.w.im));
            z.im[i][e] = round_once(y, w.w.re, x, w.w.im, x * w.lo.im + y * w.lo.re + (yl * w.w.re + xl * w.w.im));
        }
    }
}

}  // namespace kernel
