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
// one is not rounded away or up at every step the same. Below a half 1 + (e^{loss} - 1) would lose digits, and e^{loss} is
// taken as it is.
KERNEL_HD inline Unit scaled(const Unit& u, double loss) {
    const double e = std::expm1(loss);
    if (e < -0.5) {
        const double s = std::exp(loss);
        const Two a = two_product(u.w.re, s), b = two_product(u.w.im, s);
        return {{a.hi, b.hi}, {a.lo + u.lo.re * s, b.lo + u.lo.im * s}};
    }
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

// The product of rows a and b is the row a ^ b times a power of i, which is returned: Pauli's 1 2 = i 3 and round, digit by digit.
KERNEL_HD inline int row_turn(int p, int a, int b) {
    int turn = 0;
    for (int d = 0; d < p; ++d) {
        const int x = a >> (2 * d) & 3, y = b >> (2 * d) & 3;
        turn += x == 0 || y == 0 || x == y ? 0 : y == x % 3 + 1 ? 1 : 3;
    }
    return turn & 3;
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
    const double R = std::fmax(reach, kLast);  // below it the series is its first term
    long last = 0;  // |J_k(R)| <= (R / 2)^k / k!, and the recurrence begins where that is the square of what is left out
    for (double size = 0.0; size > 2.0 * std::log2(kLast);) {
        size += std::log2(0.5 * R / static_cast<double>(++last));
    }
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
    s.c[last] = {1e-280, 0.0};  // any number: the sum of all of them says what it was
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

// The matrix made of the rows of the list without the unit row.
inline void matrix_of(int p, const Used& use, const Rows& c, Matrix& m) {
    const int D = 1 << p;
    m.n = 0;
    for (int u = 1; u < use.n; ++u) {
        const Row r = row_make(p, use.row[u]);
        int f = 0;
        while (f < m.n && m.flip[f] != r.flip) {
            ++f;
        }
        if (f == m.n) {
            m.flip[m.n++] = r.flip;
            std::memset(m.re[f], 0, static_cast<std::size_t>(D) * sizeof m.re[f][0]);
            std::memset(m.im[f], 0, static_cast<std::size_t>(D) * sizeof m.im[f][0]);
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

// The same on a block: s <- s + by a b. None of the arrays overlap, or the compiler could not take the points in pairs.
KERNEL_HD inline void add_block(double* __restrict hi, double* __restrict lo, double by, const double* __restrict a, const double* __restrict b,
                                const double* __restrict b_lo) {
    for (int e = 0; e < kBlock; ++e) {
        add_product(hi[e], lo[e], by * a[e], b[e], b_lo[e]);
    }
}
KERNEL_HD inline void add_scaled(double* __restrict hi, double* __restrict lo, const double* __restrict from, const double* __restrict from_lo,
                                 const double* __restrict z, Two c) {  // s <- from + c z
    for (int e = 0; e < kBlock; ++e) {
        hi[e] = from[e], lo[e] = from_lo[e];
        add_product(hi[e], lo[e], z[e], c.hi, c.lo);
    }
}
KERNEL_HD inline bool any(const double* a) {
    double most = 0.0;
    for (int e = 0; e < kBlock; ++e) {
        most = std::fmax(most, std::fabs(a[e]));
    }
    return most > 0.0;
}

// z <- e^{i angle} e^{-i a tau} b on a block, a the coefficient of the unit row: a phase, and a loss. It joins last, and
// the product is rounded once.
inline void join(int p, const Rows& c, double tau, double angle, const Exact& b, Spinor& z) {
    Unit w[kBlock];
    for (int e = 0; e < kBlock; ++e) {
        w[e] = scaled(unit(expi(angle - c.re[0][e] * tau)), c.im[0][e] * tau);
    }
    for (int i = 0; i < 1 << p; ++i) {
        for (int e = 0; e < kBlock; ++e) {
            const Unit u = w[e];
            const double x = b.hi.re[i][e], y = b.hi.im[i][e], xl = b.lo.re[i][e], yl = b.lo.im[i][e];
            z.re[i][e] = round_once(x, u.w.re, -y, u.w.im, x * u.lo.re - y * u.lo.im + (xl * u.w.re - yl * u.w.im));
            z.im[i][e] = round_once(y, u.w.re, x, u.w.im, x * u.lo.im + y * u.lo.re + (yl * u.w.re + xl * u.w.im));
        }
    }
}

// psi <- e^{i angle} e^{-i M tau} psi on a block. s is the series for |tau| (the bound of M without its unit row).
inline void factor_block(int p, const Used& use, const Rows& c, const Series& s, double tau, double angle, Spinor& z) {
    const int D = 1 << p;
    Exact room[3];  // b_k, b_{k+1} and b_{k+2} of the recurrence that sums the series from its end; they change places
    Exact *b = &room[0], *b1 = &room[1], *b2 = &room[2];
    for (int i = 0; i < D; ++i) {
        for (int e = 0; e < kBlock; ++e) {
            b1->hi.re[i][e] = b1->hi.im[i][e] = b1->lo.re[i][e] = b1->lo.im[i][e] = 0.0;
            b2->hi.re[i][e] = b2->hi.im[i][e] = b2->lo.re[i][e] = b2->lo.im[i][e] = 0.0;
        }
    }
    if (s.terms > 0) {
        Matrix m;
        bool real[kMaxD][kMaxD], imag[kMaxD][kMaxD];  // a matrix of the table has entries of one sort: zeros are not added
        matrix_of(p, use, c, m);
        for (int f = 0; f < m.n; ++f) {
            for (int i = 0; i < D; ++i) {
                for (int e = 0; e < kBlock; ++e) {  // X = M tau / R
                    m.re[f][i][e] *= tau / s.reach;
                    m.im[f][i][e] *= tau / s.reach;
                }
                real[f][i] = any(m.re[f][i]), imag[f][i] = any(m.im[f][i]);
            }
        }
        for (int k = s.terms; k >= 0; --k) {  // b_k = c_k z - 2 i X b_{k+1} + b_{k+2}, and the sum is c_0 z - i X b_1 + b_2
            const double twice = k > 0 ? 2.0 : 1.0;
            for (int i = 0; i < D; ++i) {
                double *const re = b->hi.re[i], *const im = b->hi.im[i], *const rl = b->lo.re[i], *const il = b->lo.im[i];
                add_scaled(re, rl, b2->hi.re[i], b2->lo.re[i], z.re[i], s.c[k]);
                add_scaled(im, il, b2->hi.im[i], b2->lo.im[i], z.im[i], s.c[k]);
                for (int f = 0; f < m.n; ++f) {
                    const int j = i ^ m.flip[f];
                    if (real[f][i]) {
                        add_block(re, rl, twice, m.re[f][i], b1->hi.im[j], b1->lo.im[j]);
                        add_block(im, il, -twice, m.re[f][i], b1->hi.re[j], b1->lo.re[j]);
                    }
                    if (imag[f][i]) {
                        add_block(re, rl, twice, m.im[f][i], b1->hi.re[j], b1->lo.re[j]);
                        add_block(im, il, twice, m.im[f][i], b1->hi.im[j], b1->lo.im[j]);
                    }
                }
            }
            Exact* const free = b2;
            b2 = b1;
            b1 = b;
            b = free;
        }
    } else {
        for (int i = 0; i < D; ++i) {
            for (int e = 0; e < kBlock; ++e) {
                b1->hi.re[i][e] = z.re[i][e], b1->hi.im[i][e] = z.im[i][e];
            }
        }
    }
    join(p, c, tau, angle, *b1, z);
}

// The second body, without a series. The rows beyond the unit fall into sets: rows of two sets commute, so the factor is
// a product, one of each set; within a set all rows anticommute pair by pair and have real coefficients, so the square
// of its matrix is a number, r^2 = the sum of the squares of the coefficients, and
//
//   e^{-i M tau} = cos(r tau) - i M sin(r tau) / r.
//
// So it is without such rows, with one, with the Dirac operator of any number of particles, with every matrix of two
// lines and with every diagonal one.
struct Sets {
    int n, of[kMaxQ];  // of[u]: the set of the row use.row[u]
};
// False if the rows do not fall so.
inline bool sets_make(int p, const Used& use, Sets& s) {
    bool all = true;
    s.n = 0;
    for (int u = 1; u < use.n; ++u) {
        const Row a = row_make(p, use.row[u]);
        bool anti[kMaxQ];
        s.of[u] = s.n;
        for (int v = u - 1; v > 0; --v) {
            const Row b = row_make(p, use.row[v]);
            anti[v] = odd(a.flip & b.sign) != odd(a.sign & b.flip);
            s.of[u] = anti[v] ? s.of[v] : s.of[u];
        }
        for (int v = 1; v < u; ++v) {
            all = all && anti[v] == (s.of[v] == s.of[u]);
        }
        s.n += s.of[u] == s.n ? 1 : 0;
    }
    return all;
}
inline bool real(const Used& use, const Rows& c) {
    bool all = true;
    for (int u = 1; u < use.n; ++u) {
        for (int e = 0; e < kBlock; ++e) {
            all = all && c.im[use.row[u]][e] == 0.0;
        }
    }
    return all;
}
// b <- e^{-i M tau} b for the rows of one set. cos and sin are those of a rounded angle; what brings the whole to a
// unitary matrix, to 1e-32, is found as `unit` finds it for a phase. False if the square of a coefficient is beyond the
// numbers there are.
inline bool set_turn(int p, const Used& use, const Sets& s, int set, const Rows& c, double tau, Exact& b) {
    const int D = 1 << p;
    bool finite = true;
    double cs[kBlock], sn[kBlock], rest[kBlock];  // cos, sin / r, and the share that both lack
    for (int e = 0; e < kBlock; ++e) {
        Two rr{0.0, 0.0};
        for (int u = 1; u < use.n; ++u) {
            const double a = s.of[u] == set ? c.re[use.row[u]][e] : 0.0;
            rr = rr + two_product(a, a);
        }
        const double r = std::sqrt(rr.hi);
        const cplx w = expi(r * tau);
        finite = finite && std::isfinite(r);
        cs[e] = w.re;
        sn[e] = r > 0.0 ? w.im / r : tau;
        rest[e] = -0.5 * (two_product(cs[e], cs[e]) - Two{1.0, 0.0} + two_product(sn[e], sn[e]) * rr).hi;
    }
    Exact a;
    for (int i = 0; i < D; ++i) {
        for (int e = 0; e < kBlock; ++e) {
            const double re = b.hi.re[i][e], im = b.hi.im[i][e], rl = b.lo.re[i][e], il = b.lo.im[i][e];
            const Two x = two_product(cs[e], re), y = two_product(cs[e], im);
            a.hi.re[i][e] = re, a.hi.im[i][e] = im, a.lo.re[i][e] = rl, a.lo.im[i][e] = il;
            b.hi.re[i][e] = x.hi, b.lo.re[i][e] = x.lo + (rest[e] * x.hi + cs[e] * rl);
            b.hi.im[i][e] = y.hi, b.lo.im[i][e] = y.lo + (rest[e] * y.hi + cs[e] * il);
        }
    }
    for (int u = 1; u < use.n; ++u) {
        const Row r = row_make(p, use.row[u]);
        double x[kBlock], x_lo[kBlock];
        for (int e = 0; e < kBlock; ++e) {
            const Two t = two_product(sn[e], c.re[use.row[u]][e]);
            x[e] = t.hi, x_lo[e] = t.lo + rest[e] * t.hi;
        }
        for (int i = 0; s.of[u] == set && any(x) && i < D; ++i) {
            const int j = i ^ r.flip;
            const cplx g = cplx{0.0, -1.0} * row_entry(r, i);  // 1, -1, i or -i
            const bool turned = g.re == 0.0;
            const double *const vr = turned ? a.hi.im[j] : a.hi.re[j], *const vi = turned ? a.hi.re[j] : a.hi.im[j];
            const double *const lr = turned ? a.lo.im[j] : a.lo.re[j], *const li = turned ? a.lo.re[j] : a.lo.im[j];
            const double gr = turned ? -g.im : g.re, gi = turned ? g.im : g.re;
            for (int e = 0; e < kBlock; ++e) {
                add_product(b.hi.re[i][e], b.lo.re[i][e], gr * vr[e], x[e], x_lo[e]);
                add_product(b.hi.im[i][e], b.lo.im[i][e], gi * vi[e], x[e], x_lo[e]);
                b.lo.re[i][e] += gr * lr[e] * x[e];
                b.lo.im[i][e] += gi * li[e] * x[e];
            }
        }
    }
    return finite;
}
inline bool factor_closed(int p, const Used& use, const Sets& s, const Rows& c, double tau, double angle, Spinor& z) {
    Exact b;
    for (int i = 0; i < 1 << p; ++i) {
        for (int e = 0; e < kBlock; ++e) {
            b.hi.re[i][e] = z.re[i][e], b.hi.im[i][e] = z.im[i][e];
            b.lo.re[i][e] = b.lo.im[i][e] = 0.0;
        }
    }
    bool finite = true;
    for (int set = 0; set < s.n; ++set) {
        finite = set_turn(p, use, s, set, c, tau, b) && finite;
    }
    join(p, c, tau, angle, b, z);
    return finite;
}

}  // namespace kernel
