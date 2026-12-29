#pragma once
// What a module sees, and all it sees: complex numbers and the form of a function of a point.

#include <cmath>
#include <cstring>

#ifdef __CUDACC__
#define KERNEL_HD __host__ __device__
#else
#define KERNEL_HD
#endif

namespace kernel {

struct cplx {
    double re, im;
};

KERNEL_HD inline cplx operator+(cplx a, cplx b) { return {a.re + b.re, a.im + b.im}; }
KERNEL_HD inline cplx operator-(cplx a, cplx b) { return {a.re - b.re, a.im - b.im}; }
KERNEL_HD inline cplx operator*(cplx a, cplx b) { return {a.re * b.re - a.im * b.im, a.re * b.im + a.im * b.re}; }
KERNEL_HD inline cplx operator*(double s, cplx a) { return {s * a.re, s * a.im}; }
KERNEL_HD inline cplx conj(cplx a) { return {a.re, -a.im}; }
KERNEL_HD inline double norm2(cplx a) { return a.re * a.re + a.im * a.im; }
KERNEL_HD inline cplx expi(double t) { return {std::cos(t), std::sin(t)}; }

constexpr int kAxes = 6;      // the most a grid can have: the place of one particle, or the coordinates of several
constexpr int kMaxPar = 16;   // parameters of a function
constexpr int kBlock = 8;     // points taken together: the innermost loop runs over them
constexpr int kMaxFill = 16;  // rows of the table that one function fills
constexpr int kMaxP = 4;      // digits of a row
constexpr int kMaxD = 1 << kMaxP;  // components

// A function of a point: from the displacement x to its centre (in r the shortest way round the
// box, in k the plain difference) and its parameters it gives complex coefficients on the rows of
// the table that it names. A field, a kinetic operator, a region, a basis and the form of an initial
// state are all of this one kind.
//
// A row is a string of digits, one for every Pauli matrix of the product: 0 the unit, 1 2 3 the
// three matrices. What a row means in physics is said where an equation is written, in a config.
struct Function {
    bool everywhere;   // the same at every point, of r and of k alike: a matrix
    const char* name;
    const char* rows;  // a row for every number it gives, "00 30 11", unless the term names others; "" is one number, and the term says on which rows
    const char* par;   // the names of its parameters, in order: "height=1 w*=inf", with the value of one that is not given
    void (*at)(const double x[kAxes][kBlock], const double* p, cplx out[][kBlock]);  // [axis][point], [row][point]
};

// The number of the row written as a string of p digits, -1 if it is none.
constexpr int row_number(const char* s, int p) {
    int a = 0, n = 0;
    for (; *s >= '0' && *s <= '3'; ++s, ++n) {
        a = 4 * a + (*s - '0');
    }
    return n == p && (*s == '\0' || *s == ' ') ? a : -1;
}

// The words of a list. A word with a * is one for every axis: "w*" is w1 w2 .. w6.
constexpr int words(const char* s) {
    int n = 0;
    for (bool in = false; *s != '\0'; ++s) {
        n += *s != ' ' && !in ? 1 : *s == '*' ? kAxes - 1 : 0;
        in = *s != ' ';
    }
    return n;
}

// A module is a struct of doubles, its parameters by name, with `void at(const double x[kAxes], cplx* out) const` for one
// point, or `void at(cplx* out) const` if it is the same everywhere. The core never calls that: it calls the loop over a
// block of points below, into which the compiler puts the body.
template <class M>
KERNEL_HD constexpr auto put(const M& m, const double*, cplx* v, int) -> decltype(m.at(v)) { return m.at(v); }
template <class M>
KERNEL_HD constexpr auto put(const M& m, const double* x, cplx* v, long) -> decltype(m.at(x, v)) { return m.at(x, v); }
template <class M>
constexpr auto everywhere(int) -> decltype(static_cast<const M*>(nullptr)->at(static_cast<cplx*>(nullptr)), true) { return true; }
template <class M>
constexpr bool everywhere(long) { return false; }

template <class M, int kRows>
KERNEL_HD void call(const double x[kAxes][kBlock], const double* p, cplx out[][kBlock]) {
    M m;
    std::memcpy(&m, p, sizeof m);
    for (int e = 0; e < kBlock; ++e) {
        double at[kAxes];
        cplx v[kRows];
        for (int d = 0; d < kAxes; ++d) {
            at[d] = x[d][e];
        }
        put(m, at, v, 0);
        for (int q = 0; q < kRows; ++q) {
            out[q][e] = v[q];
        }
    }
}

#define KERNEL_FUNCTION(M, name, rows, par)                                                              \
    inline constexpr ::kernel::Function k##M = {::kernel::everywhere<M>(0), name, rows, par, ::kernel::call<M, ::kernel::words(rows) == 0 ? 1 : ::kernel::words(rows)>}; \
    static_assert(sizeof(M) == sizeof(double) * ::kernel::words(par), name ": one name for every number"); \
    static_assert(::kernel::words(par) <= ::kernel::kMaxPar && ::kernel::words(rows) <= ::kernel::kMaxFill, name ": too many")

}  // namespace kernel
