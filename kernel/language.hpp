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
constexpr int kMaxPar = 12;   // parameters of a function
constexpr int kMaxFill = 16;  // rows of the table that one function fills

// A function of a point: from the displacement x to its centre (in r the shortest way round the
// box, in k the plain difference) and its parameters it gives complex coefficients on the rows of
// the table that it names. A field, a kinetic operator, a region, a basis and an initial packet are
// all of this one kind.
//
// A row is a string of digits, one for every Pauli matrix of the product: 0 the unit, 1 2 3 the
// three matrices. For the Dirac equation in space the first digit is rho, the second sigma:
// 00 the unit, 30 beta, 11 12 13 alpha, 01 02 03 the spin.
struct Function {
    const char* name;
    const char* rows;  // the rows it fills, "00 30 11"; "" is one number, and the term says on which rows
    const char* par;   // the names of its parameters, in order
    void (*at)(const double x[kAxes], const double* p, cplx* out);
};

constexpr int words(const char* s) {
    int n = 0;
    for (bool in = false; *s != '\0'; ++s) {
        n += (*s != ' ' && !in) ? 1 : 0;
        in = *s != ' ';
    }
    return n;
}

// A module is a struct of doubles, its parameters by name, with `void at(const double x[kAxes], cplx* out) const`.
template <class M>
KERNEL_HD void call(const double x[kAxes], const double* p, cplx* out) {
    M m;
    std::memcpy(&m, p, sizeof m);
    m.at(x, out);
}

#define KERNEL_FUNCTION(M, name, rows, par)                                                              \
    inline constexpr ::kernel::Function k##M = {name, rows, par, ::kernel::call<M>};                     \
    static_assert(sizeof(M) == sizeof(double) * ::kernel::words(par), name ": one name for every number"); \
    static_assert(::kernel::words(par) <= ::kernel::kMaxPar && ::kernel::words(rows) <= ::kernel::kMaxFill, name ": too many")

}  // namespace kernel
