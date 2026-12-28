#pragma once
// What a program sees, and all it sees: how an operator is written, and the doors of the core. The core itself is not
// defined here, so a program has no way to a wave function but these.

#include "language.hpp"

namespace kernel {

constexpr int kMaxLaws = 4;    // laws of time in one term
constexpr int kMaxTerms = 16;  // terms of the fields, and of an operator
constexpr int kConstant = -1;  // the function (1, 0, .., 0) at every point: it can be read and not written

// A parameter that follows time, given by numbers: a cubic through the four nearest (through all, if there are fewer).
// Where they come from is the business of whoever brings them. Outside them the law has no value: they have to hold
// every moment that a factor of the run asks for.
struct Law {
    int par;  // the parameter it moves; kMaxPar + d is the centre on axis d
    int n;
    const double *t, *v;  // n moments, growing, and the values; they stay with the one who brought them
};

// A function of a point put somewhere: its parameters, its centre, its rows of the table and their coefficients.
struct Term {
    const Function* f;
    double par[kMaxPar], centre[kAxes];
    int rows, row[kMaxFill];
    cplx on[kMaxFill];  // what the function gives for a row is multiplied by this
    int laws;
    Law law[kMaxLaws];
};
// nullptr, or the reason. p is the number of digits of a row. `on` names the rows of a function that gives one number.
const char* term_make(Term& t, int p, const Function& f, const double* par, const char* on = "");
template <class M>
const char* term_make(Term& t, int p, const Function& f, const M& par, const char* on = "") {
    double v[kMaxPar] = {};
    static_assert(sizeof(M) <= sizeof v, "a module has up to kMaxPar parameters");
    std::memcpy(v, &par, sizeof par);
    return term_make(t, p, f, static_cast<const double*>(v), on);  // an array would choose this template again
}

// An operator is a sum of products P(r) Q(k); nullptr stands for one.
struct Product {
    const Term *r, *k;
};
struct Operator {
    int n;
    Product s[kMaxTerms + 1];
};
inline constexpr Operator kOne = {1, {{nullptr, nullptr}}};

struct Core;

// n steps of dt from the time t for the functions named; the others stand still.
bool advance(Core& c, const int* which, int count, double t, double dt, long n);
// psi_i <- a psi_i + b O psi_j.
bool apply(Core& c, int i, cplx a, cplx b, const Operator& O, int j, double t);
// < psi_i | O | psi_j >.
cplx measure(Core& c, const Operator& O, int i, int j, double t);
// A program hands in its answer, and the core puts it into the equation. At the time t the claim is the curve
// P = sum_j a_j psi_j with dP/dt = sum_j d_j psi_j; returned is the length of i hbar dP/dt - H P. A level is one
// function with a = 1 and d = -i E / hbar: r = |H psi - E psi|, and where the fields are real a level of this grid
// lies within r of E.
double claim(Core& c, int count, const int* which, const cplx* a, const cplx* d, double t);

// The right-hand side of the equation for function n, eps_n + phi_n, as an operator.
Operator hamiltonian(const Core& c, int n);
// Why the last door refused: `advance` and `apply` return false then, `measure` and `claim` a number that is none.
// What was asked for could not be computed; no door judges physics. After a refusal in the middle of a step the
// function is at no moment, and the run is over.
const char* refusal(const Core& c);

}  // namespace kernel
