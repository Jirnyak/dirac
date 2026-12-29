#pragma once
// What a program sees, and all it sees: how an operator is written, and the doors of the core. The core itself is not
// defined here, so a program has no way to a wave function but these.

#include "language.hpp"

namespace kernel {

constexpr int kMaxLaws = 4;    // laws of time in one term
constexpr int kMaxTerms = 16;  // terms of the equation, and products of an operator
constexpr int kMaxFactors = 6; // functions in a product

// A parameter that follows time, given by numbers: a cubic through the four nearest (through all, if there are fewer).
// Where they come from is the business of whoever brings them. Outside them the law has no value: they have to hold
// every moment that a factor of the run asks for.
struct Law {
    int par;  // the parameter it moves; kMaxPar + d is the centre on axis d
    int n;
    const double *t, *v;  // n moments, growing, and the values; they stay with the one who brought them
};

// Where a function lives: at the points of r, at those of k, or anywhere, a matrix that is the same at every point and goes
// with whatever stands beside it.
enum Space { kR, kK, kAny };

// A function of a point put somewhere: whether its point is a place or a wave vector, its parameters, its centre, its
// rows of the table and their coefficients. `adjoint` puts the adjoint matrix in place of the matrix.
struct Term {
    const Function* f;
    Space space;
    bool adjoint;
    double par[kMaxPar], centre[kAxes];
    int gives;                   // numbers at a point: one for all rows, or as many as there are rows
    int p, rows, row[kMaxFill];  // the rows are numbers of p digits
    cplx on[kMaxFill];  // what the function gives for a row is multiplied by this
    int laws;
    Law law[kMaxLaws];
    const cplx* map;    // the numbers themselves in place of a formula, [number][point]; they stay with the one who brought them
    long points;
};
// nullptr, or the reason. p is the number of digits of a row. `on` names the rows: of a function that gives one number all that
// it stands on, of one that gives several a row for each, in place of its own.
const char* term_make(Term& t, int p, Space space, const Function& f, const double* par, const char* on = "");
// A function that is given by its numbers at all points of the grid, the first axis running fastest, those of k from zero up and
// then from below. It has no centre and no parameters. With one number it stands on the unit row, with several on none yet.
void term_map(Term& t, int p, Space space, const cplx* map, long points, int gives);
template <class M>
const char* term_make(Term& t, int p, Space space, const Function& f, const M& par, const char* on = "") {
    double v[kMaxPar] = {};
    static_assert(sizeof(M) <= sizeof v, "a module has up to kMaxPar parameters");
    if (sizeof(M) != sizeof(double) * static_cast<std::size_t>(words(f.par))) {
        return "these are the numbers of another function";
    }
    std::memcpy(v, &par, sizeof par);
    return term_make(t, p, space, f, static_cast<const double*>(v), on);  // an array would choose this template again
}

// An operator is a sum of products: a number and functions of a point, of r and of k in any order. The last one written
// acts first, as in P(r) Q(k) psi. A product of none is the number.
struct Product {
    cplx by;
    int n;
    const Term* f[kMaxFactors];
};
// Is it a function of k? One of matrices alone counts as one of r.
inline Space space_of(const Product& p) {
    Space s = kR;
    for (int k = 0; k < p.n; ++k) {
        s = p.f[k]->space == kK ? kK : s;
    }
    return s;
}
struct Operator {
    int n;
    Product s[kMaxTerms];
};
inline constexpr Operator kOne = {1, {{{1.0, 0.0}, 0, {}}}};

// What an operator stands between: psi_n, or a column, the same 2^p numbers at every point, which are the caller's.
struct Side {
    int n = 0;
    const cplx* column = nullptr;
    constexpr Side() = default;
    constexpr Side(int function) : n(function) {}
    constexpr Side(const cplx* numbers) : column(numbers) {}
};

struct Core;

// n steps of dt for the functions named; the others stand still. Step q goes from the time q dt, and `first` is the number
// of the first: n steps and n more are then the same as 2 n.
bool advance(Core& c, const int* which, int count, long first, double dt, long n);
// psi_i <- a psi_i + b O j.
bool apply(Core& c, int i, cplx a, cplx b, const Operator& O, Side j, double t);
// < i | O | j >.
cplx measure(Core& c, const Operator& O, Side i, Side j, double t);
// A program hands in its answer for function n, and the core puts it into the equation of that function. At the time t the
// claim is the curve P = sum_j a_j psi_j with i hbar dP/dt = sum_j e_j psi_j; returned is |i hbar dP/dt - H_n P| / |P|, an
// energy. A level is one function with a = 1 and e = E: r = |H psi - E psi| / |psi|, and where the fields are real a level
// of this grid lies within r of E.
double claim(Core& c, int n, int count, const int* which, const cplx* a, const cplx* e, double t);

// The right-hand side of the equation for function n, the sum of its terms, as an operator.
Operator hamiltonian(const Core& c, int n);
// What a program is told: the function it works on, functions of its own beside it, and the moment whose fields it is to take.
struct Task {
    int x;
    const int* own;
    double hbar, t;
    void* who;  // ran it
    void (*say)(void* who, const char* name, double value);  // tells a number to the reader
    bool (*going)(void* who);                                // false: stop
};
// A program is a struct of doubles, its parameters by name, with `bool run(Core& c, const Task& w, double* E) const`: false
// if it stopped or a door refused. What it leaves in w.x it may claim to be a level of the energy E; whoever ran it asks the
// core about it. With E left as it was, not a number, it claims nothing.
struct Program {
    const char* name;
    const char* par;
    int own;  // functions of its own
    bool (*run)(Core& c, const Task& w, const double* p, double* E);
};
template <class M>
bool call_program(Core& c, const Task& w, const double* p, double* E) {
    M m;
    std::memcpy(&m, p, sizeof m);
    return m.run(c, w, E);
}
#define KERNEL_PROGRAM(M, name, own, par)                                                                \
    inline constexpr ::kernel::Program k##M = {name, par, own, ::kernel::call_program<M>};               \
    static_assert(sizeof(M) == sizeof(double) * ::kernel::words(par) && ::kernel::words(par) <= ::kernel::kMaxPar, name ": one name for every number")

// Why the last door refused: `advance` and `apply` return false then, `measure` and `claim` a number that is none.
// What was asked for could not be computed; no door judges physics. After a refusal in the middle of a step the
// function is at no moment, and the run is over.
const char* refusal(const Core& c);

}  // namespace kernel
