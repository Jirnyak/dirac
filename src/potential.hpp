#pragma once
// External potential V(r, t) as a sum of terms. Each term is a named shape with
// named parameters: one module per file in potentials/, listed in
// potentials.hpp. The integrators only ever see the filled array V, so a new
// shape is one file plus one line of that list - nothing else in the program
// changes, including the command line and its help.
//
// A term belongs to one part of the local term (the electrostatic potential V,
// the scalar one, the absorbing one: see the parts below); V is the part of
// every term that does not say otherwise.
//
// A term depends on time through its parameters: any of them may follow a law
// of time (law.hpp), and its value at time t is then the number given plus the
// law, p(t) = p + f(t). A height that follows a law is a potential switched on
// or oscillating; a position that follows one, a potential that moves. A term
// without laws is a potential that does not change: the case p(t) = p.

#include "core.hpp"
#include "law.hpp"

namespace dirac {

constexpr int kPotMaxPar = 8;

struct PotShape {
    const char* name;
    const char* what;
    int npar;
    const char* par[kPotMaxPar];  // parameter names
    double def[kPotMaxPar];       // default values
    // value at the point x (coordinates on the grid) for parameters p
    double (*value)(const Grid& g, const double x[3], const double* p);
    // nullptr if the parameters make sense on this grid, otherwise the reason
    const char* (*check)(const Grid& g, const double* p);
};

// ------------------------------------------------------------------- parts
//
// The local term of the equation is, at every point, a matrix on the four
// components of Psi,
//
//   M(r, t) = V + beta S - i W,
//
// made of three real fields, its parts:
//   V    electrostatic potential energy: the same number for the four components
//   S    scalar potential: an energy added to the rest energy, beta (m c^2 + S),
//        so V + S for the upper components and V - S for the lower ones
//   W    absorbing potential: where it is positive the density falls at the
//        rate 2 W / hbar, and the norm with it
// Every term of the sum belongs to one part, and a part without terms is zero:
// a run whose terms all belong to V is the electron in an electrostatic
// potential, and nothing else is computed for it.
//
// The Schroedinger equation has one local energy, V + S, and W.

constexpr int kPartV = 0;
constexpr int kPartS = 1;
constexpr int kPartW = 2;
constexpr int kNumParts = 3;

struct Part {
    const char* key;     // the word that adds a term to it in a config file
    const char* symbol;
    const char* what;
};

inline constexpr Part kParts[kNumParts] = {
    {"pot", "V", "electrostatic potential energy V: the same for the four components"},
    {"scalar", "S", "scalar potential S: an energy added to the rest energy, beta (m c^2 + S)"},
    {"absorb", "W", "absorbing potential W >= 0: the density falls at the rate 2 W / hbar"},
};

// The local term on the grid: one real field per part, nullptr where the part
// has no terms (it is zero there). V is always there.
struct LocalTerm {
    double* part[kNumParts];
};

// The local term that is the electrostatic potential V alone.
inline LocalTerm local_of(double* V) {
    LocalTerm M{};
    M.part[kPartV] = V;
    return M;
}

// ------------------------------------------------------------------- terms

constexpr int kMaxVary = 4;  // laws of time on one term

struct Vary {  // one parameter of a term following a law
    int par;   // which parameter of the shape
    const Law* law;
    double p[kLawMaxPar];
};

struct PotTerm {
    const PotShape* shape;
    double p[kPotMaxPar];
    Vary vary[kMaxVary];
    int nvary;
    int part;  // which part of the local term it adds to: kPartV .. kPartW
};

// A term of V of the given shape with default parameters, constant in time.
inline PotTerm pot_term_of(const PotShape* shape) {
    PotTerm t{};
    t.shape = shape;
    for (int i = 0; i < shape->npar; ++i) {
        t.p[i] = shape->def[i];
    }
    return t;
}

// Sets one parameter by name; false if the shape has no such parameter.
inline bool pot_set(PotTerm& t, const char* key, double value) {
    for (int i = 0; i < t.shape->npar; ++i) {
        if (std::strcmp(key, t.shape->par[i]) == 0) {
            t.p[i] = value;
            return true;
        }
    }
    return false;
}

// The parameters of the term at the time `time`.
inline void pot_at(const PotTerm& t, double time, double p[kPotMaxPar]) {
    for (int i = 0; i < kPotMaxPar; ++i) {
        p[i] = t.p[i];
    }
    for (int k = 0; k < t.nvary; ++k) {
        p[t.vary[k].par] += t.vary[k].law->value(time, t.vary[k].p);
    }
}

// nullptr if the term can be put on this grid at the time `time`, otherwise the reason.
inline const char* pot_check(const Grid& g, const PotTerm& t, double time) {
    for (int k = 0; k < t.nvary; ++k) {
        const char* why = t.vary[k].law->check(t.vary[k].p);
        if (why != nullptr) {
            return why;
        }
    }
    double p[kPotMaxPar];
    pot_at(t, time, p);
    return t.shape->check(g, p);
}

// V += term at the time `time`. Call once per term on a zeroed array. Returns
// nullptr, or the reason the term cannot be put on this grid (V is then unchanged).
inline const char* potential_add(const Grid& g, const PotTerm& t, double time, double* V) {
    const char* why = pot_check(g, t, time);
    if (why != nullptr) {
        return why;
    }
    double p[kPotMaxPar];
    pot_at(t, time, p);
    for (int iz = 0; iz < g.n[2]; ++iz) {
        for (int iy = 0; iy < g.n[1]; ++iy) {
            for (int ix = 0; ix < g.n[0]; ++ix) {
                const double x[3] = {coord(g, 0, ix), coord(g, 1, iy), coord(g, 2, iz)};
                V[ix + g.stride[1] * iy + g.stride[2] * iz] += t.shape->value(g, x, p);
            }
        }
    }
    return nullptr;
}

}  // namespace dirac
