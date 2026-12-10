#pragma once
// External potential V(r) as a sum of terms. Each term is a named shape with
// named parameters: one module per file in potentials/, listed in
// potentials.hpp. The integrators only ever see the filled array V, so a new
// shape is one file plus one line of that list - nothing else in the program
// changes, including the command line and its help.

#include "core.hpp"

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

// ------------------------------------------------------------------- terms

struct PotTerm {
    const PotShape* shape;
    double p[kPotMaxPar];
};

// A term of the given shape with default parameters.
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

// V += term. Call once per term on a zeroed array. Returns nullptr, or the
// reason the term cannot be put on this grid (V is then unchanged).
inline const char* potential_add(const Grid& g, const PotTerm& t, double* V) {
    const char* why = t.shape->check(g, t.p);
    if (why != nullptr) {
        return why;
    }
    for (int iz = 0; iz < g.n[2]; ++iz) {
        for (int iy = 0; iy < g.n[1]; ++iy) {
            for (int ix = 0; ix < g.n[0]; ++ix) {
                const double x[3] = {coord(g, 0, ix), coord(g, 1, iy), coord(g, 2, iz)};
                V[ix + g.stride[1] * iy + g.stride[2] * iz] += t.shape->value(g, x, t.p);
            }
        }
    }
    return nullptr;
}

}  // namespace dirac
