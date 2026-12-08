#pragma once
// External potential V(r) as a sum of terms. Each term is a named shape with
// named parameters. The integrators only ever see the filled array V, so a new
// shape is one function plus one row in kShapes below - nothing else in the
// program changes, including the command line and its help.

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

// ------------------------------------------------------------------ shapes
// The first three are Gaussian in the distance d to "something":
//   V = V0 exp(-d^2 / (2 w^2)),   V0 < 0 attracts.

// d = distance to the point (x0, y0, z0): a well or a barrier.
inline double shape_gauss(const Grid& g, const double x[3], const double* p) {
    double d2 = 0.0;
    for (int d = 0; d < 3; ++d) {
        const double dx = wrap(g, d, x[d] - p[2 + d]);
        d2 += dx * dx;
    }
    return p[0] * std::exp(-d2 / (2.0 * p[1] * p[1]));
}
inline const char* check_gauss(const Grid&, const double* p) {
    return (p[1] > 0.0) ? nullptr : "w must be positive";
}

// d = distance to the straight line through (x0, y0, z0) along `axis`: a narrow channel.
inline double shape_tube(const Grid& g, const double x[3], const double* p) {
    const int axis = static_cast<int>(p[2]);
    double d2 = 0.0;
    for (int d = 0; d < 3; ++d) {
        if (d != axis) {
            const double dx = wrap(g, d, x[d] - p[3 + d]);
            d2 += dx * dx;
        }
    }
    return p[0] * std::exp(-d2 / (2.0 * p[1] * p[1]));
}
inline const char* check_tube(const Grid&, const double* p) {
    if (!(p[1] > 0.0)) return "w must be positive";
    if (p[2] != 0.0 && p[2] != 1.0 && p[2] != 2.0) return "axis must be x, y or z";
    return nullptr;
}

// d = distance to the curve that winds around the line through (x0, y0, z0)
// along `axis` with radius R, one turn per |pitch|; the sign of pitch is the
// handedness. The distance is taken across the channel: of a displacement in
// the plane across the axis, the radial part counts fully and the part along
// the azimuth is reduced by 1 / sqrt(1 + (2 pi R / pitch)^2), because it runs
// partly along the channel. The cross-section of the channel is then round
// (exactly so for d small compared with the radius of curvature).
inline double shape_helix(const Grid& g, const double x[3], const double* p) {
    const int axis = static_cast<int>(p[2]);
    const int u = (axis + 1) % 3, v = (axis + 2) % 3;
    const double q = 2.0 * kPi / p[4];
    const double turn = q * (x[axis] - p[5 + axis]);
    const double cs = std::cos(turn), sn = std::sin(turn);
    const double du = wrap(g, u, x[u] - p[5 + u] - p[3] * cs);
    const double dv = wrap(g, v, x[v] - p[5 + v] - p[3] * sn);
    const double radial = du * cs + dv * sn;
    const double azimuthal = -du * sn + dv * cs;
    const double d2 = radial * radial + azimuthal * azimuthal / (1.0 + p[3] * p[3] * q * q);
    return p[0] * std::exp(-d2 / (2.0 * p[1] * p[1]));
}
inline const char* check_helix(const Grid& g, const double* p) {
    if (!(p[1] > 0.0)) return "w must be positive";
    if (p[2] != 0.0 && p[2] != 1.0 && p[2] != 2.0) return "axis must be x, y or z";
    if (g.n[0] == 1 || g.n[1] == 1 || g.n[2] == 1) return "a helix needs a 3D grid";
    if (p[4] == 0.0) return "pitch must be non-zero";
    {
        const int axis = static_cast<int>(p[2]);
        const double across = std::fmin(g.L[(axis + 1) % 3], g.L[(axis + 2) % 3]);
        if (std::fabs(p[3]) + 2.0 * p[1] > 0.5 * across) return "the helix and its channel do not fit into the box";
    }
    const double turns = g.L[static_cast<int>(p[2])] / std::fabs(p[4]);
    if (std::fabs(turns - std::round(turns)) > 1e-9) {
        return "the box length along the helix must be a whole number of turns";
    }
    return nullptr;
}

// A plateau of height V0 and thickness len across `axis`, centred at s0, with
// smooth edges of width w:
//   V = V0/2 [tanh((u + len/2)/w) - tanh((u - len/2)/w)],  u = distance to s0.
// Each edge is a layer of electric field ~ V0/w along the axis; the two edges
// have opposite fields, so the slab is a dipole layer pair and V stays periodic.
inline double shape_slab(const Grid& g, const double x[3], const double* p) {
    const int axis = static_cast<int>(p[2]);
    const double u = wrap(g, axis, x[axis] - p[3]);
    return 0.5 * p[0] * (std::tanh((u + 0.5 * p[4]) / p[1]) - std::tanh((u - 0.5 * p[4]) / p[1]));
}
inline const char* check_slab(const Grid& g, const double* p) {
    if (!(p[1] > 0.0)) return "w must be positive";
    if (p[2] != 0.0 && p[2] != 1.0 && p[2] != 2.0) return "axis must be x, y or z";
    if (!(p[4] > 0.0)) return "len must be positive";
    const int axis = static_cast<int>(p[2]);
    if (g.n[axis] == 1) return "the slab axis is switched off";
    if (0.5 * p[4] + 5.0 * p[1] > 0.5 * g.L[axis]) return "the slab and its edges do not fit into the box";
    return nullptr;
}

// Attraction to a point charge with a softened core:
//   V = -Z / sqrt(d^2 + a^2),  d = distance to (x0, y0, z0).
// For a -> 0 this is the Coulomb potential of a nucleus; unlike the Gaussian
// well its gradient keeps growing towards the centre. The 1/d tail is cut at
// the edge of the periodic box, so keep the state well inside.
inline double shape_coulomb(const Grid& g, const double x[3], const double* p) {
    double d2 = 0.0;
    for (int d = 0; d < 3; ++d) {
        const double dx = wrap(g, d, x[d] - p[2 + d]);
        d2 += dx * dx;
    }
    return -p[0] / std::sqrt(d2 + p[1] * p[1]);
}
inline const char* check_coulomb(const Grid&, const double* p) {
    return (p[1] > 0.0) ? nullptr : "a must be positive";
}

inline const PotShape kShapes[] = {
    {"gauss", "well or barrier around a point", 5,
     {"V0", "w", "x0", "y0", "z0"}, {0.0, 1.0, 0.0, 0.0, 0.0}, shape_gauss, check_gauss},
    {"tube", "straight channel along an axis", 6,
     {"V0", "w", "axis", "x0", "y0", "z0"}, {0.0, 1.0, 2.0, 0.0, 0.0, 0.0}, shape_tube, check_tube},
    {"helix", "helical channel winding around an axis", 8,
     {"V0", "w", "axis", "R", "pitch", "x0", "y0", "z0"}, {0.0, 1.0, 2.0, 1.0, 1.0, 0.0, 0.0, 0.0},
     shape_helix, check_helix},
    {"coulomb", "point charge with a softened core, -Z / sqrt(d^2 + a^2)", 5,
     {"Z", "a", "x0", "y0", "z0"}, {1.0, 0.1, 0.0, 0.0, 0.0}, shape_coulomb, check_coulomb},
    {"slab", "plateau across an axis; its edges are layers of axial field", 5,
     {"V0", "w", "axis", "s0", "len"}, {0.0, 1.0, 2.0, 0.0, 1.0}, shape_slab, check_slab},
};
constexpr int kNumShapes = static_cast<int>(sizeof(kShapes) / sizeof(kShapes[0]));

// ------------------------------------------------------------------- terms

struct PotTerm {
    const PotShape* shape;
    double p[kPotMaxPar];
};

// The shape of that name, or nullptr.
inline const PotShape* shape_find(const char* name) {
    for (int s = 0; s < kNumShapes; ++s) {
        if (std::strcmp(name, kShapes[s].name) == 0) {
            return &kShapes[s];
        }
    }
    return nullptr;
}

// A term of the given shape with default parameters.
inline PotTerm pot_term_of(const PotShape* shape) {
    PotTerm t{};
    t.shape = shape;
    for (int i = 0; i < shape->npar; ++i) {
        t.p[i] = shape->def[i];
    }
    return t;
}

// The same by name; the name must exist.
inline PotTerm pot_term(const char* name) {
    const PotShape* shape = shape_find(name);
    if (shape == nullptr) {
        std::fprintf(stderr, "dirac: unknown potential shape '%s'\n", name);
        std::exit(2);
    }
    return pot_term_of(shape);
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

// V += term. Call once per term on a zeroed array.
inline void potential_add(const Grid& g, const PotTerm& t, double* V) {
    const char* why = t.shape->check(g, t.p);
    if (why != nullptr) {
        std::fprintf(stderr, "dirac: potential '%s': %s\n", t.shape->name, why);
        std::exit(2);
    }
    for (int iz = 0; iz < g.n[2]; ++iz) {
        for (int iy = 0; iy < g.n[1]; ++iy) {
            for (int ix = 0; ix < g.n[0]; ++ix) {
                const double x[3] = {coord(g, 0, ix), coord(g, 1, iy), coord(g, 2, iz)};
                V[ix + g.stride[1] * iy + g.stride[2] * iz] += t.shape->value(g, x, t.p);
            }
        }
    }
}

}  // namespace dirac
