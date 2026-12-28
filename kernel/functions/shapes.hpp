#pragma once
// Shapes: one number at a point. The term says on which rows it stands.

#include "../language.hpp"

namespace kernel {

// height exp(-sum_d x_d^2 / (2 w_d^2)) e^{i k.x}: a well, a hill, a tube (infinite along an axis whose width is inf)
// and, with a wave vector, a packet; one whose square has the width s is w = s sqrt(2).
struct Gauss {
    double height, wx, wy, wz, kx, ky, kz;
    KERNEL_HD void at(const double x[kAxes], cplx* out) const {
        const double w[3] = {wx, wy, wz};
        double e = 0.0;
        for (int d = 0; d < 3; ++d) {
            e -= x[d] * x[d] / (2.0 * w[d] * w[d]);
        }
        *out = height * std::exp(e) * expi(kx * x[0] + ky * x[1] + kz * x[2]);
    }
};
KERNEL_FUNCTION(Gauss, "gauss", "", "height wx wy wz kx ky kz");

// A plateau of that height, of the length len along the unit vector (nx, ny, nz), with edges of width w.
struct Slab {
    double height, w, len, nx, ny, nz;
    KERNEL_HD void at(const double x[kAxes], cplx* out) const {
        const double u = nx * x[0] + ny * x[1] + nz * x[2];
        *out = {0.5 * height * (std::tanh((u + 0.5 * len) / w) - std::tanh((u - 0.5 * len) / w)), 0.0};
    }
};
KERNEL_FUNCTION(Slab, "slab", "", "height w len nx ny nz");

// The same number everywhere.
struct Uniform {
    double height;
    KERNEL_HD void at(const double*, cplx* out) const { *out = {height, 0.0}; }
};
KERNEL_FUNCTION(Uniform, "uniform", "", "height");

// b k^2: the kinetic operator hbar^2 k^2 / 2m of the Schroedinger equation, b = hbar^2 / 2m.
struct Square {
    double b;
    KERNEL_HD void at(const double k[kAxes], cplx* out) const { *out = {b * (k[0] * k[0] + k[1] * k[1] + k[2] * k[2]), 0.0}; }
};
KERNEL_FUNCTION(Square, "square", "", "b");

}  // namespace kernel
