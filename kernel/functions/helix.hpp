#pragma once
// height exp(-d^2 / 2 w^2), d the distance to a curve that winds along the axis c in the plane of the axes a and b with the
// radius R, one turn a length |pitch|, whose sign is the handedness. The distance is taken across the channel: the part of a
// displacement along the azimuth is shorter by 1 / sqrt(1 + (2 pi R / pitch)^2), as it runs partly along it. La and Lb are
// the lengths of the box across (inf: far from the seam); the length along c holds a whole number of turns, or the channel
// breaks there.

#include "../language.hpp"

namespace kernel {

struct Helix {
    double height, w, R, pitch, La, Lb, a, b, c;
    KERNEL_HD void at(const double x[kAxes], cplx* out) const {
        const double q = 2.0 * 3.14159265358979323846 / pitch, turn = q * x[static_cast<int>(c) - 1];
        const double cs = std::cos(turn), sn = std::sin(turn);
        const double u = std::remainder(x[static_cast<int>(a) - 1] - R * cs, La), v = std::remainder(x[static_cast<int>(b) - 1] - R * sn, Lb);
        const double radial = u * cs + v * sn, azimuthal = v * cs - u * sn;
        *out = {height * std::exp(-(radial * radial + azimuthal * azimuthal / (1.0 + R * R * q * q)) / (2.0 * w * w)), 0.0};
    }
};
KERNEL_FUNCTION(Helix, "helix", "", "height=1 w R pitch La=inf Lb=inf a=1 b=2 c=3");

}  // namespace kernel
