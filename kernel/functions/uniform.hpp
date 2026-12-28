#pragma once
// The same number everywhere. With rows named it is a matrix.

#include "../language.hpp"

namespace kernel {

struct Uniform {
    double height;
    KERNEL_HD void at(cplx* out) const { *out = {height, 0.0}; }
};
KERNEL_FUNCTION(Uniform, "uniform", "", "height=1");

}  // namespace kernel
