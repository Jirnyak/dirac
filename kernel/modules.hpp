#pragma once
// The modules there are: one file each, one line here.

#include "functions/coulomb.hpp"
#include "functions/dirac.hpp"
#include "functions/free_on_a_line.hpp"
#include "functions/gauss.hpp"
#include "functions/helix.hpp"
#include "functions/linear.hpp"
#include "functions/ridge.hpp"
#include "functions/ring.hpp"
#include "functions/schroedinger.hpp"
#include "functions/slab.hpp"
#include "functions/square.hpp"
#include "functions/uniform.hpp"
#include "programs/filter.hpp"
#include "programs/level.hpp"

namespace kernel {

inline constexpr const Function* kFunctions[] = {&kCoulomb, &kDirac, &kFreeSolutions, &kFreeOnALine, &kGauss, &kHelix, &kLinear, &kRidge, &kRing,
                                                 &kSchroedinger, &kSchroedingerVelocity, &kSlab, &kSquare, &kUniform};
inline constexpr const Program* kPrograms[] = {&kFilter, &kLevel};

}  // namespace kernel
