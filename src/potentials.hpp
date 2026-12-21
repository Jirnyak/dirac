#pragma once
// The potential modules of the program: the list. A new shape is one file in
// potentials/ and one line here; the command line, the config files, the help
// text and the window read the list, and no other file changes.

#include "potential.hpp"
#include "potentials/coulomb.hpp"
#include "potentials/gauss.hpp"
#include "potentials/helix.hpp"
#include "potentials/slab.hpp"
#include "potentials/tube.hpp"
#include "potentials/uniform.hpp"

namespace dirac {

inline constexpr PotShape kShapes[] = {
    kShapeGauss,
    kShapeTube,
    kShapeHelix,
    kShapeCoulomb,
    kShapeSlab,
    kShapeUniform,
};
constexpr int kNumShapes = static_cast<int>(sizeof(kShapes) / sizeof(kShapes[0]));
static_assert(forms_ok(kShapes), "a shape names as many parameters as it says, and no two shapes share a name");

}  // namespace dirac
