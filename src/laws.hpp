#pragma once
// The laws of time of the program: the list. A new law is one file in laws/
// and one line here; the command line, the config files, the help text and the
// window read the list, and no other file changes.

#include "law.hpp"
#include "laws/cos.hpp"
#include "laws/line.hpp"
#include "laws/pulse.hpp"
#include "laws/ramp.hpp"

namespace dirac {

inline constexpr Law kLaws[] = {
    kLawLine,
    kLawCos,
    kLawPulse,
    kLawRamp,
};
constexpr int kNumLaws = static_cast<int>(sizeof(kLaws) / sizeof(kLaws[0]));
static_assert(forms_ok(kLaws), "a law names as many parameters as it says, and no two laws share a name");

}  // namespace dirac
