#pragma once
// The laws of time of the program: the list. A new law is one file in laws/
// and one line here; the command line, the config files, the help text and the
// window read the list, and no other file changes.

#include "law.hpp"
#include "laws/cos.hpp"
#include "laws/line.hpp"
#include "laws/pulse.hpp"
#include "laws/ramp.hpp"

#include <cstring>

namespace dirac {

inline const Law kLaws[] = {
    kLawLine,
    kLawCos,
    kLawPulse,
    kLawRamp,
};
constexpr int kNumLaws = static_cast<int>(sizeof(kLaws) / sizeof(kLaws[0]));

// The law of that name, or nullptr.
inline const Law* law_find(const char* name) {
    for (int s = 0; s < kNumLaws; ++s) {
        if (std::strcmp(name, kLaws[s].name) == 0) {
            return &kLaws[s];
        }
    }
    return nullptr;
}

}  // namespace dirac
