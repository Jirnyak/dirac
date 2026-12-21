#pragma once
// The packet modules of the program: the list. A new envelope is one file in
// packets/ and one line here; the command line, the config files, the help
// text and the window read the list, and no other file changes. The first of
// the list is the envelope of a run that names none.

#include "packet.hpp"
#include "packets/gauss.hpp"
#include "packets/ring.hpp"

namespace dirac {

inline const Envelope kEnvelopes[] = {
    kEnvGauss,
    kEnvRing,
};
constexpr int kNumEnvelopes = static_cast<int>(sizeof(kEnvelopes) / sizeof(kEnvelopes[0]));

}  // namespace dirac
