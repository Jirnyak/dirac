#pragma once
// The packet modules of the program: the list. A new envelope is one file in
// packets/ and one line here; the command line, the config files, the help
// text and the window read the list, and no other file changes. The first of
// the list is the envelope of a run that names none.

#include "packet.hpp"
#include "packets/cigar.hpp"
#include "packets/gauss.hpp"
#include "packets/ring.hpp"

namespace dirac {

inline const Envelope kEnvelopes[] = {
    kEnvGauss,
    kEnvCigar,
    kEnvRing,
};
constexpr int kNumEnvelopes = static_cast<int>(sizeof(kEnvelopes) / sizeof(kEnvelopes[0]));

// The envelope of that name, or nullptr.
inline const Envelope* envelope_find(const char* name) {
    for (int s = 0; s < kNumEnvelopes; ++s) {
        if (std::strcmp(name, kEnvelopes[s].name) == 0) {
            return &kEnvelopes[s];
        }
    }
    return nullptr;
}

}  // namespace dirac
