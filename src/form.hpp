#pragma once
// The form of a module: what a packet envelope (packet.hpp), a shape of the
// potential (potential.hpp) and a law of time (law.hpp) each say about
// themselves. A module of any of the three kinds is this form plus its own
// functions. The command line, the config files, the help text and the window
// read the form alone, so the three kinds are named, set and written by the
// same functions.

#include "core.hpp"

namespace dirac {

constexpr int kMaxPar = 8;

struct Form {
    const char* name;
    const char* what;
    int npar;
    const char* par[kMaxPar];  // parameter names
    double def[kMaxPar];       // default values
};

// p = the default values of the parameters.
inline void form_defaults(const Form& f, double p[kMaxPar]) {
    for (int i = 0; i < kMaxPar; ++i) {
        p[i] = (i < f.npar) ? f.def[i] : 0.0;
    }
}

// Which parameter has that name; -1 if none.
inline int form_par(const Form& f, const char* key) {
    for (int i = 0; i < f.npar; ++i) {
        if (std::strcmp(key, f.par[i]) == 0) {
            return i;
        }
    }
    return -1;
}

// Sets the parameter of that name among the values p; false if there is none.
inline bool form_set(const Form& f, double p[kMaxPar], const char* key, double value) {
    const int i = form_par(f, key);
    if (i >= 0) {
        p[i] = value;
    }
    return i >= 0;
}

// Whether the forms of a list of modules are well made: each has as many names
// of parameters as it says, and no two modules of the list share a name. For
// the compiler: every list is checked by a static_assert where it stands.
template <class Module, int N>
constexpr bool forms_ok(const Module (&list)[N]) {
    for (int s = 0; s < N; ++s) {
        const Form& f = list[s].form;
        if (f.npar < 0 || f.npar > kMaxPar) {
            return false;
        }
        for (int i = 0; i < kMaxPar; ++i) {
            if ((f.par[i] != nullptr) != (i < f.npar)) {
                return false;
            }
        }
        for (int t = 0; t < s; ++t) {
            if (same_text(list[t].form.name, f.name)) {
                return false;
            }
        }
    }
    return true;
}

// The module of that name in the list of the modules of one kind, or nullptr.
template <class Module, int N>
inline const Module* module_find(const Module (&list)[N], const char* name) {
    for (int s = 0; s < N; ++s) {
        if (std::strcmp(name, list[s].form.name) == 0) {
            return &list[s];
        }
    }
    return nullptr;
}

}  // namespace dirac
