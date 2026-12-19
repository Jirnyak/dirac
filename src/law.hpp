#pragma once
// A law of time: a named function f(t) with named parameters, one module per
// file in laws/, listed in laws.hpp. A parameter of a potential term may follow
// one (potential.hpp): its value at time t is the number given plus f(t).

namespace dirac {

constexpr int kLawMaxPar = 4;

struct Law {
    const char* name;
    const char* what;
    int npar;
    const char* par[kLawMaxPar];  // parameter names
    double def[kLawMaxPar];       // default values
    double (*value)(double t, const double* p);
    // nullptr if the parameters make sense, otherwise the reason
    const char* (*check)(const double* p);
};

}  // namespace dirac
