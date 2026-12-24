#pragma once
// One field of a run on a line or on a plane, for the window.
//
// The way from the engine to the picture is one way. A run is read here and
// never written: it comes as a const Run, and what a picture needs to be
// computed in - the current density, the wave function read in another basis,
// the local term at the moment of an earlier state - are arrays of its own
// (Easel). The engine has no part of
// this file, and a run is the same whether it is looked at or not
// (tests/test_session.cpp).

#include "run.hpp"

namespace dirac {

// The arrays in which pictures of one run are computed.
struct Easel {
    LocalTerm M;   // the local term at the moment of an earlier state; a run whose potential varies
    Field4 work;   // for the current density by the Schroedinger equation
    double* cur;   // the current density along the axis asked for
    Field4 amp;    // the wave function read in a basis (picture_read); taken when one is first asked for
};

inline void easel_free(Easel& e) {
    for (int k = 0; k < kNumParts; ++k) {
        std::free(e.M.part[k]);
    }
    field4_free(e.work);
    field4_free(e.amp);
    std::free(e.cur);
    e = Easel{};
}

// False if the memory could not be had; nothing is left allocated then.
inline bool easel_alloc(Easel& e, const Run& r) {
    const std::size_t count = static_cast<std::size_t>(r.g.N);
    e = Easel{};
    e.cur = static_cast<double*>(std::calloc(count, sizeof(double)));
    bool got = e.cur != nullptr;
    if (r.cfg.par.equation == kSchroedinger) {
        e.work = field4_alloc(r.g.N);
        got = got && e.work.c[0] != nullptr;
    }
    for (int k = 0; r.varies && k < kNumParts; ++k) {
        if (r.M.part[k] != nullptr) {
            e.M.part[k] = static_cast<double*>(std::calloc(count, sizeof(double)));
            got = got && e.M.part[k] != nullptr;
        }
    }
    if (!got) {
        easel_free(e);
    }
    return got;
}

// Reads psi in a basis, for picture_reduce of its amplitudes: once for all four
// of them, since it takes two Fourier transforms. Where B = 1 there is nothing to
// do. False if the memory could not be had.
inline bool picture_read(const Run& r, const Field4& psi, int basis, Easel& e) {
    if (basis_is_one(r.cfg.par, basis)) {
        return true;
    }
    if (e.amp.c[0] == nullptr) {
        e.amp = field4_alloc(r.g.N);
        if (e.amp.c[0] == nullptr) {
            return false;
        }
    }
    field4_copy(r.g.N, psi, e.amp);
    basis_turn(r.g, r.cfg.par, r.fft, basis, false, e.amp);
    return true;
}

// The amplitudes in the basis read last.
inline const Field4& picture_amplitudes(const Run& r, const Field4& psi, int basis, const Easel& e) {
    return basis_is_one(r.cfg.par, basis) ? psi : e.amp;
}

// Field `which` (an index into kFields) of the wave function psi, a state of
// the run r, with the local term M of its moment, on a line or a plane through
// the grid. at[d] says what happens to axis d: it runs (kKeep), it is
// integrated over (kSum), or it is fixed at a grid index. `out` receives the
// kept axes in the order of the grid, the first of them running fastest, and
// must hold the product of their n. A field that belongs to a basis needs
// picture_read of that basis before.
constexpr int kKeep = -1;
constexpr int kSum = -2;

inline void picture_reduce(const Run& r, const Field4& psi, const LocalTerm& M, int which, const int at[3], Easel& e,
                           double* out) {
    const Grid& g = r.g;
    if (which >= kFieldJ && which < kFieldSpin) {
        current_density(g, r.cfg.par, r.fft, psi, which - kFieldJ, e.work, e.cur);
    }
    const double* const cur[3] = {e.cur, e.cur, e.cur};  // of the one axis that is read
    const int basis = field_basis(which);
    const Field4& amp = (basis >= 0) ? picture_amplitudes(r, psi, basis, e) : psi;
    long size = 1;
    long stride[3] = {0, 0, 0};
    double weight = 1.0;
    for (int d = 0; d < 3; ++d) {
        if (at[d] == kKeep) {
            stride[d] = size;
            size *= g.n[d];
        } else if (at[d] == kSum && g.n[d] > 1) {
            weight *= g.h[d];
        }
    }
    for (long o = 0; o < size; ++o) {
        out[o] = 0.0;
    }
    for (int iz = 0; iz < g.n[2]; ++iz) {
        if (at[2] >= 0 && iz != at[2]) continue;
        for (int iy = 0; iy < g.n[1]; ++iy) {
            if (at[1] >= 0 && iy != at[1]) continue;
            for (int ix = 0; ix < g.n[0]; ++ix) {
                if (at[0] >= 0 && ix != at[0]) continue;
                const double f = field_value(psi, amp, M, cur, which, ix + g.stride[1] * iy + g.stride[2] * iz);
                out[ix * stride[0] + iy * stride[1] + iz * stride[2]] += weight * f;
            }
        }
    }
}

}  // namespace dirac
