#pragma once
// What the shell sees besides the doors: how a run is posed. All memory of a run is taken by core_make, but that of a
// series longer than any before.

#include "doors.hpp"

namespace kernel {

constexpr int kMaxSet = 128;   // wave functions
constexpr int kMaxStage = 16;  // factors of one sort in a step

// The order of the factors of a step, b_0 a_0 b_1 a_1 .. b_n: local factors b dt long, free factors a dt long.
struct Table {
    int n;
    double a[kMaxStage], b[kMaxStage + 1];
};
inline constexpr Table kStrang = {1, {1.0}, {0.5, 0.5}};

// A box of n points an axis (1: the axis is off) and the lengths L; `set` functions of 2^p components.
struct Box {
    int n[kAxes];
    double L[kAxes];
    int p, set;
    double hbar;
    int threads = 1;  // that do the work; no number that is computed depends on them
};
// nullptr with the reason in `why` if there can be no such run.
Core* core_make(const Box& box, const char** why);
void core_free(Core* c);

// The equation: one more part of H, a product of functions of r alone or of k alone, which is a matrix at every point; the
// parts of k are the kinetic operator, those of r the field. It acts on the functions named; if none is named, on all. Each
// returns nullptr or the reason; the core keeps a copy.
const char* pose(Core& c, const Product& part, int count = 0, const int* which = nullptr);
const char* pose_step(Core& c, const Table& table);

// The value of a law, with no question whether it holds.
double law_at(const Law& l, double t);

// For whoever looks. i^+ (O j), the real part, point by point of r or of k: along the axes with at[d] = kKeep,
// the first running fastest, summed over those with kSum, at one point of the others. The numbers add up to < psi_i | O | psi_j >;
// divided by the spacing of the axes that are kept they are a density. A column on the left is the same at every point that is
// looked at: (0, 1, 0, 0) gives the second number of O psi_j itself. No psi is written.
constexpr int kKeep = -1, kSum = -2;
bool look(Core& c, const Operator& O, Side i, Side j, double t, Space space, const int at[kAxes], double* out);
// The first `count` psi as numbers; returned are their bytes, and nullptr asks for these alone. state_in puts them into another
// core of the same box, or into this one.
long state_out(const Core& c, int count, cplx* psi);
void state_in(Core& c, int count, const cplx* psi);

}  // namespace kernel
