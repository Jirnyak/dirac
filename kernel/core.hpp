#pragma once
// What the shell sees besides the doors: how a run is posed. All memory of a run is taken by core_make, but that of a
// series longer than any before.

#include "doors.hpp"

namespace kernel {

constexpr int kMaxSet = 64;    // wave functions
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
};
// nullptr with the reason in `why` if there can be no such run.
Core* core_make(const Box& box, const char** why);
void core_free(Core* c);

// The equation. Each returns nullptr or the reason, and keeps a copy of what it is given.
const char* pose_kinetic(Core& c, int n, const Term& eps);  // of function n
// One more field. It acts on the functions named; if none is named, on all.
const char* pose_field(Core& c, const Term& phi, int count = 0, const int* which = nullptr);
const char* pose_step(Core& c, const Table& table);

}  // namespace kernel
