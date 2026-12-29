#pragma once
// A run in a file: where it stands, so that it goes on from there as if it had never stopped, to the last bit.
//
// The file begins with lines of text: the number of the step, the step itself, and the problem as it was run. After a line of
// dashes come bytes, as this machine has them: what the run has told so far, psi, and a sum over all of it.

#include "text.hpp"

namespace kernel {

struct Piece {
    void* at;
    long bytes;
};

// For a problem that is posed: is there a line `keep`, and does its file hold a run? s.from is the step it stands at, -1 if
// there is none; s.dt becomes the step of that run, bit for bit. False with the reason if it cannot be gone on with.
bool kept_look(Setup& s);
// The pieces, written at the step named; the file is whole or as it was. Nothing is done without a line `keep`.
bool kept_write(Setup& s, long step, const Piece* piece, int pieces);
// The pieces of the run that kept_look found, of the same lengths.
bool kept_read(Setup& s, const Piece* piece, int pieces);

// What a program claims, a level of the energy E for which the core has found |H psi - E psi| = r: psi and the functions of the
// equation at the points as numbers, one claim after another in the file. False with the reason.
bool claim_write(Setup& s, const Job& j, double E, double r, std::FILE* f);

}  // namespace kernel
