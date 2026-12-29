#pragma once
// The shell: a problem written as lines of text, posed to the core, run and read. The console program and the window are
// both callers of these functions.
//
// A line is `NAME = BODY`; a later line of the same name takes the place of the earlier one, number by number, and `none`
// takes it away.
// Names stand for six things:
//
//   c = 137.035999177                       a number; complex: 2i, 1-0.5i; also inf
//   ramp = 0:0 1:0.5 2:0.7                  a law of time, moments and values; or @file with two columns
//   hill = gauss height=0.6 w=1.5 x=3       a function of the point r (functions/), put somewhere: parameters by name, the
//                                           centre x, and on=ROW:NUMBER,.. its rows of the table; of a function that gives
//                                           several numbers a row for each, where they are to be others than its own
//   kinetic = dirac(k) m=m c=c hbar=hbar    the same of the wave vector: one of places has no mark
//   hill.height = 0.7                       one number of a function, or a law for it: hill.height = ramp
//   cloud = @file on=S                      a function given by its numbers at the points of the grid. The file is a table with
//                                           commas, as `maps` writes it: its first line x1,x2,cloud, or k1,.. for one of k, then
//                                           a line for every point, in any order; a number may be complex. Of a file of
//                                           several columns, column=density says which, and column=a,b with on=V,B1 takes two
//   column = 1 0 0 0                        a column, a number for every component, 2^p of them, complex if they are to be. The same
//                                           column goes for a problem of a smaller p if what is cut off are zeros
//
// The number of axes is a number, `axes = 2`, 1 to 6. What every axis has, a width, a wave vector, a centre, the points and
// the length of the box, is given once for all of them, w=1.5, or as a list, w=1.5,2, with the axes after its end as if not given; w2 is
// that of the second axis alone.
// A line with a * is a line for every axis: x* = linear a*=1.
//
// Everything else is one phrase, an operator: a sum of products of names and numbers, as on paper. The last name of a
// product acts first; f' is the adjoint of f; a number stands at the beginning of its product, or behind it and a / : D eps / hbar.
//
//   H = kinetic + hill - 3i edge            the equation i hbar d(psi)/dt = H psi: every product is one of functions
//                                           of r or one of functions of k
//   H 1 = ..                                of function 1 alone; `H 1 = 0` stands still
//   psi = energy packet column                the state at the start, read from its end: a column, times a function of the point, one
//                                           number at each, and these are its numbers in a basis, one of `bases`. All that is in
//                                           it is named: every product begins with a basis and ends with a column. The sum of the
//                                           products is brought to length one
//
// And what is asked of the state, < psi | O | psi >, the mean of O, the real part. It has a name, and whoever asks takes it as
// one number, at every row, or point by point of r or of k, a density whose sum is that number.
//
//   see density = 1                         a quantity; no basis is a part of it, for it is the same in all
//   see spin = B1, B2, B3                   one of several parts: an arrow has three
//   see x = x*                              a part for every axis
//   see density = 1, basis w1 basis', ..    a part with the word `basis` is asked in each of `bases`, one without it once: the
//                                           whole, and what each number of the state in a basis has of it
//   see amplitude = <1| 1 |0>               between two functions
//
// In a phrase the core names H, its part of k `eps` and its part of r `phi`. The other lines:
//
//   use = FILE                              the lines of that file, in this place
//   bases = energy standard weyl            what the word `basis` of a question stands for, one after another
//   p, hbar, axes, n, L                     2^p components; the axes, their points (a power of two, or 1: off) and lengths
//   span, rows, dt                          the time of the run, rows after the first, the step (the nearest that fits
//                                           between two rows)
//   threads                                 how many do the work, 1 without the line: the numbers are the same to the last bit
//   step = 0.5 1 0.5                        the order of the factors, b a b ..: local and free parts of dt
//   program NAME = level guess=-3 of=0      a program (programs/) that works on a function before the run
//   series, maps                            files for what is seen: as numbers at every row, and point by point at the end, with
//                                           the functions of r that the equation is made of and psi itself, Re psi and Im psi
//   claims = FILE                           what the programs claim, as numbers, for the second checker: dirac_check FILE
//   keep = FILE                             where the run is kept, at every row and when it is told to stop; a run that is there
//                                           goes on, to the bit as if it had not stopped, and span may be longer by then

#include "core.hpp"

#include <cstdio>

namespace kernel {

constexpr int kKeyLen = 48, kBodyLen = 463, kMaxLines = 256, kWhyLen = 320;
constexpr int kMaxWords = 192, kMaxParts = 256, kMaxSees = 128, kMaxPrograms = 8, kMaxTables = 64;

struct Line {
    char key[kKeyLen], body[kBodyLen];
    bool from_use;  // of a file named by `use`
    bool known;     // its name stands in such a file: another meaning of it is no new name
};
struct Config {
    int n;
    Line line[kMaxLines];
};
// One line of text, or a file of them. Relative names of files are taken from `dir`. False with the reason in `why`.
bool config_line(Config& c, const char* text, const char* dir, char why[kWhyLen]);
bool config_read(Config& c, const char* path, char why[kWhyLen]);
// Every line there is, with `before` in front of it.
void config_write(const Config& c, std::FILE* f, const char* before);
const Line* config_find(const Config& c, const char* key);
// The length of the name of the file in a body @FILE NAME=.., which ends before the first word that gives something a value.
std::size_t file_length(const char* body);
// Over what the function is that such a body gives point by point: 'x', 'k', or 0 if it is none, a law for one.
char map_over(const char* body);

const Function* function_find(const char* name);
const Program* program_find(const char* name);
void modules_write(std::FILE* f);
// Parameter k of a list "height=1 w*=inf": its name, and its default as text (empty if it has none). False past the end.
bool par_at(const char* list, int k, char name[kKeyLen], char preset[kKeyLen]);

enum WordKind { kNumber, kTable, kPoint, kColumn };
struct Word {
    const char* name;
    WordKind kind;
    cplx number;
    int law;    // of a table: its number in Setup::law
    Term term;  // of a function
    cplx column[kMaxD];
};
struct Map {    // of a function that is given by numbers
    cplx* v;
    long count;
    double off;  // how far the places in the file are from the points of the grid at most, in spacings
};
struct Phrase {
    const char *name, *basis;  // of a question, and the basis it is asked in; nullptr: there is none in it
    int part;                  // 1, 2, ..; 0: it has no parts
    Side i, j;  // functions; a column on the left: what is seen is no mean but the numbers themselves (setup_given)
    Operator O;
};
// "density", "spin 3", "density energy 1".
void phrase_name(const Phrase& f, char out[3 * kKeyLen]);
struct Job {
    const char* name;
    const Program* program;
    double par[kMaxPar];
    int of;
};

// A problem as it is posed. It is not copied: its operators point into it.
struct Setup {
    Config cfg;
    Core* core;
    Box box;
    int axes;
    int functions;  // of the config; as many more go beside them with a longer step, and lend their room to the programs before
    int words, parts, laws, maps, sees, jobs;
    Word word[kMaxWords];
    Term part[kMaxParts];  // adjoints
    Law law[kMaxTables];
    Map map[kMaxTables];
    Operator H[kMaxSet];
    Phrase see[kMaxSees];
    Job job[kMaxPrograms];
    double span, dt;
    long rows, steps;  // steps between two rows
    int depth;
    const Word* basis;  // while a question is posed: what `basis` stands for, and whether the question has that word
    bool reads;
    bool begins;  // while a state is posed: a column has a meaning
    long from;  // the step at which the file of `keep` has this run; -1: it has none
    char itself[2][kMaxSet][16];  // names: Re psi, Im psi, Re psi 1, ..
    char note[kWhyLen], why[kWhyLen];
};
// nullptr with the reason in `why`. Notes for the reader go to `notes`, which may be nullptr.
Setup* setup_make(const Config& c, std::FILE* notes, char why[kWhyLen]);
void setup_free(Setup* s);
double setup_megabytes(const Setup& s);
// The questions of c that the problem has not got, with the names they need, are added to it: the state can be asked later than
// it was run. What it has already stays. False with the reason in `why`, and then nothing is added.
bool setup_see(Setup& s, const Config& c, char why[kWhyLen]);
// What is there itself and no mean of anything can be seen as well, over places: every function of r that the equation is made of,
// by its own name, and psi, the real and the imaginary part of its numbers in each of `bases`. The last questions there are.
void setup_given(Setup& s);

// Whoever runs a problem. All but `row` may be nullptr.
struct Watch {
    void* who;
    // What is seen; false: stop. A run that goes on tells its earlier rows again: before the step s.from psi is not theirs.
    bool (*row)(void* who, Setup& s, long step, double t, const double* value);
    bool (*going)(void* who, long step, long steps);                             // before every step; false: stop
    void (*say)(void* who, const char* text);                                    // a line for the reader
};
// The programs, then the run with its rows, then the passport. False with the reason in s.why, an empty one if it was
// told to stop: then s.from says what of it is kept, and so does the last line for the reader.
bool setup_run(Setup& s, const Watch& w);
// What is seen of the present state, point by point: densities, as a table with commas.
bool maps_write(Setup& s, double t, std::FILE* f);

}  // namespace kernel
