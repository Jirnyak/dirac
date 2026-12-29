// The core: N wave functions, one equation, one step.
//
//   i hbar d(psi_n)/dt = [ eps_n(k, t) + phi_n(r, t) ] psi_n
//
// It knows no physics but this line. What eps and phi are, and what is measured, comes in as functions of a point: those of
// k add up to eps, those of r to phi.

#include "core.hpp"
#include "machine.hpp"

#include <cstddef>

namespace kernel {

// A part of the equation: a number and up to kMaxFactors functions of one sort of point, multiplied.
struct Part {
    Space space;
    cplx by;
    int n;
    Term f[kMaxFactors];
};

struct Core {
    Grid g;
    Team* team;
    Fourier w;
    int p, set;
    double hbar;
    Table table;
    bool over;  // a step was broken off: a function stands at no moment
    int parts;
    Part part[kMaxTerms];
    bool acts[kMaxTerms][kMaxSet];  // part, function
    cplx* psi;          // [function][component][point]
    cplx *work, *more;  // [component][point]
    int in_work;        // the function that stands there over the wave vectors, for the next question; kNobody
    Series series;
    const char* why;
};

namespace {

int components(const Core& c) { return 1 << c.p; }
long size(const Core& c) { return components(c) * c.g.N; }
cplx* function(const Core& c, int n) { return c.psi + n * size(c); }

constexpr int kNobody = -2;
constexpr char kNone[] = "the wave function is not a number at some point";

bool refuse(Core& c, const char* why) {
    c.why = why;
    return false;
}

// ------------------------------------------------------------- terms


const char* term_check(const Core& c, const Term& t) {
    if (t.p != c.p) {
        return "a term is made of other matrices than this run";
    }
    if (t.gives > 1 && t.rows != t.gives) {
        return "a row is wanted for every number that the function gives";
    }
    if (t.map != nullptr && (t.points != c.g.N || t.laws > 0)) {
        return t.laws > 0 ? "a law moves a number of a formula, and this function is given point by point" : "the numbers of this function are those of another grid";
    }
    for (int l = 0; l < t.laws; ++l) {
        const Law& law = t.law[l];
        if (law.n < 1 || law.par < 0 || law.par >= kMaxPar + kAxes || (law.par >= words(t.f->par) && law.par < kMaxPar)) {
            return "a law needs a number at least, and a parameter that is there";
        }
        for (int i = 1; i < law.n; ++i) {
            if (!(law.t[i] > law.t[i - 1])) {
                return "the moments of a law have to grow";
            }
        }
        for (int k = 0; k < l; ++k) {
            if (t.law[k].par == law.par) {
                return "two laws move one parameter";
            }
        }
    }
    return nullptr;
}
// A moment is a few products and sums of numbers of its size, and may miss the end of a law by their rounding.
bool law_holds(const Term& t, double from, double to) {
    const double slack = 0x1p-50 * (std::fabs(from) + std::fabs(to));
    bool ok = true;
    for (int l = 0; l < t.laws; ++l) {
        ok = ok && t.law[l].t[0] <= from + slack && to - slack <= t.law[l].t[t.law[l].n - 1];
    }
    return ok;
}

// The parts of eps (space kK) or of phi (kR) of function n.
int parts_of(const Core& c, int n, Space space, const Part* list[kMaxTerms]) {
    int count = 0;
    for (int k = 0; k < c.parts; ++k) {
        if (c.acts[k][n] && c.part[k].space == space) {
            list[count++] = &c.part[k];
        }
    }
    return count;
}

// The numbers of a term at the time t.
void at_moment(Term& f, double t) {
    for (int l = 0; l < f.laws; ++l) {
        (f.law[l].par < kMaxPar ? f.par[f.law[l].par] : f.centre[f.law[l].par - kMaxPar]) = law_at(f.law[l], t);
    }
}

// Some parts with the parameters of one moment, and the rows of the table that they use, the unit row first.
struct Moment {
    int n;
    Part s[kMaxTerms];
    Used use;
};
void moment_make(const Core& c, Moment& m, int n, const Part* const* part, double t) {
    m.n = n;
    m.use = Used{1, {0}};
    bool in[kMaxQ] = {true};
    for (int i = 0; i < n; ++i) {
        Part& s = m.s[i];
        std::memcpy(&s, part[i], offsetof(Part, f) + static_cast<std::size_t>(part[i]->n) * sizeof(Term));
        bool now[kMaxQ] = {true};  // rows of the product of what stands before
        for (int k = 0; k < s.n; ++k) {
            Term& f = s.f[k];
            at_moment(f, t);
            bool next[kMaxQ] = {};
            for (int a = 0; a < 1 << (2 * c.p); ++a) {
                for (int q = 0; now[a] && q < f.rows; ++q) {
                    next[a ^ f.row[q]] = true;
                }
            }
            std::memcpy(now, next, sizeof now);
        }
        for (int a = 0; a < 1 << (2 * c.p); ++a) {
            if (now[a] && !in[a]) {
                in[a] = true;
                m.use.row[m.use.n++] = a;
            }
        }
    }
}
// What a function gives at the points of a block for its rows, times their numbers.
void term_at(const Grid& g, const Term& t, long i, cplx v[kMaxFill][kBlock]) {
    double x[kAxes][kBlock];
    cplx one[kMaxFill][kBlock];
    const int next = t.gives == 1 ? 0 : 1;  // one number for all its rows, or a number for each
    if (t.map != nullptr) {
        for (int q = 0; q < t.gives; ++q) {
            std::memcpy(one[q], t.map + q * g.N + i, sizeof one[q]);
        }
    } else {
        if (!t.f->everywhere) {
            place(g, t.space, i, t.centre, x);
        }
        t.f->at(x, t.par, one);
    }
    for (int q = 0; q < t.rows; ++q) {
        for (int e = 0; e < kBlock; ++e) {
            const cplx z = t.on[q] * one[q * next][e];
            v[q][e] = t.adjoint ? conj(z) : z;  // the matrices of the table are their own adjoints
        }
    }
}
// all <- all times the function, over all rows of the table; `more` is room.
void term_times(const Core& c, const Term& t, const cplx v[kMaxFill][kBlock], cplx all[kMaxQ][kBlock], cplx more[kMaxQ][kBlock]) {
    const cplx power[4] = {{1.0, 0.0}, {0.0, 1.0}, {-1.0, 0.0}, {0.0, -1.0}};
    const int Q = 1 << (2 * c.p);
    std::memset(more, 0, static_cast<std::size_t>(Q) * sizeof more[0]);
    for (int a = 0; a < Q; ++a) {
        for (int q = 0; q < t.rows; ++q) {
            const int to = a ^ t.row[q];
            const cplx by = power[row_turn(c.p, a, t.row[q])];
            for (int e = 0; e < kBlock; ++e) {
                more[to][e] = more[to][e] + by * (all[a][e] * v[q][e]);
            }
        }
    }
    std::memcpy(all, more, static_cast<std::size_t>(Q) * sizeof all[0]);
}
// The coefficients of the sum of the parts at the points of a block. False if one is not a number.
bool rows_at(const Core& c, const Moment& m, long i, Rows& r) {
    for (int u = 0; u < m.use.n; ++u) {
        std::memset(r.re[m.use.row[u]], 0, sizeof r.re[0]);
        std::memset(r.im[m.use.row[u]], 0, sizeof r.im[0]);
    }
    cplx v[kMaxFill][kBlock];
    for (int k = 0; k < m.n; ++k) {
        const Part& s = m.s[k];
        if (s.n == 1) {  // most parts: its rows and no others
            term_at(c.g, s.f[0], i, v);
            for (int q = 0; q < s.f[0].rows; ++q) {
                const int a = s.f[0].row[q];
                for (int e = 0; e < kBlock; ++e) {
                    const cplx z = s.by * v[q][e];
                    r.re[a][e] += z.re;
                    r.im[a][e] += z.im;
                }
            }
            continue;
        }
        cplx all[kMaxQ][kBlock], more[kMaxQ][kBlock];
        std::memset(all, 0, (static_cast<std::size_t>(1) << (2 * c.p)) * sizeof all[0]);
        for (int e = 0; e < kBlock; ++e) {
            all[0][e] = s.by;
        }
        for (int j = 0; j < s.n; ++j) {
            term_at(c.g, s.f[j], i, v);
            term_times(c, s.f[j], v, all, more);
        }
        for (int u = 0; u < m.use.n; ++u) {
            const int a = m.use.row[u];
            for (int e = 0; e < kBlock; ++e) {
                r.re[a][e] += all[a][e].re;
                r.im[a][e] += all[a][e].im;
            }
        }
    }
    bool finite = true;
    for (int u = 0; u < m.use.n; ++u) {
        for (int e = 0; e < kBlock; ++e) {
            finite = finite && std::isfinite(r.re[m.use.row[u]][e]) && std::isfinite(r.im[m.use.row[u]][e]);
        }
    }
    return finite;
}

void spinor_get(const Core& c, const cplx* f, long i, Spinor& z) {
    for (int a = 0; a < components(c); ++a, f += c.g.N) {
        for (int e = 0; e < kBlock; ++e) {
            z.re[a][e] = f[i + e].re;
            z.im[a][e] = f[i + e].im;
        }
    }
}
void spinor_put(const Core& c, cplx* f, long i, const Spinor& z) {
    for (int a = 0; a < components(c); ++a, f += c.g.N) {
        for (int e = 0; e < kBlock; ++e) {
            f[i + e] = {z.re[a][e], z.im[a][e]};
        }
    }
}
void transform_all(const Core& c, cplx* f, bool back) {
    transform(*c.team, c.g, c.w, f, components(c), back);
}

// ------------------------------------------------------------- the two things done with a matrix at every point

// Zero, and not a number as soon as one number of the block is none.
double nothing(int components, const Spinor& z) {
    double sum = 0.0;
    for (int a = 0; a < components; ++a) {
        for (int e = 0; e < kBlock; ++e) {
            sum += 0.0 * z.re[a][e] + 0.0 * z.im[a][e];
        }
    }
    return sum;
}

// f <- e^{i angle} e^{-i M dt / hbar} f. Where the rows allow it a block is done at once; the others wait for the bound of
// all of them, and for the series that it asks for.
bool factor(Core& c, cplx* f, const Moment& s, double dt, double angle) {
    const double tau = dt / c.hbar;
    Sets sets;
    const bool closed = sets_make(c.p, s.use, sets);
    // What the blocks say: is a term no number, or psi; does one wait; the bound of the matrix without its unit row, and of the
    // part of it that is not hermitian.
    enum { kTerm, kPsi, kWait, kReach, kGrow, kSaid };
    double said[kSaid], late[1];
    most<kSaid>(*c.team, c.g.N, [&](long i, double* out) {
        Rows rows;
        const bool finite = rows_at(c, s, i, rows);
        if (closed && real(s.use, rows)) {
            Spinor z;
            spinor_get(c, f, i, z);
            const bool good = factor_closed(c.p, s.use, sets, rows, tau, angle, z);
            spinor_put(c, f, i, z);
            out[kTerm] = finite && good ? out[kTerm] : 1.0;
            out[kPsi] = nothing(components(c), z) == 0.0 ? out[kPsi] : 1.0;
            return;
        }
        Matrix m;
        matrix_of(c.p, s.use, rows, m);
        const double reach = matrix_reach(c.p, m);
        out[kTerm] = finite && std::isfinite(reach * tau) ? out[kTerm] : 1.0;
        out[kWait] = 1.0;
        out[kReach] = std::fmax(out[kReach], reach);
        for (int e = 0; e < kBlock; ++e) {
            double sum = 0.0;
            for (int u = 1; u < s.use.n; ++u) {
                sum += std::fabs(rows.im[s.use.row[u]][e]);
            }
            out[kGrow] = std::fmax(out[kGrow], sum);
        }
    }, said);
    if (said[kTerm] > 0.0) {
        return refuse(c, "a term is not a number at some point");
    }
    if (said[kWait] == 0.0) {
        return said[kPsi] == 0.0 || refuse(c, kNone);
    }
    // Where the matrix is not hermitian the terms of the series grow as e^{sqrt(reach grow) tau} before they cancel: the
    // factor is cut so that they do not.
    const double reach = said[kReach], parts = 1.0 + std::floor(std::sqrt(reach * said[kGrow]) * std::fabs(tau)), piece = tau / parts;
    if (!(parts < 0x1p31) || !series_make(c.series, reach * std::fabs(piece))) {
        return refuse(c, "out of memory: the step is too long for the energies of this run");
    }
    most<1>(*c.team, c.g.N, [&](long i, double* out) {
        Rows rows;
        Spinor z;
        rows_at(c, s, i, rows);
        if (closed && real(s.use, rows)) {
            return;
        }
        spinor_get(c, f, i, z);
        for (double q = 0.0; q < parts; q += 1.0) {
            factor_block(c.p, s.use, rows, c.series, piece, q == 0.0 ? angle : 0.0, z);
        }
        spinor_put(c, f, i, z);
        out[0] = nothing(components(c), z) == 0.0 ? out[0] : 1.0;
    }, late);
    return (said[kPsi] == 0.0 && late[0] == 0.0) || refuse(c, kNone);
}

// f <- M f. A row of the table has one entry in a line, 1, -1, i or -i, and no matrix is put together.
bool multiply(Core& c, cplx* f, const Term& term, double t) {
    Term now = term;
    Row row[kMaxFill];
    double none[1];
    at_moment(now, t);
    for (int q = 0; q < now.rows; ++q) {
        row[q] = row_make(c.p, now.row[q]);
    }
    most<1>(*c.team, c.g.N, [&](long i, double* out) {
        cplx v[kMaxFill][kBlock], y[kMaxD][kBlock];
        term_at(c.g, now, i, v);
        std::memset(y, 0, static_cast<std::size_t>(components(c)) * sizeof y[0]);
        for (int q = 0; q < now.rows; ++q) {
            double nought = 0.0;
            for (int e = 0; e < kBlock; ++e) {
                nought += 0.0 * v[q][e].re + 0.0 * v[q][e].im;
            }
            out[0] = nought == 0.0 ? out[0] : 1.0;
            for (int a = 0; a < components(c); ++a) {
                const cplx by = row_entry(row[q], a);
                const cplx* const z = f + (a ^ row[q].flip) * c.g.N + i;
                for (int e = 0; e < kBlock; ++e) {
                    y[a][e] = y[a][e] + by * v[q][e] * z[e];
                }
            }
        }
        for (int a = 0; a < components(c); ++a) {
            std::memcpy(f + a * c.g.N + i, y[a], sizeof y[a]);
        }
    }, none);
    return none[0] == 0.0 || refuse(c, "a term is not a number at some point");
}

bool usable(Core& c, const Term& term, double t) {
    const char* why = term_check(c, term);
    if (why == nullptr && !law_holds(term, t, t)) {
        why = "a law has no numbers at this moment";
    }
    return why == nullptr || refuse(c, why);
}

// to <- psi_j, or the column at every point.
void copy(Core& c, cplx* to, Side j) {
    const cplx* const from = j.column == nullptr ? function(c, j.n) : nullptr;
    loop(*c.team, size(c), [&](long i) {
        for (int e = 0; e < kBlock; ++e) {
            to[i + e] = from != nullptr ? from[i + e] : j.column[i / c.g.N];
        }
    });
}

// psi_j over the wave vectors, in c.work. It stays there: of all that a state is asked one transform is made. Whatever changes a
// psi or needs the room says that nobody stands there any more.
const cplx* over_k(Core& c, Side j) {
    if (j.column != nullptr || c.in_work != j.n) {
        copy(c, c.work, j);
        transform_all(c, c.work, false);
        c.in_work = j.column == nullptr ? j.n : kNobody;
    }
    return c.work;
}

// more <- the functions of a product put to j, without its number; `now` says over which points it stands then. It begins
// where the first function that acts wants it, and a product that wants nothing where `now` said. `kept`: c.work is free.
bool put(Core& c, const Product& s, Side j, double t, bool kept, Space& now) {
    for (int k = 0; k < s.n; ++k) {  // the last one that has a space acts first
        now = s.f[k]->space != kAny ? s.f[k]->space : now;
    }
    if (now == kK && kept) {
        const cplx* const from = over_k(c, j);
        loop(*c.team, size(c), [&](long i) { std::memcpy(c.more + i, from + i, kBlock * sizeof(cplx)); });
    } else {
        copy(c, c.more, j);
        if (now == kK) {
            transform_all(c, c.more, false);
        }
    }
    for (int k = s.n - 1; k >= 0; --k) {
        if (!usable(c, *s.f[k], t)) {
            return false;
        }
        if (s.f[k]->space != kAny && s.f[k]->space != now) {
            transform_all(c, c.more, now == kK);
            now = s.f[k]->space;
        }
        if (!multiply(c, c.more, *s.f[k], t)) {
            return false;
        }
    }
    return true;
}

// work <- work + by O j.
bool add_operator(Core& c, cplx by, const Operator& O, Side j, double t) {
    for (int q = 0; q < O.n; ++q) {
        Space now = kR;
        if (!put(c, O.s[q], j, t, false, now)) {
            return false;
        }
        if (now == kK) {
            transform_all(c, c.more, true);
        }
        const cplx z = by * O.s[q].by;
        loop(*c.team, size(c), [&](long i) {
            for (int e = 0; e < kBlock; ++e) {
                c.work[i + e] = c.work[i + e] + z * c.more[i + e];
            }
        });
    }
    return true;
}

// < f | g > over the points of r, or of k, where a sum is N times that over r. Without f the column stands there.
cplx overlap(const Core& c, const cplx* f, const cplx* g, Space space, const cplx* column = nullptr) {
    cplx all{0.0, 0.0};
    for (int a = 0; a < components(c); ++a, g += c.g.N) {
        double part[2] = {};
        sum<2>(*c.team, c.g.N, [&](long i, double out[2]) {
            for (int e = 0; e < kBlock; ++e) {
                const cplx z = conj(f != nullptr ? f[a * c.g.N + i + e] : column[a]) * g[i + e];
                out[0] += z.re;
                out[1] += z.im;
            }
        }, part);
        all = all + cplx{part[0], part[1]};
    }
    return (space == kR ? c.g.dV : c.g.dV / static_cast<double>(c.g.N)) * all;
}

void clear(Core& c) {
    loop(*c.team, size(c), [&](long i) { std::memset(c.work + i, 0, kBlock * sizeof(cplx)); });
    c.in_work = kNobody;
}

bool there(Core& c, Side j, bool read_only) {
    if (c.over) {
        return refuse(c, "the run is over: a step was refused in the middle");
    }
    return (j.column != nullptr ? read_only : j.n >= 0 && j.n < c.set) || refuse(c, "there is no function of that number");
}

// What stands on the left of a product, over the points where that ended; nullptr: the column itself.
const cplx* left(Core& c, Side i, Space now) { return now == kK ? over_k(c, i) : i.column == nullptr ? function(c, i.n) : nullptr; }

}  // namespace

// ------------------------------------------------------------- how a run is posed

const char* term_make(Term& t, int p, Space space, const Function& f, const double* par, const char* on) {
    t = Term{};
    t.f = &f;
    t.space = space;
    t.p = p;
    t.gives = f.rows[0] != '\0' ? words(f.rows) : 1;
    std::memcpy(t.par, par, static_cast<std::size_t>(words(f.par)) * sizeof(double));
    const char* s = on[0] != '\0' ? on : f.rows;
    do {  // for p = 0 the one row is the empty string
        s += *s == ' ' ? 1 : 0;
        const int a = row_number(s, p);
        if (a < 0 || t.rows == kMaxFill) {
            return "a row is a string of p digits, 0 to 3";
        }
        t.row[t.rows] = a;
        t.on[t.rows++] = {1.0, 0.0};
        s += p;
    } while (*s != '\0');
    return t.gives == 1 || t.rows == t.gives ? nullptr : "a row is wanted for every number that the function gives";
}
void term_map(Term& t, int p, Space space, const cplx* map, long points, int gives) {
    static constexpr Function kMap = {false, "", "", "", nullptr};
    t = Term{};
    t.f = &kMap;
    t.space = space;
    t.p = p;
    t.gives = gives;
    t.map = map;
    t.points = points;
    t.rows = gives == 1 ? 1 : 0;
    t.on[0] = {1.0, 0.0};
}

void core_free(Core* c) {
    if (c != nullptr) {
        team_free(c->team);
        fourier_free(c->w);
        series_free(c->series);
        std::free(c->psi);
        std::free(c->work);
        std::free(c);
    }
}

Core* core_make(const Box& box, const char** why) {
    Grid g;
    *why = grid_make(g, box.n, box.L);
    if (*why == nullptr && (box.p < 0 || box.p > kMaxP || box.set < 1 || box.set > kMaxSet || !(box.hbar > 0.0) || !std::isfinite(box.hbar))) {
        *why = "a run has 1 to 128 functions of 2^p components, p from 0 to 4, and hbar above zero";
    }
    if (*why == nullptr && static_cast<double>(g.N) * (box.set + 2) * (1 << box.p) * sizeof(cplx) > 0x1p63) {
        *why = "out of memory";
    }
    if (*why == nullptr && (box.threads < 1 || box.threads > kMaxThreads)) {
        *why = "a run has 1 to 256 threads";
    }
    if (*why != nullptr) {
        return nullptr;
    }
    Core* c = static_cast<Core*>(take(sizeof(Core)));
    if (c != nullptr) {
        c->g = g;
        c->p = box.p;
        c->set = box.set;
        c->hbar = box.hbar;
        c->table = kStrang;
        const std::size_t one = static_cast<std::size_t>(size(*c)) * sizeof(cplx);
        c->psi = static_cast<cplx*>(take(static_cast<std::size_t>(box.set) * one));
        c->work = static_cast<cplx*>(take(2 * one));
        c->team = team_make(box.threads);
        if (c->psi != nullptr && c->work != nullptr && c->team != nullptr && fourier_make(c->w, g)) {
            c->more = c->work + size(*c);
            c->in_work = kNobody;
            return c;
        }
    }
    *why = c != nullptr && c->team == nullptr ? "so many threads cannot be had" : "out of memory";
    core_free(c);
    return nullptr;
}

const char* pose(Core& c, const Product& part, int count, const int* which) {
    if (c.parts == kMaxTerms) {
        return "there is no room for one more part";
    }
    const char* why = part.n < 0 || part.n > kMaxFactors ? "too many functions in a product" : nullptr;
    for (int k = 0; why == nullptr && k < part.n; ++k) {
        const Space one = part.f[k]->space;
        why = one != kAny && one != space_of(part) ? "a step is made of functions of r and functions of k, here two are multiplied" : term_check(c, *part.f[k]);
    }
    for (int j = 0; j < count; ++j) {
        why = which[j] < 0 || which[j] >= c.set ? "there is no function of that number" : why;
    }
    if (why != nullptr) {
        return why;
    }
    for (int n = 0; n < c.set; ++n) {
        c.acts[c.parts][n] = count == 0;
    }
    for (int j = 0; j < count; ++j) {
        c.acts[c.parts][which[j]] = true;
    }
    Part& s = c.part[c.parts++];
    s = Part{};
    s.space = space_of(part);
    s.by = part.by;
    for (s.n = 0; s.n < part.n; ++s.n) {
        s.f[s.n] = *part.f[s.n];
    }
    return nullptr;
}
const char* pose_step(Core& c, const Table& table) {
    if (table.n < 1 || table.n > kMaxStage) {
        return "a step has 1 to 16 free factors";
    }
    double sum[2] = {table.b[0] - 1.0, -1.0};
    for (int k = 0; k < table.n; ++k) {
        sum[0] += table.b[k + 1];
        sum[1] += table.a[k];
    }
    const double rounding = table.n * 0x1p-52;
    if (!(std::fabs(sum[0]) <= rounding && std::fabs(sum[1]) <= rounding)) {
        return "the parts of a step have to add up to one, the local and the free ones, or it solves another equation";
    }
    c.table = table;
    return nullptr;
}

// ------------------------------------------------------------- the doors

// Each sort of factor has a clock, and a factor takes its terms at the time the other sort has reached. Every factor is
// then the exact flow of its part, and any table (a, b) keeps its order with terms that depend on time.
//
// A state that comes back to the same numbers after a step is rounded the same way every time, and its norm drifts. So
// the first factor of step n turns psi by n^2 radians more and the last one takes them back: no step meets the numbers
// of another, and no energy undoes an angle that grows as a square. Nothing that is measured sees it.
bool advance(Core& c, const int* which, int count, long first, double dt, long n) {
    double early[2] = {0.0, 0.0}, late[2] = {1.0, 1.0};  // how far the clocks go outside the step, in steps
    double clock[2] = {0.0, 0.0};                        // of the local and of the free factors
    for (int k = 0; k < c.table.n; ++k) {
        clock[0] += c.table.b[k];
        clock[1] += c.table.a[k];
        for (int s = 0; s < 2; ++s) {
            early[s] = std::fmin(early[s], clock[s]);
            late[s] = std::fmax(late[s], clock[s]);
        }
    }
    const double begin = static_cast<double>(first) * dt, last = static_cast<double>(first + n - 1) * dt;
    const Part* list[kMaxTerms];
    bool holds = true;
    for (int j = 0; j < count; ++j) {
        if (!there(c, which[j], false)) {
            return false;
        }
        for (int i = 0; i < j; ++i) {
            if (which[i] == which[j]) {
                return refuse(c, "a function is named twice for one step");
            }
        }
        for (int s = kR; s <= kK; ++s) {  // a factor of one sort is taken at the time of the other clock
            const int parts = parts_of(c, which[j], static_cast<Space>(s), list), other = s == kR ? 1 : 0;
            const double a = begin + early[other] * dt, b = last + late[other] * dt;  // dt may be below zero
            for (int k = 0; k < parts; ++k) {
                for (int q = 0; q < list[k]->n; ++q) {
                    holds = holds && law_holds(list[k]->f[q], std::fmin(a, b), std::fmax(a, b));
                }
            }
        }
    }
    if (!holds) {
        return refuse(c, "a law has no numbers at some moment of these steps");
    }
    c.in_work = kNobody;
    Moment s;
    for (long q = 0; q < n; ++q) {
        const double m = static_cast<double>(first + q + 1), turn = std::remainder(m * m, 2.0 * kPi);
        const double from = static_cast<double>(first + q) * dt;
        double local = 0.0, free = 0.0;
        for (int k = 0; k <= c.table.n; ++k) {
            for (int j = 0; j < count; ++j) {
                moment_make(c, s, parts_of(c, which[j], kR, list), list, from + free * dt);
                if (!factor(c, function(c, which[j]), s, c.table.b[k] * dt, k == 0 ? turn : k == c.table.n ? -turn : 0.0)) {
                    c.over = true;
                    return false;
                }
            }
            if (k == c.table.n) {
                break;
            }
            local += c.table.b[k];
            for (int j = 0; j < count; ++j) {
                moment_make(c, s, parts_of(c, which[j], kK, list), list, from + local * dt);
                transform_all(c, function(c, which[j]), false);
                if (!factor(c, function(c, which[j]), s, c.table.a[k] * dt, 0.0)) {
                    c.over = true;
                    return false;
                }
                transform_all(c, function(c, which[j]), true);
            }
            free += c.table.a[k];
        }
    }
    return true;
}

bool apply(Core& c, int i, cplx a, cplx b, const Operator& O, Side j, double t) {
    clear(c);
    if (!there(c, i, false) || !there(c, j, true) || !add_operator(c, b, O, j, t)) {
        return false;
    }
    cplx* const f = function(c, i);
    double none[1];
    most<1>(*c.team, size(c), [&](long q, double* out) {
        double nought = 0.0;
        for (int e = 0; e < kBlock; ++e) {
            f[q + e] = (a.re == 0.0 && a.im == 0.0 ? cplx{0.0, 0.0} : a * f[q + e]) + c.work[q + e];
            nought += 0.0 * f[q + e].re + 0.0 * f[q + e].im;
        }
        out[0] = nought == 0.0 ? out[0] : 1.0;
    }, none);
    return none[0] == 0.0 || refuse(c, kNone);
}

cplx measure(Core& c, const Operator& O, Side i, Side j, double t) {
    cplx all{0.0, 0.0};
    if (!there(c, i, true) || !there(c, j, true)) {
        return {NAN, NAN};
    }
    for (int q = 0; q < O.n; ++q) {  // each summed over the points where it ends: no way back
        Space now = kR;
        if (!put(c, O.s[q], j, t, true, now)) {
            return {NAN, NAN};
        }
        all = all + O.s[q].by * overlap(c, left(c, i, now), c.more, now, i.column);
    }
    if (!std::isfinite(all.re) || !std::isfinite(all.im)) {
        refuse(c, kNone);
    }
    return all;
}

Operator hamiltonian(const Core& c, int n) {
    Operator h{};
    for (int k = 0; k < c.parts; ++k) {
        if (n >= 0 && n < c.set && c.acts[k][n]) {
            const Part& s = c.part[k];
            Product& p = h.s[h.n++];
            p.by = s.by;
            for (p.n = 0; p.n < s.n; ++p.n) {
                p.f[p.n] = &s.f[p.n];
            }
        }
    }
    return h;
}

bool look(Core& c, const Operator& O, Side i, Side j, double t, Space space, const int at[kAxes], double* out) {
    if (!there(c, i, true) || !there(c, j, true)) {
        return false;
    }
    long points = 1, begin = 0, rest = 1;  // of the picture; the point of the axes that stand at one; the points summed for each
    int kept[kAxes], summed[kAxes], keeps = 0, sums = 0;
    for (int d = 0; d < kAxes; ++d) {
        if (at[d] == kKeep) {
            kept[keeps++] = d, points *= c.g.n[d];
        } else if (at[d] == kSum) {
            summed[sums++] = d, rest *= c.g.n[d];
        } else {
            begin += at[d] * c.g.stride[d];
        }
    }
    std::memset(out, 0, static_cast<std::size_t>(points) * sizeof(double));
    const double share_of = space == kR ? c.g.dV : c.g.dV / static_cast<double>(c.g.N);
    for (int q = 0; q < O.n; ++q) {
        Space now = space;
        if (!put(c, O.s[q], j, t, true, now)) {
            return false;
        }
        if (now != space) {
            transform_all(c, c.more, now == kK);
        }
        const cplx* const f = i.column == nullptr ? left(c, i, space) : nullptr;
        const cplx by = O.s[q].by;
        share(*c.team, points, [&](long from, long to, int) {
            for (long p = from; p < to; ++p) {
                long first = begin, left_over = p;
                for (int k = 0; k < keeps; ++k) {
                    first += left_over % c.g.n[kept[k]] * c.g.stride[kept[k]];
                    left_over /= c.g.n[kept[k]];
                }
                int turn[kAxes] = {};
                long here = first;
                double sum = 0.0;
                for (long r = 0; r < rest; ++r) {
                    for (long a = here; a < size(c); a += c.g.N) {
                        const cplx z = by * c.more[a], w = f != nullptr ? f[a] : i.column[a / c.g.N];
                        sum += w.re * z.re + w.im * z.im;
                    }
                    for (int k = 0; k < sums; ++k) {  // the next point of the axes that are summed
                        const int d = summed[k];
                        here += c.g.stride[d];
                        if (++turn[k] < c.g.n[d]) {
                            break;
                        }
                        here -= c.g.n[d] * c.g.stride[d];
                        turn[k] = 0;
                    }
                }
                out[p] += share_of * sum;
            }
        });
    }
    return true;
}

long state_out(const Core& c, int count, cplx* psi) {
    const std::size_t all = static_cast<std::size_t>(count) * static_cast<std::size_t>(size(c)) * sizeof(cplx);
    if (psi != nullptr) {
        std::memcpy(psi, c.psi, all);
    }
    return static_cast<long>(all);
}
void state_in(Core& c, int count, const cplx* psi) {
    std::memcpy(c.psi, psi, static_cast<std::size_t>(state_out(c, count, nullptr)));
    c.in_work = kNobody;
}

double law_at(const Law& l, double t) {
    int lo = 0, hi = l.n - 1;
    while (hi - lo > 1) {
        const int mid = (lo + hi) / 2;
        (l.t[mid] <= t ? lo : hi) = mid;
    }
    const int m = l.n < 4 ? l.n : 4;
    const int a = lo < 1 ? 0 : lo - 1 > l.n - m ? l.n - m : lo - 1;
    double sum = 0.0;
    for (int i = a; i < a + m; ++i) {
        double v = l.v[i];
        for (int j = a; j < a + m; ++j) {
            v *= j != i ? (t - l.t[j]) / (l.t[i] - l.t[j]) : 1.0;
        }
        sum += v;
    }
    return sum;
}

double claim(Core& c, int n, int count, const int* which, const cplx* a, const cplx* e, double t) {
    clear(c);
    for (int j = 0; j < count; ++j) {
        if (!there(c, n, false) || !there(c, which[j], false) || !add_operator(c, a[j], kOne, which[j], t)) {
            return NAN;
        }
    }
    const double length = overlap(c, c.work, c.work, kR).re;
    if (!(length > 0.0) || !std::isfinite(length)) {
        refuse(c, length == 0.0 ? "the claim is no state: its length is zero" : kNone);
        return NAN;
    }
    clear(c);
    const Operator H = hamiltonian(c, n);
    for (int j = 0; j < count; ++j) {
        if (!add_operator(c, {-a[j].re, -a[j].im}, H, which[j], t) || !add_operator(c, e[j], kOne, which[j], t)) {
            return NAN;
        }
    }
    return std::sqrt(overlap(c, c.work, c.work, kR).re / length);
}

const char* refusal(const Core& c) { return c.why; }

}  // namespace kernel
