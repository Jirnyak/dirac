// The core: N wave functions, one equation, one step.
//
//   i hbar d(psi_n)/dt = [ eps_n(k) + phi_n(r, t) ] psi_n
//
// It knows no physics but this line. What eps and phi are, and what is measured, comes in as terms.

#include "core.hpp"
#include "machine.hpp"

namespace kernel {

struct Core {
    Grid g;
    Fourier w;
    int p, set;
    double hbar;
    Table table;
    long step;  // steps made since the beginning: with the psi it holds the run
    bool kinetic[kMaxSet];
    Term eps[kMaxSet];
    int fields;
    Term field[kMaxTerms];
    bool acts[kMaxTerms][kMaxSet];  // field, function
    cplx* psi;          // [function][component][point]
    cplx *work, *more;  // [component][point]
    Series series;
    const char* why;
};

namespace {

int components(const Core& c) { return 1 << c.p; }
long size(const Core& c) { return components(c) * c.g.N; }
cplx* function(const Core& c, int n) { return c.psi + n * size(c); }

bool refuse(Core& c, const char* why) {
    c.why = why;
    return false;
}

// ------------------------------------------------------------- terms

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

const char* term_check(const Core& c, const Term& t) {
    for (int k = 0; k < t.rows; ++k) {
        if (t.row[k] >= 1 << (2 * c.p)) {
            return "a term names a row that the matrices of this run do not have";
        }
    }
    for (int l = 0; l < t.laws; ++l) {
        const Law& law = t.law[l];
        if (law.n < 1 || law.par < 0 || law.par >= kMaxPar + kAxes) {
            return "a law needs a number at least, and a parameter that is there";
        }
        for (int i = 1; i < law.n; ++i) {
            if (!(law.t[i] > law.t[i - 1])) {
                return "the moments of a law have to grow";
            }
        }
    }
    return nullptr;
}
bool law_holds(const Term& t, double from, double to) {
    bool ok = true;
    for (int l = 0; l < t.laws; ++l) {
        ok = ok && t.law[l].t[0] <= from && to <= t.law[l].t[t.law[l].n - 1];
    }
    return ok;
}

// The fields that act on function n.
int fields_of(const Core& c, int n, const Term* list[kMaxTerms]) {
    int count = 0;
    for (int k = 0; k < c.fields; ++k) {
        if (c.acts[k][n]) {
            list[count++] = &c.field[k];
        }
    }
    return count;
}

// Some terms with the parameters of one moment, and the rows of the table that they use, the unit row first.
struct Moment {
    Space space;
    int n;
    Term t[kMaxTerms];
    Used use;
};
void moment_make(Moment& s, Space space, int n, const Term* const* term, double t) {
    s.space = space;
    s.n = n;
    s.use = Used{1, {0}};
    bool in[kMaxQ] = {true};
    for (int i = 0; i < n; ++i) {
        s.t[i] = *term[i];
        for (int l = 0; l < s.t[i].laws; ++l) {
            const Law& law = s.t[i].law[l];
            (law.par < kMaxPar ? s.t[i].par[law.par] : s.t[i].centre[law.par - kMaxPar]) = law_at(law, t);
        }
        for (int k = 0; k < s.t[i].rows; ++k) {
            const int a = s.t[i].row[k];
            if (!in[a]) {
                in[a] = true;
                s.use.row[s.use.n++] = a;
            }
        }
    }
}
// Their coefficients at the points of a block. False if one is not a number.
bool rows_at(const Grid& g, const Moment& s, long i, Rows& c) {
    for (int u = 0; u < s.use.n; ++u) {
        std::memset(c.re[s.use.row[u]], 0, sizeof c.re[0]);
        std::memset(c.im[s.use.row[u]], 0, sizeof c.im[0]);
    }
    for (int k = 0; k < s.n; ++k) {
        const Term& t = s.t[k];
        const int next = t.f->rows[0] == '\0' ? 0 : 1;  // one number for all its rows, or a number for each
        for (int e = 0; e < kBlock; ++e) {
            double x[kAxes];
            cplx v[kMaxFill];
            place(g, s.space, i + e, t.centre, x);
            t.f->at(x, t.par, v);
            for (int q = 0; q < t.rows; ++q) {
                const cplx z = t.on[q] * v[q * next];
                c.re[t.row[q]][e] += z.re;
                c.im[t.row[q]][e] += z.im;
            }
        }
    }
    bool finite = true;
    for (int u = 0; u < s.use.n; ++u) {
        for (int e = 0; e < kBlock; ++e) {
            finite = finite && std::isfinite(c.re[s.use.row[u]][e]) && std::isfinite(c.im[s.use.row[u]][e]);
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
    for (int a = 0; a < components(c); ++a) {
        transform(c.g, c.w, f + a * c.g.N, back);
    }
}

// ------------------------------------------------------------- the two things done with a matrix at every point

// f <- e^{i angle} e^{-i M dt / hbar} f.
bool factor(Core& c, cplx* f, const Moment& s, double dt, double angle) {
    const double tau = dt / c.hbar;
    double reach = 0.0;
    bool finite = true;
    loop(c.g.N, [&](long i) {
        Rows rows;
        Matrix m;
        finite = rows_at(c.g, s, i, rows) && finite;
        matrix_of(c.p, s.use, 1, rows, m);
        reach = std::fmax(reach, matrix_reach(c.p, m));
    });
    if (!finite || !std::isfinite(reach * tau)) {
        return refuse(c, "a term is not a number at some point");
    }
    if (!series_make(c.series, reach * std::fabs(tau))) {
        return refuse(c, "out of memory: the step is too long for the energies of this run");
    }
    loop(c.g.N, [&](long i) {
        Rows rows;
        Spinor z;
        rows_at(c.g, s, i, rows);
        spinor_get(c, f, i, z);
        factor_block(c.p, s.use, rows, c.series, tau, angle, z);
        spinor_put(c, f, i, z);
    });
    return true;
}

// f <- M f.
bool multiply(Core& c, cplx* f, Space space, const Term& term, double t) {
    Moment s;
    const Term* const list = &term;
    bool finite = true;
    moment_make(s, space, 1, &list, t);
    loop(c.g.N, [&](long i) {
        Rows rows;
        Matrix m;
        Spinor z, y{};
        finite = rows_at(c.g, s, i, rows) && finite;
        matrix_of(c.p, s.use, 0, rows, m);
        spinor_get(c, f, i, z);
        for (int q = 0; q < m.n; ++q) {
            for (int a = 0; a < components(c); ++a) {
                const int b = a ^ m.flip[q];
                for (int e = 0; e < kBlock; ++e) {
                    y.re[a][e] += m.re[q][a][e] * z.re[b][e] - m.im[q][a][e] * z.im[b][e];
                    y.im[a][e] += m.re[q][a][e] * z.im[b][e] + m.im[q][a][e] * z.re[b][e];
                }
            }
        }
        spinor_put(c, f, i, y);
    });
    return finite || refuse(c, "a term is not a number at some point");
}

bool usable(Core& c, const Term* term, double t) {
    const char* why = term != nullptr ? term_check(c, *term) : nullptr;
    if (why == nullptr && term != nullptr && !law_holds(*term, t, t)) {
        why = "a law has no numbers at this moment";
    }
    return why == nullptr || refuse(c, why);
}

// work <- work + by O psi_j.
bool add_operator(Core& c, cplx by, const Operator& O, int j, double t) {
    const long n = size(c);
    for (int q = 0; q < O.n; ++q) {
        const Term *const r = O.s[q].r, *const k = O.s[q].k;
        if (!usable(c, r, t) || !usable(c, k, t)) {
            return false;
        }
        for (long i = 0; i < n; ++i) {
            c.more[i] = j != kConstant ? function(c, j)[i] : cplx{i < c.g.N ? 1.0 : 0.0, 0.0};
        }
        if (k != nullptr) {
            transform_all(c, c.more, false);
            if (!multiply(c, c.more, kK, *k, t)) {
                return false;
            }
            transform_all(c, c.more, true);
        }
        if (r != nullptr && !multiply(c, c.more, kR, *r, t)) {
            return false;
        }
        for (long i = 0; i < n; ++i) {
            c.work[i] = c.work[i] + by * c.more[i];
        }
    }
    return true;
}

cplx overlap(const Core& c, const cplx* f, const cplx* g) {
    cplx all{0.0, 0.0};
    for (int a = 0; a < components(c); ++a, f += c.g.N, g += c.g.N) {
        double part[2] = {};
        sum<2>(0, c.g.N, [&](long i, double out[2]) {
            for (int e = 0; e < kBlock; ++e) {
                const cplx z = conj(f[i + e]) * g[i + e];
                out[0] += z.re;
                out[1] += z.im;
            }
        }, part);
        all = all + cplx{part[0], part[1]};
    }
    return c.g.dV * all;
}

void clear(Core& c) { std::memset(c.work, 0, static_cast<std::size_t>(size(c)) * sizeof(cplx)); }

bool there(Core& c, int n, bool read_only) {
    return (n >= 0 && n < c.set) || (read_only && n == kConstant) || refuse(c, "there is no function of that number");
}

}  // namespace

// ------------------------------------------------------------- how a run is posed

const char* term_make(Term& t, int p, const Function& f, const double* par, const char* on) {
    t = Term{};
    t.f = &f;
    std::memcpy(t.par, par, static_cast<std::size_t>(words(f.par)) * sizeof(double));
    if (f.rows[0] != '\0' && on[0] != '\0') {
        return "this function names its rows itself";
    }
    const char* s = f.rows[0] != '\0' ? f.rows : on;
    do {  // for p = 0 the one row is the empty string
        s += *s == ' ' ? 1 : 0;
        const int a = row_number(s, p);
        if (a < 0 || t.rows == kMaxFill) {
            return "a row is a string of as many digits, 0 to 3, as the kinetic operator has";
        }
        t.row[t.rows] = a;
        t.on[t.rows++] = {1.0, 0.0};
        s += p;
    } while (*s != '\0');
    return nullptr;
}

void core_free(Core* c) {
    if (c != nullptr) {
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
    if (*why == nullptr && (box.p < 0 || box.p > kMaxP || box.set < 1 || box.set > kMaxSet || !(box.hbar > 0.0))) {
        *why = "a run has 1 to 64 functions of 2^p components, p from 0 to 4, and hbar above zero";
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
        if (c->psi != nullptr && c->work != nullptr && fourier_make(c->w, g)) {
            c->more = c->work + size(*c);
            return c;
        }
    }
    *why = "out of memory";
    core_free(c);
    return nullptr;
}

const char* pose_kinetic(Core& c, int n, const Term& eps) {
    if (n < 0 || n >= c.set) {
        return "there is no function of that number";
    }
    c.eps[n] = eps;
    c.kinetic[n] = true;
    return term_check(c, eps);
}
const char* pose_field(Core& c, const Term& phi, int count, const int* which) {
    if (c.fields == kMaxTerms) {
        return "there is no room for one more field";
    }
    for (int j = 0; j < count; ++j) {
        if (which[j] < 0 || which[j] >= c.set) {
            return "there is no function of that number";
        }
    }
    for (int n = 0; n < c.set; ++n) {
        c.acts[c.fields][n] = count == 0;
    }
    for (int j = 0; j < count; ++j) {
        c.acts[c.fields][which[j]] = true;
    }
    c.field[c.fields++] = phi;
    return term_check(c, phi);
}
const char* pose_step(Core& c, const Table& table) {
    if (table.n < 1 || table.n > kMaxStage) {
        return "a step has 1 to 16 free factors";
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
bool advance(Core& c, const int* which, int count, double t, double dt, long n) {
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
    const double last = t + static_cast<double>(n - 1) * dt;
    const Term* list[kMaxTerms];
    bool holds = true;
    for (int j = 0; j < count; ++j) {
        if (!there(c, which[j], false)) {
            return false;
        }
        if (!c.kinetic[which[j]]) {
            return refuse(c, "a function has no kinetic operator");
        }
        holds = holds && law_holds(c.eps[which[j]], t + early[0] * dt, last + late[0] * dt);
        const int fields = fields_of(c, which[j], list);
        for (int k = 0; k < fields; ++k) {
            holds = holds && law_holds(*list[k], t + early[1] * dt, last + late[1] * dt);
        }
    }
    if (!holds) {
        return refuse(c, "a law has no numbers at some moment of these steps");
    }
    Moment s;
    for (long q = 0; q < n; ++q) {
        const double m = static_cast<double>(++c.step), turn = std::remainder(m * m, 2.0 * kPi);
        const double from = t + static_cast<double>(q) * dt;
        double local = 0.0, free = 0.0;
        for (int k = 0; k <= c.table.n; ++k) {
            for (int j = 0; j < count; ++j) {
                moment_make(s, kR, fields_of(c, which[j], list), list, from + free * dt);
                if (!factor(c, function(c, which[j]), s, c.table.b[k] * dt, k == 0 ? turn : k == c.table.n ? -turn : 0.0)) {
                    return false;
                }
            }
            if (k == c.table.n) {
                break;
            }
            local += c.table.b[k];
            for (int j = 0; j < count; ++j) {
                list[0] = &c.eps[which[j]];
                moment_make(s, kK, 1, list, from + local * dt);
                transform_all(c, function(c, which[j]), false);
                if (!factor(c, function(c, which[j]), s, c.table.a[k] * dt, 0.0)) {
                    return false;
                }
                transform_all(c, function(c, which[j]), true);
            }
            free += c.table.a[k];
        }
    }
    return true;
}

bool apply(Core& c, int i, cplx a, cplx b, const Operator& O, int j, double t) {
    clear(c);
    if (!there(c, i, false) || !there(c, j, true) || !add_operator(c, b, O, j, t)) {
        return false;
    }
    cplx* const f = function(c, i);
    for (long q = 0; q < size(c); ++q) {
        f[q] = a * f[q] + c.work[q];
    }
    return true;
}

cplx measure(Core& c, const Operator& O, int i, int j, double t) {
    clear(c);
    if (!there(c, i, false) || !there(c, j, true) || !add_operator(c, {1.0, 0.0}, O, j, t)) {
        return {NAN, NAN};
    }
    const cplx z = overlap(c, function(c, i), c.work);
    if (!std::isfinite(z.re) || !std::isfinite(z.im)) {
        refuse(c, "the wave function is not a number at some point");
    }
    return z;
}

Operator hamiltonian(const Core& c, int n) {
    Operator h{};
    if (n >= 0 && n < c.set) {
        h.s[h.n++] = {nullptr, &c.eps[n]};
        const Term* list[kMaxTerms];
        const int fields = fields_of(c, n, list);
        for (int k = 0; k < fields; ++k) {
            h.s[h.n++] = {list[k], nullptr};
        }
    }
    return h;
}

double claim(Core& c, int count, const int* which, const cplx* a, const cplx* d, double t) {
    clear(c);
    for (int j = 0; j < count; ++j) {
        if (!there(c, which[j], false)) {
            return NAN;
        }
        if (!c.kinetic[which[j]]) {
            refuse(c, "a function has no kinetic operator");
            return NAN;
        }
        if (!add_operator(c, {-a[j].re, -a[j].im}, hamiltonian(c, which[j]), which[j], t)
            || !add_operator(c, cplx{0.0, c.hbar} * d[j], kOne, which[j], t)) {
            return NAN;
        }
    }
    return std::sqrt(overlap(c, c.work, c.work).re);
}

const char* refusal(const Core& c) { return c.why; }

}  // namespace kernel
