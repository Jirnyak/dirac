// A config into a problem posed to the core: names into numbers, laws and terms, phrases into operators.

#include "modules_print.hpp"  // made by the build: kPrint, a number made of every file of kernel/
#include "keep.hpp"

#include <initializer_list>

namespace kernel {

// ------------------------------------------------------------- words

namespace {

const Word* word_of(Setup& s, const char* name);

// A number, written out or by name, with a sign or without.
bool number_of(Setup& s, const char* about, const char* text, cplx& z) {
    if (literal(text, z)) {
        return true;
    }
    const bool minus = *text == '-';
    const char* const name = text + (minus ? 1 : 0);
    if (!is_name(name) || config_find(s.cfg, name) == nullptr) {
        return wrong(s, about, "neither a number nor a name: ", text);
    }
    const Word* const w = word_of(s, name);
    if (w == nullptr) {
        return false;
    }
    if (w->kind != kNumber) {
        return wrong(s, about, "this name is no number: ", name);
    }
    z = minus ? cplx{-w->number.re, -w->number.im} : w->number;
    return true;
}
bool real_of(Setup& s, const char* about, const char* text, double& v) {
    cplx z;
    if (!number_of(s, about, text, z)) {
        return false;
    }
    v = z.re;
    return z.im == 0.0 || wrong(s, about, "a real number is wanted: ", text);
}
// A line that is one number, or `preset` without the line.
bool line_number(Setup& s, const char* key, double preset, double& v) {
    v = preset;
    return config_find(s.cfg, key) == nullptr || real_of(s, key, key, v);
}
bool whole(Setup& s, const char* key, double v, double least, double most, long& n) {
    n = static_cast<long>(std::fmin(std::fmax(v, least), most));
    return static_cast<double>(n) == v || wrong(s, key, "a whole number in its range is wanted");
}

bool table_like(const char* body) { return body[0] == '@' || std::strcspn(body, ":") < std::strcspn(body, " ="); }

// Moments and values into a law of the setup; returned is its number, -1 with the reason.
int table_make(Setup& s, const char* about, const char* body) {
    long n = 0, room = 0;
    double* t = nullptr;
    auto keep = [&](double moment, double value) {
        if (n == room) {
            room = room == 0 ? 64 : 2 * room;
            double* const more = static_cast<double*>(std::realloc(t, 2 * static_cast<std::size_t>(room) * sizeof(double)));
            if (more == nullptr) {
                return wrong(s, about, "out of memory");
            }
            t = more;
        }
        t[2 * n] = moment, t[2 * n + 1] = value;
        ++n;
        return true;
    };
    bool ok = s.laws < kMaxTables || wrong(s, about, "too many laws");
    if (ok && body[0] == '@') {
        char text[kBodyLen];
        const std::size_t length = file_length(body);
        std::snprintf(text, sizeof text, "%.*s", static_cast<int>(length), body + 1);
        std::FILE* const f = std::fopen(text, "r");
        ok = f != nullptr || wrong(s, about, "cannot open the file ", text);
        ok = ok && (body[1 + length] == '\0' || wrong(s, about, "nothing stands behind the file of a law:", body + 1 + length));
        while (ok && std::fgets(text, sizeof text, f) != nullptr) {
            char* end = nullptr;
            const char* const from = text + std::strspn(text, " \t");
            if (*from == '#' || *from == '\n' || *from == '\0') {
                continue;
            }
            const double moment = std::strtod(from, &end);
            const char* const next = end + std::strspn(end, " \t,;");
            const double value = std::strtod(next, &end);
            ok = (end != next && std::isfinite(moment) && std::isfinite(value)) || wrong(s, about, "a line of the file is no moment and value: ", text);
            ok = ok && keep(moment, value);
        }
        if (f != nullptr) {
            std::fclose(f);
        }
    } else {
        char one[kBodyLen], part[kBodyLen];
        for (const char* q = body; ok && (q = piece(q, " ", one)) != nullptr;) {
            double v[2];
            const char* r = one;
            for (int k = 0; ok && k < 2; ++k) {
                r = piece(r, ":", part);
                ok = (r != nullptr || wrong(s, about, "a law is written moment:value: ", one)) && real_of(s, about, part, v[k]);
            }
            ok = ok && (*r == '\0' || wrong(s, about, "a law is written moment:value: ", one)) && keep(v[0], v[1]);
        }
    }
    ok = ok && (n > 0 || wrong(s, about, "a law without a number"));
    double* const both = ok ? static_cast<double*>(std::malloc(2 * static_cast<std::size_t>(n) * sizeof(double))) : nullptr;
    if (both == nullptr) {
        std::free(t);
        return ok ? (wrong(s, about, "out of memory"), -1) : -1;
    }
    for (long i = 0; i < n; ++i) {
        both[i] = t[2 * i], both[n + i] = t[2 * i + 1];
    }
    std::free(t);
    s.law[s.laws] = {0, static_cast<int>(n), both, both + n};
    return s.laws++;
}

// on=S or on=30, on=V,Bx:0.5i, on=P:c:2: rows by their digits or by a name that stands for a matrix, times numbers.
bool rows_of(Setup& s, const char* about, const char* text, Term& t) {
    char one[kBodyLen], part[kBodyLen];
    t.rows = 0;
    for (const char* q = text; (q = piece(q, ",", one)) != nullptr;) {
        const char* r = piece(one, ":", part);
        const Word* w = nullptr;
        cplx matrix[kMaxFill][kBlock];
        int row = -1, count = 1;
        cplx by{1.0, 0.0};
        if (is_name(part)) {
            w = config_find(s.cfg, part) != nullptr ? word_of(s, part) : nullptr;
            if (w == nullptr || w->kind != kPoint || !w->term.f->everywhere) {
                return w == nullptr && s.why[0] != '\0' ? false : wrong(s, about, "this name stands for no matrix, a function that is the same everywhere: ", part);
            }
            count = w->term.rows;
            const double nowhere[kAxes][kBlock] = {};
            w->term.f->at(nowhere, w->term.par, matrix);
        } else {
            row = row_number(part, s.box.p);
            if (row < 0) {
                return wrong(s, about, "a row is a string of p digits, 0 to 3, or a name: ", part);
            }
        }
        while ((r = piece(r, ":", part)) != nullptr) {
            cplx z;
            if (!number_of(s, about, part, z)) {
                return false;
            }
            by = by * z;
        }
        for (int k = 0; k < count; ++k) {
            if (t.rows == kMaxFill) {
                return wrong(s, about, "too many rows");
            }
            t.row[t.rows] = w != nullptr ? w->term.row[k] : row;
            t.on[t.rows++] = w != nullptr ? by * (w->term.on[k] * matrix[w->term.gives == 1 ? 0 : k][0]) : by;
        }
    }
    return (t.gives == 1 ? t.rows > 0 : t.rows == t.gives) || wrong(s, about, "a row is wanted for every number that the function gives: on=", text);
}

// Is this the name of a number that every axis has, "w" of the list ".. w*=inf .."?
bool for_axes(const char* list, const char* name) {
    char text[kKeyLen + 2];
    std::snprintf(text, sizeof text, "%s*", name);
    const char* const at = std::strstr(list, text);
    return at != nullptr && (at == list || at[-1] == ' ');
}
constexpr char kVectors[] = "x";  // the centre

// name=1.5 is the same number for every axis, name=1.5,2 those of the first two, the others are not given: set("name1", "1.5"), ..
template <class Set>
bool each_axis(Setup& s, const char* about, const char* name, const char* text, Set set) {
    char one[kBodyLen], full[kKeyLen];
    int count = 0;
    for (const char* q = text; (q = piece(q, ",", one)) != nullptr;) {
        ++count;
    }
    if (count > s.axes) {
        return wrong(s, about, "a list longer than the number of axes: ", text);
    }
    const char* q = text;
    for (int d = 0; d < (count > 1 ? count : s.axes); ++d) {
        q = count > 1 || d == 0 ? piece(q, ",", one) : q;
        std::snprintf(full, sizeof full, "%s%d", name, d + 1);
        if (!set(full, one)) {
            return false;
        }
    }
    return true;
}

// name = text for a function that is put somewhere: a parameter, a coordinate of its centre, its rows; a number or a law.
bool term_set(Setup& s, const char* about, Term& t, const char* name, const char* text) {
    if (same(name, "on")) {
        return rows_of(s, about, text, t);
    }
    if (among(kVectors, name) || for_axes(t.f->par, name)) {
        return each_axis(s, about, name, text, [&](const char* one, const char* value) { return term_set(s, about, t, one, value); });
    }
    int par = -1;
    char p[kKeyLen], preset[kKeyLen];
    for (int k = 0; par_at(t.f->par, k, p, preset); ++k) {
        par = same(p, name) ? k : par;
    }
    for (int d = 0; par < 0 && d < kAxes; ++d) {
        par = name[0] == 'x' && name[1] == '1' + d && name[2] == '\0' ? kMaxPar + d : par;
    }
    if (par < 0) {
        return wrong(s, about, "there is no such number: ", name);
    }
    const Word* const w = is_name(text) && config_find(s.cfg, text) != nullptr ? word_of(s, text) : nullptr;
    if (table_like(text) || (w != nullptr && w->kind == kTable)) {
        const int law = w != nullptr ? w->law : table_make(s, about, text);
        if (law < 0) {
            return false;
        }
        if (t.laws == kMaxLaws) {
            return wrong(s, about, "too many laws on one function");
        }
        t.law[t.laws] = s.law[law];
        t.law[t.laws++].par = par;
        return true;
    }
    return real_of(s, about, text, par < kMaxPar ? t.par[par] : t.centre[par - kMaxPar]);
}

// The parameters of a list "height=1 w" from the text "w=2 .."; what is no parameter goes to `other`.
template <class Other>
bool pars_of(Setup& s, const char* about, const char* list, const char* text, double par[kMaxPar], Other other) {
    char one[kBodyLen], name[kKeyLen], preset[kKeyLen];
    bool given[kMaxPar] = {};
    for (int k = 0; par_at(list, k, name, preset); ++k) {
        cplx z{0.0, 0.0};
        given[k] = preset[0] != '\0' && literal(preset, z);
        par[k] = z.re;
    }
    auto set = [&](const char* key, const char* value) {
        int k = 0;
        while (par_at(list, k, name, preset) && !same(name, key)) {
            ++k;
        }
        if (k == words(list)) {
            return other(key, value);
        }
        given[k] = !table_like(value) && real_of(s, about, value, par[k]);
        return given[k] || s.why[0] != '\0' ? given[k] : wrong(s, about, "a law stands in a line of its own, NAME.NUMBER = 0:1 2:3: ", key);
    };
    for (const char* q = text; (q = piece(q, " ", one)) != nullptr;) {
        char* const eq = std::strchr(one, '=');
        if (eq == nullptr) {
            return wrong(s, about, "NAME=NUMBER is wanted: ", one);
        }
        *eq = '\0';
        if (for_axes(list, one) ? !each_axis(s, about, one, eq + 1, set) : !set(one, eq + 1)) {
            return false;
        }
    }
    for (int k = 0; par_at(list, k, name, preset); ++k) {
        if (!given[k]) {
            return wrong(s, about, "this number has to be given: ", name);
        }
    }
    return true;
}

bool point_of(Setup& s, const char* name, const char* body, Term& t) {
    char one[kBodyLen], unit[kMaxPar] = {};
    const char* rest = piece(body, " ", one);
    const bool of_k = same(one, "k");
    if (of_k && (rest = piece(rest, " ", one)) == nullptr) {
        return wrong(s, name, "the name of a function is wanted after k");
    }
    const Function* const f = function_find(one);
    if (f == nullptr) {
        return wrong(s, name, "neither a number, a law, a function nor a name: ", one);
    }
    double par[kMaxPar] = {};
    std::memset(unit, '0', static_cast<std::size_t>(s.box.p));
    const Space space = of_k ? kK : f->everywhere ? kAny : kR;
    const char* const why = term_make(t, s.box.p, space, *f, static_cast<const double*>(par), f->rows[0] != '\0' ? "" : unit);
    if (why != nullptr) {
        t.rows = 0;  // its own rows are those of another p: the line has to name others
    }
    Term place = t;
    if (!pars_of(s, name, f->par, rest, par, [&](const char* key, const char* text) { return term_set(s, name, place, key, text); })) {
        return false;
    }
    t = place;
    std::memcpy(t.par, par, sizeof par);
    const std::size_t n = std::strlen(name);
    for (int i = 0; i < s.cfg.n; ++i) {
        const Line& l = s.cfg.line[i];
        if (std::strncmp(l.key, name, n) == 0 && l.key[n] == '.' && !term_set(s, l.key, t, l.key + n + 1, l.body)) {
            return false;
        }
    }
    return t.rows > 0 || wrong(s, name, why);
}

// ------------------------------------------------------------- a function given point by point

constexpr int kMapLine = 1 << 14, kMapCell = 3 * kKeyLen;

// The next cell of a line, without the blanks around it; nullptr at the end of the line, and if the cell is too long.
const char* cell_of(const char* s, char out[kMapCell]) {
    const std::size_t n = std::strcspn(s, ",\n");
    return *s == '\0' || !copy_words(s, s + n, out, kMapCell) ? nullptr : s + n + (s[n] != '\0' ? 1 : 0);
}
// The axis of a column of places, x1 or k1; -1: it is none.
int axis_in(const char* cell) { return (cell[0] == 'x' || cell[0] == 'k') && cell[1] >= '1' && cell[1] < '1' + kAxes && cell[2] == '\0' ? cell[1] - '1' : -1; }
// The next line with something in it, and its number. False at the end of the file.
bool map_line(std::FILE* f, char text[kMapLine], long& number) {
    while (std::fgets(text, kMapLine, f) != nullptr) {
        ++number;
        const char c = text[std::strspn(text, " \t\r")];
        if (c != '#' && c != '\n' && c != '\0') {
            return true;
        }
    }
    return false;
}
}  // namespace

// Such a file begins with the name of an axis, and a law with a number.
char map_over(const char* body) {
    char path[kBodyLen], cell[kMapCell];
    static char text[kMapLine];
    std::snprintf(path, sizeof path, "%.*s", body[0] == '@' ? static_cast<int>(file_length(body)) : 0, body + 1);
    std::FILE* const f = path[0] != '\0' ? std::fopen(path, "r") : nullptr;
    long number = 0;
    const char over = f != nullptr && map_line(f, text, number) && cell_of(text, cell) != nullptr && axis_in(cell) >= 0 ? cell[0] : '\0';
    if (f != nullptr) {
        std::fclose(f);
    }
    return over;
}

namespace {

// A blank in the name of a column, "spin 3", is written _ in a line.
bool same_column(const char* column, const char* word) {
    for (; *column != '\0' && (*column == *word || (*column == ' ' && *word == '_')); ++column, ++word) {
    }
    return *column == '\0' && *word == '\0';
}

struct Reader {  // of a file that is a map
    std::FILE* f;
    char text[kMapLine];
    long line;
    Space space;
    int places, axis[kAxes];            // the first columns
    int columns, number[kMapLine / 2];  // the others, and which number of the function each is; -1: none
    int gives;
    cplx* v;
    bool* there;
};
// The first line: the places, and which of the other columns are taken, those that `take` names or all.
bool map_head(Setup& s, const char* about, const char* take, Reader& r) {
    char cell[kMapCell], word[kBodyLen], named[kMaxFill][kBodyLen];
    int wanted = 0;
    bool on[kAxes] = {}, found[kMaxFill] = {};
    for (const char* q = take; (q = piece(q, ",", word)) != nullptr; ++wanted) {
        if (wanted == kMaxFill) {
            return wrong(s, about, "too many columns");
        }
        std::memcpy(named[wanted], word, sizeof word);
    }
    if (!map_line(r.f, r.text, r.line) || std::strchr(r.text, '\n') == nullptr) {
        return wrong(s, about, "the first line of the file names its columns: x1,x2,NAME");
    }
    for (const char* q = r.text; (q = cell_of(q, cell)) != nullptr;) {
        const int d = r.columns == 0 ? axis_in(cell) : -1;
        if (d >= 0) {
            const Space space = cell[0] == 'k' ? kK : kR;
            if (on[d] || s.box.n[d] < 2 || (r.places > 0 && space != r.space)) {
                return wrong(s, about, "the places of the file are not over the axes of this problem: ", cell);
            }
            r.space = space, on[d] = true, r.axis[r.places++] = d;
            continue;
        }
        int& number = r.number[r.columns++];
        number = wanted == 0 ? r.gives++ : -1;
        for (int k = 0; k < wanted; ++k) {
            if (!found[k] && number < 0 && same_column(cell, named[k])) {
                number = k, found[k] = true, ++r.gives;
            }
        }
    }
    for (int d = 0; d < kAxes; ++d) {
        if (s.box.n[d] > 1 && !on[d]) {
            return wrong(s, about, "the file has no places along an axis of this problem");
        }
    }
    for (int k = 0; k < wanted; ++k) {
        if (!found[k]) {
            return wrong(s, about, "the file has no such column: ", named[k]);
        }
    }
    return (r.gives > 0 && r.gives <= kMaxFill) || wrong(s, about, "1 to 16 columns are taken from a file: column=NAME,..");
}
// A line for every point, in any order: each belongs to the point of the grid that is nearest, and no point has two or none. How
// far the places are from the points is told to the reader.
bool map_body(Setup& s, const char* about, Reader& r, long points, double& off) {
    char cell[kMapCell];
    long lines = 0;
    const auto here = [&](const char* reason) {
        std::snprintf(cell, sizeof cell, "%ld", r.line);
        return wrong(s, about, reason, cell);
    };
    for (; map_line(r.f, r.text, r.line); ++lines) {
        const char* q = r.text;
        long at = 0;
        for (int k = 0; k < r.places; ++k) {
            const int d = r.axis[k], n = s.box.n[d];
            cplx z{0.0, 0.0};
            q = cell_of(q, cell);
            if (q == nullptr || !literal(cell, z) || z.im != 0.0) {
                return here("no place where one is wanted in the file, line ");
            }
            const double u = r.space == kR ? (z.re / s.box.L[d] + 0.5) * n : z.re * s.box.L[d] / (2.0 * 3.14159265358979323846);
            const double j = std::round(u), least = r.space == kR ? 0.0 : -0.5 * n;
            if (!(j >= least && j < least + n)) {
                return here("a place outside of the grid of this problem in the file, line ");
            }
            off = std::fmax(off, std::fabs(u - j));
            long stride = 1;
            for (int e = 0; e < d; ++e) {
                stride *= s.box.n[e] > 1 ? s.box.n[e] : 1;
            }
            at += stride * ((static_cast<long>(j) + n) % n);
        }
        if (r.there[at]) {
            return here("a point of the grid is given twice in the file, the second time in line ");
        }
        r.there[at] = true;
        for (int k = 0; k < r.columns; ++k) {
            cplx z{0.0, 0.0};
            q = q != nullptr ? cell_of(q, cell) : nullptr;
            if (q == nullptr || (r.number[k] >= 0 && (!literal(cell, z) || !std::isfinite(z.re) || !std::isfinite(z.im)))) {
                return here("a number is wanted for every column of the file, line ");
            }
            if (r.number[k] >= 0) {
                r.v[r.number[k] * points + at] = z;
            }
        }
        if (*q != '\0') {
            return here("more numbers than there are columns in the file, line ");
        }
    }
    if (std::ferror(r.f) != 0 || lines != points) {
        std::snprintf(cell, sizeof cell, "%ld of %ld", lines, points);
        return wrong(s, about, "the file has not all points of the grid: ", cell);
    }
    return true;
}
// @FILE column=NAME,.. on=ROW,..
bool map_of(Setup& s, const char* name, const char* body, Term& t) {
    char path[kBodyLen], one[kBodyLen], take[kBodyLen] = "", on[kBodyLen] = "";
    const std::size_t length = file_length(body), n = std::strlen(name);
    auto set = [&](const char* key, const char* value) {
        char* const to = same(key, "column") ? take : same(key, "on") ? on : nullptr;
        if (to != nullptr) {
            std::snprintf(to, kBodyLen, "%s", value);
        }
        return to != nullptr || wrong(s, name, "a function that is given point by point has a column= and an on=, and no ", key);
    };
    std::snprintf(path, sizeof path, "%.*s", static_cast<int>(length), body + 1);
    for (const char* q = body + 1 + length; (q = piece(q, " ", one)) != nullptr;) {
        char* const eq = std::strchr(one, '=');
        if (eq == nullptr) {
            return wrong(s, name, "NAME=.. is wanted: ", one);
        }
        *eq = '\0';
        if (!set(one, eq + 1)) {
            return false;
        }
    }
    for (int i = 0; i < s.cfg.n; ++i) {
        const Line& l = s.cfg.line[i];
        if (std::strncmp(l.key, name, n) == 0 && l.key[n] == '.' && !set(l.key + n + 1, l.body)) {
            return false;
        }
    }
    long points = 1;
    for (int d = 0; d < kAxes; ++d) {
        points *= s.box.n[d] > 1 ? s.box.n[d] : 1;
    }
    Reader* const r = static_cast<Reader*>(std::calloc(1, sizeof(Reader)));
    bool ok = (r != nullptr || wrong(s, name, "out of memory")) && (s.maps < kMaxTables || wrong(s, name, "too many files"));
    if (ok) {
        r->f = std::fopen(path, "r");
        ok = r->f != nullptr || wrong(s, name, "cannot open the file ", path);
    }
    ok = ok && map_head(s, name, take, *r);
    if (ok) {
        r->v = static_cast<cplx*>(std::calloc(static_cast<std::size_t>(r->gives * points), sizeof(cplx)));
        r->there = static_cast<bool*>(std::calloc(static_cast<std::size_t>(points), sizeof(bool)));
        ok = (r->v != nullptr && r->there != nullptr) || wrong(s, name, "out of memory");
    }
    double off = 0.0;
    ok = ok && map_body(s, name, *r, points, off);
    if (ok) {
        term_map(t, s.box.p, r->space, r->v, points, r->gives);
        s.map[s.maps++] = {r->v, r->gives * points, off};
        r->v = nullptr;
        ok = on[0] != '\0' ? rows_of(s, name, on, t) : r->gives == 1 || wrong(s, name, "a row is wanted for every column: on=..");
    }
    if (r != nullptr) {
        if (r->f != nullptr) {
            std::fclose(r->f);
        }
        std::free(r->v);
        std::free(r->there);
        std::free(r);
    }
    return ok;
}

// Several numbers, the first of them written out or by name.
bool column_like(const Setup& s, const char* body) {
    char one[kBodyLen];
    cplx z;
    return has_space(body) && piece(body, " ", one) != nullptr
           && (literal(one, z) || (is_name(one) && !same(one, "k") && function_find(one) == nullptr && config_find(s.cfg, one) != nullptr));
}
bool column_of(Setup& s, const char* name, const char* body, cplx column[kMaxD]) {
    char one[kBodyLen];
    int count = 0;
    for (const char* q = body; (q = piece(q, " ", one)) != nullptr; ++count) {
        cplx z;
        if (!number_of(s, name, one, z)) {
            return false;
        }
        if (count < 1 << s.box.p) {
            column[count] = z;
        } else if (z.re != 0.0 || z.im != 0.0) {
            return wrong(s, name, "a column has a number for every component, 2^p of them, and what is beyond is no zero: ", one);
        }
    }
    return count >= 1 << s.box.p || wrong(s, name, "a column has a number for every component, 2^p of them");
}

const Word* word_of(Setup& s, const char* name) {
    for (int i = 0; i < s.words; ++i) {
        if (same(s.word[i].name, name)) {
            return &s.word[i];
        }
    }
    const Line* const l = config_find(s.cfg, name);
    if (l == nullptr || among(kLines, name)) {
        wrong(s, name, "there is no such name");
        return nullptr;
    }
    if (s.depth > 16) {
        wrong(s, name, "names that stand for each other");
        return nullptr;
    }
    ++s.depth;
    Word w{};
    w.name = l->key;
    bool ok = true;
    if (map_over(l->body) != '\0') {
        w.kind = kPoint;
        ok = map_of(s, l->key, l->body, w.term);
    } else if (table_like(l->body)) {
        w.kind = kTable;
        w.law = table_make(s, name, l->body);
        ok = w.law >= 0;
    } else if (literal(l->body, w.number)) {
        w.kind = kNumber;
    } else if (is_name(l->body) && function_find(l->body) == nullptr && config_find(s.cfg, l->body) != nullptr) {
        const Word* const same_as = word_of(s, l->body);
        ok = same_as != nullptr;
        if (ok) {
            w = *same_as;
            w.name = l->key;
        }
    } else if (column_like(s, l->body)) {
        w.kind = kColumn;
        ok = column_of(s, l->key, l->body, w.column);
    } else {
        w.kind = kPoint;
        ok = point_of(s, l->key, l->body, w.term);
    }
    --s.depth;
    if (ok && s.words == kMaxWords) {
        ok = wrong(s, name, "too many names");
    }
    if (!ok) {
        return nullptr;
    }
    s.word[s.words] = w;
    return &s.word[s.words++];
}

// ------------------------------------------------------------- phrases

const Term* part_keep(Setup& s, const char* about, const Term& t) {
    if (s.parts == kMaxParts) {
        wrong(s, about, "too many parts");
        return nullptr;
    }
    s.part[s.parts] = t;
    return &s.part[s.parts++];
}

// O <- O times the sum of `count` products.
bool times(Setup& s, const char* about, Operator& O, int first, const Product* by, int count) {
    const int old = O.n;
    Product all[kMaxTerms];
    int n = 0;
    for (int a = first; a < old; ++a) {
        for (int b = 0; b < count; ++b) {
            if (first + n == kMaxTerms || O.s[a].n + by[b].n > kMaxFactors) {
                return wrong(s, about, "too long: a phrase is up to 16 products of up to 6 names");
            }
            Product& p = all[n++];
            p = O.s[a];
            p.by = p.by * by[b].by;
            for (int k = 0; k < by[b].n; ++k) {
                p.f[p.n++] = by[b].f[k];
            }
        }
    }
    std::memcpy(O.s + first, all, static_cast<std::size_t>(n) * sizeof(Product));
    O.n = first + n;
    return true;
}

// The sum of products that `text` says; H, eps and phi are those of function j (-1: they have no meaning yet), `basis` is
// s.basis (nullptr: it has none).
bool operator_of(Setup& s, const char* about, const char* text, int j, Operator& O) {
    char one[kBodyLen];
    int first = 0;        // of the products that are being multiplied
    bool fresh = true;    // nothing of the product has been read
    double sign = 1.0;
    O = Operator{};
    auto begin = [&]() {
        first = O.n;
        if (O.n == kMaxTerms) {
            return wrong(s, about, "too long: a phrase is up to 16 products of up to 6 names");
        }
        O.s[O.n++] = {{sign, 0.0}, 0, {}};
        return true;
    };
    if (!begin()) {
        return false;
    }
    for (const char* q = text; (q = piece(q, " ", one)) != nullptr;) {
        if (same(one, "+") || same(one, "-")) {
            if (fresh && (O.n != 1 || same(one, "+") || sign < 0.0)) {
                return wrong(s, about, "a name or a number is wanted after a sign");
            }
            sign = same(one, "-") ? -1.0 : 1.0;
            if (fresh) {
                O.s[0].by = {sign, 0.0};
            } else if (!begin()) {
                return false;
            }
            fresh = true;
            continue;
        }
        if (same(one, "/")) {
            cplx z{0.0, 0.0};
            q = piece(q, " ", one);
            if (fresh || q == nullptr || !number_of(s, about, one, z)) {
                return s.why[0] != '\0' ? false : wrong(s, about, "a product is divided by a number that stands behind it: D eps / hbar");
            }
            const double size = norm2(z);
            if (!(size > 0.0) || !std::isfinite(size)) {
                return wrong(s, about, "nothing is divided by this number: ", one);
            }
            for (int k = first; k < O.n; ++k) {
                O.s[k].by = (1.0 / size) * (O.s[k].by * conj(z));
            }
            continue;
        }
        Product by[kMaxTerms];
        int count = 1;
        by[0] = {{1.0, 0.0}, 0, {}};
        const std::size_t length = std::strlen(one);
        const bool adjoint = one[length - 1] == '\'';
        one[length - (adjoint ? 1 : 0)] = '\0';
        if (literal(one, by[0].by)) {
            if (!fresh || adjoint) {
                return wrong(s, about, "a number stands at the beginning of its product, and a sign between spaces: ", one);
            }
        } else if (among("H eps phi", one)) {
            if (j < 0 || adjoint) {
                return wrong(s, about, "this name has no meaning here: ", one);
            }
            count = 0;
            for (int k = 0; k < s.H[j].n; ++k) {
                if (same(one, "H") || (space_of(s.H[j].s[k]) == kK) == same(one, "eps")) {
                    by[count++] = s.H[j].s[k];
                }
            }
        } else {
            const bool basis = same(one, "basis");  // the one the question is being asked in
            if (basis && s.basis == nullptr) {
                return wrong(s, about, "the word `basis` stands in a question, and no line bases = .. says which there are");
            }
            s.reads = s.reads || basis;
            const Word* const w = basis ? s.basis : is_name(one) ? word_of(s, one) : nullptr;
            if (w == nullptr) {
                return s.why[0] != '\0' ? false : wrong(s, about, "neither a number nor a name: ", one);
            }
            if (w->kind == kTable) {
                return wrong(s, about, "a law moves a number of a function, it is no operator: ", one);
            }
            if (w->kind == kColumn && (!s.begins || adjoint)) {
                return wrong(s, about, "a column stands at the end of psi = .. and nowhere else: ", one);
            }
            if (w->kind == kNumber) {
                by[0].by = adjoint ? conj(w->number) : w->number;
            } else {
                Term t = w->term;
                t.adjoint = adjoint;
                by[0].n = 1;
                by[0].f[0] = adjoint ? part_keep(s, about, t) : &w->term;
                if (by[0].f[0] == nullptr) {
                    return false;
                }
            }
        }
        if (!times(s, about, O, first, by, count)) {
            return false;
        }
        fresh = false;
    }
    return !fresh || wrong(s, about, "a name or a number is wanted at the end");
}

// The functions on the two sides of <i| O |j>, or function 0 on both if O stands alone; `inside` is O.
bool sides_of(Setup& s, const Line& l, int at[2], char inside[kBodyLen]) {
    at[0] = at[1] = 0;
    std::snprintf(inside, kBodyLen, "%s", l.body);
    if (l.body[0] != '<') {
        return true;
    }
    const char *const a = std::strchr(l.body, '|'), *const b = std::strrchr(l.body, '|');
    const std::size_t n = std::strlen(l.body);
    if (a == nullptr || b == a || l.body[n - 1] != '>') {
        return wrong(s, l.key, "written <1| O |0>, with the numbers of two functions");
    }
    const char *const from[2] = {l.body + 1, b + 1}, *const to[2] = {a, l.body + n - 1};
    for (int k = 0; k < 2; ++k) {
        char who[kBodyLen];
        long number = 0;
        double v = 0.0;
        copy_words(from[k], to[k], who, sizeof who);
        if (!real_of(s, l.key, who, v) || !whole(s, l.key, v, 0, kMaxSet - 1, number)) {
            return false;
        }
        if (number >= s.functions) {
            return wrong(s, l.key, "there is no function of that number");
        }
        at[k] = static_cast<int>(number);
    }
    copy_words(a + 1, b, inside, kBodyLen);
    return true;
}

// The parts of a question, one after another; a part with a * is one for every axis. Those with the word `basis` are counted by
// themselves, and one without it is the same in every basis: `again` it is not asked.
bool parts_of(Setup& s, const Line& l, const int at[2], const char* inside, bool again) {
    const int first = s.sees;
    int count[2] = {};
    bool many[2] = {};
    char text[kBodyLen];
    for (const char* q = inside; (q = piece(q, ",", text)) != nullptr;) {
        const bool axes = std::strchr(text, '*') != nullptr;
        for (int d = 0; d < (axes ? s.axes : 1); ++d) {
            char one[kBodyLen];
            copy_words(text, text + std::strlen(text), one, sizeof one);
            for (char* c = one; *c != '\0'; ++c) {
                *c = *c == '*' ? static_cast<char>('1' + d) : *c;
            }
            if (s.sees == kMaxSees) {
                return wrong(s, l.key, "too many questions");
            }
            Phrase& f = s.see[s.sees];
            f = Phrase{};
            f.i = at[0], f.j = at[1];
            s.reads = false;
            if (!operator_of(s, l.key, one, at[1], f.O)) {
                return false;
            }
            if (again && !s.reads) {
                continue;
            }
            f.name = l.key + 4;
            f.basis = s.reads ? s.basis->name : nullptr;
            f.part = ++count[s.reads ? 1 : 0];
            many[s.reads ? 1 : 0] = axes || f.part > 1;
            ++s.sees;
        }
    }
    for (int k = first; k < s.sees; ++k) {
        s.see[k].part = many[s.see[k].basis != nullptr ? 1 : 0] ? s.see[k].part : 0;
    }
    s.reads = count[1] > 0;
    return true;
}
// One more question to the state, in each of `bases` if it holds the word `basis`.
bool see_of(Setup& s, const Line& l) {
    char one[kBodyLen] = "", inside[kBodyLen];
    int at[2];
    if (!sides_of(s, l, at, inside)) {
        return false;
    }
    const Line* const all = config_find(s.cfg, "bases");
    const char* rest = all != nullptr ? piece(all->body, " ", one) : nullptr;
    bool ok = true, again = false;
    do {
        s.basis = rest != nullptr ? word_of(s, one) : nullptr;
        if (rest != nullptr && (s.basis == nullptr || s.basis->kind != kPoint)) {
            return s.why[0] != '\0' ? false : wrong(s, "bases", "a basis is a function of a point: ", one);
        }
        ok = parts_of(s, l, at, inside, again);
        again = true;
        rest = rest != nullptr ? piece(rest, " ", one) : nullptr;
    } while (ok && s.reads && rest != nullptr);
    s.basis = nullptr;
    return ok;
}

// ------------------------------------------------------------- the problem

// The number of axes: the line `axes`, or as many as `n` has numbers. A line with a * in it is a line for every axis, "x* =
// linear a*=1" is x1 = linear a1=1 and so on, unless the config has that line itself.
bool axes_of(Setup& s, const Config& c, Config& to) {
    char one[kBodyLen];
    s.axes = 0;
    if (const Line* const l = config_find(c, "n")) {
        for (const char* q = l->body; (q = piece(q, " ", one)) != nullptr;) {
            ++s.axes;
        }
    }
    if (const Line* const l = config_find(c, "axes")) {
        cplx z{0.0, 0.0};
        s.axes = literal(l->body, z) ? static_cast<int>(std::fmin(std::fabs(z.re), 99.0)) : 0;
        if (static_cast<double>(s.axes) != z.re) {
            s.axes = 0;
        }
    }
    if (s.axes < 1 || s.axes > kAxes) {
        return wrong(s, "axes", "a run has 1 to 6 axes: axes = 2, or a list for n");
    }
    to.n = 0;
    for (int i = 0; i < c.n; ++i) {
        const Line& l = c.line[i];
        const bool many = std::strchr(l.key, '*') != nullptr;
        const bool see = std::strncmp(l.key, "see ", 4) == 0;  // there a * is a part for every axis: parts_of
        if (!many && !see && std::strchr(l.body, '*') != nullptr) {
            return wrong(s, l.key, "a * in the body, a line for every axis, wants one in the name");
        }
        for (int d = 0; d < (many ? s.axes : 1); ++d) {
            Line now = l;
            for (char* q = now.key; many && *q != '\0'; ++q) {
                *q = *q == '*' ? static_cast<char>('1' + d) : *q;
            }
            for (char* q = now.body; many && *q != '\0'; ++q) {
                *q = *q == '*' ? static_cast<char>('1' + d) : *q;
            }
            if (many && config_find(c, now.key) != nullptr) {
                continue;
            }
            if (to.n == kMaxLines) {
                return wrong(s, l.key, "too many lines");
            }
            to.line[to.n++] = now;
        }
    }
    return true;
}

bool vector_of(Setup& s, const char* key, double* v, int most, int& n) {
    const Line* const l = config_find(s.cfg, key);
    char one[kBodyLen];
    n = 0;
    if (l == nullptr) {
        return wrong(s, key, "this line is missing");
    }
    for (const char* q = l->body; (q = piece(q, " ", one)) != nullptr;) {
        if (n == most) {
            return wrong(s, key, "too many numbers");
        }
        if (!real_of(s, key, one, v[n++])) {
            return false;
        }
    }
    return true;
}
bool box_of(Setup& s) {
    double v[2][kAxes], p = 0.0, hbar = 1.0;
    int count = 0;
    long n = 0;
    if (config_find(s.cfg, "p") == nullptr) {
        return wrong(s, "p", "this line is missing: a function has 2^p components");
    }
    if (!line_number(s, "p", 0.0, p) || !whole(s, "p", p, 0, 4, n) || !line_number(s, "hbar", 1.0, hbar)) {
        return false;
    }
    s.box = Box{{}, {}, static_cast<int>(n), 1, hbar};
    double threads = 1.0;
    if (!line_number(s, "threads", 1.0, threads) || !whole(s, "threads", threads, 1, 1 << 30, n)) {
        return false;
    }
    s.box.threads = static_cast<int>(n);
    const char* const key[2] = {"n", "L"};
    for (int k = 0; k < 2; ++k) {
        if (!vector_of(s, key[k], v[k], kAxes, count)) {
            return false;
        }
        if (count != 1 && count != s.axes) {
            return wrong(s, key[k], "one number for every axis or a list of as many as there are axes is wanted");
        }
        for (int d = 1; count == 1 && d < s.axes; ++d) {
            v[k][d] = v[k][0];
        }
    }
    for (int d = 0; d < s.axes; ++d) {
        if (!whole(s, "n", v[0][d], 1, 1 << 30, n)) {
            return false;
        }
        s.box.n[d] = static_cast<int>(n);
        s.box.L[d] = v[1][d];
    }
    return true;
}
bool time_of(Setup& s) {
    double rows = 1.0, dt = 0.0;
    if (!line_number(s, "span", 0.0, s.span) || !line_number(s, "rows", 1.0, rows) || !line_number(s, "dt", 0.0, dt) || !whole(s, "rows", rows, 1, 1e9, s.rows)) {
        return false;
    }
    if (!(s.span >= 0.0) || !std::isfinite(s.span)) {
        return wrong(s, "span", "a time is not below zero");
    }
    s.steps = 1;
    if (s.span > 0.0) {
        if (!(dt > 0.0)) {
            return wrong(s, "dt", "the step is set by hand: dt = ..");
        }
        const double a_row = std::round(s.span / static_cast<double>(s.rows) / dt);
        if (!(a_row < 1e15)) {
            return wrong(s, "dt", "too many steps");
        }
        s.steps = a_row < 1.0 ? 1 : static_cast<long>(a_row);
    }
    s.dt = s.span / static_cast<double>(s.rows * s.steps);
    return true;
}
bool step_of(Setup& s) {
    if (config_find(s.cfg, "step") == nullptr) {
        return true;
    }
    double v[2 * kMaxStage + 1];
    int n = 0;
    if (!vector_of(s, "step", v, 2 * kMaxStage + 1, n)) {
        return false;
    }
    Table table{};
    table.n = n / 2;
    for (int k = 0; k < n; ++k) {
        (k % 2 == 0 ? table.b[k / 2] : table.a[k / 2]) = v[k];
    }
    const char* const why = n % 2 == 0 ? "written b a b .. b, a local part first and last" : pose_step(*s.core, table);
    return why == nullptr || wrong(s, "step", why);
}
// The equation of every function: its own line H n, or the line H.
bool equation_of(Setup& s) {
    char key[kKeyLen];
    bool done[kMaxSet] = {};
    for (int n = 0; n < s.functions; ++n) {
        std::snprintf(key, sizeof key, "H %d", n);
        const bool own = config_find(s.cfg, key) != nullptr;
        const Line* const l = config_find(s.cfg, own ? key : "H");
        if (l == nullptr) {
            return wrong(s, key, "this function has no equation: H = ..");
        }
        if (done[n]) {
            continue;
        }
        int which[kMaxSet], count = 0;
        for (int m = n; m < s.functions; ++m) {
            std::snprintf(key, sizeof key, "H %d", m);
            if (m == n || (!own && config_find(s.cfg, key) == nullptr)) {
                which[count++] = m;
                done[m] = true;
            }
        }
        for (int m = 0; m < count; ++m) {  // the same function with a longer step
            which[count + m] = s.functions + which[m];
        }
        Operator O;
        if (!operator_of(s, l->key, l->body, -1, O)) {
            return false;
        }
        Operator& H = s.H[n];
        for (int k = 0; k < O.n; ++k) {
            const Product& p = O.s[k];
            if (p.by.re == 0.0 && p.by.im == 0.0) {
                continue;
            }
            const char* const why = pose(*s.core, p, 2 * count, which);
            if (why != nullptr) {
                return wrong(s, l->key, why);
            }
            H.s[H.n++] = p;
        }
        for (int m = 1; m < count; ++m) {
            s.H[which[m]] = H;
        }
    }
    return true;
}
// The word that a factor of a phrase was written as; nullptr: it is an adjoint.
const Word* word_with(const Setup& s, const Term* t) {
    for (int k = 0; k < s.words; ++k) {
        if (&s.word[k].term == t) {
            return &s.word[k];
        }
    }
    return nullptr;
}
// All that is in a state is named: its product begins with a basis and ends with a column, the only one. Returned is that one,
// nullptr with the reason.
const Word* state_column(Setup& s, const char* key, const Product& p) {
    const Line* const bases = config_find(s.cfg, "bases");
    const Word* const first = p.n > 0 ? word_with(s, p.f[0]) : nullptr;
    if (first == nullptr || bases == nullptr || !among(bases->body, first->name)) {
        wrong(s, key, "numbers of what? a product begins with a basis, a name of the line bases = ..: psi = BASIS FUNCTION COLUMN");
        return nullptr;
    }
    for (int k = 0; k < p.n; ++k) {
        const Word* const w = word_with(s, p.f[k]);
        if ((w != nullptr && w->kind == kColumn) != (k == p.n - 1)) {
            wrong(s, key, "which numbers? a product ends with a column, a line of 2^p numbers: psi = BASIS FUNCTION COLUMN");
            return nullptr;
        }
    }
    return word_with(s, p.f[p.n - 1]);
}
bool states_of(Setup& s) {
    char key[kKeyLen];
    for (int n = 0; n < s.functions; ++n) {
        std::snprintf(key, sizeof key, n == 0 ? "psi" : "psi %d", n);
        const Line* const l = config_find(s.cfg, key);
        Operator O;
        if (l == nullptr) {
            return wrong(s, key, "the state at the start is missing: psi = ..");
        }
        s.begins = true;
        const bool read = operator_of(s, l->key, l->body, n, O);
        s.begins = false;
        if (!read) {
            return false;
        }
        for (int k = 0; k < O.n; ++k) {
            const Word* const last = state_column(s, key, O.s[k]);
            if (last == nullptr) {
                return false;
            }
            --O.s[k].n;  // the functions, and what they are put to
            if (!apply(*s.core, n, {k == 0 ? 0.0 : 1.0, 0.0}, {1.0, 0.0}, {1, {O.s[k]}}, last->column, 0.0)) {
                return wrong(s, key, refusal(*s.core));
            }
        }
        const double length = std::sqrt(measure(*s.core, kOne, n, n, 0.0).re);
        if (!(length > 0.0) || !std::isfinite(length)) {
            return wrong(s, key, "this is no state: its length is zero or no number");
        }
        if (!apply(*s.core, n, {1.0 / length, 0.0}, {0.0, 0.0}, kOne, n, 0.0)) {
            return wrong(s, key, refusal(*s.core));
        }
    }
    return true;
}
bool jobs_of(Setup& s) {
    for (int i = 0; i < s.cfg.n; ++i) {
        const Line& l = s.cfg.line[i];
        if (std::strncmp(l.key, "program ", 8) != 0) {
            continue;
        }
        char name[kBodyLen];
        const char* const rest = piece(l.body, " ", name);
        Job j{l.key + 8, program_find(name), {}, 0};
        if (j.program == nullptr || s.jobs == kMaxPrograms) {
            return wrong(s, l.key, j.program == nullptr ? "there is no program of that name: " : "too many programs: ", name);
        }
        const bool ok = pars_of(s, l.key, j.program->par, rest, j.par, [&](const char* key, const char* text) {
            double v = 0.0;
            long n = 0;
            if (!same(key, "of")) {
                return wrong(s, l.key, "there is no such number: ", key);
            }
            if (!real_of(s, l.key, text, v) || !whole(s, l.key, v, 0, kMaxSet - 1, n)) {
                return false;
            }
            j.of = static_cast<int>(n);
            return j.of < s.functions || wrong(s, l.key, "there is no function of that number");
        });
        if (!ok) {
            return false;
        }
        s.job[s.jobs++] = j;
    }
    return true;
}
bool phrases_of(Setup& s) {
    for (int i = 0; i < s.cfg.n; ++i) {
        const Line& l = s.cfg.line[i];
        if (std::strncmp(l.key, "see ", 4) == 0 && !see_of(s, l)) {
            return false;
        }
    }
    return true;
}
// How far a law lies from the curve through every second of its numbers: 10 to 20 times what is wrong with the law itself.
double law_doubt(const Law& l) {
    double *const t = static_cast<double*>(std::malloc(2 * static_cast<std::size_t>(l.n) * sizeof(double))), most = 0.0;
    if (t == nullptr || l.n < 3) {
        std::free(t);
        return 0.0;
    }
    double* const v = t + l.n;
    int n = 0;
    for (int i = 0; i < l.n; i += 2) {
        t[n] = l.t[i], v[n++] = l.v[i];
    }
    if (l.n % 2 == 0) {
        t[n] = l.t[l.n - 1], v[n++] = l.v[l.n - 1];
    }
    const Law half = {0, n, t, v};
    for (int i = 1; i < l.n; i += 2) {
        most = std::fmax(most, std::fabs(law_at(half, l.t[i]) - l.v[i]));
    }
    std::free(t);
    return most;
}
void notes_of(const Setup& s, std::FILE* f) {
    unsigned long long print = kPrintStart;  // of the lines as they were run
    for (int i = 0; i < s.cfg.n; ++i) {
        for (const char* const text : {s.cfg.line[i].key, "=", s.cfg.line[i].body, "\n"}) {
            print = print_on(print, text, std::strlen(text));
        }
    }
    std::fprintf(f, "## fingerprints: the problem %016llx, the kernel and its modules %s\n", print, kPrint);
    std::fprintf(f, "## %d function%s of %d components", s.functions, s.functions == 1 ? "" : "s", 1 << s.box.p);
    for (int d = 0; d < kAxes; ++d) {
        if (s.box.n[d] > 1) {
            std::fprintf(f, ", axis %d: %d points %g apart", d + 1, s.box.n[d], s.box.L[d] / s.box.n[d]);
        }
    }
    std::fprintf(f, "; %.0f MB\n", setup_megabytes(s));
    if (s.span > 0.0) {
        std::fprintf(f, "## dt %.10g, %ld steps, a row every %ld\n", s.dt, s.rows * s.steps, s.steps);
    }
    for (int i = 0; i < s.cfg.n; ++i) {
        const Line& l = s.cfg.line[i];
        bool used = l.known || has_space(l.key) || std::strchr(l.key, '.') != nullptr || among(kNumbers, l.key) || among(kLines, l.key);
        for (int k = 0; k < s.words; ++k) {
            if (same(s.word[k].name, l.key)) {
                used = true;
            }
        }
        if (!used) {
            std::fprintf(f, "## the name `%s` is used nowhere\n", l.key);
        }
    }
    for (int k = 0; k < s.laws; ++k) {
        std::fprintf(f, "## a law of %d numbers from t = %g to %g: the curve through every second one lies within %.2g of it\n", s.law[k].n,
                     s.law[k].t[0], s.law[k].t[s.law[k].n - 1], law_doubt(s.law[k]));
    }
    for (int k = 0; k < s.maps; ++k) {
        std::fprintf(f, "## a function from a file, %ld numbers: its places lie within %.2g spacings of the points of the grid\n", s.map[k].count, s.map[k].off);
    }
}

}  // namespace

bool setup_see(Setup& s, const Config& c, char why[kWhyLen]) {
    const int axes = s.axes, lines = s.cfg.n, words = s.words, sees = s.sees;
    Config* const all = static_cast<Config*>(std::malloc(sizeof(Config)));
    bool ok = all != nullptr || wrong(s, "see", "out of memory");
    ok = ok && axes_of(s, c, *all) && (s.axes == axes || wrong(s, "axes", "the run has another number of them"));
    s.axes = axes;
    for (int i = 0; ok && i < all->n; ++i) {
        if (config_find(s.cfg, all->line[i].key) == nullptr) {
            ok = s.cfg.n < kMaxLines || wrong(s, all->line[i].key, "too many lines");
            if (ok) {
                s.cfg.line[s.cfg.n++] = all->line[i];
            }
        }
    }
    for (int i = lines; ok && i < s.cfg.n; ++i) {
        const Line& l = s.cfg.line[i];
        const bool see = std::strncmp(l.key, "see ", 4) == 0;
        for (int k = 0; see && ok && k < sees; ++k) {
            ok = !same(s.see[k].name, l.key + 4) || wrong(s, l.key, "there is something of that name to be seen already");
        }
        ok = ok && (!see || see_of(s, l));
    }
    if (!ok) {
        s.cfg.n = lines, s.words = words, s.sees = sees;
        std::memcpy(why, s.why, kWhyLen);
        s.why[0] = '\0';
    }
    std::free(all);
    return ok;
}
// The columns that take one number each. Of a matrix that is the unit one any of them gives the number it is multiplied by.
struct Units {
    cplx of[kMaxD][kMaxD];
};
constexpr Units units_make() {
    Units u{};
    for (int a = 0; a < kMaxD; ++a) {
        u.of[a][a].re = 1.0;
    }
    return u;
}
constexpr Units kUnits = units_make();
void psi_given(Setup& s) {
    const Line* const bases = config_find(s.cfg, "bases");
    char one[kBodyLen];
    for (int im = 0; im < 2; ++im) {
        for (int n = 0; n < s.functions; ++n) {
            std::snprintf(s.itself[im][n], sizeof s.itself[im][n], n == 0 ? "%s psi" : "%s psi %d", im == 0 ? "Re" : "Im", n);
            for (const char* q = bases != nullptr ? bases->body : ""; (q = piece(q, " ", one)) != nullptr;) {
                const Word* const w = word_of(s, one);
                if (w == nullptr || w->kind != kPoint || s.parts == kMaxParts) {
                    s.why[0] = '\0';  // a basis that nobody has asked for
                    continue;
                }
                Term back = w->term;
                back.adjoint = true;
                const Term* const reads = part_keep(s, one, back);
                const int numbers = 1 << s.box.p;
                for (int a = 0; a < numbers && s.sees < kMaxSees; ++a) {
                    Phrase& f = s.see[s.sees++];
                    f = Phrase{s.itself[im][n], w->name, numbers > 1 ? a + 1 : 0, kUnits.of[a], n, {1, {{im == 0 ? cplx{1.0, 0.0} : cplx{0.0, -1.0}, 1, {reads}}}}};
                }
            }
        }
    }
}
void setup_given(Setup& s) {
    for (int w = 0; w < s.words; ++w) {
        const Term& t = s.word[w].term;
        bool in = false, taken = s.word[w].kind != kPoint || t.space != kR;
        for (int n = 0; !taken && n < s.functions; ++n) {
            for (int k = 0; k < s.H[n].n; ++k) {
                for (int q = 0; q < s.H[n].s[k].n; ++q) {
                    in = in || s.H[n].s[k].f[q] == &t;
                }
            }
        }
        for (int k = 0; k < s.sees; ++k) {
            taken = taken || same(s.see[k].name, s.word[w].name);
        }
        const int numbers = t.gives;
        for (int part = 0; in && !taken && part < numbers && s.sees < kMaxSees && s.parts < kMaxParts; ++part) {
            Term alone = t;  // the function itself, whatever it stands on: this number of it on the unit row, put to the constant
            alone.rows = numbers;
            for (int q = 0; q < numbers; ++q) {
                alone.row[q] = 0, alone.on[q] = {q == part ? 1.0 : 0.0, 0.0};
            }
            Phrase& f = s.see[s.sees++];
            f = Phrase{};
            f.name = s.word[w].name;
            f.part = numbers > 1 ? part + 1 : 0;
            f.i = f.j = kUnits.of[0];
            f.O = Operator{1, {{{1.0, 0.0}, 1, {part_keep(s, f.name, alone)}}}};
        }
    }
    psi_given(s);
}
double setup_megabytes(const Setup& s) {
    double points = 1.0;
    for (int d = 0; d < kAxes; ++d) {
        points *= s.box.n[d] > 1 ? s.box.n[d] : 1;
    }
    double numbers = points * (1 << s.box.p) * (s.box.set + 2);
    for (int k = 0; k < s.maps; ++k) {
        numbers += static_cast<double>(s.map[k].count);
    }
    return numbers * sizeof(cplx) / 1048576.0;
}

void setup_free(Setup* s) {
    if (s != nullptr) {
        core_free(s->core);
        for (int k = 0; k < s->laws; ++k) {
            std::free(const_cast<double*>(s->law[k].t));
        }
        for (int k = 0; k < s->maps; ++k) {
            std::free(s->map[k].v);
        }
        std::free(s);
    }
}

Setup* setup_make(const Config& c, std::FILE* notes, char why[kWhyLen]) {
    Setup* const s = static_cast<Setup*>(std::calloc(1, sizeof(Setup)));
    if (s == nullptr) {
        std::snprintf(why, kWhyLen, "out of memory");
        return nullptr;
    }
    bool ok = axes_of(*s, c, s->cfg);
    s->functions = 1;
    for (int i = 0; i < c.n; ++i) {  // the functions are those that have a state at the start
        if (std::strncmp(c.line[i].key, "psi ", 4) == 0) {
            const int n = std::atoi(c.line[i].key + 4) + 1;
            s->functions = n > s->functions ? n : s->functions;
        }
    }
    ok = ok && box_of(*s) && time_of(*s) && jobs_of(*s);
    int own = s->functions;
    for (int k = 0; k < s->jobs; ++k) {
        own = s->job[k].program->own > own ? s->job[k].program->own : own;
    }
    if (ok) {
        const char* reason = nullptr;
        s->box.set = s->functions + own;
        s->core = core_make(s->box, &reason);
        ok = s->core != nullptr || wrong(*s, "the box", reason);
    }
    ok = ok && step_of(*s) && equation_of(*s) && states_of(*s) && phrases_of(*s) && kept_look(*s);
    for (int i = 0; ok && i < s->cfg.n; ++i) {  // a number for a function that is not there
        const char *const key = s->cfg.line[i].key, *const dot = std::strchr(key, '.');
        char name[kKeyLen];
        std::snprintf(name, sizeof name, "%.*s", dot == nullptr ? 0 : static_cast<int>(dot - key), key);
        ok = dot == nullptr || config_find(s->cfg, name) != nullptr || wrong(*s, key, "there is no such name: ", name);
    }
    if (!ok) {
        std::memcpy(why, s->why, kWhyLen);
        setup_free(s);
        return nullptr;
    }
    if (notes != nullptr) {
        notes_of(*s, notes);
    }
    return s;
}

}  // namespace kernel
