// A run in a file (keep.hpp).

#include "keep.hpp"
#include "modules_print.hpp"

namespace kernel {

namespace {

constexpr char kFirst[] = "dirac keeps a run here";
constexpr char kDashes[] = "----";
constexpr double kOrder[2] = {1.0 / 3.0, 5.0 * sizeof(long)};  // another machine may have other bytes for the same numbers

const char* path_of(const Setup& s) {
    const Line* const l = config_find(s.cfg, "keep");
    return l != nullptr ? l->body : nullptr;
}
// Line i of the problem, if it is a part of what a run is: how long it goes on and where its numbers go is none.
bool line_of(const Setup& s, int i, char out[kKeyLen + kBodyLen + 8]) {
    const Line& l = s.cfg.line[i];
    std::snprintf(out, kKeyLen + kBodyLen + 8, "%s = %s", l.key, l.body);
    return !among("span rows dt threads series maps keep", l.key);
}
// The numbers of the laws and of the functions that are given point by point, which may stand in files.
unsigned long long laws_of(const Setup& s) {
    unsigned long long print = kPrintStart;
    for (int k = 0; k < s.laws; ++k) {
        print = print_on(print, s.law[k].t, static_cast<std::size_t>(s.law[k].n) * sizeof(double));
        print = print_on(print, s.law[k].v, static_cast<std::size_t>(s.law[k].n) * sizeof(double));
    }
    for (int k = 0; k < s.maps; ++k) {
        print = print_on(print, s.map[k].v, static_cast<std::size_t>(s.map[k].count) * sizeof(cplx));
    }
    return print;
}
struct Closed {  // when it is left
    std::FILE* f;
    ~Closed() {
        if (f != nullptr) {
            std::fclose(f);
        }
    }
};
bool text_line(std::FILE* f, char out[kKeyLen + kBodyLen + 8]) {
    if (std::fgets(out, kKeyLen + kBodyLen + 8, f) == nullptr) {
        return false;
    }
    out[std::strcspn(out, "\n")] = '\0';
    return true;
}
bool other(Setup& s, const char* there, const char* here) {
    std::snprintf(s.why, kWhyLen, "keep: the file holds a run of another problem. There: %.120s. Here: %.120s", there, here);
    return false;
}

}  // namespace

bool kept_look(Setup& s) {
    s.from = -1;
    const char* const path = path_of(s);
    Closed file{path != nullptr ? std::fopen(path, "rb") : nullptr};
    if (file.f == nullptr) {
        return true;
    }
    char there[kKeyLen + kBodyLen + 8] = "", here[kKeyLen + kBodyLen + 8];
    long step = -1, steps = 0;
    double dt = 0.0;
    unsigned long long laws = 0;
    char print[128] = "";
    if (!text_line(file.f, there) || !same(there, kFirst) || !text_line(file.f, there)
        || std::sscanf(there, "step %ld, a row every %ld of %la, laws %llx, kernel %127s", &step, &steps, &dt, &laws, print) != 5) {
        return wrong(s, "keep", "this file holds no run: ", path);
    }
    if (!same(print, kPrint)) {
        std::snprintf(s.note, sizeof s.note, "the run in %.200s was begun by another kernel: its last digits may be others", path);
    }
    int i = 0;
    for (bool more = text_line(file.f, there); more; more = text_line(file.f, there)) {
        while (i < s.cfg.n && !line_of(s, i, here)) {
            ++i;
        }
        const bool end = same(there, kDashes);
        if (end != (i == s.cfg.n) || (!end && !same(there, here))) {
            return other(s, end ? "nothing more" : there, i == s.cfg.n ? "nothing more" : here);
        }
        if (end) {
            break;
        }
        ++i;
    }
    if (laws != laws_of(s)) {
        return other(s, "other numbers in a file that is named", "those that stand in it now");
    }
    // The same step written as another span over other rows is the same but for two roundings.
    if (steps != s.steps || std::fabs(dt - s.dt) > 2.0 * (std::nextafter(dt, INFINITY) - dt)) {
        std::snprintf(there, sizeof there, "a row every %ld steps of %.17g", steps, dt);
        std::snprintf(here, sizeof here, "every %ld of %.17g", s.steps, s.dt);
        return other(s, there, here);
    }
    if (step > s.rows * s.steps) {
        return wrong(s, "keep", "the run in the file has gone further than span");
    }
    s.dt = dt;
    s.from = step;
    return true;
}

bool kept_write(Setup& s, long step, const Piece* piece, int pieces) {
    const char* const path = path_of(s);
    if (path == nullptr) {
        return true;
    }
    char part[kBodyLen + 8], line[kKeyLen + kBodyLen + 8];
    std::snprintf(part, sizeof part, "%s.part", path);
    std::FILE* const f = std::fopen(part, "wb");
    if (f == nullptr) {
        return wrong(s, "keep", "cannot write ", part);
    }
    std::fprintf(f, "%s\nstep %ld, a row every %ld of %a, laws %llx, kernel %s\n", kFirst, step, s.steps, s.dt, laws_of(s), kPrint);
    for (int i = 0; i < s.cfg.n; ++i) {
        if (line_of(s, i, line)) {
            std::fprintf(f, "%s\n", line);
        }
    }
    std::fprintf(f, "%s\n", kDashes);
    bool ok = std::fwrite(kOrder, 1, sizeof kOrder, f) == sizeof kOrder;
    unsigned long long print = print_on(kPrintStart, &step, sizeof step);
    for (int k = 0; ok && k < pieces; ++k) {
        const std::size_t n = static_cast<std::size_t>(piece[k].bytes);
        ok = std::fwrite(piece[k].at, 1, n, f) == n;
        print = print_on(print, piece[k].at, n);
    }
    ok = ok && std::fwrite(&print, 1, sizeof print, f) == sizeof print;
    ok = std::fclose(f) == 0 && ok && std::rename(part, path) == 0;
    if (!ok) {
        std::remove(part);
        return wrong(s, "keep", "cannot write ", path);
    }
    return true;
}

bool kept_read(Setup& s, const Piece* piece, int pieces) {
    const char* const path = path_of(s);
    Closed file{std::fopen(path, "rb")};
    char line[kKeyLen + kBodyLen + 8] = "";
    while (file.f != nullptr && !same(line, kDashes) && text_line(file.f, line)) {
    }
    double order[2] = {0.0, 0.0};
    if (!same(line, kDashes) || std::fread(order, 1, sizeof order, file.f) != sizeof order || std::memcmp(order, kOrder, sizeof order) != 0) {
        return wrong(s, "keep", "the numbers in this file are written as another machine has them, or not at all: ", path);
    }
    unsigned long long print = print_on(kPrintStart, &s.from, sizeof s.from), there = 0;
    bool ok = true;
    for (int k = 0; ok && k < pieces; ++k) {
        const std::size_t n = static_cast<std::size_t>(piece[k].bytes);
        ok = std::fread(piece[k].at, 1, n, file.f) == n;
        print = print_on(print, piece[k].at, n);
    }
    ok = ok && std::fread(&there, 1, sizeof there, file.f) == sizeof there && there == print && std::fgetc(file.f) == EOF;
    return ok || wrong(s, "keep", "this file is damaged: ", path);
}

}  // namespace kernel
