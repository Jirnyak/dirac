#pragma once
// Every number that defines a run, described once.
//
// Config holds the values. kParams lists each plain parameter: its name, its
// group, its kind, where it lives in Config, and a line of help. The packet
// envelope and the potential terms are module lines with named parameters
// (tables kEnvelopes and kShapes). The command line, the config file, the help
// text and the window are all driven by these tables, so they cannot disagree.
//
// One grammar everywhere:   name = value [value ...]
//   config file    c = 10                      command line   --c 10
//                  n = 64 32 1                                --n 64 32 1
//                  packet = ring s=0.4 M=1                    --packet ring s=0.4 M=1
//                  pot = gauss V0=-9 w=1                      --pot gauss V0=-9 w=1
// `pot` may be repeated; the terms add up. `#` starts a comment in a file.

#include "core.hpp"
#include "packet.hpp"
#include "potential.hpp"

#include <cstddef>

namespace dirac {

constexpr int kMaxTerms = 16;
constexpr int kTextLen = 256;

struct Config {
    int n[3];
    double L[3];
    Params par;
    Packet packet;
    PotTerm pot[kMaxTerms];
    int npot;
    int stepper;       // 0 split, 1 rk4
    int fd;            // finite-difference order of the rk4 path
    double dt;         // NaN: from `phase`
    double phase;
    long steps;
    long every;
    double filter_tau;
    int filter_passes;
    double filter_at;  // NaN: the mean energy of the state itself
    int probe_axis;    // 0 off, 1 x, 2 y, 3 z
    double probe_lo;
    double probe_hi;
    double origin[3];
    char series[kTextLen];
    char snap[kTextLen];
};

inline Config config_default() {
    Config c{};
    c.n[0] = 1; c.n[1] = 1; c.n[2] = 1024;
    c.L[0] = 1.0; c.L[1] = 1.0; c.L[2] = 80.0;
    c.par = Params{1.0, 1.0, kSpeedOfLightAu};
    c.packet = packet_make("gauss");
    c.stepper = 0;
    c.fd = 6;
    c.dt = std::nan("");
    c.phase = 0.2;
    c.steps = 1000;
    c.every = 100;
    c.filter_tau = 0.0;
    c.filter_passes = 2;
    c.filter_at = std::nan("");
    return c;
}

// ------------------------------------------------------------------- table

enum class ParKind {
    Real,     // one number
    OptReal,  // one number, or the word `auto`
    Int,
    Long,
    Vec3,     // three numbers
    Int3,
    Choice,   // one word out of a fixed list, stored as its index
    Text,     // a file name
};

struct ParDesc {
    const char* name;
    const char* group;
    ParKind kind;
    std::size_t offset;   // of the field in Config
    const char* choices;  // Choice only: words separated by '|'
    const char* help;
};

#define DIRAC_AT(field) offsetof(Config, field)
inline const ParDesc kParams[] = {
    {"n", "grid", ParKind::Int3, DIRAC_AT(n), nullptr, "points per axis: 1 switches the axis off, otherwise a power of two"},
    {"L", "grid", ParKind::Vec3, DIRAC_AT(L), nullptr, "box lengths (periodic)"},
    {"c", "physics", ParKind::Real, DIRAC_AT(par.c), nullptr, "speed of light"},
    {"m", "physics", ParKind::Real, DIRAC_AT(par.m), nullptr, "mass"},
    {"hbar", "physics", ParKind::Real, DIRAC_AT(par.hbar), nullptr, "Planck constant"},
    {"r0", "packet", ParKind::Vec3, DIRAC_AT(packet.r0), nullptr, "centre of the packet"},
    {"k0", "packet", ParKind::Vec3, DIRAC_AT(packet.k0), nullptr, "mean wavevector"},
    {"spin", "packet", ParKind::Vec3, DIRAC_AT(packet.spin), nullptr, "spin direction"},
    {"state", "packet", ParKind::Choice, DIRAC_AT(packet.positive), "naive|positive",
     "naive: lower components empty; positive: no negative-energy part"},
    {"stepper", "time", ParKind::Choice, DIRAC_AT(stepper), "split|rk4", "time integrator"},
    {"fd", "time", ParKind::Int, DIRAC_AT(fd), nullptr, "finite-difference order 2, 4 or 6 (rk4 only)"},
    {"dt", "time", ParKind::OptReal, DIRAC_AT(dt), nullptr, "time step; auto: from phase"},
    {"phase", "time", ParKind::Real, DIRAC_AT(phase), nullptr,
     "radians per step of the fastest phase treated approximately, (2mc^2 + max|V|) dt / hbar"},
    {"steps", "time", ParKind::Long, DIRAC_AT(steps), nullptr, "number of time steps"},
    {"every", "time", ParKind::Long, DIRAC_AT(every), nullptr, "steps between output rows"},
    {"filter_tau", "prepare", ParKind::Real, DIRAC_AT(filter_tau), nullptr,
     "0: off; otherwise first keep the part of the packet within hbar/tau of its mean energy"},
    {"filter_passes", "prepare", ParKind::Int, DIRAC_AT(filter_passes), nullptr, "number of filter passes (8 tau each)"},
    {"filter_at", "prepare", ParKind::OptReal, DIRAC_AT(filter_at), nullptr, "centre of the first pass; auto: own mean energy"},
    {"probe_axis", "detector", ParKind::Choice, DIRAC_AT(probe_axis), "off|x|y|z", "detector slab across this axis"},
    {"probe_lo", "detector", ParKind::Real, DIRAC_AT(probe_lo), nullptr, "the slab is probe_lo <= coordinate < probe_hi"},
    {"probe_hi", "detector", ParKind::Real, DIRAC_AT(probe_hi), nullptr, ""},
    {"origin", "observe", ParKind::Vec3, DIRAC_AT(origin), nullptr, "point about which the orbital momentum is taken"},
    {"series", "output", ParKind::Text, DIRAC_AT(series), nullptr, "time series as CSV (empty: standard output)"},
    {"snap", "output", ParKind::Text, DIRAC_AT(snap), nullptr, "final density, current, spin density and V on the grid (CSV)"},
};
#undef DIRAC_AT
constexpr int kNumParams = static_cast<int>(sizeof(kParams) / sizeof(kParams[0]));

template <class T>
inline T* par_ptr(Config& c, const ParDesc& d) {
    return reinterpret_cast<T*>(reinterpret_cast<char*>(&c) + d.offset);
}
template <class T>
inline const T* par_ptr(const Config& c, const ParDesc& d) {
    return reinterpret_cast<const T*>(reinterpret_cast<const char*>(&c) + d.offset);
}

// ------------------------------------------------------------------ reading

// A number, or one of the letters x, y, z standing for 0, 1, 2.
inline bool parse_number(const char* s, double& out) {
    if ((s[0] == 'x' || s[0] == 'y' || s[0] == 'z') && s[1] == '\0') {
        out = static_cast<double>(s[0] - 'x');
        return true;
    }
    char* end = nullptr;
    out = std::strtod(s, &end);
    return end != s && *end == '\0';
}

inline int choice_index(const char* choices, const char* word) {
    int index = 0;
    const std::size_t len = std::strlen(word);
    for (const char* p = choices; *p != '\0'; ++index) {
        const char* bar = std::strchr(p, '|');
        const std::size_t n = (bar != nullptr) ? static_cast<std::size_t>(bar - p) : std::strlen(p);
        if (n == len && std::strncmp(p, word, n) == 0) {
            return index;
        }
        p += n + (bar != nullptr ? 1 : 0);
    }
    return -1;
}

inline void choice_word(const char* choices, int index, char* out, std::size_t cap) {
    const char* p = choices;
    for (int i = 0; i < index; ++i) {
        p = std::strchr(p, '|') + 1;
    }
    const char* bar = std::strchr(p, '|');
    std::size_t n = (bar != nullptr) ? static_cast<std::size_t>(bar - p) : std::strlen(p);
    if (n >= cap) n = cap - 1;
    std::memcpy(out, p, n);
    out[n] = '\0';
}

// name=value pairs of a module line; `set` stores one pair or refuses it.
template <class Setter>
inline const char* set_pairs(int ntok, const char* const* tok, Setter set) {
    for (int i = 0; i < ntok; ++i) {
        const char* eq = std::strchr(tok[i], '=');
        char key[32];
        double v = 0.0;
        if (eq == nullptr || eq == tok[i] || static_cast<std::size_t>(eq - tok[i]) >= sizeof key
            || !parse_number(eq + 1, v)) {
            return "module parameters are written name=number";
        }
        std::memcpy(key, tok[i], static_cast<std::size_t>(eq - tok[i]));
        key[eq - tok[i]] = '\0';
        if (!set(key, v)) {
            return "this shape has no parameter of that name";
        }
    }
    return nullptr;
}

// Applies one `name = tokens` assignment. Returns nullptr, or what is wrong.
inline const char* config_set(Config& c, const char* name, int ntok, const char* const* tok) {
    if (ntok < 1) {
        return "a value is missing";
    }
    if (std::strcmp(name, "packet") == 0) {
        const double keep_r0[3] = {c.packet.r0[0], c.packet.r0[1], c.packet.r0[2]};
        const double keep_k0[3] = {c.packet.k0[0], c.packet.k0[1], c.packet.k0[2]};
        const double keep_spin[3] = {c.packet.spin[0], c.packet.spin[1], c.packet.spin[2]};
        const int keep_state = c.packet.positive;
        c.packet = packet_make(tok[0]);
        for (int d = 0; d < 3; ++d) {
            c.packet.r0[d] = keep_r0[d];
            c.packet.k0[d] = keep_k0[d];
            c.packet.spin[d] = keep_spin[d];
        }
        c.packet.positive = keep_state;
        return set_pairs(ntok - 1, tok + 1, [&](const char* k, double v) { return packet_set(c.packet, k, v); });
    }
    if (std::strcmp(name, "pot") == 0) {
        if (c.npot == kMaxTerms) {
            return "too many potential terms";
        }
        PotTerm t = pot_term(tok[0]);
        const char* why = set_pairs(ntok - 1, tok + 1, [&](const char* k, double v) { return pot_set(t, k, v); });
        if (why == nullptr) {
            c.pot[c.npot++] = t;
        }
        return why;
    }
    for (int i = 0; i < kNumParams; ++i) {
        const ParDesc& d = kParams[i];
        if (std::strcmp(name, d.name) != 0) {
            continue;
        }
        const int want = (d.kind == ParKind::Vec3 || d.kind == ParKind::Int3) ? 3 : 1;
        if (ntok != want) {
            return want == 3 ? "three values are expected" : "one value is expected";
        }
        double v[3] = {};
        switch (d.kind) {
            case ParKind::Text:
                if (std::strlen(tok[0]) >= static_cast<std::size_t>(kTextLen)) return "the name is too long";
                std::strcpy(par_ptr<char>(c, d), tok[0]);
                return nullptr;
            case ParKind::Choice: {
                const int index = choice_index(d.choices, tok[0]);
                if (index < 0) return "not one of the allowed words";
                *par_ptr<int>(c, d) = index;
                return nullptr;
            }
            case ParKind::OptReal:
                if (std::strcmp(tok[0], "auto") == 0) {
                    *par_ptr<double>(c, d) = std::nan("");
                    return nullptr;
                }
                break;
            default:
                break;
        }
        for (int k = 0; k < want; ++k) {
            if (!parse_number(tok[k], v[k])) return "not a number";
        }
        switch (d.kind) {
            case ParKind::Real:
            case ParKind::OptReal: *par_ptr<double>(c, d) = v[0]; break;
            case ParKind::Int: *par_ptr<int>(c, d) = static_cast<int>(v[0]); break;
            case ParKind::Long: *par_ptr<long>(c, d) = static_cast<long>(v[0]); break;
            case ParKind::Vec3: for (int k = 0; k < 3; ++k) par_ptr<double>(c, d)[k] = v[k]; break;
            case ParKind::Int3: for (int k = 0; k < 3; ++k) par_ptr<int>(c, d)[k] = static_cast<int>(v[k]); break;
            default: break;
        }
        return nullptr;
    }
    return "no such parameter";
}

// What cannot be simulated, in words; nullptr if the values make sense.
inline const char* config_check(const Config& c) {
    if (!(c.par.c > 0.0 && c.par.m > 0.0 && c.par.hbar > 0.0)) return "c, m and hbar must be positive";
    if (!(c.phase > 0.0)) return "phase must be positive";
    if (c.dt <= 0.0) return "dt must be positive (or auto)";
    if (c.fd != 2 && c.fd != 4 && c.fd != 6) return "fd must be 2, 4 or 6";
    if (c.steps < 0 || c.every < 1) return "steps must not be negative and every must be at least 1";
    if (c.filter_tau < 0.0 || c.filter_passes < 1) return "filter_tau must not be negative and filter_passes at least 1";
    if (c.probe_axis != 0 && !(c.probe_lo < c.probe_hi)) return "the detector needs probe_lo < probe_hi";
    return nullptr;
}

// Reads a config file line by line. Stops the program on the first error.
inline void config_read_file(Config& c, const char* path) {
    std::FILE* f = std::fopen(path, "r");
    if (f == nullptr) {
        std::fprintf(stderr, "dirac: cannot open config file %s\n", path);
        std::exit(2);
    }
    char line[1024];
    for (int number = 1; std::fgets(line, sizeof line, f) != nullptr; ++number) {
        char* hash = std::strchr(line, '#');
        if (hash != nullptr) *hash = '\0';
        char* eq = std::strchr(line, '=');
        const char* tok[64];
        int ntok = 0;
        char* name = std::strtok(line, " \t\r\n=");
        if (name == nullptr) {
            continue;  // empty line
        }
        const char* why = (eq == nullptr) ? "expected  name = value" : nullptr;
        if (why == nullptr) {
            // everything after the first '=' is the value; later '=' belong to name=number pairs
            for (char* t = std::strtok(eq + 1, " \t\r\n"); t != nullptr && ntok < 64; t = std::strtok(nullptr, " \t\r\n")) {
                tok[ntok++] = t;
            }
            why = config_set(c, name, ntok, tok);
        }
        if (why != nullptr) {
            std::fprintf(stderr, "dirac: %s line %d (%s): %s\n", path, number, name, why);
            std::exit(2);
        }
    }
    std::fclose(f);
}

// ------------------------------------------------------------------ writing

// The whole configuration in the grammar config_read_file understands, each
// line preceded by `prefix` ("" for a config file, "# " inside a log).
inline void config_write(std::FILE* f, const Config& c, const char* prefix) {
    const char* group = "";
    for (int i = 0; i < kNumParams; ++i) {
        const ParDesc& d = kParams[i];
        if (std::strcmp(group, d.group) != 0) {
            group = d.group;
            if (std::strcmp(group, "time") == 0) {
                // module lines sit between the packet group and the time group
                std::fprintf(f, "%spacket = %s", prefix, c.packet.shape->name);
                for (int k = 0; k < c.packet.shape->npar; ++k) {
                    std::fprintf(f, " %s=%.12g", c.packet.shape->par[k], c.packet.p[k]);
                }
                std::fprintf(f, "\n");
                for (int t = 0; t < c.npot; ++t) {
                    std::fprintf(f, "%spot = %s", prefix, c.pot[t].shape->name);
                    for (int k = 0; k < c.pot[t].shape->npar; ++k) {
                        std::fprintf(f, " %s=%.12g", c.pot[t].shape->par[k], c.pot[t].p[k]);
                    }
                    std::fprintf(f, "\n");
                }
            }
        }
        if (d.kind == ParKind::Text && par_ptr<char>(c, d)[0] == '\0') {
            continue;
        }
        std::fprintf(f, "%s%s =", prefix, d.name);
        switch (d.kind) {
            case ParKind::Real: std::fprintf(f, " %.12g", *par_ptr<double>(c, d)); break;
            case ParKind::OptReal: {
                const double v = *par_ptr<double>(c, d);
                if (std::isnan(v)) std::fprintf(f, " auto");
                else std::fprintf(f, " %.12g", v);
                break;
            }
            case ParKind::Int: std::fprintf(f, " %d", *par_ptr<int>(c, d)); break;
            case ParKind::Long: std::fprintf(f, " %ld", *par_ptr<long>(c, d)); break;
            case ParKind::Vec3: for (int k = 0; k < 3; ++k) std::fprintf(f, " %.12g", par_ptr<double>(c, d)[k]); break;
            case ParKind::Int3: for (int k = 0; k < 3; ++k) std::fprintf(f, " %d", par_ptr<int>(c, d)[k]); break;
            case ParKind::Choice: {
                char word[32];
                choice_word(d.choices, *par_ptr<int>(c, d), word, sizeof word);
                std::fprintf(f, " %s", word);
                break;
            }
            case ParKind::Text: std::fprintf(f, " %s", par_ptr<char>(c, d)); break;
        }
        std::fprintf(f, "\n");
    }
}

// Help text: the table with its defaults, then the two module tables.
inline void config_help(std::FILE* f) {
    std::fprintf(f, "Parameters (group, name, default):\n");
    const Config c = config_default();
    for (int i = 0; i < kNumParams; ++i) {
        const ParDesc& d = kParams[i];
        char value[96] = "";
        switch (d.kind) {
            case ParKind::Real: std::snprintf(value, sizeof value, "%g", *par_ptr<double>(c, d)); break;
            case ParKind::OptReal: std::snprintf(value, sizeof value, "auto"); break;
            case ParKind::Int: std::snprintf(value, sizeof value, "%d", *par_ptr<int>(c, d)); break;
            case ParKind::Long: std::snprintf(value, sizeof value, "%ld", *par_ptr<long>(c, d)); break;
            case ParKind::Vec3:
                std::snprintf(value, sizeof value, "%g %g %g", par_ptr<double>(c, d)[0], par_ptr<double>(c, d)[1], par_ptr<double>(c, d)[2]);
                break;
            case ParKind::Int3:
                std::snprintf(value, sizeof value, "%d %d %d", par_ptr<int>(c, d)[0], par_ptr<int>(c, d)[1], par_ptr<int>(c, d)[2]);
                break;
            case ParKind::Choice: choice_word(d.choices, *par_ptr<int>(c, d), value, sizeof value); break;
            case ParKind::Text: break;
        }
        std::fprintf(f, "  %-9s %-14s %-16s %s%s%s%s\n", d.group, d.name, value, d.help,
                     d.choices != nullptr ? "  (" : "", d.choices != nullptr ? d.choices : "", d.choices != nullptr ? ")" : "");
    }
    std::fprintf(f, "\npacket = SHAPE [name=number ...]     the envelope of the initial packet\n");
    for (int s = 0; s < kNumEnvelopes; ++s) {
        std::fprintf(f, "  %-8s %s\n          ", kEnvelopes[s].name, kEnvelopes[s].what);
        for (int k = 0; k < kEnvelopes[s].npar; ++k) std::fprintf(f, " %s=%g", kEnvelopes[s].par[k], kEnvelopes[s].def[k]);
        std::fprintf(f, "\n");
    }
    std::fprintf(f, "\npot = SHAPE [name=number ...]        a term of the potential; repeat to add terms\n");
    for (int s = 0; s < kNumShapes; ++s) {
        std::fprintf(f, "  %-8s %s\n          ", kShapes[s].name, kShapes[s].what);
        for (int k = 0; k < kShapes[s].npar; ++k) {
            if (std::strcmp(kShapes[s].par[k], "axis") == 0) std::fprintf(f, " axis=%c", "xyz"[static_cast<int>(kShapes[s].def[k])]);
            else std::fprintf(f, " %s=%g", kShapes[s].par[k], kShapes[s].def[k]);
        }
        std::fprintf(f, "\n");
    }
}

}  // namespace dirac
