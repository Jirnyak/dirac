#pragma once
// Every number that defines a run, described once.
//
// Config holds the values. kParams lists each plain parameter: its name, its
// group, its kind, where it lives in Config, and a line of help. The packet
// envelope and the potential terms are module lines with named parameters (the
// lists kEnvelopes and kShapes, packets.hpp and potentials.hpp). The command
// line, the config file, the help text and the window are all driven by these
// tables, so they cannot disagree.
//
// One grammar everywhere:   name = value [value ...]
//   config file    c = 10                      command line   --c 10
//                  n = 64 32 1                                --n 64 32 1
//                  spinor = 1 i 0 0                           --spinor 1 i 0 0
//                  packet = ring w=0.4 M=1                    --packet ring w=0.4 M=1
//                  plus = gauss wz=1                          --plus gauss wz=1
//                  pot = gauss height=-9 w=1                  --pot gauss height=-9 w=1
//                  vary = s0 line rate=-1                     --vary s0 line rate=-1
//                  absorb = slab height=3 s0=30 len=8         --absorb slab height=3 s0=30 len=8
// `pot` may be repeated; the terms add up, and `pot = none` forgets those given
// so far. `pot` adds a term to the electrostatic potential V; `scalar` and
// `absorb` add one to the other parts of the local term (the list kParts,
// potential.hpp), each with its own `none`.
// `vary` makes a parameter of the term above it follow a law of time
// (the list kLaws, laws.hpp); it may be repeated, and `vary = none` forgets the
// laws of that term. `plus` adds a packet: the initial wave function is the sum of the
// packets, and the packet lines that follow (packet, r0, k0, spinor, basis)
// describe the new one; `plus = none` keeps the first packet only. `#` starts
// a comment in a file.
//
// Nothing in this file stops the program: a value that cannot be accepted is
// answered with the reason, and the caller decides what to do with it.

#include "core.hpp"
#include "laws.hpp"
#include "packets.hpp"
#include "potentials.hpp"

#include <cfloat>
#include <climits>
#include <cstddef>

namespace dirac {

constexpr int kMaxTerms = 16;
constexpr int kMaxPackets = 8;
constexpr int kTextLen = 256;

struct Config {
    int n[3];
    double L[3];
    Params par;
    Packet packet[kMaxPackets];  // the initial wave function is their sum
    int npacket;                 // at least one; the lines of a packet describe the last
    PotTerm pot[kMaxTerms];
    int npot;
    double span;       // total time of the run
    long rows;         // output rows after the first one
    double dt;         // NaN: from `phase`
    double phase;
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
    c.packet[0] = packet_of(&kEnvelopes[0]);
    c.npacket = 1;
    c.span = 20.0;
    c.rows = 100;
    c.dt = std::nan("");
    c.phase = 0.2;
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
    Spinor,   // four complex numbers
    Text,     // a file name
};

// Which of the words of `choices`, separated by '|', `word` is; -1 if none.
constexpr int choice_index(const char* choices, const char* word) {
    int index = 0;
    for (const char* p = choices; *p != '\0'; ++index) {
        const char* w = word;
        while (*p != '\0' && *p != '|' && *p == *w) {
            ++p;
            ++w;
        }
        if ((*p == '\0' || *p == '|') && *w == '\0') {
            return index;
        }
        while (*p != '\0' && *p != '|') {
            ++p;
        }
        if (*p == '|') {
            ++p;
        }
    }
    return -1;
}

// The words of the parameters that are a choice. A choice is stored as the
// place of its word, and the code names those places (kDirac, kEnergy, the
// axis of the detector plus one): the compiler holds the two together.
inline constexpr char kEquationWords[] = "dirac|schroedinger";
inline constexpr char kBasisWords[] = "components|energy";
inline constexpr char kProbeAxisWords[] = "off|x|y|z";
static_assert(choice_index(kEquationWords, "dirac") == kDirac && choice_index(kEquationWords, "schroedinger") == kSchroedinger,
              "the words of `equation` stand in the order of kDirac, kSchroedinger");
static_assert(choice_index(kBasisWords, "components") == kComponents && choice_index(kBasisWords, "energy") == kEnergy,
              "the words of `basis` stand in the order of kComponents, kEnergy");
static_assert(choice_index(kProbeAxisWords, "off") == 0 && choice_index(kProbeAxisWords, "x") == 1
              && choice_index(kProbeAxisWords, "y") == 2 && choice_index(kProbeAxisWords, "z") == 3,
              "probe_axis is 0 for no detector and otherwise the axis plus one");

struct ParDesc {
    const char* name;
    const char* group;
    ParKind kind;
    std::size_t offset;   // of the field in Config (kParams) or in Packet (kPacketParams)
    const char* choices;  // Choice only: words separated by '|'
    const char* help;
};

#define DIRAC_AT(field) offsetof(Config, field)
inline const ParDesc kParams[] = {
    {"n", "grid", ParKind::Int3, DIRAC_AT(n), nullptr, "points per axis: 1 switches the axis off, otherwise a power of two"},
    {"L", "grid", ParKind::Vec3, DIRAC_AT(L), nullptr, "box lengths (periodic)"},
    {"equation", "physics", ParKind::Choice, DIRAC_AT(par.equation), kEquationWords,
     "equation of motion: its kinetic operator; grid, potential and initial wave function are shared"},
    {"c", "physics", ParKind::Real, DIRAC_AT(par.c), nullptr, "speed of light"},
    {"m", "physics", ParKind::Real, DIRAC_AT(par.m), nullptr, "mass"},
    {"hbar", "physics", ParKind::Real, DIRAC_AT(par.hbar), nullptr, "Planck constant"},
    {"span", "time", ParKind::Real, DIRAC_AT(span), nullptr, "total time of the run (0: prepare the state, write one row)"},
    {"rows", "time", ParKind::Long, DIRAC_AT(rows), nullptr, "output rows after the first, equally spaced in time"},
    {"dt", "time", ParKind::OptReal, DIRAC_AT(dt), nullptr,
     "largest time step, shortened so that a whole number fits between rows; auto: from phase"},
    {"phase", "time", ParKind::Real, DIRAC_AT(phase), nullptr,
     "radians per step of the fastest phase treated approximately, (2mc^2 + max|V|) dt / hbar"},
    {"filter_tau", "prepare", ParKind::Real, DIRAC_AT(filter_tau), nullptr,
     "0: off; otherwise first keep the part of the packet within hbar/tau of its mean energy"},
    {"filter_passes", "prepare", ParKind::Int, DIRAC_AT(filter_passes), nullptr, "number of filter passes (8 tau each)"},
    {"filter_at", "prepare", ParKind::OptReal, DIRAC_AT(filter_at), nullptr, "centre of the first pass; auto: own mean energy"},
    {"probe_axis", "detector", ParKind::Choice, DIRAC_AT(probe_axis), kProbeAxisWords, "detector slab across this axis"},
    {"probe_lo", "detector", ParKind::Real, DIRAC_AT(probe_lo), nullptr, "the slab is probe_lo <= coordinate < probe_hi"},
    {"probe_hi", "detector", ParKind::Real, DIRAC_AT(probe_hi), nullptr, ""},
    {"origin", "observe", ParKind::Vec3, DIRAC_AT(origin), nullptr, "point about which the orbital momentum is taken"},
    {"series", "output", ParKind::Text, DIRAC_AT(series), nullptr, "time series as CSV (empty: standard output)"},
    {"snap", "output", ParKind::Text, DIRAC_AT(snap), nullptr,
     "every field of the final state on the grid: densities, current, spin density, the local term (CSV)"},
};
#undef DIRAC_AT
constexpr int kNumParams = static_cast<int>(sizeof(kParams) / sizeof(kParams[0]));

// The parameters of one packet (the shape and its numbers come with the line
// `packet = SHAPE ...`). They describe the last packet given: the first one,
// until a line `plus` adds another.
#define DIRAC_PK(field) offsetof(Packet, field)
inline const ParDesc kPacketParams[] = {
    {"r0", "packet", ParKind::Vec3, DIRAC_PK(r0), nullptr, "centre of the packet"},
    {"k0", "packet", ParKind::Vec3, DIRAC_PK(k0), nullptr,
     "mean wavevector: the packet carries the momentum hbar k0 and moves with the group velocity"},
    {"spinor", "packet", ParKind::Spinor, DIRAC_PK(spinor), nullptr,
     "the four amplitudes w1 w2 w3 w4 of the packet f(r) w, complex (1, -0.5, i, 1+2i). Psi is normalised: "
     "a factor common to all packets does not matter; between packets |w|^2 is the weight, the phase of w the phase"},
    {"basis", "packet", ParKind::Choice, DIRAC_PK(basis), kBasisWords,
     "what they are amplitudes of. components: psi1..psi4 themselves; "
     "energy: the free solutions, E>0 spin up, down, then E<0 up, down"},
};
#undef DIRAC_PK
constexpr int kNumPacketParams = static_cast<int>(sizeof(kPacketParams) / sizeof(kPacketParams[0]));

// The field that d describes in the record at `base` (a Config for kParams, a
// Packet for kPacketParams).
template <class T>
inline T* par_ptr(void* base, const ParDesc& d) {
    return reinterpret_cast<T*>(static_cast<char*>(base) + d.offset);
}
template <class T>
inline const T* par_ptr(const void* base, const ParDesc& d) {
    return reinterpret_cast<const T*>(static_cast<const char*>(base) + d.offset);
}

// ------------------------------------------------------------------ reading

// A number: finite, so the words inf and nan are not numbers here.
inline bool parse_number(const char* s, double& out) {
    char* end = nullptr;
    out = std::strtod(s, &end);
    return end != s && *end == '\0' && std::isfinite(out);
}

// The value of the parameter `name` of a module line. A parameter called `axis`
// is an axis of the box and may be written as its letter, x, y or z, standing
// for 0, 1, 2 (module_par_format writes it so); every other value is a number.
inline bool parse_module_par(const char* name, const char* s, double& out) {
    if (std::strcmp(name, "axis") == 0 && (s[0] == 'x' || s[0] == 'y' || s[0] == 'z') && s[1] == '\0') {
        out = static_cast<double>(s[0] - 'x');
        return true;
    }
    return parse_number(s, out);
}

// A complex number: a, bi or a+bi, where a and b are numbers and a bare i
// stands for 1i (1, -0.5, i, -i, 2i, 1+2i, 0.5-i).
inline bool parse_complex(const char* s, cplx& out) {
    char* end = nullptr;
    double first = std::strtod(s, &end);
    if (end == s) {  // no number in front: +i, -i or i
        first = (*s == '-') ? -1.0 : 1.0;
        end = const_cast<char*>(s) + ((*s == '-' || *s == '+') ? 1 : 0);
        if (*end != 'i') return false;
    }
    if (*end == '\0') {
        out = cplx{first, 0.0};
        return std::isfinite(first);
    }
    if (end[0] == 'i' && end[1] == '\0') {
        out = cplx{0.0, first};
        return std::isfinite(first);
    }
    if (*end != '+' && *end != '-') {
        return false;
    }
    const char* rest = end;  // the imaginary part with its sign
    double second = std::strtod(rest, &end);
    if (end == rest) {
        second = (*rest == '-') ? -1.0 : 1.0;
        end = const_cast<char*>(rest) + 1;
    }
    out = cplx{first, second};
    return end[0] == 'i' && end[1] == '\0' && std::isfinite(first) && std::isfinite(second);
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

// The name=value pairs of a module line, stored among the values p of a
// module of that form.
inline const char* set_pairs(int ntok, const char* const* tok, const Form& form, double* p) {
    for (int i = 0; i < ntok; ++i) {
        const char* eq = std::strchr(tok[i], '=');
        char key[32];
        double v = 0.0;
        if (eq == nullptr || eq == tok[i] || static_cast<std::size_t>(eq - tok[i]) >= sizeof key) {
            return "module parameters are written name=number";
        }
        std::memcpy(key, tok[i], static_cast<std::size_t>(eq - tok[i]));
        key[eq - tok[i]] = '\0';
        if (!parse_module_par(key, eq + 1, v)) {
            return "module parameters are written name=number";
        }
        if (!form_set(form, p, key, v)) {
            return "there is no parameter of that name";
        }
    }
    return nullptr;
}

// Stores the value `tok` in the field that d describes, in the record at
// `base`. Returns nullptr, or what is wrong (the field is then unchanged).
inline const char* par_set(void* base, const ParDesc& d, int ntok, const char* const* tok) {
    const int want = (d.kind == ParKind::Spinor) ? 4 : (d.kind == ParKind::Vec3 || d.kind == ParKind::Int3) ? 3 : 1;
    if (ntok != want) {
        return want == 4 ? "four values are expected" : want == 3 ? "three values are expected" : "one value is expected";
    }
    double v[3] = {};
    switch (d.kind) {
        case ParKind::Spinor: {
            cplx w[4];
            for (int k = 0; k < 4; ++k) {
                if (!parse_complex(tok[k], w[k])) return "not a complex number (write 1, -0.5, i, 1+2i)";
            }
            for (int k = 0; k < 4; ++k) par_ptr<cplx>(base, d)[k] = w[k];
            return nullptr;
        }
        case ParKind::Text:
            if (std::strlen(tok[0]) >= static_cast<std::size_t>(kTextLen)) return "the name is too long";
            std::strcpy(par_ptr<char>(base, d), tok[0]);
            return nullptr;
        case ParKind::Choice: {
            const int index = choice_index(d.choices, tok[0]);
            if (index < 0) return "not one of the allowed words";
            *par_ptr<int>(base, d) = index;
            return nullptr;
        }
        case ParKind::OptReal:
            if (std::strcmp(tok[0], "auto") == 0) {
                *par_ptr<double>(base, d) = std::nan("");
                return nullptr;
            }
            break;
        default:
            break;
    }
    // a whole number is one a field of its kind holds: an int, or a long up to 2^53
    const bool whole = d.kind == ParKind::Int || d.kind == ParKind::Long || d.kind == ParKind::Int3;
    const double most = (d.kind == ParKind::Long) ? 9007199254740992.0 : static_cast<double>(INT_MAX);
    for (int k = 0; k < want; ++k) {
        if (!parse_number(tok[k], v[k])) return "not a number";
        if (whole && !(v[k] == std::floor(v[k]) && std::fabs(v[k]) <= most)) return "a whole number is expected";
    }
    switch (d.kind) {
        case ParKind::Real:
        case ParKind::OptReal: *par_ptr<double>(base, d) = v[0]; break;
        case ParKind::Int: *par_ptr<int>(base, d) = static_cast<int>(v[0]); break;
        case ParKind::Long: *par_ptr<long>(base, d) = static_cast<long>(v[0]); break;
        case ParKind::Vec3: for (int k = 0; k < 3; ++k) par_ptr<double>(base, d)[k] = v[k]; break;
        case ParKind::Int3: for (int k = 0; k < 3; ++k) par_ptr<int>(base, d)[k] = static_cast<int>(v[k]); break;
        default: break;
    }
    return nullptr;
}

// Applies one `name = tokens` assignment. Returns nullptr, or what is wrong
// (the configuration is then unchanged).
inline const char* config_set(Config& c, const char* name, int ntok, const char* const* tok) {
    if (ntok < 1) {
        return "a value is missing";
    }
    Packet& last = c.packet[c.npacket - 1];  // the packet the packet lines describe
    if (std::strcmp(name, "packet") == 0) {
        const Envelope* shape = module_find(kEnvelopes, tok[0]);
        if (shape == nullptr) {
            return "no packet shape of that name";
        }
        // the shape changes; where the packet is, how it moves and its spinor stay
        Packet pk = last;
        pk.shape = shape;
        form_defaults(shape->form, pk.p);
        const char* why = set_pairs(ntok - 1, tok + 1, shape->form, pk.p);
        if (why == nullptr) {
            last = pk;
        }
        return why;
    }
    if (std::strcmp(name, "plus") == 0) {
        if (std::strcmp(tok[0], "none") == 0) {
            c.npacket = 1;  // forget the packets added so far
            return (ntok == 1) ? nullptr : "`none` takes no parameters";
        }
        if (c.npacket == kMaxPackets) {
            return "too many packets";
        }
        const Envelope* shape = module_find(kEnvelopes, tok[0]);
        if (shape == nullptr) {
            return "no packet shape of that name";
        }
        Packet pk = packet_of(shape);  // at the origin, at rest, positive energy, spin up
        const char* why = set_pairs(ntok - 1, tok + 1, shape->form, pk.p);
        if (why == nullptr) {
            c.packet[c.npacket++] = pk;
        }
        return why;
    }
    for (int part = 0; part < kNumParts; ++part) {  // pot, scalar, absorb: a term of that part
        if (std::strcmp(name, kParts[part].key) != 0) {
            continue;
        }
        if (std::strcmp(tok[0], "none") == 0) {
            // forget the terms of this part given so far, e.g. those of the config file
            int kept = 0;
            for (int t = 0; t < c.npot; ++t) {
                if (c.pot[t].part != part) c.pot[kept++] = c.pot[t];
            }
            c.npot = kept;
            return (ntok == 1) ? nullptr : "`none` takes no parameters";
        }
        if (c.npot == kMaxTerms) {
            return "too many potential terms";
        }
        const PotShape* shape = module_find(kShapes, tok[0]);
        if (shape == nullptr) {
            return "no potential shape of that name";
        }
        PotTerm t = pot_term_of(shape);
        t.part = part;
        const char* why = set_pairs(ntok - 1, tok + 1, shape->form, t.p);
        if (why == nullptr) {
            c.pot[c.npot++] = t;
        }
        return why;
    }
    if (std::strcmp(name, "vary") == 0) {
        if (c.npot == 0) {
            return "there is no potential term above it";
        }
        PotTerm& term = c.pot[c.npot - 1];  // the term the `vary` lines describe
        if (std::strcmp(tok[0], "none") == 0) {
            term.nvary = 0;  // forget the laws given so far
            return (ntok == 1) ? nullptr : "`none` takes no parameters";
        }
        if (ntok < 2) {
            return "expected  vary = PARAMETER LAW [name=number ...]";
        }
        if (term.nvary == kMaxVary) {
            return "too many laws on one term";
        }
        Vary v{};
        v.par = form_par(term.shape->form, tok[0]);
        if (v.par < 0) {
            return "the term above has no parameter of that name";
        }
        v.law = module_find(kLaws, tok[1]);
        if (v.law == nullptr) {
            return "no law of that name";
        }
        form_defaults(v.law->form, v.p);
        const char* why = set_pairs(ntok - 2, tok + 2, v.law->form, v.p);
        if (why == nullptr) {
            term.vary[term.nvary++] = v;
        }
        return why;
    }
    for (int i = 0; i < kNumParams; ++i) {
        if (std::strcmp(name, kParams[i].name) == 0) {
            return par_set(&c, kParams[i], ntok, tok);
        }
    }
    for (int i = 0; i < kNumPacketParams; ++i) {
        if (std::strcmp(name, kPacketParams[i].name) == 0) {
            return par_set(&last, kPacketParams[i], ntok, tok);
        }
    }
    return "no such parameter";
}

// Whether the potential depends on time: a parameter of a term follows a law.
inline bool config_varies(const Config& c) {
    for (int t = 0; t < c.npot; ++t) {
        if (c.pot[t].nvary > 0) return true;
    }
    return false;
}

// Whether the local term has a term of that part.
inline bool config_has_part(const Config& c, int part) {
    for (int t = 0; t < c.npot; ++t) {
        if (c.pot[t].part == part) return true;
    }
    return false;
}

// Whether a run can be made of these values, as far as can be told without
// building it; if not, `why` holds the reason in words.
inline bool config_check(const Config& c, char why[kTextLen]) {
    const char* w = nullptr;
    if (!(c.par.c > 0.0 && c.par.m >= 0.0 && c.par.hbar > 0.0)) w = "c and hbar must be positive, and m not negative";
    else if (c.par.equation == kSchroedinger && c.par.m == 0.0) w = "the Schroedinger equation divides by the mass: m must be positive";
    else if (!(c.span >= 0.0) || c.rows < 1) w = "span must not be negative and rows must be at least 1";
    else if (!(c.phase > 0.0)) w = "phase must be positive";
    else if (c.dt <= 0.0) w = "dt must be positive (or auto)";
    else if (!(c.filter_tau >= 0.0) || c.filter_passes < 1) w = "filter_tau must not be negative and filter_passes at least 1";
    else if (c.filter_tau > 0.0 && config_varies(c)) w = "the energy filter takes a potential that does not change in time";
    else if (c.filter_tau > 0.0 && config_has_part(c, kPartW)) w = "the energy filter takes a potential that absorbs nothing";
    else if (c.probe_axis != 0 && !(c.probe_lo < c.probe_hi)) w = "the detector needs probe_lo < probe_hi";
    else if (c.probe_axis != 0 && c.n[c.probe_axis - 1] == 1) w = "the detector axis is switched off";
    else w = grid_check(c.n, c.L);
    if (w != nullptr) {
        std::snprintf(why, kTextLen, "%s", w);
        return false;
    }
    const Grid g = grid_make(c.n, c.L);
    for (int n = 0; n < c.npacket; ++n) {
        w = packet_check(g, c.par, c.packet[n]);
        if (w != nullptr) {
            std::snprintf(why, kTextLen, "packet %d '%s': %s", n + 1, c.packet[n].shape->form.name, w);
            return false;
        }
    }
    for (int t = 0; t < c.npot; ++t) {
        w = pot_check(g, c.pot[t], 0.0);
        if (w != nullptr) {
            std::snprintf(why, kTextLen, "potential term %d '%s': %s", t + 1, c.pot[t].shape->form.name, w);
            return false;
        }
    }
    why[0] = '\0';
    return true;
}

// Reads a config file line by line into c. False on the first line that cannot
// be accepted; `why` then names the file, the line and the reason.
inline bool config_read_file(Config& c, const char* path, char why[kTextLen]) {
    std::FILE* f = std::fopen(path, "r");
    if (f == nullptr) {
        std::snprintf(why, kTextLen, "cannot open config file %s", path);
        return false;
    }
    char line[1024];
    bool ok = true;
    for (int number = 1; ok && std::fgets(line, sizeof line, f) != nullptr; ++number) {
        char* hash = std::strchr(line, '#');
        if (hash != nullptr) *hash = '\0';
        char* eq = std::strchr(line, '=');
        const char* tok[64];
        int ntok = 0;
        char* name = std::strtok(line, " \t\r\n=");
        if (name == nullptr) {
            continue;  // empty line
        }
        const char* w = (eq == nullptr) ? "expected  name = value" : nullptr;
        if (w == nullptr) {
            // everything after the first '=' is the value; later '=' belong to name=number pairs
            for (char* t = std::strtok(eq + 1, " \t\r\n"); t != nullptr && ntok < 64; t = std::strtok(nullptr, " \t\r\n")) {
                tok[ntok++] = t;
            }
            w = config_set(c, name, ntok, tok);
        }
        if (w != nullptr) {
            std::snprintf(why, kTextLen, "%s line %d (%s): %s", path, number, name, w);
            ok = false;
        }
    }
    std::fclose(f);
    return ok;
}

// ------------------------------------------------------------------ writing

// A number as a configuration is written: the shortest text that reads back as
// the same number, so that a written configuration is the run that was made.
inline int number_format(double v, char* out, std::size_t cap) {
    char best[32] = "";
    int best_len = 0;
    for (int digits = 1; digits <= DBL_DECIMAL_DIG; ++digits) {
        char text[32];
        const int n = std::snprintf(text, sizeof text, "%.*g", digits, v);
        const bool exact = std::strtod(text, nullptr) == v || digits == DBL_DECIMAL_DIG;
        if (exact && (best_len == 0 || n < best_len)) {
            std::memcpy(best, text, sizeof best);
            best_len = n;
        }
    }
    return std::snprintf(out, cap, "%s", best);
}

// A complex number as parse_complex reads it: a, bi or a+bi.
inline int complex_format(cplx z, char* out, std::size_t cap) {
    int n = 0;
    if (z.re != 0.0 || z.im == 0.0) {
        n = number_format(z.re, out, cap);
    }
    if (z.im != 0.0) {
        n += std::snprintf(out + n, cap - static_cast<std::size_t>(n), "%s", (n > 0 && z.im > 0.0) ? "+" : "");
        n += number_format(z.im, out + n, cap - static_cast<std::size_t>(n));
        n += std::snprintf(out + n, cap - static_cast<std::size_t>(n), "i");
    }
    return n;
}

// The value of the field that d describes, in the record at `base`, as it is
// written in a config file.
inline void par_format(const void* base, const ParDesc& d, char* out, std::size_t cap) {
    switch (d.kind) {
        case ParKind::Spinor: {
            std::size_t len = 0;
            for (int k = 0; k < 4 && len + 1 < cap; ++k) {
                if (k > 0) out[len++] = ' ';
                const int n = complex_format(par_ptr<cplx>(base, d)[k], out + len, cap - len);
                len += static_cast<std::size_t>(n > 0 ? n : 0);
            }
            break;
        }
        case ParKind::Real: number_format(*par_ptr<double>(base, d), out, cap); break;
        case ParKind::OptReal: {
            const double v = *par_ptr<double>(base, d);
            if (std::isnan(v)) std::snprintf(out, cap, "auto");
            else number_format(v, out, cap);
            break;
        }
        case ParKind::Int: std::snprintf(out, cap, "%d", *par_ptr<int>(base, d)); break;
        case ParKind::Long: std::snprintf(out, cap, "%ld", *par_ptr<long>(base, d)); break;
        case ParKind::Vec3: {
            std::size_t len = 0;
            for (int k = 0; k < 3 && len + 1 < cap; ++k) {
                if (k > 0) out[len++] = ' ';
                const int n = number_format(par_ptr<double>(base, d)[k], out + len, cap - len);
                len += static_cast<std::size_t>(n > 0 ? n : 0);
            }
            break;
        }
        case ParKind::Int3:
            std::snprintf(out, cap, "%d %d %d", par_ptr<int>(base, d)[0], par_ptr<int>(base, d)[1], par_ptr<int>(base, d)[2]);
            break;
        case ParKind::Choice: choice_word(d.choices, *par_ptr<int>(base, d), out, cap); break;
        case ParKind::Text: std::snprintf(out, cap, "%s", par_ptr<char>(base, d)); break;
    }
}

// One parameter of a module line. A parameter called `axis` is an axis of the
// box and is written as a letter.
inline void module_par_format(const char* name, double value, char* out, std::size_t cap) {
    if (std::strcmp(name, "axis") == 0 && (value == 0.0 || value == 1.0 || value == 2.0)) {
        std::snprintf(out, cap, "%c", "xyz"[static_cast<int>(value)]);
    } else {
        number_format(value, out, cap);
    }
}

// A module line after the `=`: the name (the module's own, or none) and the
// parameters of the form with the values p.
inline void module_write(std::FILE* f, const char* name, const Form& form, const double* p) {
    std::fprintf(f, "%s", name);
    for (int k = 0; k < form.npar; ++k) {
        char value[32];
        module_par_format(form.par[k], p[k], value, sizeof value);
        std::fprintf(f, " %s=%s", form.par[k], value);
    }
    std::fprintf(f, "\n");
}

// The whole configuration in the grammar config_read_file understands, each
// line preceded by `prefix` ("" for a config file, "# " inside a log).
inline void config_write(std::FILE* f, const Config& c, const char* prefix) {
    const char* group = "";
    for (int i = 0; i < kNumParams; ++i) {
        const ParDesc& d = kParams[i];
        if (std::strcmp(group, d.group) != 0) {
            group = d.group;
            if (std::strcmp(group, "time") == 0) {
                // the packets and the terms of the potential sit between the
                // physics group and the time group
                for (int n = 0; n < c.npacket; ++n) {
                    const Packet& pk = c.packet[n];
                    std::fprintf(f, "%s%s = ", prefix, n == 0 ? "packet" : "plus");
                    module_write(f, pk.shape->form.name, pk.shape->form, pk.p);
                    for (int k = 0; k < kNumPacketParams; ++k) {
                        char value[kTextLen];
                        par_format(&pk, kPacketParams[k], value, sizeof value);
                        std::fprintf(f, "%s%s = %s\n", prefix, kPacketParams[k].name, value);
                    }
                }
                for (int t = 0; t < c.npot; ++t) {
                    const PotTerm& term = c.pot[t];
                    std::fprintf(f, "%s%s = ", prefix, kParts[term.part].key);
                    module_write(f, term.shape->form.name, term.shape->form, term.p);
                    for (int k = 0; k < term.nvary; ++k) {
                        const Vary& v = term.vary[k];
                        std::fprintf(f, "%svary = %s ", prefix, term.shape->form.par[v.par]);
                        module_write(f, v.law->form.name, v.law->form, v.p);
                    }
                }
            }
        }
        if (d.kind == ParKind::Text && par_ptr<char>(&c, d)[0] == '\0') {
            continue;
        }
        char value[kTextLen];
        par_format(&c, d, value, sizeof value);
        std::fprintf(f, "%s%s = %s\n", prefix, d.name, value);
    }
}

// The modules of one kind in the help text: name, what it is, its parameters with their defaults.
template <class Module, int N>
inline void help_modules(std::FILE* f, const Module (&list)[N]) {
    for (int s = 0; s < N; ++s) {
        std::fprintf(f, "  %-8s %s\n           ", list[s].form.name, list[s].form.what);
        module_write(f, "", list[s].form, list[s].form.def);
    }
}

// Help text: the table with its defaults, then the modules of each kind.
inline void config_help(std::FILE* f) {
    std::fprintf(f, "Parameters (group, name, default):\n");
    const Config c = config_default();
    auto row = [&](const void* base, const ParDesc& d) {
        char value[kTextLen];
        par_format(base, d, value, sizeof value);
        std::fprintf(f, "  %-9s %-14s %-16s %s%s%s%s\n", d.group, d.name, value, d.help,
                     d.choices != nullptr ? "  (" : "", d.choices != nullptr ? d.choices : "", d.choices != nullptr ? ")" : "");
    };
    for (int i = 0; i < kNumParams; ++i) {
        if (std::strcmp(kParams[i].group, "time") == 0 && std::strcmp(kParams[i - 1].group, "time") != 0) {
            for (int k = 0; k < kNumPacketParams; ++k) {
                row(&c.packet[0], kPacketParams[k]);  // between the physics and the time group
            }
        }
        row(&c, kParams[i]);
    }
    std::fprintf(f, "\npacket = SHAPE [name=number ...]     the envelope of the packet; r0, k0, spinor, basis place it\n"
                    "plus = SHAPE [name=number ...]       adds a packet: the initial wave function is the sum of the\n"
                    "                                     packets, normalised; the packet lines that follow describe\n"
                    "                                     the new one. `plus = none` keeps the first packet only\n");
    help_modules(f, kEnvelopes);
    std::fprintf(f, "\npot = SHAPE [name=number ...]        a term of the potential; repeat to add terms,\n"
                    "                                     `pot = none` forgets the terms given so far\n");
    std::fprintf(f, "The local term is V + beta S - i W; a term goes to the part its line names\n"
                    "(`scalar = SHAPE ...` and so on, each with its own `none`):\n");
    for (int k = 0; k < kNumParts; ++k) {
        std::fprintf(f, "  %-8s %-3s %s\n", kParts[k].key, kParts[k].symbol, kParts[k].what);
    }
    std::fprintf(f, "The shapes:\n");
    help_modules(f, kShapes);
    std::fprintf(f, "\nvary = PARAMETER LAW [name=number ...]  the parameter of the term above follows a law of time:\n"
                    "                                     its value at time t is the number given plus the law;\n"
                    "                                     repeat to add laws, `vary = none` forgets those of the term\n");
    help_modules(f, kLaws);
}

}  // namespace dirac
