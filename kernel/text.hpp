#pragma once
// Words, numbers and names in lines of text, and how a refusal is written down, for config.cpp, pose.cpp and run.cpp.

#include "shell.hpp"

#include <cstdlib>

namespace kernel {

inline bool is_space(char c) { return c == ' ' || c == '\t' || c == '\r' || c == '\n'; }
inline bool is_name(const char* s) {
    bool ok = (*s >= 'a' && *s <= 'z') || (*s >= 'A' && *s <= 'Z') || *s == '_';
    for (; ok && *s != '\0'; ++s) {
        ok = (*s >= 'a' && *s <= 'z') || (*s >= 'A' && *s <= 'Z') || (*s >= '0' && *s <= '9') || *s == '_' || *s == '*';
    }
    return ok;
}
inline bool same(const char* a, const char* b) { return std::strcmp(a, b) == 0; }
// Is `word` one of the words of `list`?
inline bool among(const char* list, const char* word) {
    const std::size_t n = std::strlen(word);
    for (const char* s = list; *s != '\0';) {
        const std::size_t m = std::strcspn(s, " ");
        if (m == n && std::strncmp(s, word, n) == 0) {
            return true;
        }
        s += m + (s[m] == ' ' ? 1 : 0);
    }
    return false;
}
// Copies [from, to) with one space for every gap and none at the ends. False if there is no room.
inline bool copy_words(const char* from, const char* to, char* out, int room) {
    int n = 0;
    bool gap = false;
    for (; from < to; ++from) {
        if (is_space(*from)) {
            gap = n > 0;
            continue;
        }
        if (n + 2 >= room) {
            return false;
        }
        if (gap) {
            out[n++] = ' ';
        }
        gap = false;
        out[n++] = *from;
    }
    out[n] = '\0';
    return true;
}
// The next piece of `s` up to one of the characters `ends`; nullptr at the end of the text.
inline const char* piece(const char* s, const char* ends, char out[kBodyLen]) {
    s += *s != '\0' && std::strchr(ends, *s) != nullptr ? 1 : 0;
    if (*s == '\0') {
        return nullptr;
    }
    const std::size_t n = std::strcspn(s, ends);
    std::memcpy(out, s, n);
    out[n] = '\0';
    return s + n;
}

// A number as it is written: 1, -0.5, inf, 2i, -i, 1+2i. If it is none, `out` stays as it was.
inline bool literal(const char* s, cplx& out) {
    cplx z{0.0, 0.0};
    for (int part = 0; part < 2; ++part) {
        char* end = nullptr;
        double v = std::strtod(s, &end);
        const char* rest = end;
        if (end == s) {  // i, +i, -i
            v = *s == '-' ? -1.0 : 1.0;
            rest = s + (*s == '-' || *s == '+' ? 1 : 0);
            if (rest[0] != 'i' || rest[1] != '\0') {
                return false;
            }
        }
        if (std::isnan(v)) {
            return false;
        }
        if (rest[0] == 'i' && rest[1] == '\0') {
            z.im = v;
            out = z;
            return true;
        }
        if (part == 1) {
            return false;
        }
        z.re = v;
        if (*rest == '\0') {
            out = z;
            return true;
        }
        if (*rest != '+' && *rest != '-') {
            return false;
        }
        s = rest;
    }
    return false;
}

inline constexpr char kNumbers[] = "axes p hbar span rows dt threads";                            // lines that are one number
inline constexpr char kLines[] = "n L bases step series maps keep H psi";                 // and those that are none
inline constexpr char kNamed[] = "see program";                                      // words that a name follows
inline constexpr char kTaken[] = "eps phi basis k use none inf nan i see program";  // no names

// FNV-1a: a number that tells one text, or one row of bytes, from another.
constexpr unsigned long long kPrintStart = 14695981039346656037ULL;
inline unsigned long long print_on(unsigned long long print, const void* at, std::size_t bytes) {
    const unsigned char* const q = static_cast<const unsigned char*>(at);
    for (std::size_t i = 0; i < bytes; ++i) {
        print = (print ^ q[i]) * 1099511628211ULL;
    }
    return print;
}

inline bool has_space(const char* s) { return std::strchr(s, ' ') != nullptr; }

inline bool wrong(Setup& s, const char* about, const char* reason, const char* what = "") {
    std::snprintf(s.why, kWhyLen, "%s: %s%s", about, reason, what);
    return false;
}

}  // namespace kernel
