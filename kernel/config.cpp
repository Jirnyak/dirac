// Lines of text into a config, and the lists of modules (shell.hpp says what the lines mean).

#include "modules.hpp"
#include "text.hpp"

#include <filesystem>

namespace kernel {

namespace {

bool fail(char why[kWhyLen], const char* what, const char* about = "", const char* reason = "") {
    std::snprintf(why, kWhyLen, "%s%s%s", what, about, reason);
    return false;
}

}  // namespace

// ------------------------------------------------------------- a config

const Line* config_find(const Config& c, const char* key) {
    for (int i = 0; i < c.n; ++i) {
        if (same(c.line[i].key, key)) {
            return &c.line[i];
        }
    }
    return nullptr;
}

namespace {

void config_remove(Config& c, int at) {
    for (int i = at; i + 1 < c.n; ++i) {
        c.line[i] = c.line[i + 1];
    }
    --c.n;
}
bool key_ok(const char* key) {
    const char* const gap = std::strchr(key, ' ');
    const char* const dot = std::strchr(key, '.');
    char head[kKeyLen];
    std::snprintf(head, sizeof head, "%s", key);
    if (gap != nullptr) {
        head[gap - key] = '\0';
        char* end = nullptr;
        const long n = std::strtol(gap + 1, &end, 10);
        return among(kNamed, head) ? is_name(gap + 1) : among("H psi", head) && end != gap + 1 && *end == '\0' && n >= 0 && n < kMaxSet;
    }
    if (dot != nullptr) {
        head[dot - key] = '\0';
        return is_name(head) && is_name(dot + 1) && !among(kTaken, head);
    }
    return is_name(key) && !among(kTaken, key);
}
bool config_read_at(Config& c, const char* path, bool from_use, int depth, char why[kWhyLen]);
// Does the body of a function name this number itself: " height=", or " w=" for w and w2?
bool names(const char* body, const char* par) {
    char text[kKeyLen + 2];
    int n = std::snprintf(text, sizeof text, " %s=", par);
    if (std::strstr(body, text) != nullptr) {
        return true;
    }
    if (n < 4 || text[n - 2] < '1' || text[n - 2] > '9') {
        return false;
    }
    std::snprintf(text + n - 2, 2, "=");
    return std::strstr(body, text) != nullptr;
}

bool config_line_at(Config& c, const char* text, const char* dir, bool from_use, int depth, char why[kWhyLen]) {
    const char* const end = text + std::strcspn(text, "#\n");
    const char* const eq = std::strchr(text, '=');
    Line l{};
    l.from_use = from_use;
    if (!copy_words(text, end, l.body, kBodyLen)) {
        return fail(why, "the line is too long; a long law goes into a file: NAME = @file");
    }
    if (l.body[0] == '\0') {
        return true;
    }
    if (eq == nullptr || eq > end) {
        return fail(why, "a line is NAME = BODY: ", l.body);
    }
    if (!copy_words(text, eq, l.key, kKeyLen) || !copy_words(eq + 1, end, l.body, kBodyLen)) {
        return fail(why, "the name is too long");
    }
    if (l.body[0] == '\0') {
        return fail(why, l.key, ": nothing stands after the sign =");
    }
    if (l.body[0] == '@' && l.body[1] != '/' && dir[0] != '\0') {
        char full[kBodyLen];
        if (std::snprintf(full, sizeof full, "@%s/%s", dir, l.body + 1) >= kBodyLen) {
            return fail(why, l.key, ": the name of the file is too long");
        }
        std::memcpy(l.body, full, sizeof full);
    }
    if (same(l.key, "use")) {
        char full[2 * kBodyLen];
        std::snprintf(full, sizeof full, "%s%s%s", l.body[0] == '/' ? "" : dir, l.body[0] == '/' || dir[0] == '\0' ? "" : "/", l.body);
        if (depth == 0) {  // remembered, for whoever writes the config down as it was given
            if (c.n == kMaxLines || std::strlen(full) >= kBodyLen) {
                return fail(why, "too many lines, or too long a name: ", l.body);
            }
            std::memcpy(l.body, full, std::strlen(full) + 1);
            c.line[c.n++] = l;
        }
        return config_read_at(c, full, true, depth + 1, why);
    }
    if (same(l.key, "psi 0")) {
        l.key[3] = '\0';
    }
    if (!key_ok(l.key)) {
        return fail(why, "this is no name for a line: ", l.key);
    }
    const bool gone = same(l.body, "none"), word = !has_space(l.key) && std::strchr(l.key, '.') == nullptr;
    const std::size_t length = std::strlen(l.key);
    int at = -1;
    for (int i = 0; i < c.n; ++i) {
        const char* const key = c.line[i].key;
        const bool itself = same(key, l.key);
        if (itself && !gone) {
            at = i;
        } else if (itself || (word && std::strncmp(key, l.key, length) == 0 && key[length] == '.' && (gone || names(l.body, key + length + 1)))) {
            config_remove(c, i--);
            at -= at > i ? 1 : 0;
        }
    }
    if (gone) {
        return true;
    }
    if (at < 0 && c.n == kMaxLines) {
        return fail(why, "too many lines");
    }
    l.known = from_use || (at >= 0 && c.line[at].known);
    c.line[at < 0 ? c.n++ : at] = l;
    return true;
}
bool config_read_at(Config& c, const char* path, bool from_use, int depth, char why[kWhyLen]) {
    char dir[kBodyLen] = "", text[2 * kBodyLen];
    std::FILE* const f = depth > 8 ? nullptr : std::fopen(path, "r");
    if (f == nullptr) {
        return fail(why, depth > 8 ? "files that use each other: " : "cannot open the file ", path);
    }
    if (const char* const slash = std::strrchr(path, '/')) {
        std::snprintf(dir, sizeof dir, "%.*s", static_cast<int>(slash - path), path);
    }
    bool ok = true;
    int number = 0;
    while (ok && std::fgets(text, sizeof text, f) != nullptr) {
        ++number;
        char reason[kWhyLen];
        ok = std::strchr(text, '\n') != nullptr || std::feof(f) ? config_line_at(c, text, dir, from_use, depth, reason)
                                                                : fail(reason, "the line is too long; a long law goes into a file: NAME = @file");
        if (!ok) {
            std::snprintf(why, kWhyLen, "%s:%d: %.200s", path, number, reason);
        }
    }
    if (ok && std::ferror(f) != 0) {  // a directory, for one
        ok = fail(why, "cannot read the file ", path);
    }
    std::fclose(f);
    return ok;
}

}  // namespace

bool config_line(Config& c, const char* text, const char* dir, char why[kWhyLen]) { return config_line_at(c, text, dir, false, 0, why); }
bool config_read(Config& c, const char* path, char why[kWhyLen]) { return config_read_at(c, path, false, 0, why); }
void config_write(const Config& c, std::FILE* f, const char* before, const char* dir) {
    for (int pass = dir != nullptr ? 0 : 1; pass < 2; ++pass) {  // the files first: what stands beside them wins over them
        for (int i = 0; i < c.n; ++i) {
            const Line& l = c.line[i];
            const bool use = same(l.key, "use"), law = l.body[0] == '@';
            if (use != (pass == 0) || (dir != nullptr && l.from_use)) {
                continue;
            }
            if ((use || law) && dir != nullptr && dir[0] != '\0') {  // a file is named from the folder of whoever names it
                std::fprintf(f, "%s%s = %s%s\n", before, l.key, law ? "@" : "", std::filesystem::proximate(l.body + (law ? 1 : 0), dir).string().c_str());
            } else {
                std::fprintf(f, "%s%s = %s\n", before, l.key, l.body);
            }
        }
    }
}

// ------------------------------------------------------------- modules

const Function* function_find(const char* name) {
    for (const Function* f : kFunctions) {
        if (same(f->name, name)) {
            return f;
        }
    }
    return nullptr;
}
const Program* program_find(const char* name) {
    for (const Program* p : kPrograms) {
        if (same(p->name, name)) {
            return p;
        }
    }
    return nullptr;
}
void modules_write(std::FILE* f) {
    std::fprintf(f, "functions of a point (kernel/functions/), the numbers without a value have to be given:\n");
    for (const Function* m : kFunctions) {
        std::fprintf(f, "  %-22s %s%s%s\n", m->name, m->par, m->rows[0] != '\0' ? "   on rows " : "", m->rows);
    }
    std::fprintf(f, "programs (kernel/programs/):\n");
    for (const Program* p : kPrograms) {
        std::fprintf(f, "  %-22s %s\n", p->name, p->par);
    }
}
bool par_at(const char* list, int k, char name[kKeyLen], char preset[kKeyLen]) {
    char one[kBodyLen];
    int count = 1;  // of the names that the word stands for
    for (const char* s = list; k >= 0; k -= count) {
        s = piece(s, " ", one);
        if (s == nullptr) {
            return false;
        }
        count = words(one);
        if (k < count) {
            break;
        }
    }
    if (char* const axis = std::strchr(one, '*')) {
        *axis = static_cast<char>('1' + k);
    }
    const std::size_t n = std::strcspn(one, "=");
    std::snprintf(name, kKeyLen, "%.*s", static_cast<int>(n), one);
    std::snprintf(preset, kKeyLen, "%s", one[n] == '=' ? one + n + 1 : "");
    return true;
}

}  // namespace kernel
