#pragma once
// The text of a problem, as the window keeps it. The text is the problem and the file: a Config is always read from it, a
// number that is changed is changed in its line, and a file gets it as it stands, remarks and all.

#include "../kernel/shell.hpp"

#include <filesystem>
#include <string>
#include <system_error>

namespace window {

using namespace kernel;

struct Sheet {
    std::string text;
    std::string dir;  // the folder that the files named in it are named from; "" is the present one
};

namespace detail {

// One line of a text: its name, and where its body stands, without the blanks around it and the remark after it.
struct Row {
    std::string key;
    std::size_t begin, end, body, body_end;  // end: of the line, before its line break
};
inline bool row_next(const std::string& t, std::size_t& at, Row& r) {
    if (at >= t.size()) {
        return false;
    }
    const auto blank = [](char c) { return c == ' ' || c == '\t' || c == '\r'; };
    r = Row{"", at, std::min(t.find('\n', at), t.size()), 0, 0};
    at = r.end + 1;
    const std::size_t stop = std::min(t.find('#', r.begin), r.end), eq = std::min(t.find('=', r.begin), stop);
    for (std::size_t i = r.begin; i < eq; ++i) {
        if (!blank(t[i])) {
            r.key += (!r.key.empty() && blank(t[i - 1]) ? " " : "") + std::string(1, t[i]);
        }
    }
    r.key = eq < stop ? r.key : "";
    r.body = eq < stop ? eq + 1 : stop;
    r.body_end = stop;
    while (r.body < r.body_end && blank(t[r.body])) ++r.body;
    while (r.body_end > r.body && blank(t[r.body_end - 1])) --r.body_end;
    return true;
}
inline bool text_read(const std::string& path, std::string& text) {
    std::FILE* const f = std::fopen(path.c_str(), "r");
    if (f == nullptr) {
        return false;
    }
    char some[4096];
    text.clear();
    for (std::size_t n; (n = std::fread(some, 1, sizeof some, f)) > 0;) {
        text.append(some, n);
    }
    const bool ok = std::ferror(f) == 0;  // a directory, for one
    return std::fclose(f) == 0 && ok;
}
inline std::string folder_of(const std::string& path) { return std::filesystem::path(path).parent_path().string(); }
// A file that is named from the folder `from`, named from `to`.
inline std::string named_from(const std::string& name, const std::string& from, const std::string& to) {
    std::error_code trouble;
    if (std::filesystem::path(name).is_absolute()) {
        return name;
    }
    const std::string there = std::filesystem::proximate(std::filesystem::path(from) / name, to.empty() ? "." : to, trouble).string();
    return trouble ? name : there;
}

}  // namespace detail

inline bool sheet_open(Sheet& s, const std::string& path) {
    Sheet fresh;
    fresh.dir = detail::folder_of(path);
    const bool ok = detail::text_read(path, fresh.text);
    s = ok ? fresh : s;
    return ok;
}
inline void sheet_add(Sheet& s, const std::string& line) {
    s.text += (s.text.empty() || s.text.back() == '\n' ? "" : "\n") + line + "\n";
}
// The lines of a file, laid over what stands here.
inline void sheet_use(Sheet& s, const std::string& path) { sheet_add(s, "use = " + detail::named_from(path, "", s.dir)); }
// The line of this name says `body` from now on. It is the last one of the name that counts; its remark stays.
inline void sheet_set(Sheet& s, const std::string& key, const std::string& body) {
    detail::Row r, last{};
    bool there = false;
    for (std::size_t at = 0; detail::row_next(s.text, at, r);) {
        if (r.key == key) {
            last = r, there = true;
        }
    }
    if (there) {
        s.text.replace(last.body, last.body_end - last.body, body);
    } else {
        sheet_add(s, key + " = " + body);
    }
}
// The problem that it is. False with the reason in `why`, and c is then of no use.
inline bool sheet_read(const Sheet& s, Config& c, char why[kWhyLen]) {
    c = Config{};
    int number = 0;
    detail::Row r;
    for (std::size_t at = 0; detail::row_next(s.text, at, r);) {
        char reason[kWhyLen];
        ++number;
        if (!config_line(c, s.text.substr(r.begin, r.end - r.begin).c_str(), s.dir.c_str(), reason)) {
            std::snprintf(why, kWhyLen, "line %d: %.*s", number, kWhyLen - 32, reason);
            return false;
        }
    }
    return true;
}
// Is there a file of that name that says something else?
inline bool sheet_over(const Sheet& s, const std::string& path) {
    std::string there;
    std::error_code trouble;
    return std::filesystem::exists(path, trouble) && !(detail::text_read(path, there) && there == s.text);
}
// Into a file. In another folder the files it names are named from there. The file is whole or as it was.
inline bool sheet_save(Sheet& s, const std::string& path) {
    Sheet moved = s;
    moved.dir = detail::folder_of(path);
    detail::Row r;
    for (std::size_t at = 0; moved.dir != s.dir && detail::row_next(moved.text, at, r);) {
        const bool law = r.body < r.body_end && moved.text[r.body] == '@';
        if (law || r.key == "use") {
            const std::size_t from = r.body + (law ? 1 : 0), whole = r.body_end - from;
            const std::size_t was = law ? file_length(moved.text.substr(r.body, r.body_end - r.body).c_str()) : whole;
            const std::string name = detail::named_from(moved.text.substr(from, was), s.dir, moved.dir);
            moved.text.replace(from, was, name);
            at = at - was + name.size();
        }
    }
    const std::string part = path + ".part";
    std::FILE* const f = std::fopen(part.c_str(), "w");
    if (f == nullptr) {
        return false;
    }
    const bool all = std::fwrite(moved.text.data(), 1, moved.text.size(), f) == moved.text.size();
    std::error_code trouble;
    if (std::fclose(f) != 0 || !all) {
        std::filesystem::remove(part, trouble);
        return false;
    }
    std::filesystem::rename(part, path, trouble);
    s = trouble ? s : moved;
    return !trouble;
}

}  // namespace window
