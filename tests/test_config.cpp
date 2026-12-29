// The text of a problem, as the window keeps it (window/sheet.hpp): read, changed in one line and saved into another folder
// it is the same problem, and nothing of what was written is lost. For every config named on the command line.

#include "../window/sheet.hpp"

#include <algorithm>
#include <cstdio>
#include <cstring>

using namespace window;

namespace {

// Every line there is; files by their full names.
std::string lines(const Config& c) {
    std::string all;
    for (int i = 0; i < c.n; ++i) {
        const Line& l = c.line[i];
        const bool law = l.body[0] == '@';
        all += std::string(l.key) + " = " + (law ? std::filesystem::weakly_canonical(std::string(l.body + 1, file_length(l.body))).string() + (l.body + 1 + file_length(l.body)) : l.body) + "\n";
    }
    return all;
}
// One line is changed and nothing beside it: the last of its name, which is the one that counts, and its remark stays.
bool one_line() {
    Sheet s{"# of the hill\nhill = gauss w=1   # low\n\n  hill  =  gauss w=2\t# high\nhill.x = 3", ""};
    sheet_set(s, "hill", "gauss w=5");
    sheet_set(s, "hill.x", "4");
    sheet_set(s, "see it", "hill");
    const bool ok = s.text == "# of the hill\nhill = gauss w=1   # low\n\n  hill  =  gauss w=5\t# high\nhill.x = 4\nsee it = hill\n";
    std::printf("%s one line is changed and nothing beside it\n", ok ? "ok  " : "FAIL");
    return ok;
}
bool same_problem(const std::string& path) {
    static Config file, changed, text, saved;
    char why[kWhyLen] = "";
    file = Config{};
    Sheet s;
    bool ok = config_read(file, path.c_str(), why) && sheet_open(s, path) && sheet_read(s, text, why) && lines(text) == lines(file);
    const std::string before = s.text, there = "saved/there/" + path.substr(path.find_last_of('/') + 1);

    // a line that is there and one that is not: only the one is another, and the other comes at the end
    const Line* const n = config_find(file, "rows");
    changed = file;
    ok = ok && config_line(changed, "rows = 7", "", why) && config_line(changed, "a_law = @a_law", s.dir.c_str(), why) && config_line(changed, "a_map = @a map  column=b on=S", s.dir.c_str(), why);
    sheet_set(s, "rows", "7");
    sheet_set(s, "a_law", "@a_law");
    sheet_set(s, "a_map", "@a map  column=b on=S");
    std::string was = before;
    if (n != nullptr && !n->from_use) {
        const std::size_t at = was.find("\nrows") + 1, body = was.find_first_not_of(" =", at + 4);
        was.replace(body, std::strlen(n->body), "7");
    } else {
        was += "rows = 7\n";
    }
    ok = ok && s.text == was + "a_law = @a_law\na_map = @a map  column=b on=S\n" && sheet_read(s, text, why) && lines(text) == lines(changed);

    // into another folder, where the files it names are as far as they are; over itself it is no other file
    std::filesystem::remove(there);
    ok = ok && !sheet_over(s, there) && sheet_save(s, there) && !sheet_over(s, there) && sheet_read(s, text, why) && lines(text) == lines(changed);
    saved = Config{};
    ok = ok && config_read(saved, there.c_str(), why) && lines(saved) == lines(changed);
    sheet_set(s, "rows", "8");
    ok = ok && sheet_over(s, there) && std::count(before.begin(), before.end(), '#') == std::count(s.text.begin(), s.text.end(), '#');
    std::printf("%s %s %s\n", ok ? "ok  " : "FAIL", path.c_str(), why);
    return ok;
}

}  // namespace

int main(int argc, char** argv) {
    std::filesystem::create_directories("saved/there");
    int failed = argc > 1 && one_line() ? 0 : 1;
    for (int i = 1; i < argc; ++i) {
        failed += same_problem(std::filesystem::proximate(argv[i]).string()) ? 0 : 1;
    }
    return failed == 0 ? 0 : 1;
}
