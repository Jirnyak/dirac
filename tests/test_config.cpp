// A config that is written down as it was given is the same problem for whoever reads it, from the folder it was put into.
// What the window does when it opens a file, takes a change of its text and saves it, for every config named on the
// command line; they are named from the present folder, and saved into another one.

#include "../kernel/shell.hpp"

#include <algorithm>
#include <cstdio>
#include <cstring>
#include <filesystem>
#include <string>

using namespace kernel;

namespace {

// Every line there is, in an order of its own; files by their full names.
std::string lines(const Config& c) {
    static std::string all[kMaxLines];
    int n = 0;
    for (int i = 0; i < c.n; ++i) {
        const Line& l = c.line[i];
        const bool law = l.body[0] == '@', use = std::strcmp(l.key, "use") == 0;
        all[n++] = std::string(l.key) + " = " + (law || use ? std::filesystem::weakly_canonical(l.body + (law ? 1 : 0)).string() : l.body) + "\n";
    }
    std::sort(all, all + n);
    std::string text;
    for (int i = 0; i < n; ++i) {
        text += all[i];
    }
    return text;
}
bool save(const Config& c, const std::string& path, const char* dir) {
    std::FILE* const f = std::fopen(path.c_str(), "w");
    if (f == nullptr) {
        return false;
    }
    config_write(c, f, "", dir);
    return std::fclose(f) == 0;
}
bool same_problem(const std::string& path, const std::string& dir) {
    static Config given, text, saved;
    given = text = saved = Config{};
    char why[kWhyLen] = "";
    const std::string beside = path.substr(path.find_last_of('/') + 1) + ".text", there = dir + "/" + beside;
    const bool ok = config_read(given, path.c_str(), why) && config_line(given, "a_law = @a_law", "", why) && save(given, beside, "")
                    && config_read(text, beside.c_str(), why) && save(text, there, dir.c_str()) && config_read(saved, there.c_str(), why);
    const bool same = ok && lines(given) == lines(text) && lines(given) == lines(saved);
    std::printf("%s %s %s\n", same ? "ok  " : "FAIL", path.c_str(), why);
    return same;
}

}  // namespace

int main(int argc, char** argv) {
    std::filesystem::create_directories("saved/there");
    int failed = argc < 2 ? 1 : 0;
    for (int i = 1; i < argc; ++i) {
        failed += same_problem(std::filesystem::proximate(argv[i]).string(), "saved/there") ? 0 : 1;
    }
    return failed == 0 ? 0 : 1;
}
