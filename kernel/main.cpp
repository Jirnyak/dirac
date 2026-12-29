// dirac: a problem posed in lines of text, run on the kernel.
//
//   dirac barrier.cfg span=2 "hill.height = 0.7"
//
// Every argument is a file of lines or, if it holds the sign =, a line; later ones win over earlier ones. What is seen goes to
// standard output (or to the file named by `series`) as a table with commas, everything else to standard error: the
// problem as it was run, notes about it, what the programs found, the passport.

#include "shell.hpp"

#include <csignal>
#include <cstdlib>

using namespace kernel;

namespace {

[[noreturn]] void stop(const char* why) {
    std::fprintf(stderr, "dirac: %s\n", why);
    std::exit(2);
}
bool row(void* out, Setup& s, long step, double t, const double* value) {
    std::FILE* const f = static_cast<std::FILE*>(out);
    if (step == 0) {
        std::fprintf(f, "step,t");
        for (int k = 0; k < s.sees; ++k) {
            char name[3 * kKeyLen];
            phrase_name(s.see[k], name);
            std::fprintf(f, ",%s", name);
        }
        std::fprintf(f, "\n");
    }
    std::fprintf(f, "%ld,%.17g", step, t);  // 17 digits hold the number itself
    for (int k = 0; k < s.sees; ++k) {
        std::fprintf(f, ",%.17g", value[k]);
    }
    std::fprintf(f, "\n");
    return true;
}
void say(void*, const char* text) { std::fprintf(stderr, "## %s\n", text); }
volatile std::sig_atomic_t told_to_stop = 0;
void on_signal(int) { told_to_stop = 1; }
bool going(void*, long, long) { return told_to_stop == 0; }
std::FILE* open_for(const Config& c, const char* key) {
    const Line* const l = config_find(c, key);
    std::FILE* const f = l != nullptr ? std::fopen(l->body, "w") : nullptr;
    if (l != nullptr && f == nullptr) {
        stop("cannot open the file for the output");
    }
    return f;
}

}  // namespace

int main(int argc, char** argv) {
    static Config cfg;
    char why[kWhyLen];
    if (argc < 2 || std::strcmp(argv[1], "--help") == 0 || std::strcmp(argv[1], "-h") == 0) {
        std::printf("dirac [FILE | LINE] ..   a problem posed in lines of text: configs in kernel/configs, the language in kernel/shell.hpp\n\n");
        modules_write(stdout);
        return argc < 2 ? 2 : 0;
    }
    for (int i = 1; i < argc; ++i) {
        if (!(std::strchr(argv[i], '=') != nullptr ? config_line(cfg, argv[i], "", why) : config_read(cfg, argv[i], why))) {
            stop(why);
        }
    }
    config_write(cfg, stderr, "# ");
    Setup* const s = setup_make(cfg, stderr, why);
    if (s == nullptr) {
        stop(why);
    }
    std::FILE *const series = open_for(cfg, "series"), *const maps = open_for(cfg, "maps");
    const Watch watch = {series != nullptr ? series : stdout, row, going, say};
    if (config_find(cfg, "keep") != nullptr) {  // Ctrl-C, or the end of the time that a cluster gives: the run is kept
        std::signal(SIGINT, on_signal);
        std::signal(SIGTERM, on_signal);
    }
    bool good = setup_run(*s, watch);
    if (good && maps != nullptr) {
        setup_given(*s);
        good = maps_write(*s, s->span, maps);
    }
    if (!good) {
        std::fflush(stdout);
        stop(s->why[0] != '\0' ? s->why : "the run is not at its end");
    }
    if ((series != nullptr && std::fclose(series) != 0) || (maps != nullptr && std::fclose(maps) != 0) || std::fflush(stdout) != 0) {
        stop("the output could not be written");
    }
    setup_free(s);
    return 0;
}
