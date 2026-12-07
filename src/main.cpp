// dirac_sim: one electron obeying the time-dependent Dirac equation in a periodic box.
//
//   dirac_sim [file.cfg] [--name value ...]
//
// A config file sets the parameters; options on the command line override
// it. `--help` lists every parameter, `--save FILE` writes the resulting
// configuration in the same form. The time series goes to standard output (or
// to the file named by `series`) as CSV, notes about the run to standard error.

#include "params.hpp"
#include "run.hpp"

using namespace dirac;

namespace {

const char* kUsage =
    "dirac_sim - time-dependent Dirac equation for one electron, periodic box\n"
    "\n"
    "  dirac_sim [file.cfg] [--name value ...] [--save FILE]\n"
    "\n"
    "A config file holds lines `name = value`; options override it. Vectors take\n"
    "three numbers (x y z). An axis with n = 1 is switched off, so n = 1 1 1024\n"
    "is 1D along z and n = 256 128 1 is 2D in the xy plane.\n"
    "\n";

[[noreturn]] void usage_error(const char* what, const char* why) {
    std::fprintf(stderr, "dirac: %s: %s (try --help)\n", what, why);
    std::exit(2);
}

}  // namespace

int main(int argc, char** argv) {
    Config cfg = config_default();
    const char* save_path = nullptr;

    int i = 1;
    if (i < argc && std::strncmp(argv[i], "--", 2) != 0 && std::strcmp(argv[i], "-h") != 0) {
        config_read_file(cfg, argv[i++]);
    }
    while (i < argc) {
        const char* a = argv[i];
        if (std::strcmp(a, "--help") == 0 || std::strcmp(a, "-h") == 0) {
            std::fputs(kUsage, stdout);
            config_help(stdout);
            return 0;
        }
        if (std::strncmp(a, "--", 2) != 0) {
            usage_error(a, "expected an option of the form --name");
        }
        char name[64];
        std::size_t len = 0;
        for (const char* p = a + 2; *p != '\0' && len + 1 < sizeof name; ++p) {
            name[len++] = (*p == '-') ? '_' : *p;  // --filter-tau and --filter_tau are the same
        }
        name[len] = '\0';
        const int first = i + 1;
        int ntok = 0;
        while (first + ntok < argc && std::strncmp(argv[first + ntok], "--", 2) != 0) {
            ++ntok;
        }
        if (std::strcmp(name, "save") == 0) {
            if (ntok != 1) {
                usage_error(a, "one file name is expected");
            }
            save_path = argv[first];
        } else {
            const char* why = config_set(cfg, name, ntok, argv + first);
            if (why != nullptr) {
                usage_error(a, why);
            }
        }
        i = first + ntok;
    }

    if (save_path != nullptr) {
        std::FILE* f = std::fopen(save_path, "w");
        if (f == nullptr) {
            fail("cannot open the file to save the configuration");
        }
        config_write(f, cfg, "");
        std::fclose(f);
    }

    // the exact configuration of this run, then notes about it, go to the log
    config_write(stderr, cfg, "# ");
    Run run;
    run_create(run, cfg, stderr);

    std::FILE* out = stdout;
    if (cfg.series[0] != '\0') {
        out = std::fopen(cfg.series, "w");
        if (out == nullptr) {
            fail("cannot open series file");
        }
    }
    for (int k = 0; k < kNumColumns; ++k) {
        std::fprintf(out, "%s%s", k == 0 ? "" : ",", kColumns[k]);
    }
    std::fprintf(out, "\n");

    double row[kNumColumns];
    for (;;) {
        run_sample(run, row);
        std::fprintf(out, "%ld", run.step);
        for (int k = 1; k < kNumColumns; ++k) {
            std::fprintf(out, ",%.13g", row[k]);
        }
        std::fprintf(out, "\n");
        if (run.step >= cfg.steps) {
            break;
        }
        long chunk = cfg.every - run.step % cfg.every;
        if (run.step + chunk > cfg.steps) {
            chunk = cfg.steps - run.step;
        }
        run_advance(run, chunk);
    }

    if (cfg.snap[0] != '\0') {
        run_snapshot(run, cfg.snap);
    }
    if (out != stdout) {
        std::fclose(out);
    }
    run_destroy(run);
    return 0;
}
