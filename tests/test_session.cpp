// The run on a thread (gui/session.hpp) against the plain loop of the console
// program: the rows must be the same to the last bit, whatever the window does
// in between - pausing, asking for other pictures, starting over. The picture
// is checked against picture_reduce on a run advanced to the same time, and so is
// every frame of the film: an earlier moment of the run looked at afterwards.

#include "../gui/session.hpp"

using namespace dirac;

namespace {

int g_checks = 0;
int g_failed = 0;

void check(bool ok, const char* name) {
    ++g_checks;
    if (!ok) ++g_failed;
    std::printf("  %s %s\n", ok ? "ok  " : "FAIL", name);
}

Config make(const char* const* lines, int count) {
    Config c = config_default();
    c.packet[0].basis = kEnergy;  // unless the lines say otherwise
    for (int i = 0; i < count; ++i) {
        char line[256];
        std::snprintf(line, sizeof line, "%s", lines[i]);
        const char* tok[32];
        int ntok = 0;
        char* name = std::strtok(line, " ");
        for (char* t = std::strtok(nullptr, " "); t != nullptr && ntok < 32; t = std::strtok(nullptr, " ")) {
            tok[ntok++] = t;
        }
        const char* why = config_set(c, name, ntok, tok);
        if (why != nullptr) {
            std::fprintf(stderr, "test_session: %s: %s\n", lines[i], why);
            std::exit(2);
        }
    }
    return c;
}

// The rows the console program would print.
long reference(const Config& cfg, double* rows) {
    Run run;
    char why[kTextLen];
    if (!run_create(run, cfg, nullptr, why)) {
        std::fprintf(stderr, "test_session: %s\n", why);
        std::exit(2);
    }
    run_prepare(run, kNoLimit, nullptr);
    long n = 0;
    for (;;) {
        run_sample(run, rows + n * kNumColumns);
        ++n;
        const long steps = run_steps_to_row(run);
        if (steps == 0) break;
        run_advance(run, steps);
    }
    run_destroy(run);
    return n;
}

// A field of the present state of a run, as the window takes it.
void reduce(const Run& run, int which, const int at[3], double* out) {
    Easel e;
    const int basis = field_basis(which);
    if (!easel_alloc(e, run) || (basis >= 0 && !picture_read(run, run.psi, basis, e))) {
        fail("out of memory");
    }
    picture_reduce(run, run.psi, run.M, which, at, e, out);
    easel_free(e);
}

// The stage of the run asked for last (Empty while it is still being set up).
Stage stage_of(Session& s) {
    std::lock_guard<std::mutex> hold(s.lock);
    return s.has_next ? Stage::Empty : s.stage;
}

// A wait ends: a session that does not get where it is expected within kPatience
// is reported and the program stops, where a loop without a limit would stand
// for ever on a stage that never comes. The whole program takes about six
// seconds; the limit is ten times that.
constexpr double kPatience = 60.0;

void out_of_patience(const char* waited_for) {
    std::fprintf(stderr, "test_session: no %s within %g seconds\n", waited_for, kPatience);
    std::exit(1);
}

void wait_for(Session& s, Stage stage) {
    const auto begin = std::chrono::steady_clock::now();
    while (stage_of(s) != stage) {
        if (std::chrono::duration<double>(std::chrono::steady_clock::now() - begin).count() > kPatience) {
            out_of_patience("stage that was waited for");
        }
        std::this_thread::sleep_for(std::chrono::milliseconds(2));
    }
}

// Asks for a picture and waits until it is the one published.
void look_and_wait(Session& s, const View& view) {
    session_look(s, view);
    const auto begin = std::chrono::steady_clock::now();
    for (;;) {
        {
            std::lock_guard<std::mutex> hold(s.lock);
            if (!s.look_changed && view_same(s.view, view)) return;
        }
        if (std::chrono::duration<double>(std::chrono::steady_clock::now() - begin).count() > kPatience) {
            out_of_patience("picture that was asked for");
        }
        std::this_thread::sleep_for(std::chrono::milliseconds(1));
    }
}

bool same_rows(Session& s, const double* rows, long n) {
    std::lock_guard<std::mutex> hold(s.lock);
    return s.series.nrows == n
           && std::memcmp(s.series.rows, rows, static_cast<std::size_t>(n) * kNumColumns * sizeof(double)) == 0;
}

}  // namespace

int main() {
    // a ring current in a well, made stationary by the filter, with a detector
    const char* const bound[] = {
        "n 32 32 1", "L 16 16 1", "c 5", "pot gauss height=-9 w=1", "packet ring w=0.4 M=1",
        "filter_tau 0.5", "probe slab height=1 w=1 axis=x s0=4 len=4", "span 0.4", "rows 16",
    };
    // a packet moving through a 3D box with a slab of potential
    const char* const moving[] = {
        "n 16 16 16", "L 12 12 12", "c 10", "k0 1 0 0", "packet gauss wx=1 wy=1 wz=1",
        "pot slab height=0.3 w=0.6 axis=x s0=2 len=3", "span 0.3", "rows 12",
    };
    const Config cfg_bound = make(bound, static_cast<int>(sizeof bound / sizeof bound[0]));
    const Config cfg_moving = make(moving, static_cast<int>(sizeof moving / sizeof moving[0]));

    double* rows = static_cast<double*>(std::calloc(64 * kNumColumns, sizeof(double)));
    Session s{};
    session_open(s);

    std::printf("\nA run on a thread gives the rows of the console loop\n");
    long n = reference(cfg_bound, rows);
    session_look(s, View{0, {kKeep, kKeep, 0}, kNow, kNoParts});
    session_start(s, cfg_bound);
    wait_for(s, Stage::Finished);
    check(n == 17 && same_rows(s, rows, n), "2D, filter and detector: all rows identical");
    {
        std::lock_guard<std::mutex> hold(s.lock);
        check(std::strstr(s.log, "filter pass 2") != nullptr, "the notes of the engine are published");
        check(s.prep_done == s.prep_total && s.prep_total > 0 && s.step == s.steps, "progress counters are at their ends");
    }

    // the same again, disturbed: paused and resumed, other pictures asked for
    session_start(s, cfg_bound);
    for (int k = 0; k < 40; ++k) {
        session_pause(s, k % 2 == 0);
        session_look(s, View{k % kNumFields, {kKeep, (k % 3 == 0) ? kSum : kKeep, 0}, (k % 4 == 0) ? kNow : k % 7, k % (kNumBases + 1) + kNoParts});
        std::this_thread::sleep_for(std::chrono::milliseconds(3));
    }
    session_pause(s, false);
    wait_for(s, Stage::Finished);
    check(same_rows(s, rows, n), "paused, resumed and looked at 40 times: all rows identical");

    // a run dropped half-way does not leak into the next one
    // (the run is held as soon as it is started: a stage that only passes by,
    // like Running, may come and go between two looks at the session)
    session_start(s, cfg_bound);
    session_pause(s, true);
    for (const auto begin = std::chrono::steady_clock::now(); stage_of(s) == Stage::Empty;) {
        if (std::chrono::duration<double>(std::chrono::steady_clock::now() - begin).count() > kPatience) {
            out_of_patience("run that was started");
        }
        std::this_thread::sleep_for(std::chrono::milliseconds(2));
    }
    const bool half_way = stage_of(s) != Stage::Finished;
    n = reference(cfg_moving, rows);
    session_look(s, View{0, {kKeep, kSum, 4}, kNow, kNoParts});
    session_start(s, cfg_moving);
    wait_for(s, Stage::Finished);
    check(half_way && n == 13 && same_rows(s, rows, n), "3D, started over a run in progress: all rows identical");

    std::printf("\nThe picture is the field of the final state\n");
    {
        Run run;
        char why[kTextLen];
        run_create(run, cfg_moving, nullptr, why);
        run_prepare(run, kNoLimit, nullptr);
        run_advance(run, run.steps);
        const int at[3] = {kKeep, kSum, 4};
        double line[16], potential[16];
        reduce(run, 0, at, line);
        reduce(run, kFieldV, at, potential);
        // the density summed over y at one z, integrated over x and z, is the norm
        const int all[3] = {kSum, kSum, kSum};
        double total = 0.0;
        reduce(run, 0, all, &total);
        check(std::fabs(total - 1.0) < 1e-9, "picture_reduce: the density integrated over the box is 1");
        {
            std::lock_guard<std::mutex> hold(s.lock);
            check(s.ndim == 1 && s.axis[0] == 0 && std::memcmp(s.picture, line, sizeof line) == 0
                  && std::memcmp(s.profile, potential, sizeof potential) == 0,
                  "density along x and the potential under it: identical to picture_reduce");
            check(s.t == run.dt * static_cast<double>(run.steps), "and stamped with the final time");
        }
        // the same picture with the squares of the four amplitudes under it, in every basis
        int norm = 0;
        for (int k = 0; k < kNumColumns; ++k) {
            if (std::strcmp(kColumns[k], "norm") == 0) norm = k;
        }
        const double* last = rows + (n - 1) * kNumColumns;
        // n_a of the row is the sum of the squares divided by the sum of the density; the norm,
        // the latter times the cell. Their product is the weight after three more roundings.
        // In the energy basis the row takes the sum over k and the picture the sum over r of the
        // transform back: equal by Parseval, up to the rounding of one transform, log2(N) = 12
        // passes of a few roundings each.
        const double rounding[kNumBases] = {4.0 * DBL_EPSILON, 12.0 * 4.0 * DBL_EPSILON};
        for (int b = 0; b < kNumBases; ++b) {
            double parts[4][16];
            for (int a = 0; a < 4; ++a) {
                reduce(run, kFieldAmp + 4 * b + a, at, parts[a]);
            }
            char first[8];
            std::snprintf(first, sizeof first, "%s1", kBases[b].letter);
            int column = -1;
            for (int k = 0; k < kNumColumns; ++k) {
                if (std::strcmp(kColumns[k], first) == 0) column = k;
            }
            look_and_wait(s, View{0, {kKeep, kSum, 4}, kNow, b});
            std::lock_guard<std::mutex> hold(s.lock);
            std::printf("       basis %s, weights %.6f %.6f %.6f %.6f\n", kBases[b].name, s.weight[0], s.weight[1], s.weight[2],
                        s.weight[3]);
            check(std::memcmp(s.picture, line, sizeof line) == 0 && std::memcmp(s.parts, parts, sizeof parts) == 0,
                  "the same density, and the four squares along x identical to picture_reduce");
            bool weights = column >= 0;
            for (int a = 0; a < 4 && column >= 0; ++a) {
                weights = weights && std::fabs(s.weight[a] - last[column + a] * last[norm]) <= rounding[b];
            }
            check(weights, "and their weights in the box: the four columns of that basis in the last row, times its norm");
        }
        run_destroy(run);
    }

    std::printf("\nThe film: an earlier moment of the run, looked at when the run is over\n");
    {
        // the run above is over; a second copy of it is advanced row by row beside the film
        Run run;
        char why[kTextLen];
        run_create(run, cfg_moving, nullptr, why);
        run_prepare(run, kNoLimit, nullptr);
        const int at[3] = {kKeep, kSum, 4};
        long frames = 0;
        {
            std::lock_guard<std::mutex> hold(s.lock);
            frames = s.nframes;
        }
        check(frames == 13, "one frame for each of the 13 rows");
        bool same = true, stamped = true;
        double line[16];
        for (long k = 0; k < frames; ++k) {
            reduce(run, 0, at, line);
            look_and_wait(s, View{0, {kKeep, kSum, 4}, k, kNoParts});
            {
                std::lock_guard<std::mutex> hold(s.lock);
                same = same && s.ndim == 1 && std::memcmp(s.picture, line, sizeof line) == 0;
                stamped = stamped && s.t == run.dt * static_cast<double>(run.step);
            }
            run_advance(run, run_steps_to_row(run));
        }
        check(same, "every frame: the density the run had at that row, to the last bit");
        check(stamped, "and stamped with the time of that row");
        look_and_wait(s, View{0, {kKeep, kSum, 4}, kNow, kNoParts});
        {
            std::lock_guard<std::mutex> hold(s.lock);
            check(s.ndim == 1 && std::memcmp(s.picture, line, sizeof line) == 0, "the present state is still the final one");
        }
        look_and_wait(s, View{0, {kKeep, kSum, 4}, frames, kNoParts});
        {
            std::lock_guard<std::mutex> hold(s.lock);
            check(s.ndim == 0, "a frame that is not there gives no picture");
        }
        run_destroy(run);
    }
    {
        // Memory for five frames only: 12 rows after the first are kept every 4th,
        // rows 0, 4, 8, 12; for 13 rows, every 5th and the last, rows 0, 5, 10, 13.
        const double frame_mb = 4.0 * 16 * 16 * 16 * sizeof(cplx) / 1048576.0;
        const Film a = film_plan(16 * 16 * 16, 12, 5.5 * frame_mb);
        const Film b = film_plan(16 * 16 * 16, 13, 5.5 * frame_mb);
        check(a.every == 4 && a.cap == 4 && b.every == 5 && b.cap == 4, "a film short of memory keeps equally spaced rows and the last");
        check(film_plan(16 * 16 * 16, 12, 2.5 * frame_mb).cap == 0, "and none if three frames do not fit");
        {
            std::lock_guard<std::mutex> hold(s.lock);
            s.film_room = 5.5 * frame_mb;
        }
        Config odd = cfg_moving;
        odd.rows = 13;
        session_start(s, odd);
        wait_for(s, Stage::Finished);
        Run run;
        char why[kTextLen];
        run_create(run, odd, nullptr, why);
        run_prepare(run, kNoLimit, nullptr);
        const int at[3] = {kKeep, kSum, 4};
        const long kept[4] = {0, 5, 10, 13};
        bool same = true;
        long frames = 0;
        {
            std::lock_guard<std::mutex> hold(s.lock);
            frames = s.nframes;
        }
        for (long k = 0; k < 4 && frames == 4; ++k) {
            run_advance(run, kept[k] * run.every - run.step);
            double line[16];
            reduce(run, 0, at, line);
            look_and_wait(s, View{0, {kKeep, kSum, 4}, k, kNoParts});
            std::lock_guard<std::mutex> hold(s.lock);
            same = same && s.ndim == 1 && std::memcmp(s.picture, line, sizeof line) == 0
                   && s.t == run.dt * static_cast<double>(run.step);
        }
        check(frames == 4 && same, "the run with that memory: frames are rows 0, 5, 10 and 13");
        run_destroy(run);
        std::lock_guard<std::mutex> hold(s.lock);
        s.film_room = kFilmMegabytes;
    }

    std::printf("\nWhat cannot be run is refused with the reason\n");
    Config bad = cfg_bound;
    bad.n[0] = 30;
    session_start(s, bad);
    wait_for(s, Stage::Refused);
    {
        std::lock_guard<std::mutex> hold(s.lock);
        check(std::strstr(s.why, "power of two") != nullptr, "a grid that is not a power of two");
    }
    bad = cfg_bound;
    bad.rows = kMaxRows;
    session_start(s, bad);
    wait_for(s, Stage::Refused);
    {
        std::lock_guard<std::mutex> hold(s.lock);
        check(std::strstr(s.why, "rows") != nullptr, "more rows than the window keeps");
    }
    bad = cfg_moving;
    {
        const char* shrink[] = {"w", "line", "rate=-10"};  // the edges of the slab: w(t) = 0.6 - 10 t is zero at t = 0.06
        config_set(bad, "vary", 3, shrink);
    }
    session_start(s, bad);
    wait_for(s, Stage::Refused);
    {
        std::lock_guard<std::mutex> hold(s.lock);
        check(std::strstr(s.why, "at t = ") != nullptr, "a potential that stops making sense during the run, with the moment");
    }
    session_start(s, cfg_bound);
    wait_for(s, Stage::Finished);
    n = reference(cfg_bound, rows);
    check(same_rows(s, rows, n), "and the session runs again afterwards");

    const Series taken = session_take_series(s);
    {
        std::lock_guard<std::mutex> hold(s.lock);
        check(taken.nrows == n && s.stage == Stage::Finished && s.series.rows == nullptr,
              "the rows can be taken away for keeping");
    }
    std::free(taken.rows);

    std::printf("\nA run on a line keeps its film as fields, for when it is an earlier run\n");
    {
        const char* const line[] = {
            "n 1 1 256", "L 1 1 40", "c 10", "r0 0 0 -5", "k0 0 0 2", "packet gauss wz=1",
            "pot gauss height=1 w=1", "span 2", "rows 10",
        };
        const Config cfg_line = make(line, static_cast<int>(sizeof line / sizeof line[0]));
        session_start(s, cfg_line);
        wait_for(s, Stage::Finished);
        Trace tr = session_take_trace(s);
        {
            std::lock_guard<std::mutex> hold(s.lock);
            check(s.trace.values == nullptr, "it can be taken away for keeping");
        }
        // a second copy of the run, advanced row by row beside the trace
        Run run;
        char why[kTextLen];
        run_create(run, cfg_line, nullptr, why);
        run_prepare(run, kNoLimit, nullptr);
        const int at[3] = {0, 0, kKeep};
        double values[256];
        bool same = true, stamped = true;
        for (long k = 0; k < tr.nframes; ++k) {
            for (int f = 0; f < kNumFields; ++f) {
                reduce(run, f, at, values);
                for (int i = 0; i < 256; ++i) {
                    same = same && tr.values[(k * kNumFields + f) * 256 + i] == static_cast<float>(values[i]);
                }
            }
            stamped = stamped && tr.t[k] == run.dt * static_cast<double>(run.step);
            run_advance(run, run_steps_to_row(run));
        }
        check(tr.nframes == 11 && tr.axis == 2 && tr.n == 256 && tr.x0 == coord(run.g, 2, 0) && tr.h == run.g.h[2],
              "one frame for each of the 11 rows, on the line along z");
        check(same, "every field of every frame: what picture_reduce gives at that row, to single precision");
        check(stamped, "and stamped with the time of that row");
        trace_free(tr);
        run_destroy(run);

        session_start(s, cfg_bound);
        wait_for(s, Stage::Finished);
        tr = session_take_trace(s);
        check(tr.values == nullptr && tr.nframes == 0, "a run on a plane keeps none");
    }

    std::printf("\nA potential that varies in time: a picture shows the potential of its own moment\n");
    {
        const char* const sliding[] = {
            "n 1 1 64", "L 1 1 20", "c 10", "k0 0 0 1", "packet gauss wz=1",
            "pot slab height=1 w=0.5 len=2", "vary s0 line rate=2", "span 1", "rows 4",
        };
        const Config cfg = make(sliding, static_cast<int>(sizeof sliding / sizeof sliding[0]));
        session_start(s, cfg);
        wait_for(s, Stage::Finished);
        const Grid g = grid_make(cfg.n, cfg.L);
        bool same = true;
        double last = 0.0;
        // back through the film, then the present state: the slab stands where it was at each time
        for (long k = 5; k >= 0; --k) {
            look_and_wait(s, View{kFieldV, {0, 0, kKeep}, k == 5 ? kNow : k, kNoParts});
            std::lock_guard<std::mutex> hold(s.lock);
            const double t = (k == 5) ? s.dt * static_cast<double>(s.steps) : s.frame_t[k];
            double V[64] = {};
            potential_add(g, cfg.pot[0], t, V);
            same = same && s.nframes == 5 && s.ndim == 1 && std::memcmp(s.picture, V, sizeof V) == 0;
            if (k == 4) last = t;
        }
        check(same && last == 1.0, "V of the present state and of every frame of the film: the slab at s0 + 2 t");

        // A run is only read: looked at all the time it is made, at the potential and the
        // current of its first moments, it is the run nobody looks at. (A picture is taken
        // about every 20 ms; fewer than five would say little.)
        Config busy = cfg;
        busy.rows = 40;
        busy.dt = 2e-5;
        n = reference(busy, rows);
        session_start(s, busy);
        long looks = 0;
        for (long k = 0; stage_of(s) != Stage::Finished; ++k) {
            look_and_wait(s, View{(k % 2 == 0) ? kFieldV : kFieldJ, {0, 0, kKeep}, k % 3, static_cast<int>(k % kNumBases)});
            ++looks;
        }
        std::printf("       %ld pictures of rows 0, 1, 2 while 50000 steps are made\n", looks);
        check(looks >= 5 && same_rows(s, rows, n), "a potential that varies, looked at in the past: all rows identical");
    }

    session_close(s);
    std::free(rows);
    std::printf("\n%s: %d of %d checks passed\n", g_failed == 0 ? "PASS" : "FAIL", g_checks - g_failed, g_checks);
    return g_failed == 0 ? 0 : 1;
}
