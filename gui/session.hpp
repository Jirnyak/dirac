#pragma once
// A run on a thread of its own.
//
// The window never touches the memory of the engine. It hands a Config to the
// session and reads what the session publishes: how far the run is, the rows
// of observables so far, the notes the engine wrote about the run, and one
// picture of the present wave function - a field on a line or on a plane.
//
// The thread does exactly what the console program does: run_create,
// run_prepare, then a row, the steps to the next row, a row, and so on. The
// numbers are therefore the same, and so are the files named by `series` and
// `snap`, which are written when the run is over.
//
// Use: session_open; then session_start, session_pause, session_look as often
// as wanted; read the published fields while holding `lock`; session_close.

#include "run.hpp"

#include <chrono>
#include <condition_variable>
#include <mutex>
#include <thread>

namespace dirac {

constexpr long kMaxRows = 200000;         // rows the window is willing to keep for one run
constexpr double kMaxMegabytes = 8192.0;  // memory the window is willing to give to one run
constexpr int kLogLen = 4096;

enum class Stage {
    Empty,      // no run yet
    Refused,    // the configuration cannot be run; `why` says why
    Preparing,  // the energy filter is at work
    Running,
    Finished,
};

// Which picture of the wave function is wanted: one of kFields, and for every
// axis whether it runs (kKeep), is integrated over (kSum) or is cut at an index.
struct View {
    int field;
    int at[3];
};

// The rows of observables of one run.
struct Series {
    double* rows;  // nrows x kNumColumns
    long nrows;
    long cap;
};

struct Session {
    std::thread thread;
    std::mutex lock;  // guards everything below
    std::condition_variable wake;

    // what the window asks for
    bool quit;
    bool has_next;
    Config next;        // the run to start; the present one is dropped
    bool paused;
    bool look_changed;
    View look;

    // what the thread publishes
    Stage stage;
    char why[kTextLen];
    char log[kLogLen];
    Config cfg;         // of the run that is published
    Grid g;
    double dt;
    long step, steps;
    long prep_done, prep_total;
    double seconds_per_step;
    Series series;
    long serial;        // counts the pictures published, so that a new one is noticed
    View view;          // the picture below shows this
    double t;           // and belongs to this time
    int ndim;           // 0: no picture, 1: a line, 2: a plane
    int axis[2];        // the axes of the box that run in it
    double* picture;    // n[axis[0]] x n[axis[1]] values, axis[0] running fastest
    double* profile;    // a line only: the potential along it
};

namespace session_detail {

inline double now() {
    return std::chrono::duration<double>(std::chrono::steady_clock::now().time_since_epoch()).count();
}

// Everything written to `f` so far, as text.
inline void read_back(std::FILE* f, char* out, long cap) {
    out[0] = '\0';
    if (f == nullptr) {
        return;
    }
    std::fflush(f);
    const long end = std::ftell(f);
    std::rewind(f);
    const long n = (end < cap - 1) ? end : cap - 1;
    const std::size_t got = (n > 0) ? std::fread(out, 1, static_cast<std::size_t>(n), f) : 0;
    out[got] = '\0';
    std::fseek(f, 0, SEEK_END);
}

inline long plane_points(const Grid& g) {
    long m = 1;
    for (int d = 0; d < 3; ++d) {
        const long p = static_cast<long>(g.n[d]) * g.n[(d + 1) % 3];
        m = (p > m) ? p : m;
    }
    return m;
}

// Takes the picture `v` of the run into `picture` (and V along it into
// `profile` if it is a line); returns the number of axes that run.
inline int take_picture(const Run& run, const View& v, double* picture, double* profile, int axis[2]) {
    int ndim = 0;
    for (int d = 0; d < 3; ++d) {
        if (v.at[d] == kKeep) {
            if (ndim == 2) {
                return 0;  // a picture has at most two axes
            }
            axis[ndim++] = d;
        } else if (v.at[d] >= run.g.n[d]) {
            return 0;
        }
    }
    if (ndim == 0 || v.field < 0 || v.field >= kNumFields) {
        return 0;
    }
    run_reduce(run, v.field, v.at, picture);
    if (ndim == 1) {
        run_reduce(run, kNumFields - 1, v.at, profile);
    }
    return ndim;
}

inline void thread_main(Session* s) {
    Run run{};
    bool alive = false;          // `run` holds a run
    std::FILE* notes = nullptr;  // what the engine says about it
    double* back = nullptr;      // the picture being drawn; swapped with the published one
    double* back_profile = nullptr;
    View view{};
    bool have_view = false;

    std::unique_lock<std::mutex> hold(s->lock);
    for (;;) {
        s->wake.wait(hold, [&] {
            const bool working = s->stage == Stage::Preparing || s->stage == Stage::Running;
            return s->quit || s->has_next || s->look_changed || (working && !s->paused);
        });
        if (s->quit) {
            break;
        }
        if (s->look_changed) {
            view = s->look;
            have_view = true;
            s->look_changed = false;
        }

        if (s->has_next) {
            const Config cfg = s->next;
            s->has_next = false;
            s->stage = Stage::Empty;
            s->ndim = 0;
            std::free(s->series.rows);
            s->series = Series{};
            std::free(s->picture);
            std::free(s->profile);
            s->picture = s->profile = nullptr;
            hold.unlock();

            run_destroy(run);
            alive = false;
            std::free(back);
            std::free(back_profile);
            back = back_profile = nullptr;
            if (notes != nullptr) {
                std::fclose(notes);
            }
            notes = std::tmpfile();

            char why[kTextLen] = "";
            Series series{};
            double* front = nullptr;
            double* front_profile = nullptr;
            if (!config_check(cfg, why)) {
                // refused as it stands
            } else if (cfg.rows + 1 > kMaxRows) {
                std::snprintf(why, kTextLen, "the window keeps at most %ld rows of one run; lower `rows`", kMaxRows);
            } else if (run_megabytes(cfg) > kMaxMegabytes) {
                std::snprintf(why, kTextLen, "this grid needs %.0f MB; the window stops at %.0f MB",
                              run_megabytes(cfg), kMaxMegabytes);
            } else if (run_create(run, cfg, notes, why)) {
                alive = true;
                series.cap = cfg.rows + 1;
                series.rows = static_cast<double*>(
                    std::calloc(static_cast<std::size_t>(series.cap) * kNumColumns, sizeof(double)));
                const std::size_t points = static_cast<std::size_t>(plane_points(run.g));
                back = static_cast<double*>(std::calloc(points, sizeof(double)));
                back_profile = static_cast<double*>(std::calloc(points, sizeof(double)));
                front = static_cast<double*>(std::calloc(points, sizeof(double)));
                front_profile = static_cast<double*>(std::calloc(points, sizeof(double)));
                if (series.rows == nullptr || back == nullptr || back_profile == nullptr || front == nullptr
                    || front_profile == nullptr) {
                    fail("out of memory");
                }
            }
            int axis[2] = {0, 0};
            const int ndim = (alive && have_view) ? take_picture(run, view, back, back_profile, axis) : 0;

            hold.lock();
            s->cfg = cfg;
            std::snprintf(s->why, kTextLen, "%s", why);
            read_back(notes, s->log, kLogLen);
            s->series = series;
            s->picture = front;
            s->profile = front_profile;
            s->step = s->prep_done = 0;
            s->seconds_per_step = 0.0;
            if (alive) {
                s->g = run.g;
                s->dt = run.dt;
                s->steps = run.steps;
                s->prep_total = run.prep_total;
                s->stage = Stage::Preparing;
                s->view = view;
                s->t = 0.0;
                s->ndim = ndim;
                s->axis[0] = axis[0];
                s->axis[1] = axis[1];
                std::swap(s->picture, back);
                std::swap(s->profile, back_profile);
                ++s->serial;
            } else {
                s->stage = Stage::Refused;
            }
            continue;
        }

        const Stage stage = s->stage;
        const bool work = alive && !s->paused && (stage == Stage::Preparing || stage == Stage::Running);
        hold.unlock();

        // A slice of work, about a fiftieth of a second, in pieces short
        // enough for the rows to come out one by one.
        Stage reached = stage;
        double per_step = 0.0;
        if (work) {
            const double begin = now();
            long made = 0;
            long piece = 1;
            while (now() - begin < 0.02 && (reached == Stage::Preparing || reached == Stage::Running)) {
                bool row = false;
                if (reached == Stage::Preparing) {
                    const long before = run.prep_done;
                    if (run_prepare(run, piece, notes)) {
                        reached = Stage::Running;
                        row = true;  // the row of the initial state
                    }
                    made += run.prep_done - before;
                } else {
                    const long to_row = run_steps_to_row(run);
                    const long n = (piece < to_row) ? piece : to_row;
                    run_advance(run, n);
                    made += n;
                    row = (n == to_row);
                }
                if (row) {
                    double values[kNumColumns];
                    run_sample(run, values);
                    if (run.step >= run.steps) {
                        reached = Stage::Finished;
                    }
                    hold.lock();
                    if (s->series.nrows < s->series.cap) {
                        std::memcpy(s->series.rows + s->series.nrows * kNumColumns, values, sizeof values);
                        ++s->series.nrows;
                    }
                    hold.unlock();
                }
                // let a piece last about a millisecond
                const double spent = now() - begin;
                if (made > 0 && spent > 0.0) {
                    per_step = spent / static_cast<double>(made);
                    const double want = 0.001 / per_step;
                    piece = (want < 1.0) ? 1 : (want > 1e6) ? 1000000 : static_cast<long>(want);
                }
            }
            if (reached == Stage::Finished) {
                if (run.cfg.series[0] != '\0') {
                    std::FILE* f = std::fopen(run.cfg.series, "w");
                    if (f != nullptr) {
                        run_write_header(f);
                        hold.lock();
                        for (long k = 0; k < s->series.nrows; ++k) {
                            run_write_row(f, s->series.rows + k * kNumColumns);
                        }
                        hold.unlock();
                        std::fclose(f);
                    }
                    if (notes != nullptr) {
                        std::fprintf(notes, f != nullptr ? "# series written to %s\n" : "# cannot write the series to %s\n",
                                     run.cfg.series);
                    }
                }
                if (run.cfg.snap[0] != '\0' && notes != nullptr) {
                    std::fprintf(notes, run_snapshot(run, run.cfg.snap) ? "# snapshot written to %s\n"
                                                                         : "# cannot write the snapshot to %s\n",
                                 run.cfg.snap);
                } else if (run.cfg.snap[0] != '\0') {
                    run_snapshot(run, run.cfg.snap);
                }
            }
        }
        int axis[2] = {0, 0};
        const int ndim = (alive && have_view) ? take_picture(run, view, back, back_profile, axis) : 0;

        hold.lock();
        if (alive) {
            s->stage = reached;
            s->step = run.step;
            s->prep_done = run.prep_done;
            if (per_step > 0.0) {
                s->seconds_per_step = per_step;
            }
            if (stage == Stage::Preparing || reached != stage) {
                read_back(notes, s->log, kLogLen);  // the filter and the end of the run add notes
            }
            s->view = view;
            s->t = run.dt * static_cast<double>(run.step);
            s->ndim = ndim;
            s->axis[0] = axis[0];
            s->axis[1] = axis[1];
            std::swap(s->picture, back);
            std::swap(s->profile, back_profile);
            ++s->serial;
        }
    }
    hold.unlock();
    run_destroy(run);
    std::free(back);
    std::free(back_profile);
    if (notes != nullptr) {
        std::fclose(notes);
    }
}

}  // namespace session_detail

inline void session_open(Session& s) {
    s.thread = std::thread(session_detail::thread_main, &s);
}

inline void session_close(Session& s) {
    {
        std::lock_guard<std::mutex> hold(s.lock);
        s.quit = true;
    }
    s.wake.notify_one();
    s.thread.join();
    std::free(s.series.rows);
    std::free(s.picture);
    std::free(s.profile);
    s.series = Series{};
    s.picture = s.profile = nullptr;
}

// Drops the present run, if any, and starts this one.
inline void session_start(Session& s, const Config& cfg) {
    {
        std::lock_guard<std::mutex> hold(s.lock);
        s.next = cfg;
        s.has_next = true;
        s.paused = false;
    }
    s.wake.notify_one();
}

inline void session_pause(Session& s, bool paused) {
    {
        std::lock_guard<std::mutex> hold(s.lock);
        s.paused = paused;
    }
    s.wake.notify_one();
}

// Asks for another picture of the wave function; it is taken from the present
// state at once, whether the run is going or not.
inline void session_look(Session& s, const View& view) {
    {
        std::lock_guard<std::mutex> hold(s.lock);
        s.look = view;
        s.look_changed = true;
    }
    s.wake.notify_one();
}

// Hands the rows gathered so far to the caller, who frees them; the session
// keeps none. Meant to be called just before the next session_start.
inline Series session_take_series(Session& s) {
    std::lock_guard<std::mutex> hold(s.lock);
    const Series out = s.series;
    s.series = Series{};
    return out;
}

}  // namespace dirac
