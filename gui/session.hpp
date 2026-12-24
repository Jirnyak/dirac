#pragma once
// A run on a thread of its own.
//
// The window never touches the memory of the engine. It hands a Config to the
// session and reads what the session publishes: how far the run is, the rows
// of observables so far, the notes the engine wrote about the run, and one
// picture of the wave function - a field on a line or on a plane, and with it,
// if asked for, the density of each of the four components on the same points.
// The picture is of the present state or of an earlier one: the thread keeps
// the wave function of the output rows (the film), so that the run can be
// looked at again from its start when it has moved on or is over.
//
// The thread does exactly what the console program does: run_create,
// run_prepare, then a row, the steps to the next row, a row, and so on. The
// numbers are therefore the same, and so are the files named by `series` and
// `snap`, which are written when the run is over.
//
// Use: session_open; then session_start, session_pause, session_look as often
// as wanted; read the published fields while holding `lock`; session_close.

#include "picture.hpp"
#include "run.hpp"

#include <chrono>
#include <condition_variable>
#include <mutex>
#include <thread>

namespace dirac {

constexpr long kMaxRows = 200000;         // rows the window is willing to keep for one run
constexpr double kMaxMegabytes = 8192.0;  // memory the window is willing to give to one run
constexpr double kFilmMegabytes = 1024.0; // and to the film of that run
constexpr int kLogLen = 4096;

enum class Stage {
    Empty,      // no run yet
    Refused,    // the configuration cannot be run; `why` says why
    Preparing,  // the energy filter is at work
    Running,
    Finished,
};

// Which picture of the wave function is wanted: one of kFields, for every axis
// whether it runs (kKeep), is integrated over (kSum) or is cut at an index, and
// of which state: a frame of the film, or the present one (kNow). `parts` is the
// basis (an index into kBases) in which the squares of the four amplitudes are
// taken on the same points as well, or kNoParts.
constexpr long kNow = -1;
constexpr int kNoParts = -1;

struct View {
    int field;
    int at[3];
    long frame;
    int parts;
};

inline bool view_same(const View& a, const View& b) {
    return a.field == b.field && a.at[0] == b.at[0] && a.at[1] == b.at[1] && a.at[2] == b.at[2] && a.frame == b.frame
           && a.parts == b.parts;
}

// The film of a run: the wave function at its output rows, every one of them
// or as many, equally spaced, as the memory given to it holds. The last row is
// always kept.
struct Film {
    cplx* data;  // cap frames; a frame is the four components, N points each
    long cap;    // frames there is room for (0: not even three would fit - no film)
    long count;  // frames kept so far
    long every;  // a frame is kept every so many rows
};

// How the film of a run of `rows` rows after the first on N grid points is
// laid out in that many megabytes: sets cap and every.
inline Film film_plan(long N, long rows, double megabytes) {
    const double frame = 4.0 * static_cast<double>(N) * sizeof(cplx);
    const double room = std::floor(megabytes * 1048576.0 / frame);
    Film f{};
    f.every = 1;
    if (room >= static_cast<double>(rows + 1)) {
        f.cap = rows + 1;
    } else if (room >= 3.0) {
        // rows 0, every, 2 every, ... and the last one
        f.cap = static_cast<long>(room);
        f.every = (rows + f.cap - 3) / (f.cap - 2);
        f.cap = rows / f.every + 1 + (rows % f.every != 0 ? 1 : 0);
    }
    return f;
}

// The same for a configuration, without building the run.
inline Film film_plan(const Config& cfg, double megabytes) {
    return film_plan(static_cast<long>(cfg.n[0]) * cfg.n[1] * cfg.n[2], cfg.span > 0.0 ? cfg.rows : 0, megabytes);
}

inline double film_megabytes(const Film& f, long N) {
    return static_cast<double>(f.cap) * 4.0 * static_cast<double>(N) * sizeof(cplx) / 1048576.0;
}

// Frame k of the film as a wave function (it points into the film).
inline Field4 film_frame(const Film& f, long N, long k) {
    Field4 psi{};
    for (int a = 0; a < 4; ++a) {
        psi.c[a] = f.data + (4 * k + a) * N;
    }
    return psi;
}

// The rows of observables of one run.
struct Series {
    double* rows;  // nrows x kNumColumns
    long nrows;
    long cap;
};

// The film of a run on a line (a grid with one axis) as every field of kFields
// along that line at every frame, in single precision: what an earlier run is
// drawn from in the picture once its wave function is gone.
struct Trace {
    float* values;  // field f of frame k at point i: values[(k * kNumFields + f) * n + i]
    double* t;      // the time of each frame
    long nframes;
    long cap;
    int n;          // points on the line
    int axis;       // the axis of the box it runs along
    double x0, h;   // point i is at x0 + i h
};

inline void trace_free(Trace& tr) {
    std::free(tr.values);
    std::free(tr.t);
    tr = Trace{};
}

// The axis of a grid with exactly one active axis, otherwise -1.
inline int line_axis(const Grid& g) {
    int axis = -1;
    for (int d = 0; d < 3; ++d) {
        if (g.n[d] > 1) {
            if (axis >= 0) return -1;
            axis = d;
        }
    }
    return axis;
}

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
    double film_room;       // megabytes the film of the next run may take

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
    Trace trace;        // a run on a line: its film as fields, frame by frame (empty otherwise)
    long nframes;       // frames of the film kept so far
    long film_every;    // rows between two of them (0: this run has no film)
    double* frame_t;    // the time of each frame
    long serial;        // counts the pictures published, so that a new one is noticed
    View view;          // the picture below shows this
    double t;           // and belongs to this time
    int ndim;           // 0: no picture, 1: a line, 2: a plane
    int axis[2];        // the axes of the box that run in it
    double* picture;    // n[axis[0]] x n[axis[1]] values, axis[0] running fastest
    double* profile;    // a line only: the parts of the local term along it, V first (kNumParts lines)
    double* parts;      // view.parts only: the squares of the four amplitudes on the points of the picture, one after another
    double weight[4];   // and the weight of each in the whole box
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

// Takes the picture `v` of the run into `picture` (if it is a line, V and the
// other parts of the local term along it into `profile`, one after another;
// with v.parts the squares of the four amplitudes in that basis on the same
// points into `parts`, and their integrals over the box into `weight`); returns
// the number of axes that run, 0 if there is no such picture.
// The run is read and not written (picture.hpp). For a frame of the film of a
// potential that varies, the local term of its moment is put into the arrays of
// `easel`; frame_t holds the times of the frames.
inline int take_picture(const Run& run, Easel& easel, const Film& film, const double* frame_t, const View& v, double* picture, double* profile,
                        double* parts, double weight[4], int axis[2]) {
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
    if (ndim == 0 || v.field < 0 || v.field >= kNumFields || v.frame < kNow || v.frame >= film.count || v.parts < kNoParts
        || v.parts >= kNumBases) {
        return 0;
    }
    const Field4 psi = (v.frame == kNow) ? run.psi : film_frame(film, run.g.N, v.frame);
    const bool earlier = run.varies && v.frame != kNow;
    if (earlier) {
        run_potential(run, frame_t[v.frame], easel.M);
    }
    const LocalTerm& M = earlier ? easel.M : run.M;
    const int basis = field_basis(v.field);
    if (basis >= 0 && !picture_read(run, psi, basis, easel)) {
        fail("out of memory");
    }
    picture_reduce(run, psi, M, v.field, v.at, easel, picture);
    if (ndim == 1) {
        for (int k = 0; k < kNumParts; ++k) {
            picture_reduce(run, psi, M, kFieldV + k, v.at, easel, profile + k * run.g.n[axis[0]]);
        }
    }
    if (v.parts != kNoParts) {
        if (v.parts != basis && !picture_read(run, psi, v.parts, easel)) {
            fail("out of memory");
        }
        const Field4& amp = picture_amplitudes(run, psi, v.parts, easel);
        const long count = static_cast<long>(run.g.n[axis[0]]) * (ndim == 2 ? run.g.n[axis[1]] : 1);
        for (int a = 0; a < 4; ++a) {
            picture_reduce(run, psi, M, kFieldAmp + 4 * v.parts + a, v.at, easel, parts + a * count);
            double sum = 0.0;
            for (long i = 0; i < run.g.N; ++i) {
                sum += norm2(amp.c[a][i]);
            }
            weight[a] = sum * run.g.dV;
        }
    }
    return ndim;
}

inline void thread_main(Session* s) {
    Run run{};
    bool alive = false;          // `run` holds a run
    std::FILE* notes = nullptr;  // what the engine says about it
    double* back = nullptr;      // the picture being drawn; swapped with the published one
    double* back_profile = nullptr;
    double* back_parts = nullptr;
    double weight[4] = {};
    Easel easel{};               // the arrays its pictures are computed in
    Film film{};                 // the wave function at the rows of this run
    float* trace_row = nullptr;  // a run on a line: the fields of the frame being kept
    int line = -1;               // and that line: its axis and points
    int line_n = 0;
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
            const double film_room = s->film_room;
            s->has_next = false;
            s->stage = Stage::Empty;
            s->ndim = 0;
            std::free(s->series.rows);
            s->series = Series{};
            trace_free(s->trace);
            std::free(s->picture);
            std::free(s->profile);
            std::free(s->parts);
            std::free(s->frame_t);
            s->picture = s->profile = s->parts = s->frame_t = nullptr;
            s->nframes = s->film_every = 0;
            hold.unlock();

            run_destroy(run);
            alive = false;
            easel_free(easel);
            std::free(film.data);
            film = Film{};
            std::free(trace_row);
            trace_row = nullptr;
            line = -1;
            std::free(back);
            std::free(back_profile);
            std::free(back_parts);
            back = back_profile = back_parts = nullptr;
            if (notes != nullptr) {
                std::fclose(notes);
            }
            notes = std::tmpfile();

            char why[kTextLen] = "";
            Series series{};
            Trace trace{};
            double* front = nullptr;
            double* front_profile = nullptr;
            double* front_parts = nullptr;
            double* frame_t = nullptr;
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
                back_profile = static_cast<double*>(std::calloc(kNumParts * points, sizeof(double)));
                back_parts = static_cast<double*>(std::calloc(4 * points, sizeof(double)));
                front = static_cast<double*>(std::calloc(points, sizeof(double)));
                front_profile = static_cast<double*>(std::calloc(kNumParts * points, sizeof(double)));
                front_parts = static_cast<double*>(std::calloc(4 * points, sizeof(double)));
                if (!easel_alloc(easel, run) || series.rows == nullptr || back == nullptr || back_profile == nullptr || back_parts == nullptr
                    || front == nullptr || front_profile == nullptr || front_parts == nullptr) {
                    fail("out of memory");
                }
                // the film: without it the run is still made, and only its present state is seen
                film = film_plan(run.g.N, run.steps / run.every, film_room);
                if (film.cap > 0) {
                    film.data = static_cast<cplx*>(
                        std::calloc(static_cast<std::size_t>(film.cap) * 4 * static_cast<std::size_t>(run.g.N), sizeof(cplx)));
                    frame_t = static_cast<double*>(std::calloc(static_cast<std::size_t>(film.cap), sizeof(double)));
                    if (film.data == nullptr || frame_t == nullptr) {
                        std::free(film.data);
                        std::free(frame_t);
                        frame_t = nullptr;
                        film = Film{};
                    }
                }
                // a run on a line keeps its film as fields too, for when it is an earlier run
                line = (film.cap > 0) ? line_axis(run.g) : -1;
                if (line >= 0) {
                    line_n = run.g.n[line];
                    const std::size_t frame = static_cast<std::size_t>(kNumFields) * static_cast<std::size_t>(line_n);
                    trace.values = static_cast<float*>(std::calloc(static_cast<std::size_t>(film.cap) * frame, sizeof(float)));
                    trace.t = static_cast<double*>(std::calloc(static_cast<std::size_t>(film.cap), sizeof(double)));
                    trace_row = static_cast<float*>(std::calloc(frame, sizeof(float)));
                    if (trace.values == nullptr || trace.t == nullptr || trace_row == nullptr) {
                        trace_free(trace);
                        std::free(trace_row);
                        trace_row = nullptr;
                        line = -1;
                    } else {
                        trace.cap = film.cap;
                        trace.n = line_n;
                        trace.axis = line;
                        trace.x0 = coord(run.g, line, 0);
                        trace.h = run.g.h[line];
                    }
                }
            }
            int axis[2] = {0, 0};
            const int ndim =
                (alive && have_view) ? take_picture(run, easel, film, frame_t, view, back, back_profile, back_parts, weight, axis) : 0;

            hold.lock();
            s->cfg = cfg;
            std::snprintf(s->why, kTextLen, "%s", why);
            read_back(notes, s->log, kLogLen);
            s->series = series;
            s->trace = trace;
            s->picture = front;
            s->profile = front_profile;
            s->parts = front_parts;
            s->frame_t = frame_t;
            s->film_every = (film.cap > 0) ? film.every : 0;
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
                std::swap(s->parts, back_parts);
                std::memcpy(s->weight, weight, sizeof weight);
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
                    // this row goes into the film if it is one of every `every`, or the last
                    const bool frame = film.count < film.cap
                                       && ((run.step / run.every) % film.every == 0 || reached == Stage::Finished);
                    if (frame) {
                        Field4 kept = film_frame(film, run.g.N, film.count);
                        field4_copy(run.g.N, run.psi, kept);
                    }
                    if (frame && line >= 0) {
                        int at[3] = {0, 0, 0};
                        at[line] = kKeep;
                        for (int f = 0; f < kNumFields; ++f) {
                            const int b = field_basis(f);
                            if (b >= 0 && b != field_basis(f - 1) && !picture_read(run, run.psi, b, easel)) {
                                fail("out of memory");
                            }
                            picture_reduce(run, run.psi, run.M, f, at, easel, back);  // back: scratch until the picture is taken
                            for (int i = 0; i < line_n; ++i) {
                                trace_row[f * line_n + i] = static_cast<float>(back[i]);
                            }
                        }
                    }
                    hold.lock();
                    if (s->series.nrows < s->series.cap) {
                        std::memcpy(s->series.rows + s->series.nrows * kNumColumns, values, sizeof values);
                        ++s->series.nrows;
                    }
                    if (frame) {
                        s->frame_t[film.count] = values[1];
                        s->nframes = ++film.count;
                    }
                    Trace& tr = s->trace;
                    if (frame && line >= 0 && tr.values != nullptr && tr.nframes < tr.cap) {
                        std::memcpy(tr.values + tr.nframes * kNumFields * line_n, trace_row,
                                    static_cast<std::size_t>(kNumFields) * static_cast<std::size_t>(line_n) * sizeof(float));
                        tr.t[tr.nframes++] = values[1];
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
        // the times of the frames are written by this thread alone
        const int ndim =
            (alive && have_view) ? take_picture(run, easel, film, s->frame_t, view, back, back_profile, back_parts, weight, axis) : 0;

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
            s->t = (ndim != 0 && view.frame != kNow) ? s->frame_t[view.frame] : run.dt * static_cast<double>(run.step);
            s->ndim = ndim;
            s->axis[0] = axis[0];
            s->axis[1] = axis[1];
            std::swap(s->picture, back);
            std::swap(s->profile, back_profile);
            std::swap(s->parts, back_parts);
            std::memcpy(s->weight, weight, sizeof weight);
            ++s->serial;
        }
    }
    hold.unlock();
    run_destroy(run);
    easel_free(easel);
    std::free(film.data);
    std::free(trace_row);
    std::free(back);
    std::free(back_profile);
    std::free(back_parts);
    if (notes != nullptr) {
        std::fclose(notes);
    }
}

}  // namespace session_detail

inline void session_open(Session& s) {
    s.film_room = kFilmMegabytes;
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
    trace_free(s.trace);
    std::free(s.picture);
    std::free(s.profile);
    std::free(s.parts);
    std::free(s.frame_t);
    s.series = Series{};
    s.picture = s.profile = s.parts = s.frame_t = nullptr;
    s.nframes = 0;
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

// Asks for another picture of the wave function; it is taken at once, whether
// the run is going or not: from the present state (view.frame = kNow) or from
// a frame of the film, 0 <= view.frame < nframes.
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

// The same for the film of a run on a line as fields (empty for other grids).
inline Trace session_take_trace(Session& s) {
    std::lock_guard<std::mutex> hold(s.lock);
    const Trace out = s.trace;
    s.trace = Trace{};
    return out;
}

}  // namespace dirac
