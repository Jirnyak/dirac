#pragma once
// A run on a thread, for the window. What the window sees of a run is a Take: the numbers of its rows, and its film, psi
// itself at the rows, which can be asked later what the run was not asked. A picture is never taken from the core that runs:
// a second core, the eye, is posed by the same config, a frame of the film is put into it, and it is looked at. So a run is
// the same whether it is watched or not.

#include "../kernel/shell.hpp"

#include <condition_variable>
#include <cstdlib>
#include <mutex>
#include <thread>

namespace window {

using namespace kernel;

constexpr int kMaxTakes = 8;          // the present run and seven earlier ones
constexpr int kMaxPanels = 9;
constexpr int kMaxAsks = 48;           // of all panels, part by part
constexpr long kLogLen = 1 << 15;
constexpr double kFilmMegabytes = 1024.0;  // for all films together; with less a film keeps every second row, every third ..

struct Take {
    Config cfg;
    char label[96];
    int slot;          // its colour
    Setup* eye;        // nullptr: the config was refused
    int columns;       // the questions that the run answered itself, the first ones of the eye
    double* rows;      // nrows x (2 + columns): the step, the time, the answers
    long nrows, cap_rows;
    cplx* film;
    double* film_t;
    long frames, cap_frames, every, frame_bytes;
    double* late[kMaxSees];     // the answers to the later ones, a number a frame
    long late_n[kMaxSees];
};

enum Stage { kIdle, kPreparing, kRunning, kFinished, kStopped, kRefused };

// What a panel asks: a question of the config by its name, the basis it is asked in ("": there is none in it), which of its
// parts (0: all, or it has none), and over what, the points of r, those of k, or time (kAny). Over points it keeps one axis or
// two, by their numbers as in x1, x2, the smaller one first; 0, 0 are the first two there are, or the only one.
struct Question {
    char name[kKeyLen], basis[kKeyLen];
    int part;
    Space over;
    int axis[2];
};
inline bool same_basis(const Phrase& f, const char* basis) { return std::strcmp(f.basis != nullptr ? f.basis : "", basis) == 0; }
inline int see_at(const Setup& s, const Question& q) {
    for (int m = 0; m < s.sees; ++m) {
        if (s.see[m].part == q.part && std::strcmp(s.see[m].name, q.name) == 0 && same_basis(s.see[m], q.basis)) {
            return m;
        }
    }
    return -1;
}
// How many parts it has here: 0 if it is asked as a whole, -1 if there is no such question.
inline int parts_in(const Setup& s, const Question& q) {
    int n = -1;
    for (int m = 0; m < s.sees; ++m) {
        if (std::strcmp(s.see[m].name, q.name) == 0 && same_basis(s.see[m], q.basis)) {
            n = s.see[m].part > n ? s.see[m].part : n;
        }
    }
    return n;
}
inline bool same_question(const Question& a, const Question& b) {
    return a.over == b.over && a.part == b.part && a.axis[0] == b.axis[0] && a.axis[1] == b.axis[1] && std::strcmp(a.name, b.name) == 0
           && std::strcmp(a.basis, b.basis) == 0;
}
// Is it something itself, a function that the equation is made of or psi, and no mean? It is seen over places.
inline bool is_given(const Setup& s, const Question& q) {
    for (int m = 0; m < s.sees; ++m) {
        if (std::strcmp(s.see[m].name, q.name) == 0) {
            return s.see[m].i.column != nullptr;
        }
    }
    return false;
}
// The question as it is asked in this problem: with its own axes if they are all there; and a plane shows one part.
inline Question settled(const Setup& s, Question q) {
    q.over = is_given(s, q) ? kR : q.over;
    bool there = q.axis[0] > 0 && q.over != kAny;
    for (const int d : q.axis) {
        there = there && (d == 0 || s.box.n[d - 1] > 1);
    }
    if (!there) {
        q.axis[0] = q.axis[1] = 0;
        for (int d = 1; d <= kAxes && q.over != kAny && q.axis[1] == 0; ++d) {
            if (s.box.n[d - 1] > 1) {
                q.axis[q.axis[0] == 0 ? 0 : 1] = d;
            }
        }
    }
    const int parts = parts_in(s, q);
    q.part = q.part > parts ? 0 : q.part;
    q.part = q.part == 0 && q.axis[1] > 0 && parts > 0 ? 1 : q.part;
    return q;
}

// What is wanted of the looker: the pictures of some panels, and numbers over time that the run has not given.
struct View {
    Question ask[kMaxAsks];       // settled, one part each
    int at[kMaxAsks][kAxes];      // along every axis: kKeep, kSum, or a point
    int count;
    long serial_of_takes;         // changes when a run is started or forgotten
    int take[kMaxTakes], takes;   // pictures of these runs; a plane is that of the first alone
    long frame[kMaxTakes];
    int all;                      // numbers of all runs, up to these frames
    long film[kMaxTakes];
};
inline bool same_view(const View& a, const View& b) { return std::memcmp(&a, &b, sizeof a) == 0; }

struct Picture {
    View view;
    int n[kMaxAsks][2];              // points along the axes that are kept; the second is 1 for a line
    double* value;
    long from[kMaxTakes][kMaxAsks];  // where the points of an answer begin; -1: there is none
    long total, room, serial;
};

struct Session {
    std::thread runner, looker;
    std::mutex lock;  // guards all below but the numbers a Take already has
    std::condition_variable wake;
    bool quit, start, paused, stop, look;
    Config next;
    char next_label[96];
    int next_slot;
    View want;

    Take take[kMaxTakes];
    int takes;                 // the last one is the present run
    long serial_of_takes;
    bool looking;              // the eyes are in use: no take may go
    Stage stage;
    char why[kWhyLen], log[kLogLen];
    long step, steps;
    double seconds_a_step;
    Picture front;
};

namespace detail {

inline void take_free(Take& t) {
    setup_free(t.eye);
    std::free(t.rows);
    std::free(t.film);
    std::free(t.film_t);
    for (double* const late : t.late) {
        std::free(late);
    }
    t = Take{};
}
inline void log_add(Session& s, const char* text) {
    const std::size_t n = std::strlen(s.log);
    std::snprintf(s.log + n, kLogLen - n, "%s\n", text);
}

struct Clock {
    Session* s;
    Take* t;
    double since;
    long from;
};
inline double now() {
    timespec t;
    timespec_get(&t, TIME_UTC);
    return static_cast<double>(t.tv_sec) + 1e-9 * static_cast<double>(t.tv_nsec);
}

inline void say(void* who, const char* text) {
    Session& s = *static_cast<Clock*>(who)->s;
    std::lock_guard<std::mutex> hold(s.lock);
    log_add(s, text);
}
inline bool going(void* who, long step, long steps) {
    Clock& c = *static_cast<Clock*>(who);
    Session& s = *c.s;
    const double t = now();
    std::unique_lock<std::mutex> hold(s.lock);
    s.step = step, s.steps = steps;
    if (step > c.from && t > c.since + 0.2) {
        s.seconds_a_step = (t - c.since) / static_cast<double>(step - c.from);
        c.since = t, c.from = step;
    }
    if (s.paused) {
        s.wake.wait(hold, [&] { return s.quit || s.stop || !s.paused; });
        c.since = now(), c.from = step;
    }
    return !s.quit && !s.stop;
}
inline bool row(void* who, Setup& run, long step, double t, const double* value) {
    Clock& c = *static_cast<Clock*>(who);
    Take& k = *c.t;
    if (k.nrows < k.cap_rows) {
        double* const to = k.rows + k.nrows * (2 + k.columns);
        to[0] = static_cast<double>(step), to[1] = t;
        std::memcpy(to + 2, value, static_cast<std::size_t>(k.columns) * sizeof(double));
    }
    const bool last = k.nrows + 1 == k.cap_rows;
    const bool frame = k.frames < k.cap_frames && (k.nrows % k.every == 0 || last) && step >= run.from;  // psi is that of this row
    if (frame) {
        state_out(*run.core, run.functions, k.film + k.frames * (k.frame_bytes / static_cast<long>(sizeof(cplx))));
        k.film_t[k.frames] = t;
    }
    std::lock_guard<std::mutex> hold(c.s->lock);
    c.s->stage = kRunning;
    k.nrows += k.nrows < k.cap_rows ? 1 : 0;
    k.frames += frame ? 1 : 0;
    return true;
}

// The memory of a take: its rows, and a film of as many of them as there is room for, the first and the last among them.
inline bool take_make(Take& t, double megabytes) {
    const Setup& s = *t.eye;
    t.columns = s.sees;
    t.cap_rows = (s.span > 0.0 ? s.rows : 0) + 1;
    t.frame_bytes = state_out(*s.core, s.functions, nullptr);
    const long room = static_cast<long>(megabytes * 1048576.0 / static_cast<double>(t.frame_bytes));
    t.every = 1;
    while (room >= 3 && t.cap_rows / t.every + 2 > room) {
        ++t.every;
    }
    t.cap_frames = room < 3 ? 1 : t.cap_rows / t.every + 2;
    t.every = room < 3 ? t.cap_rows : t.every;  // no room for a film: the first state alone
    t.rows = static_cast<double*>(std::calloc(static_cast<std::size_t>(t.cap_rows * (2 + t.columns)), sizeof(double)));
    t.film = static_cast<cplx*>(std::malloc(static_cast<std::size_t>(t.cap_frames) * static_cast<std::size_t>(t.frame_bytes)));
    t.film_t = static_cast<double*>(std::calloc(static_cast<std::size_t>(t.cap_frames), sizeof(double)));
    return t.rows != nullptr && t.film != nullptr && t.film_t != nullptr;
}

inline void runner_main(Session* sp) {
    Session& s = *sp;
    std::unique_lock<std::mutex> hold(s.lock);
    for (;;) {
        s.wake.wait(hold, [&] { return s.quit || s.start; });
        if (s.quit) {
            return;
        }
        s.start = s.stop = s.paused = false;
        s.stage = kPreparing;
        s.why[0] = s.log[0] = '\0';
        s.step = s.steps = 0;
        s.seconds_a_step = 0.0;
        s.wake.wait(hold, [&] { return !s.looking; });
        Take& t = s.take[s.takes];
        t = Take{};
        t.cfg = s.next;
        std::snprintf(t.label, sizeof t.label, "%s", s.next_label);
        t.slot = s.next_slot;
        double used = 0.0;
        for (int k = 0; k < s.takes; ++k) {
            used += static_cast<double>(s.take[k].cap_frames) * static_cast<double>(s.take[k].frame_bytes) / 1048576.0;
        }
        hold.unlock();

        char why[kWhyLen] = "";
        std::FILE* const notes = std::tmpfile();
        Setup* const run = setup_make(t.cfg, notes, why);
        t.eye = run != nullptr ? setup_make(t.cfg, nullptr, why) : nullptr;
        if (t.eye != nullptr && !take_make(t, kFilmMegabytes - used)) {
            std::snprintf(why, sizeof why, "out of memory");
        }
        if (t.eye != nullptr) {
            setup_given(*t.eye);  // after the questions that the run answers
        }
        hold.lock();
        if (notes != nullptr) {
            std::rewind(notes);
            const std::size_t n = std::fread(s.log, 1, kLogLen / 2, notes);
            s.log[n] = '\0';
            std::fclose(notes);
        }
        if (why[0] != '\0') {
            take_free(t);
            s.stage = kRefused;
            std::memcpy(s.why, why, sizeof why);
            hold.unlock();
            setup_free(run);
            hold.lock();
            continue;
        }
        ++s.takes;
        ++s.serial_of_takes;
        hold.unlock();

        Clock clock = {sp, &t, now(), 0};
        const Watch watch = {&clock, row, going, say};
        const bool ok = setup_run(*run, watch);
        hold.lock();
        s.stage = ok ? kFinished : run->why[0] != '\0' ? kRefused : kStopped;
        std::memcpy(s.why, run->why, sizeof s.why);
        hold.unlock();
        setup_free(run);
        hold.lock();
    }
}

inline void frame_in(const Take& t, long frame) { state_in(*t.eye->core, t.eye->functions, t.film + frame * (t.frame_bytes / static_cast<long>(sizeof(cplx)))); }
// The questions over time that came later than the run: a number for every frame that has none yet.
inline void late_take(Session& s, const View& v) {
    for (int k = 0; k < v.all; ++k) {
        Take& t = s.take[k];
        for (int q = 0; q < v.count; ++q) {
            const int m = v.ask[q].over == kAny ? see_at(*t.eye, v.ask[q]) : -1;
            if (m < t.columns) {
                continue;
            }
            if (t.late[m] == nullptr) {
                t.late[m] = static_cast<double*>(std::calloc(static_cast<std::size_t>(t.cap_frames), sizeof(double)));
            }
            const Phrase& see = t.eye->see[m];
            for (long i = t.late_n[m]; t.late[m] != nullptr && i < v.film[k]; ++i) {
                frame_in(t, i);
                t.late[m][i] = measure(*t.eye->core, see.O, see.i, see.j, t.film_t[i]).re;
            }
        }
    }
}

// The numbers of a picture, a density: what `look` gives over the spacing of the axes that are kept.
inline void picture_take(const Session& s, const View& v, Picture& p) {
    p.view = v;
    p.total = 0;
    const Setup& first = *s.take[v.take[0]].eye;
    double cell[kMaxAsks];
    for (int q = 0; q < v.count; ++q) {
        cell[q] = 1.0;
        for (int k = 0; k < 2; ++k) {
            const int d = v.ask[q].axis[k] - 1;
            p.n[q][k] = d < 0 ? 1 : first.box.n[d];
            cell[q] *= d < 0 ? 1.0 : v.ask[q].over == kR ? first.box.L[d] / first.box.n[d] : 2.0 * 3.14159265358979323846 / first.box.L[d];
        }
    }
    for (int k = 0; k < v.takes; ++k) {
        const Setup& eye = *s.take[v.take[k]].eye;
        for (int q = 0; q < v.count; ++q) {
            bool there = v.ask[q].over != kAny && (k == 0 || p.n[q][1] == 1) && see_at(eye, v.ask[q]) >= 0;
            for (int d = 0; there && d < kAxes; ++d) {  // on the same grid along the axes that are seen
                const int at = v.at[q][d];
                there = at == kKeep ? eye.box.n[d] == first.box.n[d] && eye.box.L[d] == first.box.L[d] : at < eye.box.n[d];
            }
            p.from[k][q] = there ? p.total : -1;
            p.total += there ? static_cast<long>(p.n[q][0]) * p.n[q][1] : 0;
        }
    }
    if (p.total > p.room) {
        std::free(p.value);
        p.value = static_cast<double*>(std::malloc(static_cast<std::size_t>(p.total) * sizeof(double)));
        p.room = p.value != nullptr ? p.total : 0;
    }
    for (int k = 0; k < v.takes; ++k) {
        const Take& t = s.take[v.take[k]];
        bool put = false;  // the frame, into the eye
        for (int q = 0; q < v.count; ++q) {
            if (p.from[k][q] < 0) {
                continue;
            }
            if (!put && p.room > 0) {
                frame_in(t, v.frame[k]);
                put = true;
            }
            const Phrase& see = t.eye->see[see_at(*t.eye, v.ask[q])];  // by its name: another config may count them otherwise
            double* const to = p.value + p.from[k][q];
            if (!put || !look(*t.eye->core, see.O, see.i, see.j, t.film_t[v.frame[k]], v.ask[q].over, v.at[q], to)) {
                p.from[k][q] = -1;
                continue;
            }
            for (long i = 0; i < static_cast<long>(p.n[q][0]) * p.n[q][1]; ++i) {
                to[i] /= cell[q];
            }
        }
    }
}

inline void looker_main(Session* sp) {
    Session& s = *sp;
    Picture back{};
    std::unique_lock<std::mutex> hold(s.lock);
    for (;;) {
        s.wake.wait(hold, [&] { return s.quit || s.look; });
        if (s.quit) {
            break;
        }
        s.look = false;
        const View v = s.want;
        if (v.serial_of_takes != s.serial_of_takes || v.takes == 0 || v.count == 0) {
            continue;
        }
        s.looking = true;
        hold.unlock();
        late_take(s, v);
        picture_take(s, v, back);
        hold.lock();
        for (int k = 0; k < v.all; ++k) {
            for (int q = 0; q < v.count; ++q) {
                const int m = v.ask[q].over == kAny ? see_at(*s.take[k].eye, v.ask[q]) : -1;
                if (m >= s.take[k].columns && s.take[k].late[m] != nullptr) {
                    s.take[k].late_n[m] = v.film[k];
                }
            }
        }
        s.looking = false;
        back.serial = s.front.serial + 1;
        const Picture shown = s.front;
        s.front = back;
        back = shown;
        s.wake.notify_all();
    }
    std::free(back.value);
}

}  // namespace detail

inline void session_open(Session& s) {
    s.runner = std::thread(detail::runner_main, &s);
    s.looker = std::thread(detail::looker_main, &s);
}
inline void session_close(Session& s) {
    {
        std::lock_guard<std::mutex> hold(s.lock);
        s.quit = true;
    }
    s.wake.notify_all();
    s.runner.join();
    s.looker.join();
    for (int k = 0; k < s.takes; ++k) {
        detail::take_free(s.take[k]);
    }
    std::free(s.front.value);
}
inline bool session_busy(const Session& s) { return s.start || s.stage == kPreparing || s.stage == kRunning; }
// Drops the first runs until `keep` are left. Not while one is running.
inline void session_forget(Session& s, int keep) {
    std::unique_lock<std::mutex> hold(s.lock);
    s.wake.wait(hold, [&] { return !s.looking; });
    while (s.takes > keep) {
        detail::take_free(s.take[0]);
        for (int k = 1; k < s.takes; ++k) {
            s.take[k - 1] = s.take[k];
        }
        s.take[--s.takes] = Take{};
        ++s.serial_of_takes;
    }
}
inline void session_start(Session& s, const Config& cfg, const char* label, int slot) {
    {
        std::lock_guard<std::mutex> hold(s.lock);
        s.next = cfg;
        std::snprintf(s.next_label, sizeof s.next_label, "%s", label);
        s.next_slot = slot;
        s.start = true;
    }
    s.wake.notify_all();
}
// Asks the runs that are there what c asks and they have not been asked; q becomes the first of these questions, over what it
// was. It is refused if the last run cannot answer.
inline bool session_see(Session& s, const Config& c, Question& q, char why[kWhyLen]) {
    std::unique_lock<std::mutex> hold(s.lock);
    s.wake.wait(hold, [&] { return !s.looking; });
    if (s.takes == 0) {
        return true;
    }
    Setup& eye = *s.take[s.takes - 1].eye;
    const int first = eye.sees;
    if (!setup_see(eye, c, why)) {
        return false;
    }
    char other[kWhyLen];
    for (int k = 0; k + 1 < s.takes; ++k) {
        setup_see(*s.take[k].eye, c, other);  // an earlier run may be of another problem
    }
    if (first < eye.sees) {
        std::snprintf(q.name, sizeof q.name, "%s", eye.see[first].name);
        std::snprintf(q.basis, sizeof q.basis, "%s", eye.see[first].basis != nullptr ? eye.see[first].basis : "");
        q.part = 0;
    }
    return true;
}
inline void session_pause(Session& s, bool on) {
    {
        std::lock_guard<std::mutex> hold(s.lock);
        s.paused = on;
    }
    s.wake.notify_all();
}
inline void session_stop(Session& s) {
    {
        std::lock_guard<std::mutex> hold(s.lock);
        s.stop = true;
    }
    s.wake.notify_all();
}

}  // namespace window
