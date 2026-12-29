#pragma once
// The doors of the machine: the only code that knows on what it runs. Memory, a loop over the points, a sum over them,
// the Fourier transform. This is the body for the threads of one machine.

#include "doors.hpp"
#include "factor.hpp"

#include <condition_variable>
#include <mutex>
#include <new>
#include <system_error>
#include <thread>

namespace kernel {

constexpr int kMaxThreads = 256;

// A periodic box: axis d has n[d] points, a power of two, over the length L[d]; with 1 point, or left at 0, it is off.
// The dimension of a run is the number of axes that are on, and no axis is unlike another.
// Point (i0, i1, ..) is stored at i0 + n[0] (i1 + n[1] (i2 + ..)), in r and in k alike.
struct Grid {
    int n[kAxes];
    double L[kAxes], h[kAxes];
    long stride[kAxes], N;
    double dV;
};
// nullptr, or the reason why there is no such grid.
inline const char* grid_make(Grid& g, const int n[kAxes], const double L[kAxes]) {
    g = Grid{};
    g.N = 1;
    g.dV = 1.0;
    for (int d = 0; d < kAxes; ++d) {
        if (n[d] != 0 && n[d] != 1 && (n[d] < 8 || (n[d] & (n[d] - 1)) != 0)) {
            return "grid: an axis has 1 point (it is off) or a power of two, 8 or more";
        }
        if (n[d] > 1 && !(L[d] > 0.0 && std::isfinite(L[d]))) {
            return "grid: the length of an axis must be positive";
        }
        if (static_cast<double>(g.N) * n[d] > 0x1p62) {
            return "grid: too many points";
        }
        g.n[d] = n[d] > 1 ? n[d] : 1;
        g.L[d] = n[d] > 1 ? L[d] : 1.0;
        g.h[d] = g.L[d] / g.n[d];
        g.stride[d] = g.N;
        g.N *= g.n[d];
        g.dV *= n[d] > 1 ? g.h[d] : 1.0;
    }
    return g.N >= kBlock ? nullptr : "grid: every axis is off";
}

// The places of the points of the block at i less the centre: in r the shortest way round the box, in k the plain
// difference. The wave numbers are -n/2 .. n/2 - 1 times 2 pi / L, with no exception. Along an axis of one point nothing
// changes: the place is 0, and the wave vector 0 less the centre, which a vector potential across the axes in use may be.
KERNEL_HD inline void place(const Grid& g, Space s, long i, const double centre[kAxes], double x[kAxes][kBlock]) {
    for (int d = 0; d < kAxes; ++d) {
        if (g.n[d] == 1) {
            for (int e = 0; e < kBlock; ++e) {
                x[d][e] = s == kR ? 0.0 : -centre[d];
            }
            continue;
        }
        const double c = s == kR ? std::remainder(centre[d], g.L[d]) : centre[d], half = 0.5 * g.L[d];
        for (int e = 0; e < kBlock; ++e) {
            const long j = ((i + e) / g.stride[d]) & (g.n[d] - 1);  // n is a power of two
            const double wave = 2.0 * kPi * static_cast<double>(2 * j < g.n[d] ? j : j - g.n[d]) / g.L[d] - c;
            const double here = -half + static_cast<double>(j) * g.h[d] - c;
            x[d][e] = s == kK ? wave : here > half ? here - g.L[d] : here < -half ? here + g.L[d] : here;
        }
    }
}

inline void* take(std::size_t bytes) { return std::calloc(bytes, 1); }  // zeroed; nullptr if it cannot be had

// The threads that do the work of the doors, the one that calls among them. Between two doors the others sleep. Nothing that is
// computed depends on their number.
struct Team {
    int n, busy;
    bool over;
    long turn;  // the number of the piece of work they are at
    void (*work)(const void* what, int who);
    const void* what;
    std::mutex lock;
    std::condition_variable begin, end;
    std::thread at[kMaxThreads];
};
inline void team_free(Team* t) {
    if (t == nullptr) {
        return;
    }
    {
        std::lock_guard<std::mutex> hold(t->lock);
        t->over = true;
    }
    t->begin.notify_all();
    for (std::thread& one : t->at) {
        if (one.joinable()) {
            one.join();
        }
    }
    delete t;
}
inline Team* team_make(int n) {  // nullptr if they cannot be had
    Team* const t = new (std::nothrow) Team{};
    if (t == nullptr) {
        return nullptr;
    }
    t->n = n;
    try {
        for (int who = 1; who < n; ++who) {
            t->at[who] = std::thread([t, who] {
                std::unique_lock<std::mutex> hold(t->lock);
                for (long done = 0;; ++done) {
                    t->begin.wait(hold, [&] { return t->over || t->turn > done; });
                    if (t->over) {
                        return;
                    }
                    hold.unlock();
                    t->work(t->what, who);
                    hold.lock();
                    if (--t->busy == 0) {
                        t->end.notify_one();
                    }
                }
            });
        }
    } catch (const std::system_error&) {
        team_free(t);
        return nullptr;
    }
    return t;
}
// f(from, to, who): the numbers 0 .. count - 1, a run of them for every thread.
template <class F>
inline void share(Team& t, long count, F f) {
    if (t.n == 1 || count <= 1) {
        f(0L, count, 0);
        return;
    }
    const auto part = [&](int who) { f(count * who / t.n, count * (who + 1) / t.n, who); };
    {
        std::lock_guard<std::mutex> hold(t.lock);
        t.work = [](const void* what, int who) { (*static_cast<decltype(&part)>(what))(who); };
        t.what = &part;
        t.busy = t.n - 1;
        ++t.turn;
    }
    t.begin.notify_all();
    part(0);
    std::unique_lock<std::mutex> hold(t.lock);
    t.end.wait(hold, [&] { return t.busy == 0; });
}

// f(i) for the first point i of every block of kBlock points; it writes at the points of its own block and nowhere else.
template <class F>
inline void loop(Team& t, long N, F f) {
    share(t, N / kBlock, [&](long from, long to, int) {
        for (long q = from; q < to; ++q) {
            f(q * kBlock);
        }
    });
}

// The same, and f(i, out) says M numbers, none below zero, of which the largest are kept.
template <int M, class F>
inline void most(Team& t, long N, F f, double out[M]) {
    double all[kMaxThreads][M] = {};
    share(t, N / kBlock, [&](long from, long to, int who) {
        double here[M] = {};
        for (long q = from; q < to; ++q) {
            f(q * kBlock, here);
        }
        std::memcpy(all[who], here, sizeof here);
    });
    for (int m = 0; m < M; ++m) {
        out[m] = 0.0;
        for (int who = 0; who < t.n; ++who) {
            out[m] = std::fmax(out[m], all[who][m]);
        }
    }
}

// M sums over all points. f(i, out) adds what the block at i has. The sum is a tree, halves of halves, so its bits do not
// depend on how the grid is cut into parts.
template <int M, class F>
inline void branch(long from, long N, const F& f, double out[M]) {
    if (N == kBlock) {
        f(from, out);
        return;
    }
    double b[M] = {};
    branch<M>(from, N / 2, f, out);
    branch<M>(from + N / 2, N / 2, f, b);
    for (int m = 0; m < M; ++m) {
        out[m] += b[m];
    }
}
template <int M, class F>
inline void sum(Team& t, long N, F f, double out[M]) {
    double part[2 * kMaxThreads][M] = {};
    long parts = 1;  // the branches that are done side by side
    while (parts < t.n && N / parts > kBlock) {
        parts *= 2;
    }
    share(t, parts, [&](long from, long to, int) {
        for (long q = from; q < to; ++q) {
            branch<M>(q * (N / parts), N / parts, f, part[q]);
        }
    });
    for (; parts > 1; parts /= 2) {
        for (long q = 0; q < parts / 2; ++q) {
            for (int m = 0; m < M; ++m) {
                part[q][m] = part[2 * q][m] + part[2 * q + 1][m];
            }
        }
    }
    std::memcpy(out, part[0], M * sizeof(double));
}

// ------------------------------------------------------------- the transform
//
//   forward  F(k) = sum_r f(r) e^{-i k.r},   back  f(r) = 1/N sum_k F(k) e^{+i k.r}
//
// Its factors are of modulus one to 1e-32 as every factor is: with a transform that keeps them as cos and sin the norm
// drifts by about one rounding a step. A product with one is rounded twice and not once, the correction first: that much
// does not drift, and it is a sixth of the time of a step.

struct Fourier {
    Unit* w[kAxes];  // w[d][j] = e^{-2 pi i j / n[d]}, j < n[d] / 2
};

// cos and sin are taken of angles of the first eighth of the circle, the rest by exchange and by a quarter turn: the
// quarter turn is then -i exactly, and no factor adds a term below the last digit.
inline cplx root_of_unity(int j, int n) {
    const int quarter = n / 4, r = j % quarter;
    const bool past = 2 * r > quarter;
    const double a = 2.0 * kPi * (past ? quarter - r : r) / n;
    const double c = past ? std::sin(a) : std::cos(a), s = past ? std::cos(a) : std::sin(a);
    return j < quarter ? cplx{c, -s} : cplx{0.0 - s, -c};
}
inline void fourier_free(Fourier& f) {
    for (int d = 0; d < kAxes; ++d) {
        std::free(f.w[d]);
        f.w[d] = nullptr;
    }
}
inline bool fourier_make(Fourier& f, const Grid& g) {
    f = Fourier{};
    for (int d = 0; d < kAxes; ++d) {
        const int half = g.n[d] / 2;
        if (half == 0) {
            continue;
        }
        f.w[d] = static_cast<Unit*>(take(static_cast<std::size_t>(half) * sizeof(Unit)));
        if (f.w[d] == nullptr) {
            fourier_free(f);
            return false;
        }
        for (int j = 0; j < half; ++j) {
            f.w[d][j] = unit(root_of_unity(j, g.n[d]));
        }
    }
    return true;
}

// `count` neighbouring lines of n points, `stride` apart, in place.
inline void fourier_lines(cplx* a, int n, long stride, long count, const Unit* w, bool back) {
    for (int i = 1, j = 0; i < n; ++i) {
        int bit = n >> 1;
        for (; (j & bit) != 0; bit >>= 1) {
            j ^= bit;
        }
        j ^= bit;
        for (long c = 0; i < j && c < count; ++c) {
            const cplx t = a[i * stride + c];
            a[i * stride + c] = a[j * stride + c];
            a[j * stride + c] = t;
        }
    }
    for (long len = 2; len <= n; len *= 2) {
        for (long s = 0; s < n; s += len) {
            for (long k = 0; k < len / 2; ++k) {
                const Unit u = back ? conj(w[k * (n / len)]) : w[k * (n / len)];
                cplx* const x = a + (s + k) * stride;
                cplx* const y = x + len / 2 * stride;
                for (long c = 0; c < count; ++c) {
                    const cplx z = y[c], p = x[c];
                    const cplx v = {std::fma(z.re, u.w.re, std::fma(-z.im, u.w.im, z.re * u.lo.re - z.im * u.lo.im)),
                                    std::fma(z.im, u.w.re, std::fma(z.re, u.w.im, z.re * u.lo.im + z.im * u.lo.re))};
                    x[c] = p + v;
                    y[c] = p - v;
                }
            }
        }
    }
}
// So many fields, one after another.
inline void transform(Team& t, const Grid& g, const Fourier& f, cplx* a, int fields, bool back) {
    for (int d = 0; d < kAxes; ++d) {
        const long run = g.stride[d], count = run < g.n[0] ? run : g.n[0], side = run / count, whole = run * g.n[d];
        share(t, g.n[d] > 1 ? fields * (g.N / whole) * side : 0, [&](long from, long to, int) {
            for (long q = from; q < to; ++q) {
                fourier_lines(a + q / side * whole + q % side * count, g.n[d], run, count, f.w[d], back);
            }
        });
    }
    const double s = 1.0 / static_cast<double>(g.N);  // a power of two: exact
    loop(t, back ? fields * g.N : 0, [&](long i) {
        for (int e = 0; e < kBlock; ++e) {
            a[i + e] = s * a[i + e];
        }
    });
}

}  // namespace kernel
