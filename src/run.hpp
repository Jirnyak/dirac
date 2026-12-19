#pragma once
// One simulation from start to finish: create it from a Config, prepare it,
// advance it, read a row of observables or a field on the grid whenever
// wanted, destroy it. The console program and the window are both thin callers
// of these functions; nothing here knows about either of them, and nothing
// here stops the program on bad input: a run that cannot be made is refused
// with the reason.
//
//   run_create     allocate everything, build V and the packet, fix the time step
//   run_prepare    the energy filter, if asked for (in pieces, so it can be watched)
//   run_sample     one row of observables              run_write_row    the same as CSV
//   run_advance    time steps                          run_steps_to_row how many to the next row
//   run_reduce     a field on a line or a plane        run_snapshot     all fields, as CSV
//   run_destroy
//
// Which equation is solved is one of the parameters (Params::equation); the
// engine is the same for all of them.

#include "core.hpp"
#include "fft.hpp"
#include "filter.hpp"
#include "observe.hpp"
#include "packet.hpp"
#include "params.hpp"
#include "potential.hpp"
#include "rhs.hpp"
#include "rk4.hpp"
#include "split.hpp"

#include <cfloat>
#include <climits>

namespace dirac {

// Columns of a row of observables, in order.
//   energy = kinetic + potential, counted from m c^2
//   x..wz    mean position and rms widths             vx..vz  mean velocity, d<r>/dt
//   sx..sz   <Sigma>
//   mx..mz   mean spin (use this one to follow a spin rotation)
//   lx..lz   orbital angular momentum about `origin`
//   rate_*   spin precession rate of first-order (Pauli) theory, <grad V x p> / 2 m^2 c^2
//   turn_*   angle by which the mean spin has turned about each axis since the start
//   first_*  time integral of rate_*; turn / first compares the full equation with first order
//   soc_factor  relativistic reduction of the spin-orbit coefficient for the momenta present
//   n1..n4   weight of each of the four components; they add up to 1
//   lower    weight of the lower components, n3 + n4  p_minus  weight of negative-energy solutions
//   probe_*, flux_*  the detector slab (zero when it is off)
//   absorbed  the part of the norm taken by the absorbing potential so far: norm + absorbed
//             stays at the norm of the start (zero without an absorbing part)
// turn_* and first_* are accumulated from one row to the next.
inline const char* const kColumns[] = {
    "step", "t", "norm", "energy", "kinetic", "potential", "x", "y", "z", "wx", "wy", "wz",
    "vx", "vy", "vz", "sx", "sy", "sz", "mx", "my", "mz", "lx", "ly", "lz",
    "rate_x", "rate_y", "rate_z", "turn_x", "turn_y", "turn_z", "first_x", "first_y", "first_z",
    "soc_factor", "n1", "n2", "n3", "n4", "lower", "p_minus",
    "probe_norm", "probe_sx", "probe_sy", "probe_sz", "flux_lo", "flux_hi", "absorbed",
};
constexpr int kNumColumns = static_cast<int>(sizeof(kColumns) / sizeof(kColumns[0]));

// Local quantities on the grid, in order: probability density, probability
// current density, spin density (units of hbar/2), the density of each of the
// four components (rho = rho1 + rho2 + rho3 + rho4), then the parts of the local
// term in the order of kParts: V, S, W.
inline const char* const kFields[] = {"rho", "jx", "jy", "jz", "sx", "sy", "sz", "rho1", "rho2",
                                      "rho3", "rho4", "V",  "S",  "W"};
constexpr int kNumFields = static_cast<int>(sizeof(kFields) / sizeof(kFields[0]));
constexpr int kFieldJ = 1;     // where jx, sx, rho1 and V stand in kFields
constexpr int kFieldS = 4;
constexpr int kFieldComp = 7;
constexpr int kFieldV = 11;    // part k of the local term is the field kFieldV + k

struct Run {
    Config cfg;
    Grid g;
    Stencil st;
    Fft fft;
    Field4 psi;
    Field4 work;
    Field4 work2;
    Rk4Work rk;
    LocalTerm M;       // the local term at the time it was last asked for (run_potential)
    double* V;         // its electrostatic part, M.part[kPartV]
    bool varies;       // it depends on time: a parameter of a term follows a law
    double absorbed;   // the part of the norm its absorbing part has taken so far
    double* field[6];  // position about `origin` (0..2) and grad V (3..5), for cross_momentum
    double* cur[3];    // scratch: the current density of the state last asked about (run_current)
    double max_abs_V;  // the largest energy of the local term at a point, |V| + |S| + W;
                       // of one that varies, the largest at the output rows
    double dt;         // the time step in use
    long every;        // steps between output rows
    long steps;        // steps of the whole run
    long step;         // steps done since the start of the run proper
    TurnMeter meter;
    // the preparation (energy filter); see run_prepare
    int prep_pass;     // pass in progress, counted from 1
    bool prep_open;    // that pass has started
    long prep_s;       // steps of that pass already made
    long prep_n;       // steps in one pass
    Filter prep_flt;
    long prep_done;    // steps of all passes made so far
    long prep_total;   // steps of all passes
};

constexpr long kNoLimit = LONG_MAX;

// The local term at the time t, into r.M: every term is added to its part.
// The terms of a potential that varies were checked at every time it is asked
// for when the run was made.
inline void run_potential(Run& r, double t) {
    for (int k = 0; k < kNumParts; ++k) {
        if (r.M.part[k] != nullptr) {
            std::memset(r.M.part[k], 0, static_cast<std::size_t>(r.g.N) * sizeof(double));
        }
    }
    for (int k = 0; k < r.cfg.npot; ++k) {
        potential_add(r.g, r.cfg.pot[k], t, r.M.part[r.cfg.pot[k].part]);
    }
}

// The largest energy the local term has at a point of the grid, as it stands.
inline double run_local_bound(const Run& r) {
    const double* S = r.M.part[kPartS];
    const double* W = r.M.part[kPartW];
    double bound = 0.0;
    for (long i = 0; i < r.g.N; ++i) {
        bound = std::fmax(bound, std::fabs(r.V[i]) + (S != nullptr ? std::fabs(S[i]) : 0.0) + (W != nullptr ? std::fabs(W[i]) : 0.0));
    }
    return bound;
}

// One time step from the time step * dt. A potential that varies is taken at
// the middle of the step: both half-steps of the local term in split_step then
// use M(t + dt/2), the step stays unitary (but for the absorbing part) and its
// error stays of second order in dt. What the absorbing part takes is counted.
inline void run_step(Run& r) {
    if (r.cfg.stepper == kRk4) {
        rk4_step(r.g, r.cfg.par, r.st, r.V, r.psi, r.dt, r.rk);
    } else {
        if (r.varies) {
            run_potential(r, (static_cast<double>(r.step) + 0.5) * r.dt);
        }
        r.absorbed += split_step(r.g, r.cfg.par, r.fft, r.M, r.psi, r.dt);
    }
}

inline double run_energy(Run& r) {
    return observe_k(r.g, r.cfg.par, r.fft, r.psi, r.work).kinetic + observe(r.g, r.V, r.psi).potential
           + local_energy(r.g, r.M, r.psi);
}

// The current density of the wave function psi along axis d, into r.cur[d].
// psi is the present state r.psi, or a state of this run kept from an earlier
// time. Scratch: r.work.
inline void run_current(Run& r, const Field4& psi, int d) {
    current_density(r.g, r.cfg.par, r.fft, psi, d, r.work, r.cur[d]);
}

// Memory a run of this configuration takes, in megabytes.
inline double run_megabytes(const Config& cfg) {
    const double N = static_cast<double>(cfg.n[0]) * cfg.n[1] * cfg.n[2];
    const double fields = (cfg.stepper == kRk4) ? 6.0 : 3.0;  // four-component fields
    bool has[kNumParts] = {true};  // the parts of the local term that are on the grid: V always
    for (int k = 0; k < cfg.npot; ++k) {
        has[cfg.pot[k].part] = true;
    }
    double parts = 0.0;
    for (int k = 0; k < kNumParts; ++k) {
        parts += has[k] ? 1.0 : 0.0;
    }
    return N * (fields * 4.0 * sizeof(cplx) + (9.0 + parts) * sizeof(double)) / 1048576.0;
}

// Frees whatever the run holds (nothing, if it was never created).
inline void run_destroy(Run& r) {
    rk4_free(r.rk);
    for (int k = 0; k < 3; ++k) {
        std::free(r.cur[k]);
    }
    for (int k = 0; k < 6; ++k) {
        std::free(r.field[k]);
    }
    for (int k = 0; k < kNumParts; ++k) {
        std::free(r.M.part[k]);  // V among them
    }
    field4_free(r.work2);
    field4_free(r.work);
    field4_free(r.psi);
    fft_free(r.fft);
    r = Run{};
}

// Allocates everything, builds the potential and the initial state and fixes
// the time step. Notes for the reader go to `log` (may be nullptr). All memory
// is taken here. False if the run cannot be made: `why` then holds the reason
// and nothing is left allocated.
inline bool run_create(Run& r, const Config& cfg, std::FILE* log, char why[kTextLen]) {
    r = Run{};
    if (!config_check(cfg, why)) {
        return false;
    }
    r.cfg = cfg;
    const Params& par = r.cfg.par;
    r.g = grid_make(cfg.n, cfg.L);
    r.st = stencil_make(cfg.fd);
    r.fft = fft_alloc(r.g);
    r.psi = field4_alloc(r.g.N);
    r.work = field4_alloc(r.g.N);
    r.work2 = field4_alloc(r.g.N);
    if (cfg.stepper == kRk4) {
        r.rk = rk4_alloc(r.g.N);
    }
    const std::size_t count = static_cast<std::size_t>(r.g.N);
    r.V = static_cast<double*>(std::calloc(count, sizeof(double)));
    r.M.part[kPartV] = r.V;
    for (int k = 0; k < cfg.npot; ++k) {  // the other parts of the local term: those that have terms
        double*& part = r.M.part[cfg.pot[k].part];
        if (part == nullptr) {
            part = static_cast<double*>(std::calloc(count, sizeof(double)));
            if (part == nullptr) {
                fail("out of memory");
            }
        }
    }
    for (int k = 0; k < 6; ++k) {
        r.field[k] = static_cast<double*>(std::calloc(count, sizeof(double)));
        if (r.field[k] == nullptr || r.V == nullptr) {
            fail("out of memory");
        }
    }
    for (int k = 0; k < 3; ++k) {
        r.cur[k] = static_cast<double*>(std::calloc(count, sizeof(double)));
        if (r.cur[k] == nullptr) {
            fail("out of memory");
        }
    }

    // The local term, and its largest energy for the time step below. One that
    // varies is put on the grid at the moment of every output row, the first
    // one last: it is left as it is at t = 0.
    r.varies = config_varies(cfg);
    const char* refusal = nullptr;
    for (long row = (r.varies && cfg.span > 0.0) ? cfg.rows : 0; row >= 0; --row) {
        const double t = cfg.span * static_cast<double>(row) / static_cast<double>(cfg.rows);
        for (int k = 0; k < cfg.npot && refusal == nullptr; ++k) {
            refusal = pot_check(r.g, cfg.pot[k], t);
            if (refusal != nullptr) {
                std::snprintf(why, kTextLen, "potential term %d '%s' at t = %g: %s", k + 1, cfg.pot[k].shape->name, t, refusal);
            }
        }
        if (refusal == nullptr) {
            run_potential(r, t);
            const double* W = r.M.part[kPartW];
            for (long i = 0; W != nullptr && i < r.g.N; ++i) {
                if (W[i] < 0.0) {
                    refusal = "negative";
                    std::snprintf(why, kTextLen, "the absorbing potential is negative at t = %g: it would create probability", t);
                    break;
                }
            }
        }
        if (refusal != nullptr) {
            run_destroy(r);
            return false;
        }
        r.max_abs_V = std::fmax(r.max_abs_V, run_local_bound(r));
    }
    refusal = packet_fill(r.g, par, r.fft, cfg.packet, cfg.npacket, r.psi);
    if (refusal != nullptr) {
        std::snprintf(why, kTextLen, "initial state: %s", refusal);
        run_destroy(r);
        return false;
    }
    {
        double* const pos[3] = {r.field[0], r.field[1], r.field[2]};
        double* const grad[3] = {r.field[3], r.field[4], r.field[5]};
        position_field(r.g, cfg.origin, pos);
        gradient_field(r.g, r.fft, r.V, r.work.c[0], grad);
    }

    // Time step. One rule for both integrators: the fastest phase that the
    // integrator treats approximately advances by at most `phase` radians per step,
    //   split   dt <= phase * hbar / (2 m c^2 + max|V|)   (the splitting error grows as phase^2)
    //   rk4     dt <= phase * hbar / E_bound              (damping x^6 / 72 per step at x = phase)
    // or dt is at most what was asked for. It is then shortened so that a whole
    // number of steps fits between two output rows. The split-operator step is
    // exact for V = 0 whatever its length, so there one step per row is taken.
    // The Schroedinger equation takes the step of the Dirac equation, so that
    // the rows of the two runs of one configuration fall on the same times.
    // max|V| stands for the largest energy of the local term at a point
    // (run_local_bound); of one that varies, the largest at the output rows.
    const double mc2 = rest_energy(par);
    const double e_rk4 = rk4_energy_bound(r.g, par, r.st, r.max_abs_V);
    const double e_fast = (cfg.stepper == kRk4) ? e_rk4 : 2.0 * mc2 + r.max_abs_V;
    const bool exact = cfg.stepper == kSplit && r.max_abs_V == 0.0 && !r.varies;
    double dt_max = std::isnan(cfg.dt) ? cfg.phase * par.hbar / e_fast : cfg.dt;
    if (cfg.span > 0.0) {
        const double row_time = cfg.span / static_cast<double>(cfg.rows);
        if (std::isnan(cfg.dt) && exact && !(cfg.filter_tau > 0.0)) {
            dt_max = row_time;
        }
        const double per_row = std::ceil(row_time / dt_max * (1.0 - 1e-12));
        if (!(per_row < 1e15)) {
            std::snprintf(why, kTextLen, "the time step is too small for this span: %.3g steps per row", per_row);
            run_destroy(r);
            return false;
        }
        r.every = per_row < 1.0 ? 1 : static_cast<long>(per_row);
        r.dt = row_time / static_cast<double>(r.every);
        r.steps = cfg.rows * r.every;
    } else {
        r.every = 1;
        r.steps = 0;
        r.dt = dt_max;
    }
    // a potential that varies is asked for at the middle of every step
    for (long s = 0; r.varies && s < r.steps; ++s) {
        const double t = (static_cast<double>(s) + 0.5) * r.dt;
        for (int k = 0; k < cfg.npot; ++k) {
            refusal = (cfg.pot[k].nvary > 0) ? pot_check(r.g, cfg.pot[k], t) : nullptr;
            if (refusal != nullptr) {
                std::snprintf(why, kTextLen, "potential term %d '%s' at t = %g: %s", k + 1, cfg.pot[k].shape->name, t, refusal);
                run_destroy(r);
                return false;
            }
        }
    }

    if (log != nullptr) {
        std::fprintf(log, "# grid %d x %d x %d, box %g x %g x %g, spacing %g %g %g\n",
                     r.g.n[0], r.g.n[1], r.g.n[2], r.g.L[0], r.g.L[1], r.g.L[2], r.g.h[0], r.g.h[1], r.g.h[2]);
        std::fprintf(log, "# m c^2 %.6g, Compton length hbar/mc %.6g, Zitterbewegung period pi hbar/mc^2 %.6g\n",
                     mc2, par.hbar / (par.m * par.c), kPi * par.hbar / mc2);
        for (int n = 0; n < cfg.npacket; ++n) {
            double v0[3];
            group_velocity(par, cfg.packet[n].k0, v0);
            std::fprintf(log, "# packet %d: the wavevector k0 stands for the velocity %s = %.9g %.9g %.9g\n", n + 1,
                         par.equation == kSchroedinger ? "hbar k0 / m" : "c^2 p / E", v0[0], v0[1], v0[2]);
        }
        std::fprintf(log, "# dt %.6g, %ld steps, a row every %ld steps, total time %.6g\n",
                     r.dt, r.steps, r.every, r.dt * static_cast<double>(r.steps));
    }
    if (cfg.stepper == kRk4) {
        const double x = e_rk4 * r.dt / par.hbar;
        const double x_gap = 2.0 * mc2 * r.dt / par.hbar;
        if (log != nullptr) {
            std::fprintf(log, "# rk4: E_bound dt / hbar = %.4g (unstable above %.4g)\n", x, kRk4StabilityLimit);
            std::fprintf(log, "# rk4: fraction of the negative-energy weight removed over the run ~ %.3g\n",
                         1.0 - std::exp(-static_cast<double>(r.steps) * rk4_loss_per_step(x_gap)));
        }
        if (x >= kRk4StabilityLimit) {
            std::snprintf(why, kTextLen, "rk4: the time step is beyond the stability limit");
            run_destroy(r);
            return false;
        }
    } else if (log != nullptr) {
        if (exact) {
            std::fprintf(log, "# split: V = 0, the step is exact whatever its length\n");
        } else {
            std::fprintf(log, "# split: (2 m c^2 + max|V|) dt / hbar = %.3g; the splitting error grows as its square\n",
                         e_fast * r.dt / par.hbar);
        }
        if (r.varies) {
            std::fprintf(log, "# the potential varies: it is taken at the middle of every step; max|V| = %.6g is the largest"
                              " at the output rows\n", r.max_abs_V);
        }
    }

    r.prep_pass = 1;
    if (cfg.filter_tau > 0.0) {
        r.prep_n = static_cast<long>(std::ceil(filter_duration(cfg.filter_tau) / r.dt));
        r.prep_total = r.prep_n * cfg.filter_passes;
    }
    why[0] = '\0';
    return true;
}

// Optional preparation: replaces the packet by its stationary part (filter.hpp).
// Each pass centres the filter on the mean energy of the current state (the
// first one on filter_at if that is given). At most `max_steps` time steps are
// made per call; true once the preparation is complete (at once if no filter
// was asked for). Until then the state is in the middle of a pass and
// run_sample must not be called.
inline bool run_prepare(Run& r, long max_steps, std::FILE* log) {
    const Config& cfg = r.cfg;
    const Params& par = cfg.par;
    while (cfg.filter_tau > 0.0 && r.prep_pass <= cfg.filter_passes) {
        if (!r.prep_open) {
            const double own = run_energy(r);
            r.prep_flt = Filter{(r.prep_pass == 1 && !std::isnan(cfg.filter_at)) ? cfg.filter_at : own, cfg.filter_tau};
            r.prep_s = 0;
            filter_begin(r.g, r.work2);
            filter_add(r.g, par, r.prep_flt, 0.0, 0.5 * r.dt, r.psi, r.work2);
            r.prep_open = true;
        }
        while (r.prep_s < r.prep_n) {
            if (max_steps == 0) {
                return false;
            }
            run_step(r);
            --max_steps;
            ++r.prep_s;
            ++r.prep_done;
            filter_add(r.g, par, r.prep_flt, r.dt * static_cast<double>(r.prep_s),
                       (r.prep_s == r.prep_n) ? 0.5 * r.dt : r.dt, r.psi, r.work2);
        }
        filter_end(r.g, r.work2, r.psi);
        if (log != nullptr) {
            std::fprintf(log, "# filter pass %d: centred at E = %.10g, window hbar/tau = %.4g, new E = %.10g\n",
                         r.prep_pass, r.prep_flt.E, par.hbar / r.prep_flt.tau, run_energy(r));
        }
        r.prep_open = false;
        ++r.prep_pass;
    }
    return true;
}

// Steps from the present state to the next output row; 0 when the run is over.
inline long run_steps_to_row(const Run& r) {
    return (r.step >= r.steps) ? 0 : r.every - r.step % r.every;
}

inline void run_advance(Run& r, long nsteps) {
    for (long s = 0; s < nsteps; ++s) {
        run_step(r);
        ++r.step;
    }
}

// One row of observables for the present state, in the order of kColumns. Of a
// potential that varies, the row takes V and grad V as they are at its moment.
inline void run_sample(Run& r, double row[kNumColumns]) {
    const Params& par = r.cfg.par;
    const double t = r.dt * static_cast<double>(r.step);
    const double* const pos[3] = {r.field[0], r.field[1], r.field[2]};
    const double* const grad[3] = {r.field[3], r.field[4], r.field[5]};
    if (r.varies) {
        double* const fresh[3] = {r.field[3], r.field[4], r.field[5]};
        run_potential(r, t);
        gradient_field(r.g, r.fft, r.V, r.work.c[0], fresh);
    }

    Obs o = observe(r.g, r.V, r.psi);
    o.potential += local_energy(r.g, r.M, r.psi);  // the scalar part
    ProbeObs q{};
    if (r.cfg.probe_axis != 0) {
        const int axis = r.cfg.probe_axis - 1;
        run_current(r, r.psi, axis);
        q = observe_probe(r.g, Probe{axis, r.cfg.probe_lo, r.cfg.probe_hi}, r.psi, r.cur[axis]);
    }
    to_momentum(r.g, r.fft, r.psi, r.work);
    const KObs k = observe_k(r.g, par, r.work);
    double L[3], rate[3];
    cross_momentum(r.g, par, r.fft, r.psi, r.work, pos, r.work2, L);
    cross_momentum(r.g, par, r.fft, r.psi, r.work, grad, r.work2, rate);
    for (int d = 0; d < 3; ++d) {
        rate[d] /= 2.0 * par.m * par.m * par.c * par.c;
    }
    turn_add(r.meter, t, k.mean_spin, rate);
    const double values[kNumColumns] = {
        static_cast<double>(r.step), t, o.norm, k.kinetic + o.potential, k.kinetic, o.potential,
        o.pos[0], o.pos[1], o.pos[2], o.width[0], o.width[1], o.width[2],
        k.vel[0], k.vel[1], k.vel[2], o.spin[0], o.spin[1], o.spin[2],
        k.mean_spin[0], k.mean_spin[1], k.mean_spin[2], L[0], L[1], L[2],
        rate[0], rate[1], rate[2], r.meter.turn[0], r.meter.turn[1], r.meter.turn[2],
        r.meter.first[0], r.meter.first[1], r.meter.first[2], k.soc_factor,
        o.comp[0], o.comp[1], o.comp[2], o.comp[3], o.lower, k.p_minus,
        q.norm, q.spin[0], q.spin[1], q.spin[2], q.flux_lo, q.flux_hi, r.absorbed};
    for (int i = 0; i < kNumColumns; ++i) {
        row[i] = values[i];
    }
}

// The time series as CSV: the names of the columns, then one line per row. A
// number is written with DBL_DECIMAL_DIG = 17 digits, which is what it takes
// for the file to hold the number itself: read back, it is the same double.
// With fewer, the change of the norm (1e-14) is not in the file.
inline void run_write_header(std::FILE* f) {
    for (int k = 0; k < kNumColumns; ++k) {
        std::fprintf(f, "%s%s", k == 0 ? "" : ",", kColumns[k]);
    }
    std::fprintf(f, "\n");
}

inline void run_write_row(std::FILE* f, const double row[kNumColumns]) {
    std::fprintf(f, "%ld", static_cast<long>(row[0]));
    for (int k = 1; k < kNumColumns; ++k) {
        std::fprintf(f, ",%.*g", DBL_DECIMAL_DIG, row[k]);
    }
    std::fprintf(f, "\n");
}

// Field `which` (an index into kFields) of the wave function psi at grid point
// i. psi is the present state r.psi, or a state of this run kept from an
// earlier time. A current density is read from r.cur: run_current must have
// been called for this psi and this axis.
inline double run_field(const Run& r, const Field4& psi, int which, long i) {
    if (which >= kFieldJ && which < kFieldS) {
        return r.cur[which - kFieldJ][i];
    }
    if (which >= kFieldComp && which < kFieldV) {
        return norm2(psi.c[which - kFieldComp][i]);
    }
    if (which >= kFieldV) {
        const double* part = r.M.part[which - kFieldV];
        return (part != nullptr) ? part[i] : 0.0;
    }
    const Local q = local_densities(psi.c[0][i], psi.c[1][i], psi.c[2][i], psi.c[3][i]);
    return (which == 0) ? q.rho : q.s[which - kFieldS];
}

// One field of the wave function psi (as in run_field) on a line or a plane
// through the grid. at[d] says what happens to axis d: it runs (kKeep), it is
// integrated over (kSum), or it is fixed at a grid index. `out` receives the
// kept axes in the order of the grid, the first of them running fastest, and
// must hold the product of their n. Scratch: r.work and r.cur.
constexpr int kKeep = -1;
constexpr int kSum = -2;

inline void run_reduce(Run& r, const Field4& psi, int which, const int at[3], double* out) {
    if (which >= kFieldJ && which < kFieldS) {
        run_current(r, psi, which - kFieldJ);
    }
    const Grid& g = r.g;
    long size = 1;
    long stride[3] = {0, 0, 0};
    double weight = 1.0;
    for (int d = 0; d < 3; ++d) {
        if (at[d] == kKeep) {
            stride[d] = size;
            size *= g.n[d];
        } else if (at[d] == kSum && g.n[d] > 1) {
            weight *= g.h[d];
        }
    }
    for (long o = 0; o < size; ++o) {
        out[o] = 0.0;
    }
    for (int iz = 0; iz < g.n[2]; ++iz) {
        if (at[2] >= 0 && iz != at[2]) continue;
        for (int iy = 0; iy < g.n[1]; ++iy) {
            if (at[1] >= 0 && iy != at[1]) continue;
            for (int ix = 0; ix < g.n[0]; ++ix) {
                if (at[0] >= 0 && ix != at[0]) continue;
                const double f = run_field(r, psi, which, ix + g.stride[1] * iy + g.stride[2] * iz);
                out[ix * stride[0] + iy * stride[1] + iz * stride[2]] += weight * f;
            }
        }
    }
}

// All fields of the present state at every grid point, as CSV. False if the file cannot be written.
inline bool run_snapshot(Run& r, const char* path) {
    std::FILE* f = std::fopen(path, "w");
    if (f == nullptr) {
        return false;
    }
    for (int d = 0; d < 3; ++d) {
        run_current(r, r.psi, d);
    }
    const Grid& g = r.g;
    std::fprintf(f, "x,y,z");
    for (int k = 0; k < kNumFields; ++k) {
        std::fprintf(f, ",%s", kFields[k]);
    }
    std::fprintf(f, "\n");
    for (int iz = 0; iz < g.n[2]; ++iz) {
        for (int iy = 0; iy < g.n[1]; ++iy) {
            for (int ix = 0; ix < g.n[0]; ++ix) {
                const long i = ix + g.stride[1] * iy + g.stride[2] * iz;
                std::fprintf(f, "%.10g,%.10g,%.10g", coord(g, 0, ix), coord(g, 1, iy), coord(g, 2, iz));
                for (int k = 0; k < kNumFields; ++k) {
                    std::fprintf(f, ",%.10g", run_field(r, r.psi, k, i));
                }
                std::fprintf(f, "\n");
            }
        }
    }
    return std::fclose(f) == 0;
}

}  // namespace dirac
