#pragma once
// One simulation from start to finish: create it from a Config, advance it,
// read a row of observables whenever wanted, destroy it. The console program
// and the window are both thin callers of these four functions; nothing here
// knows about either of them.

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

namespace dirac {

// Columns of a row of observables, in order.
//   energy = kinetic + potential, counted from m c^2
//   x..wz    mean position and rms widths             vx..vz  <c alpha>
//   sx..sz   <Sigma>
//   mx..mz   mean spin (use this one to follow a spin rotation)
//   lx..lz   orbital angular momentum about `origin`
//   rate_*   spin precession rate of first-order (Pauli) theory, <grad V x p> / 2 m^2 c^2
//   turn_*   angle by which the mean spin has turned about each axis since the start
//   first_*  time integral of rate_*; turn / first compares the full equation with first order
//   soc_factor  relativistic reduction of the spin-orbit coefficient for the momenta present
//   lower    weight of the lower components           p_minus  weight of negative-energy solutions
//   probe_*, flux_*  the detector slab (zero when it is off)
// turn_* and first_* are accumulated from one row to the next.
inline const char* const kColumns[] = {
    "step", "t", "norm", "energy", "kinetic", "potential", "x", "y", "z", "wx", "wy", "wz",
    "vx", "vy", "vz", "sx", "sy", "sz", "mx", "my", "mz", "lx", "ly", "lz",
    "rate_x", "rate_y", "rate_z", "turn_x", "turn_y", "turn_z", "first_x", "first_y", "first_z",
    "soc_factor", "lower", "p_minus", "probe_norm", "probe_sx", "probe_sy", "probe_sz", "flux_lo", "flux_hi",
};
constexpr int kNumColumns = static_cast<int>(sizeof(kColumns) / sizeof(kColumns[0]));

struct Run {
    Config cfg;
    Grid g;
    Stencil st;
    Fft fft;
    Field4 psi;
    Field4 work;
    Field4 work2;
    Rk4Work rk;
    double* V;
    double* field[6];  // position about `origin` (0..2) and grad V (3..5), for cross_momentum
    double max_abs_V;
    double dt;
    long step;         // steps done since the start of the run proper
    TurnMeter meter;
};

inline void run_step(Run& r) {
    if (r.cfg.stepper == 1) {
        rk4_step(r.g, r.cfg.par, r.st, r.V, r.psi, r.dt, r.rk);
    } else {
        split_step(r.g, r.cfg.par, r.fft, nullptr, r.V, r.psi, r.dt);
    }
}

inline double run_energy(Run& r) {
    return observe_k(r.g, r.cfg.par, r.fft, r.psi, r.work).kinetic + observe(r.g, r.cfg.par, r.V, r.psi).potential;
}

// Allocates everything, builds the potential and the packet, fixes the time
// step and, if asked, turns the packet into a stationary state. Notes for the
// reader go to `log` (may be nullptr). All memory is taken here.
inline void run_create(Run& r, const Config& cfg, std::FILE* log) {
    const char* why = config_check(cfg);
    if (why != nullptr) {
        fail(why);
    }
    r = Run{};
    r.cfg = cfg;
    const Params& par = r.cfg.par;
    r.g = grid_make(cfg.n, cfg.L);
    r.st = stencil_make(cfg.fd);
    r.fft = fft_alloc(r.g);
    r.psi = field4_alloc(r.g.N);
    r.work = field4_alloc(r.g.N);
    r.work2 = field4_alloc(r.g.N);
    if (cfg.stepper == 1) {
        r.rk = rk4_alloc(r.g.N);
    }
    const std::size_t count = static_cast<std::size_t>(r.g.N);
    r.V = static_cast<double*>(std::calloc(count, sizeof(double)));
    for (int k = 0; k < 6; ++k) {
        r.field[k] = static_cast<double*>(std::calloc(count, sizeof(double)));
        if (r.field[k] == nullptr || r.V == nullptr) {
            fail("out of memory");
        }
    }

    for (int k = 0; k < cfg.npot; ++k) {
        potential_add(r.g, cfg.pot[k], r.V);
    }
    for (long i = 0; i < r.g.N; ++i) {
        r.max_abs_V = std::fmax(r.max_abs_V, std::fabs(r.V[i]));
    }
    packet_init(r.g, par, r.fft, cfg.packet, r.psi);
    {
        double* const pos[3] = {r.field[0], r.field[1], r.field[2]};
        double* const grad[3] = {r.field[3], r.field[4], r.field[5]};
        position_field(r.g, cfg.origin, pos);
        gradient_field(r.g, r.fft, r.V, r.work.c[0], grad);
    }

    // Time step. One rule for both integrators: the fastest phase that the
    // integrator treats approximately advances by `phase` radians per step,
    //   split   dt = phase * hbar / (2 m c^2 + max|V|)   (the splitting error grows as phase^2;
    //           with V = 0 the step is exact and any dt may be given)
    //   rk4     dt = phase * hbar / E_bound              (damping x^6 / 72 per step at x = phase)
    const double mc2 = rest_energy(par);
    const double e_rk4 = rk4_energy_bound(r.g, par, r.st, r.max_abs_V);
    const double e_fast = (cfg.stepper == 1) ? e_rk4 : 2.0 * mc2 + r.max_abs_V;
    r.dt = std::isnan(cfg.dt) ? cfg.phase * par.hbar / e_fast : cfg.dt;

    if (log != nullptr) {
        std::fprintf(log, "# grid %d x %d x %d, box %g x %g x %g, spacing %g %g %g\n",
                     r.g.n[0], r.g.n[1], r.g.n[2], r.g.L[0], r.g.L[1], r.g.L[2], r.g.h[0], r.g.h[1], r.g.h[2]);
        std::fprintf(log, "# m c^2 %.6g, Compton length hbar/mc %.6g, Zitterbewegung period pi hbar/mc^2 %.6g\n",
                     mc2, par.hbar / (par.m * par.c), kPi * par.hbar / mc2);
        std::fprintf(log, "# dt %.6g, %ld steps, total time %.6g\n",
                     r.dt, cfg.steps, r.dt * static_cast<double>(cfg.steps));
    }
    if (cfg.stepper == 1) {
        const double x = e_rk4 * r.dt / par.hbar;
        const double x_gap = 2.0 * mc2 * r.dt / par.hbar;
        if (log != nullptr) {
            std::fprintf(log, "# rk4: E_bound dt / hbar = %.4g (unstable above %.4g)\n", x, kRk4StabilityLimit);
            std::fprintf(log, "# rk4: fraction of the negative-energy weight removed over the run ~ %.3g\n",
                         1.0 - std::exp(-static_cast<double>(cfg.steps) * rk4_loss_per_step(x_gap)));
        }
        if (x >= kRk4StabilityLimit) {
            fail("rk4: time step is beyond the stability limit");
        }
    } else if (log != nullptr) {
        if (r.max_abs_V == 0.0) {
            std::fprintf(log, "# split: V = 0, the step is exact for any dt; give dt to cover the time span you want\n");
        } else {
            std::fprintf(log, "# split: (2 m c^2 + max|V|) dt / hbar = %.3g; the splitting error grows as its square\n",
                         e_fast * r.dt / par.hbar);
        }
    }

    // Optional preparation: replace the packet by its stationary part (filter.hpp).
    // Each pass centres the filter on the mean energy of the current state
    // (the first one on filter_at if that is given).
    for (int pass = 1; pass <= cfg.filter_passes && cfg.filter_tau > 0.0; ++pass) {
        const double own = run_energy(r);
        const Filter flt = {(pass == 1 && !std::isnan(cfg.filter_at)) ? cfg.filter_at : own, cfg.filter_tau};
        const long n = static_cast<long>(std::ceil(filter_duration(flt.tau) / r.dt));
        filter_begin(r.g, r.work2);
        for (long s = 0; s <= n; ++s) {
            filter_add(r.g, par, flt, r.dt * static_cast<double>(s), (s == 0 || s == n) ? 0.5 * r.dt : r.dt, r.psi, r.work2);
            if (s < n) {
                run_step(r);
            }
        }
        filter_end(r.g, r.work2, r.psi);
        if (log != nullptr) {
            std::fprintf(log, "# filter pass %d: centred at E = %.10g, window hbar/tau = %.4g, new E = %.10g\n",
                         pass, flt.E, par.hbar / flt.tau, run_energy(r));
        }
    }
}

inline void run_advance(Run& r, long nsteps) {
    for (long s = 0; s < nsteps; ++s) {
        run_step(r);
    }
    r.step += nsteps;
}

// One row of observables for the present state, in the order of kColumns.
inline void run_sample(Run& r, double row[kNumColumns]) {
    const Params& par = r.cfg.par;
    const double t = r.dt * static_cast<double>(r.step);
    const double* const pos[3] = {r.field[0], r.field[1], r.field[2]};
    const double* const grad[3] = {r.field[3], r.field[4], r.field[5]};

    const Obs o = observe(r.g, par, r.V, r.psi);
    to_momentum(r.g, r.fft, r.psi, r.work);
    const KObs k = observe_k(r.g, par, r.work);
    double L[3], rate[3];
    cross_momentum(r.g, par, r.fft, r.psi, r.work, pos, r.work2, L);
    cross_momentum(r.g, par, r.fft, r.psi, r.work, grad, r.work2, rate);
    for (int d = 0; d < 3; ++d) {
        rate[d] /= 2.0 * par.m * par.m * par.c * par.c;
    }
    turn_add(r.meter, t, k.mean_spin, rate);
    ProbeObs q{};
    if (r.cfg.probe_axis != 0) {
        q = observe_probe(r.g, par, Probe{r.cfg.probe_axis - 1, r.cfg.probe_lo, r.cfg.probe_hi}, r.psi);
    }
    const double values[kNumColumns] = {
        static_cast<double>(r.step), t, o.norm, k.kinetic + o.potential, k.kinetic, o.potential,
        o.pos[0], o.pos[1], o.pos[2], o.width[0], o.width[1], o.width[2],
        o.vel[0], o.vel[1], o.vel[2], o.spin[0], o.spin[1], o.spin[2],
        k.mean_spin[0], k.mean_spin[1], k.mean_spin[2], L[0], L[1], L[2],
        rate[0], rate[1], rate[2], r.meter.turn[0], r.meter.turn[1], r.meter.turn[2],
        r.meter.first[0], r.meter.first[1], r.meter.first[2], k.soc_factor, o.lower, k.p_minus,
        q.norm, q.spin[0], q.spin[1], q.spin[2], q.flux_lo, q.flux_hi};
    for (int i = 0; i < kNumColumns; ++i) {
        row[i] = values[i];
    }
}

// Density, current, spin density and potential on the grid, as CSV.
inline void run_snapshot(const Run& r, const char* path) {
    std::FILE* f = std::fopen(path, "w");
    if (f == nullptr) {
        fail("cannot open snapshot file");
    }
    const Grid& g = r.g;
    std::fprintf(f, "x,y,z,rho,jx,jy,jz,sx,sy,sz,V\n");
    for (int iz = 0; iz < g.n[2]; ++iz) {
        for (int iy = 0; iy < g.n[1]; ++iy) {
            for (int ix = 0; ix < g.n[0]; ++ix) {
                const long i = ix + g.stride[1] * iy + g.stride[2] * iz;
                const Local q = local_densities(r.psi.c[0][i], r.psi.c[1][i], r.psi.c[2][i], r.psi.c[3][i]);
                const double c = r.cfg.par.c;
                std::fprintf(f, "%.10g,%.10g,%.10g,%.10g,%.10g,%.10g,%.10g,%.10g,%.10g,%.10g,%.10g\n",
                             coord(g, 0, ix), coord(g, 1, iy), coord(g, 2, iz), q.rho,
                             c * q.j[0], c * q.j[1], c * q.j[2], q.s[0], q.s[1], q.s[2], r.V[i]);
            }
        }
    }
    std::fclose(f);
}

inline void run_destroy(Run& r) {
    if (r.cfg.stepper == 1) {
        rk4_free(r.rk);
    }
    for (int k = 0; k < 6; ++k) {
        std::free(r.field[k]);
    }
    std::free(r.V);
    field4_free(r.work2);
    field4_free(r.work);
    field4_free(r.psi);
    fft_free(r.fft);
    r = Run{};
}

}  // namespace dirac
