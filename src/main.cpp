// dirac_sim: one electron obeying the time-dependent Dirac equation in a periodic box.

#include "core.hpp"
#include "fft.hpp"
#include "filter.hpp"
#include "init.hpp"
#include "observe.hpp"
#include "potential.hpp"
#include "rhs.hpp"
#include "rk4.hpp"
#include "split.hpp"

namespace {

using namespace dirac;

constexpr int kMaxTerms = 16;

struct Config {
    int n[3] = {1, 1, 1024};
    double L[3] = {1.0, 1.0, 80.0};
    Params par = {1.0, 1.0, kSpeedOfLightAu};
    Packet pk = {{0.0, 0.0, 0.0}, {1.5, 1.5, 1.5}, {0.0, 0.0, 0.0}, {0.0, 0.0, 1.0}, true};
    PotTerm pot[kMaxTerms] = {};
    int npot = 0;
    bool use_rk4 = false;
    int fd_order = 6;
    double dt = 0.0;  // 0: from the rule below with `phase`
    double phase = 0.2;
    double filter_tau = 0.0;  // 0: no stationary-state preparation
    int filter_passes = 2;
    bool has_filter_at = false;  // centre of the first pass given explicitly
    double filter_at = 0.0;
    double origin[3] = {0.0, 0.0, 0.0};  // reference point of the orbital angular momentum
    long steps = 1000;
    long every = 100;
    bool has_probe = false;
    Probe probe = {2, 0.0, 0.0};
    const char* series_path = nullptr;
    const char* snap_path = nullptr;
};

void print_help() {
    std::fputs(
        "dirac_sim - time-dependent Dirac equation for one electron, periodic box\n"
        "\n"
        "Vectors take three numbers (x y z). An axis with n = 1 is switched off,\n"
        "so --n 1 1 1024 is 1D along z and --n 256 128 1 is 2D in the xy plane.\n"
        "\n"
        "grid       --n NX NY NZ        points per axis: 1 or a power of two   [1 1 1024]\n"
        "           --L LX LY LZ        box lengths                            [1 1 80]\n"
        "physics    --c C               speed of light                         [137.035999177]\n"
        "           --m M  --hbar H     mass, Planck constant                  [1 1]\n"
        "packet     --r0 X Y Z          centre                                 [0 0 0]\n"
        "           --sigma SX SY SZ    rms widths of |Psi|^2                  [1.5 1.5 1.5]\n"
        "           --k0 KX KY KZ       mean wavevector                        [0 0 0]\n"
        "           --spin SX SY SZ     spin direction                         [0 0 1]\n"
        "           --packet KIND       positive | naive                       [positive]\n"
        "           --vortex M          ring current: orbital momentum M hbar about the z axis\n"
        "                               through the centre (M = 1, -1: p-like state)   [0]\n"
        "           --cigar AX AY AZ LENGTH WIDTH   instead of --sigma: a packet elongated along\n"
        "                               (AX AY AZ), rms LENGTH along it and WIDTH across\n"
        "time       --stepper KIND      split | rk4                            [split]\n"
        "           --fd ORDER          finite-difference order 2|4|6 (rk4 only)     [6]\n"
        "           --dt DT             time step; if absent it follows from --phase\n"
        "           --phase X           radians per step of the fastest phase the integrator\n"
        "                               treats approximately, (2mc^2 + max|V|) dt / hbar  [0.2]\n"
        "           --steps N  --every K   number of steps, output stride      [1000 100]\n"
        "prepare    --filter TAU PASSES first turn the packet into a stationary state: keep\n"
        "                               its part within hbar/TAU of its own mean energy,\n"
        "                               PASSES times (each pass propagates for 8 TAU)\n"
        "           --filter-at E       centre the first pass at energy E instead\n"
        "detector   --probe AXIS LO HI  slab LO <= coordinate along AXIS < HI\n"
        "           --origin X Y Z      point about which the orbital momentum is taken [0 0 0]\n"
        "output     --series FILE       time series as CSV                     [stdout]\n"
        "           --snap FILE         final rho, current, spin density, V on the grid (CSV)\n"
        "\n"
        "potential  --pot SHAPE [name=value ...]\n"
        "           May be given several times; the terms add up. Shapes and their\n"
        "           parameters with defaults (axis is x, y or z):\n",
        stdout);
    for (int s = 0; s < kNumShapes; ++s) {
        std::printf("             %-6s %s\n                   ", kShapes[s].name, kShapes[s].what);
        for (int i = 0; i < kShapes[s].npar; ++i) {
            if (std::strcmp(kShapes[s].par[i], "axis") == 0) {
                std::printf(" axis=%c", "xyz"[static_cast<int>(kShapes[s].def[i])]);
            } else {
                std::printf(" %s=%g", kShapes[s].par[i], kShapes[s].def[i]);
            }
        }
        std::printf("\n");
    }
}

double to_number(const char* s) {
    if ((s[0] == 'x' || s[0] == 'y' || s[0] == 'z') && s[1] == '\0') {
        return static_cast<double>(s[0] - 'x');  // an axis
    }
    char* end = nullptr;
    const double v = std::strtod(s, &end);
    if (end == s || *end != '\0') {
        std::fprintf(stderr, "dirac: '%s' is not a number\n", s);
        std::exit(2);
    }
    return v;
}

const char* word(int argc, char** argv, int& i) {
    if (i + 1 >= argc) {
        std::fprintf(stderr, "dirac: missing value after %s\n", argv[i]);
        std::exit(2);
    }
    return argv[++i];
}

double num(int argc, char** argv, int& i) { return to_number(word(argc, argv, i)); }

void vec3(int argc, char** argv, int& i, double out[3]) {
    for (int d = 0; d < 3; ++d) {
        out[d] = num(argc, argv, i);
    }
}

// --pot SHAPE name=value name=value ...
void parse_potential(int argc, char** argv, int& i, Config& c) {
    if (c.npot == kMaxTerms) {
        fail("too many --pot terms");
    }
    PotTerm t = pot_term(word(argc, argv, i));
    while (i + 1 < argc && std::strchr(argv[i + 1], '=') != nullptr && std::strncmp(argv[i + 1], "--", 2) != 0) {
        char key[32];
        const char* arg = argv[++i];
        const char* eq = std::strchr(arg, '=');
        const std::size_t len = static_cast<std::size_t>(eq - arg);
        if (len == 0 || len >= sizeof key) {
            fail("--pot: parameters are written name=value");
        }
        std::memcpy(key, arg, len);
        key[len] = '\0';
        if (!pot_set(t, key, to_number(eq + 1))) {
            std::fprintf(stderr, "dirac: potential '%s' has no parameter '%s'\n", t.shape->name, key);
            std::exit(2);
        }
    }
    c.pot[c.npot++] = t;
}

bool parse(int argc, char** argv, Config& c) {
    for (int i = 1; i < argc; ++i) {
        const char* a = argv[i];
        auto is = [&](const char* name) { return std::strcmp(a, name) == 0; };
        if (is("--help") || is("-h")) {
            print_help();
            return false;
        } else if (is("--n")) {
            for (int d = 0; d < 3; ++d) c.n[d] = static_cast<int>(num(argc, argv, i));
        } else if (is("--L")) {
            vec3(argc, argv, i, c.L);
        } else if (is("--c")) {
            c.par.c = num(argc, argv, i);
        } else if (is("--m")) {
            c.par.m = num(argc, argv, i);
        } else if (is("--hbar")) {
            c.par.hbar = num(argc, argv, i);
        } else if (is("--r0")) {
            vec3(argc, argv, i, c.pk.r0);
        } else if (is("--sigma")) {
            vec3(argc, argv, i, c.pk.sigma);
        } else if (is("--k0")) {
            vec3(argc, argv, i, c.pk.k0);
        } else if (is("--spin")) {
            vec3(argc, argv, i, c.pk.spin);
        } else if (is("--vortex")) {
            c.pk.vortex = static_cast<int>(num(argc, argv, i));
        } else if (is("--cigar")) {
            vec3(argc, argv, i, c.pk.axis);
            c.pk.along = num(argc, argv, i);
            c.pk.across = num(argc, argv, i);
        } else if (is("--packet")) {
            const char* v = word(argc, argv, i);
            if (std::strcmp(v, "positive") == 0) c.pk.positive = true;
            else if (std::strcmp(v, "naive") == 0) c.pk.positive = false;
            else fail("--packet: positive | naive");
        } else if (is("--pot")) {
            parse_potential(argc, argv, i, c);
        } else if (is("--stepper")) {
            const char* v = word(argc, argv, i);
            if (std::strcmp(v, "split") == 0) c.use_rk4 = false;
            else if (std::strcmp(v, "rk4") == 0) c.use_rk4 = true;
            else fail("--stepper: split | rk4");
        } else if (is("--fd")) {
            c.fd_order = static_cast<int>(num(argc, argv, i));
        } else if (is("--phase")) {
            c.phase = num(argc, argv, i);
        } else if (is("--filter-at")) {
            c.has_filter_at = true;
            c.filter_at = num(argc, argv, i);
        } else if (is("--filter")) {
            c.filter_tau = num(argc, argv, i);
            c.filter_passes = static_cast<int>(num(argc, argv, i));
        } else if (is("--dt")) {
            c.dt = num(argc, argv, i);
        } else if (is("--steps")) {
            c.steps = static_cast<long>(num(argc, argv, i));
        } else if (is("--every")) {
            c.every = static_cast<long>(num(argc, argv, i));
        } else if (is("--probe")) {
            const char* v = word(argc, argv, i);
            if (v[0] < 'x' || v[0] > 'z' || v[1] != '\0') fail("--probe: AXIS is x, y or z");
            c.has_probe = true;
            c.probe.axis = v[0] - 'x';
            c.probe.lo = num(argc, argv, i);
            c.probe.hi = num(argc, argv, i);
        } else if (is("--origin")) {
            vec3(argc, argv, i, c.origin);
        } else if (is("--series")) {
            c.series_path = word(argc, argv, i);
        } else if (is("--snap")) {
            c.snap_path = word(argc, argv, i);
        } else {
            std::fprintf(stderr, "dirac: unknown option %s (try --help)\n", a);
            std::exit(2);
        }
    }
    if (!(c.par.c > 0.0 && c.par.m > 0.0 && c.par.hbar > 0.0)) {
        fail("--c, --m and --hbar must be positive");
    }
    if (!(c.phase > 0.0) || c.dt < 0.0) {
        fail("--phase must be positive and --dt must not be negative");
    }
    if (c.filter_tau < 0.0 || c.filter_passes < 1) {
        fail("--filter: TAU must not be negative and PASSES must be at least 1");
    }
    if (c.steps < 0 || c.every < 1) {
        fail("--steps must be >= 0 and --every >= 1");
    }
    return true;
}

void write_snapshot(const char* path, const Grid& g, const Params& p, const double* V, const Field4& psi) {
    std::FILE* f = std::fopen(path, "w");
    if (f == nullptr) {
        fail("cannot open snapshot file");
    }
    std::fprintf(f, "x,y,z,rho,jx,jy,jz,sx,sy,sz,V\n");
    for (int iz = 0; iz < g.n[2]; ++iz) {
        for (int iy = 0; iy < g.n[1]; ++iy) {
            for (int ix = 0; ix < g.n[0]; ++ix) {
                const long i = ix + g.stride[1] * iy + g.stride[2] * iz;
                const Local q = local_densities(psi.c[0][i], psi.c[1][i], psi.c[2][i], psi.c[3][i]);
                std::fprintf(f, "%.10g,%.10g,%.10g,%.10g,%.10g,%.10g,%.10g,%.10g,%.10g,%.10g,%.10g\n",
                             coord(g, 0, ix), coord(g, 1, iy), coord(g, 2, iz), q.rho,
                             p.c * q.j[0], p.c * q.j[1], p.c * q.j[2], q.s[0], q.s[1], q.s[2], V[i]);
            }
        }
    }
    std::fclose(f);
}

}  // namespace

int main(int argc, char** argv) {
    Config cfg;
    if (!parse(argc, argv, cfg)) {
        return 0;
    }
    const Params par = cfg.par;
    const Grid g = grid_make(cfg.n, cfg.L);
    const Stencil st = stencil_make(cfg.fd_order);
    const double mc2 = rest_energy(par);

    // all memory is taken here; the time loop allocates nothing
    Fft fft = fft_alloc(g);
    Field4 psi = field4_alloc(g.N);
    Field4 work = field4_alloc(g.N);
    Field4 work2 = field4_alloc(g.N);
    Rk4Work rk{};
    if (cfg.use_rk4) {
        rk = rk4_alloc(g.N);
    }
    double* V = static_cast<double*>(std::calloc(static_cast<std::size_t>(g.N), sizeof(double)));
    if (V == nullptr) {
        fail("out of memory");
    }

    for (int k = 0; k < cfg.npot; ++k) {
        potential_add(g, cfg.pot[k], V);
    }
    packet_init(g, par, fft, cfg.pk, psi);

    // vector fields for the two "w x p" observables: position and grad V
    double* field[6];
    for (int k = 0; k < 6; ++k) {
        field[k] = static_cast<double*>(std::calloc(static_cast<std::size_t>(g.N), sizeof(double)));
        if (field[k] == nullptr) {
            fail("out of memory");
        }
    }
    double* const pos_w[3] = {field[0], field[1], field[2]};
    double* const grad_w[3] = {field[3], field[4], field[5]};
    position_field(g, cfg.origin, pos_w);
    gradient_field(g, fft, V, work.c[0], grad_w);

    double max_abs_V = 0.0;
    for (long i = 0; i < g.N; ++i) {
        max_abs_V = std::fmax(max_abs_V, std::fabs(V[i]));
    }

    // Time step. One rule for both integrators: the fastest phase that the
    // integrator treats approximately advances by `phase` radians per step,
    //   split   dt = phase * hbar / (2 m c^2 + max|V|)   (the splitting error grows as phase^2;
    //           with V = 0 the step is exact and any --dt may be given)
    //   rk4     dt = phase * hbar / E_bound              (damping x^6 / 72 per step at x = phase)
    const double e_rk4 = rk4_energy_bound(g, par, st, max_abs_V);
    const double e_fast = cfg.use_rk4 ? e_rk4 : 2.0 * mc2 + max_abs_V;
    const double dt = (cfg.dt > 0.0) ? cfg.dt : cfg.phase * par.hbar / e_fast;

    std::FILE* out = stdout;
    if (cfg.series_path != nullptr) {
        out = std::fopen(cfg.series_path, "w");
        if (out == nullptr) {
            fail("cannot open series file");
        }
    }

    std::fprintf(stderr, "# grid %d x %d x %d, box %g x %g x %g, spacing %g %g %g\n",
                 g.n[0], g.n[1], g.n[2], g.L[0], g.L[1], g.L[2], g.h[0], g.h[1], g.h[2]);
    std::fprintf(stderr, "# hbar %g, m %g, c %.9g, m c^2 %.6g, Compton length hbar/mc %.6g\n",
                 par.hbar, par.m, par.c, mc2, par.hbar / (par.m * par.c));
    std::fprintf(stderr, "# Zitterbewegung period pi hbar / m c^2 = %.6g\n", kPi * par.hbar / mc2);
    std::fprintf(stderr, "# stepper %s, dt %.6g, %ld steps, total time %.6g\n",
                 cfg.use_rk4 ? "rk4" : "split", dt, cfg.steps, dt * static_cast<double>(cfg.steps));
    if (cfg.use_rk4) {
        const double x = e_rk4 * dt / par.hbar;
        const double x_gap = 2.0 * mc2 * dt / par.hbar;
        std::fprintf(stderr, "# rk4: E_bound dt / hbar = %.4g (unstable above %.4g)\n", x, kRk4StabilityLimit);
        std::fprintf(stderr, "# rk4: fraction of the negative-energy weight removed over the run ~ %.3g\n",
                     1.0 - std::exp(-static_cast<double>(cfg.steps) * rk4_loss_per_step(x_gap)));
        if (x >= kRk4StabilityLimit) {
            fail("rk4: time step is beyond the stability limit");
        }
    } else if (max_abs_V == 0.0) {
        std::fprintf(stderr, "# split: V = 0, the step is exact for any dt; give --dt to cover the time span you want\n");
    } else {
        std::fprintf(stderr, "# split: (2 m c^2 + max|V|) dt / hbar = %.3g; the splitting error grows as its square\n",
                     e_fast * dt / par.hbar);
    }

    auto advance = [&]() {
        if (cfg.use_rk4) {
            rk4_step(g, par, st, V, psi, dt, rk);
        } else {
            split_step(g, par, fft, nullptr, V, psi, dt);
        }
    };

    // Optional preparation: replace the packet by its stationary part (filter.hpp).
    // Each pass centres the filter on the mean energy of the current state
    // (the first one on --filter-at if that is given).
    for (int pass = 1; pass <= cfg.filter_passes && cfg.filter_tau > 0.0; ++pass) {
        const double own = observe_k(g, par, fft, psi, work).kinetic + observe(g, par, V, psi).potential;
        const Filter flt = {(pass == 1 && cfg.has_filter_at) ? cfg.filter_at : own, cfg.filter_tau};
        const long n = static_cast<long>(std::ceil(filter_duration(flt.tau) / dt));
        filter_begin(g, work2);
        for (long s = 0; s <= n; ++s) {
            filter_add(g, par, flt, dt * static_cast<double>(s), (s == 0 || s == n) ? 0.5 * dt : dt, psi, work2);
            if (s < n) {
                advance();
            }
        }
        filter_end(g, work2, psi);
        std::fprintf(stderr, "# filter pass %d: centred at E = %.10g, window hbar/tau = %.4g, new E = %.10g\n",
                     pass, flt.E, par.hbar / flt.tau,
                     observe_k(g, par, fft, psi, work).kinetic + observe(g, par, V, psi).potential);
    }

    // Columns of the time series.
    //   energy = kinetic + potential (zero at m c^2)      x..wz: mean position and rms widths
    //   vx..vz: <c alpha>                                  sx..sz: <Sigma>
    //   mx..mz: mean spin (use this one to follow a spin rotation)
    //   lx..lz: orbital angular momentum about --origin
    //   rate_*:  spin precession rate of first-order (Pauli) theory, <grad V x p> / 2 m^2 c^2
    //   turn_*:  angle by which the mean spin has turned about each axis since the start
    //   first_*: time integral of rate_*; turn / first compares the full equation with first order
    //   soc_factor: relativistic reduction of the spin-orbit coefficient for the momenta present
    //   lower: weight of the lower components         p_minus: weight of negative-energy solutions
    // turn_* and first_* are accumulated from one output row to the next.
    std::fprintf(out, "step,t,norm,energy,kinetic,potential,x,y,z,wx,wy,wz,vx,vy,vz,sx,sy,sz,mx,my,mz,lx,ly,lz,"
                      "rate_x,rate_y,rate_z,turn_x,turn_y,turn_z,first_x,first_y,first_z,soc_factor,lower,p_minus");
    if (cfg.has_probe) {
        std::fprintf(out, ",probe_norm,probe_sx,probe_sy,probe_sz,flux_lo,flux_hi");
    }
    std::fprintf(out, "\n");

    TurnMeter meter{};
    for (long s = 0; s <= cfg.steps; ++s) {
        if (s % cfg.every == 0 || s == cfg.steps) {
            const double t = dt * static_cast<double>(s);
            const Obs o = observe(g, par, V, psi);
            to_momentum(g, fft, psi, work);
            const KObs k = observe_k(g, par, work);
            double L[3], rate[3];
            cross_momentum(g, par, fft, psi, work, pos_w, work2, L);
            cross_momentum(g, par, fft, psi, work, grad_w, work2, rate);
            for (int d = 0; d < 3; ++d) {
                rate[d] /= 2.0 * par.m * par.m * par.c * par.c;
            }
            turn_add(meter, t, k.mean_spin, rate);
            const double row[] = {
                t, o.norm, k.kinetic + o.potential, k.kinetic, o.potential,
                o.pos[0], o.pos[1], o.pos[2], o.width[0], o.width[1], o.width[2],
                o.vel[0], o.vel[1], o.vel[2], o.spin[0], o.spin[1], o.spin[2],
                k.mean_spin[0], k.mean_spin[1], k.mean_spin[2], L[0], L[1], L[2],
                rate[0], rate[1], rate[2], meter.turn[0], meter.turn[1], meter.turn[2],
                meter.first[0], meter.first[1], meter.first[2], k.soc_factor, o.lower, k.p_minus};
            std::fprintf(out, "%ld", s);
            for (double value : row) {
                std::fprintf(out, ",%.13g", value);
            }
            if (cfg.has_probe) {
                const ProbeObs q = observe_probe(g, par, cfg.probe, psi);
                std::fprintf(out, ",%.10g,%.10g,%.10g,%.10g,%.10g,%.10g",
                             q.norm, q.spin[0], q.spin[1], q.spin[2], q.flux_lo, q.flux_hi);
            }
            std::fprintf(out, "\n");
        }
        if (s < cfg.steps) {
            advance();
        }
    }

    if (cfg.snap_path != nullptr) {
        write_snapshot(cfg.snap_path, g, par, V, psi);
    }
    if (out != stdout) {
        std::fclose(out);
    }
    if (cfg.use_rk4) {
        rk4_free(rk);
    }
    for (int k = 0; k < 6; ++k) {
        std::free(field[k]);
    }
    std::free(V);
    field4_free(work2);
    field4_free(work);
    field4_free(psi);
    fft_free(fft);
    return 0;
}
