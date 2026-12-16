// dirac_norm: where the norm of a run goes, to the last digit.
//
//   dirac_norm budget   [file.cfg] [--name value ...]
//   dirac_norm ensemble [file.cfg] [--name value ...]
//
// The step of the split operator is unitary, and in double precision it is so
// as far as the numbers it multiplies by have modulus one (core.hpp, Unit;
// docs/theory.tex, Step 16). This program is the instrument by which that was
// found and by which it can be checked on any run. The norm is summed without
// rounding, so that what is printed belongs to the wave function and not to
// the sum that measures it.
//
// budget    The run, with the norm taken after every factor of every step.
//           For each tenth of the run: the change made by the two phases of
//           V, by the two Fourier transforms and by the kernel of T. Then the
//           mean and the rms of the change per step; for rounding errors of
//           zero mean the first is the second over sqrt(steps) times a number
//           of order one. Last, what the same factors would do if they were
//           held as cos and sin alone, without their corrections: the drift
//           per step that their moduli imply, computed from the stored
//           numbers and the state. This is the drift the code had before
//           Unit, and the comparison of this number with a measured one is
//           what identified the cause.
// ensemble  The same run from eight initial states that differ by 1e-9. What
//           all of them share is systematic; their spread is the random part
//           of the rounding and grows as sqrt(steps).
//
// Split operator only. Parameters are those of dirac_sim.

#include "params.hpp"
#include "run.hpp"

#include <initializer_list>

using namespace dirac;

namespace {

const double kU = 1.1102230246251565e-16;  // 2^-53: the rounding of one operation, relative

// sum of |Psi|^2 over the grid without rounding (to 1e-30), as hi + lo
Two norm_exact(const Grid& g, const Field4& f) {
    Two s{0.0, 0.0};
    for (int c = 0; c < 4; ++c) {
        for (long i = 0; i < g.N; ++i) {
            for (const double x : {f.c[c][i].re, f.c[c][i].im}) {
                const Two p = two_product(x, x);
                const Two t = two_sum(s.hi, p.hi);
                s = two_sum(t.hi, s.lo + t.lo + p.lo);
            }
        }
    }
    return s;
}
// a / (b scale) - 1 for two such sums whose ratio is close to scale, a power of two
double ratio_minus_one(Two a, Two b, double scale) {
    return ((a.hi - b.hi * scale) + (a.lo - b.lo * scale)) / (b.hi * scale);
}
double density(const Field4& f, long i) {
    return norm2(f.c[0][i]) + norm2(f.c[1][i]) + norm2(f.c[2][i]) + norm2(f.c[3][i]);
}

// |w|^2 - 1 of a stored factor, without rounding
double defect(cplx w) {
    const Two a = two_product(w.re, w.re), b = two_product(w.im, w.im), s = two_sum(a.hi, b.hi);
    return (s.hi - 1.0) + (s.lo + a.lo + b.lo);
}

// What the stored factors of this run would do to the norm per step if they
// were cos and sin alone: three tables, filled once.
struct Plain {
    double* v;      // per grid point: the phase of V over half a step
    double* t;      // per k: the kernel of T
    double* tw[3];  // per factor of the Fourier transform along each axis
};
Plain plain_make(const Run& r) {
    const Grid& g = r.g;
    const Params& p = r.cfg.par;
    const std::size_t n = static_cast<std::size_t>(g.N);
    Plain d{};
    d.v = static_cast<double*>(std::calloc(n, sizeof(double)));
    d.t = static_cast<double*>(std::calloc(n, sizeof(double)));
    if (d.v == nullptr || d.t == nullptr) {
        fail("out of memory");
    }
    for (long i = 0; i < g.N; ++i) {
        d.v[i] = defect(expi(-r.V[i] * (0.5 * r.dt) / p.hbar));
    }
    const double mc2 = rest_energy(p);
    const double common = defect(expi(mc2 * r.dt / p.hbar));
    for (int iz = 0; iz < g.n[2]; ++iz) {
        for (int iy = 0; iy < g.n[1]; ++iy) {
            for (int ix = 0; ix < g.n[0]; ++ix) {
                const long i = ix + g.stride[1] * iy + g.stride[2] * iz;
                const int j[3] = {ix, iy, iz};
                double q[3];
                kinetic_vector(g, p, j, q);
                if (p.equation == kSchroedinger) {
                    const double T = (q[0] * q[0] + q[1] * q[1] + q[2] * q[2]) / (2.0 * mc2);
                    d.t[i] = defect(expi(-T * r.dt / p.hbar));
                } else {  // as free_k_step forms them
                    const double E = std::sqrt(q[0] * q[0] + q[1] * q[1] + q[2] * q[2] + mc2 * mc2);
                    const double cs = std::cos(E * r.dt / p.hbar);
                    const double sn = std::sin(E * r.dt / p.hbar) / E;
                    const double pair = -2.0 * rotation_correction(cs, sn, q, mc2);
                    d.t[i] = common + pair + common * pair;  // (1 + common)(1 + pair) - 1; both are of order u
                }
            }
        }
    }
    for (int a = 0; a < 3; ++a) {
        const int half = g.n[a] / 2;
        if (half == 0) {
            continue;
        }
        d.tw[a] = static_cast<double*>(std::calloc(static_cast<std::size_t>(half), sizeof(double)));
        if (d.tw[a] == nullptr) {
            fail("out of memory");
        }
        for (int j = 0; j < half; ++j) {
            // what the doubles alone would give: the heads of the dd pair
            d.tw[a][j] = defect({r.fft.tw[a][j].re.hi, r.fft.tw[a][j].im.hi});
        }
    }
    return d;
}
// The change of the norm that the table implies for the state f: its average with the weight |f|^2.
double plain_pointwise(const Grid& g, const double* table, const Field4& f) {
    double num = 0.0, den = 0.0;
    for (long i = 0; i < g.N; ++i) {
        const double w = density(f, i);
        num += w * table[i];
        den += w;
    }
    return num / den;
}
// The same for one Fourier transform of f. A stage multiplies half of the
// values by its factors and doubles the norm: the factors change it by the
// average of their defects over the values they multiply, relative to all.
// f is transformed on the way (the stages of fft.hpp, in the same order).
double plain_fft(const Grid& g, const Fft& fft, const Plain& d, Field4& f, bool inverse) {
    double total = 0.0;
    for (int ax = 0; ax < 3; ++ax) {
        const int n = g.n[ax];
        if (n == 1) {
            continue;
        }
        const long stride = g.stride[ax];
        for (int len = 1; len <= n; len <<= 1) {  // len = 1: the reordering before the first stage
            const int half = len >> 1;
            const int step = (len > 1) ? n / len : 0;
            double num = 0.0, den = 0.0;
            for (int c = 0; c < 4; ++c) {
                for (int iz = 0; iz < g.n[2]; ++iz) {
                    for (int iy = 0; iy < g.n[1]; ++iy) {
                        for (int ix = 0; ix < g.n[0]; ++ix) {
                            const int j3[3] = {ix, iy, iz};
                            if (j3[ax] != 0) {
                                continue;  // one line along the axis
                            }
                            cplx* a = f.c[c] + ix + g.stride[1] * iy + g.stride[2] * iz;
                            if (len == 1) {
                                for (int i = 1, j = 0; i < n; ++i) {
                                    int bit = n >> 1;
                                    for (; j & bit; bit >>= 1) {
                                        j ^= bit;
                                    }
                                    j ^= bit;
                                    if (i < j) {
                                        const cplx t = a[i * stride];
                                        a[i * stride] = a[j * stride];
                                        a[j * stride] = t;
                                    }
                                }
                                continue;
                            }
                            for (int s = 0; s < n; s += len) {
                                for (int k = 0; k < half; ++k) {
                                    const Unit w = inverse ? conj(fft.tw[ax][k * step]) : fft.tw[ax][k * step];
                                    const cplx u = a[(s + k) * stride];
                                    const cplx v0 = a[(s + k + half) * stride];
                                    num += norm2(v0) * d.tw[ax][k * step];
                                    den += norm2(u) + norm2(v0);
                                    const cplx v = turn(v0, w);
                                    a[(s + k) * stride] = u + v;
                                    a[(s + k + half) * stride] = u - v;
                                }
                            }
                        }
                    }
                }
            }
            if (len > 1) {
                total += num / den;
            }
        }
    }
    return total;
}

void budget(Run& r) {
    const Grid& g = r.g;
    const Params& p = r.cfg.par;
    const Plain d = plain_make(r);
    const double N = static_cast<double>(g.N);
    const long tenth = (r.steps >= 10) ? r.steps / 10 : 1;
    double part[3] = {};  // V, Fourier transforms, T: the tenth in progress
    double sum = 0.0, sq = 0.0, plain[3] = {};
    std::printf("change of the norm, by the factor of the step that made it\n");
    std::printf("%10s %12s %12s %12s %12s %12s\n", "step", "t", "V", "transforms", "T", "norm - 1");
    const Two start = norm_exact(g, r.psi);
    Two a = start;
    for (long s = 1; s <= r.steps; ++s) {
        double made[3] = {};
        plain[0] += plain_pointwise(g, d.v, r.psi);
        potential_phase(g.N, p, r.V, 0.5 * r.dt, r.psi);
        const Two b = norm_exact(g, r.psi);
        made[0] += ratio_minus_one(b, a, 1.0);

        field4_copy(g.N, r.psi, r.work);
        plain[1] += plain_fft(g, r.fft, d, r.work, false);
        fft_field4(g, r.fft, r.psi, false);
        const Two c = norm_exact(g, r.psi);
        made[1] += ratio_minus_one(c, b, N);

        plain[2] += plain_pointwise(g, d.t, r.psi);
        kinetic_step(g, p, r.dt, r.psi);
        const Two e = norm_exact(g, r.psi);
        made[2] += ratio_minus_one(e, c, 1.0);

        field4_copy(g.N, r.psi, r.work);
        plain[1] += plain_fft(g, r.fft, d, r.work, true);
        fft_field4(g, r.fft, r.psi, true);
        const Two f = norm_exact(g, r.psi);
        made[1] += ratio_minus_one(f, e, 1.0 / N);

        plain[0] += plain_pointwise(g, d.v, r.psi);
        potential_phase(g.N, p, r.V, 0.5 * r.dt, r.psi);
        a = norm_exact(g, r.psi);
        made[0] += ratio_minus_one(a, f, 1.0);

        const double all = made[0] + made[1] + made[2];
        sum += all;
        sq += all * all;
        for (int k = 0; k < 3; ++k) {
            part[k] += made[k];
        }
        if (s % tenth == 0) {
            std::printf("%10ld %12.6g %+12.3e %+12.3e %+12.3e %+12.3e\n", s, r.dt * static_cast<double>(s), part[0], part[1],
                        part[2], ratio_minus_one(a, start, 1.0));
            part[0] = part[1] = part[2] = 0.0;
        }
    }
    const double n = static_cast<double>(r.steps);
    const double mean = sum / n, rms = std::sqrt(sq / n);
    std::printf("\nper step, in u = 2^-53:   mean %+.4f   rms %.3f   mean / (rms / sqrt(steps)) = %+.2f\n", mean / kU, rms / kU,
                rms > 0.0 ? mean * std::sqrt(n) / rms : 0.0);
    std::printf("the same factors as cos and sin alone would give, per step:   V %+.4f   transforms %+.4f   T %+.4f   sum %+.4f\n",
                plain[0] / n / kU, plain[1] / n / kU, plain[2] / n / kU, (plain[0] + plain[1] + plain[2]) / n / kU);
}

void ensemble(Run& r) {
    constexpr int kMembers = 8, kRows = 10;
    const Grid& g = r.g;
    const long tenth = (r.steps >= kRows) ? r.steps / kRows : 1;
    field4_copy(g.N, r.psi, r.work2);  // the initial state of the run
    double change[kMembers][kRows];
    unsigned long long seed = 88172645463325252ULL;
    for (int m = 0; m < kMembers; ++m) {
        for (int c = 0; c < 4; ++c) {
            for (long i = 0; i < g.N; ++i) {
                double x[2];
                for (int k = 0; k < 2; ++k) {  // xorshift, uniform in (-1, 1)
                    seed ^= seed << 13;
                    seed ^= seed >> 7;
                    seed ^= seed << 17;
                    x[k] = 2.0 * (static_cast<double>(seed >> 11) / 9007199254740992.0) - 1.0;
                }
                const double e = (m == 0) ? 0.0 : 1e-9;  // the first member is the run itself
                r.psi.c[c][i] = cplx{r.work2.c[c][i].re * (1.0 + e * x[0]), r.work2.c[c][i].im * (1.0 + e * x[1])};
            }
        }
        const Two start = norm_exact(g, r.psi);
        for (int row = 0; row < kRows; ++row) {
            for (long s = 0; s < tenth; ++s) {
                split_step(g, r.cfg.par, r.fft, r.V, r.psi, r.dt);
            }
            change[m][row] = ratio_minus_one(norm_exact(g, r.psi), start, 1.0);
        }
    }
    std::printf("change of the norm in %d runs whose initial states differ by 1e-9\n", kMembers);
    std::printf("%10s %12s %12s %12s %16s\n", "step", "t", "mean", "spread", "spread / u sqrt(n)");
    for (int row = 0; row < kRows; ++row) {
        double mean = 0.0, var = 0.0;
        for (int m = 0; m < kMembers; ++m) {
            mean += change[m][row] / kMembers;
        }
        for (int m = 0; m < kMembers; ++m) {
            var += (change[m][row] - mean) * (change[m][row] - mean) / (kMembers - 1);
        }
        const double n = static_cast<double>((row + 1) * tenth);
        std::printf("%10.0f %12.6g %+12.3e %12.3e %16.3f\n", n, r.dt * n, mean, std::sqrt(var), std::sqrt(var) / (kU * std::sqrt(n)));
    }
}

}  // namespace

int main(int argc, char** argv) {
    const bool is_budget = argc > 1 && std::strcmp(argv[1], "budget") == 0;
    const bool is_ensemble = argc > 1 && std::strcmp(argv[1], "ensemble") == 0;
    if (!is_budget && !is_ensemble) {
        std::fprintf(stderr, "dirac_norm budget|ensemble [file.cfg] [--name value ...]\n");
        return 2;
    }
    Config cfg = config_default();
    char why[kTextLen];
    int i = 2;
    if (i < argc && std::strncmp(argv[i], "--", 2) != 0) {
        if (!config_read_file(cfg, argv[i++], why)) {
            fail(why);
        }
    }
    while (i < argc) {
        if (std::strncmp(argv[i], "--", 2) != 0) {
            fail("expected an option of the form --name");
        }
        char name[64];
        std::size_t len = 0;
        for (const char* p = argv[i] + 2; *p != '\0' && len + 1 < sizeof name; ++p) {
            name[len++] = (*p == '-') ? '_' : *p;
        }
        name[len] = '\0';
        const int first = i + 1;
        int ntok = 0;
        while (first + ntok < argc && std::strncmp(argv[first + ntok], "--", 2) != 0) {
            ++ntok;
        }
        const char* refusal = config_set(cfg, name, ntok, argv + first);
        if (refusal != nullptr) {
            fail(refusal);
        }
        i = first + ntok;
    }
    if (cfg.stepper != kSplit) {
        fail("dirac_norm follows the split operator: stepper = split");
    }
    Run run;
    if (!run_create(run, cfg, stderr, why)) {
        fail(why);
    }
    run_prepare(run, kNoLimit, stderr);
    if (run.steps < 1) {
        fail("nothing to follow: span must be positive");
    }
    if (is_budget) {
        budget(run);
    } else {
        ensemble(run);
    }
    run_destroy(run);
    return 0;
}
