// What a program claims, as numbers in a file, for a judge who shares nothing with the core (tools/check.cpp).
//
// The functions of the equation are taken from their modules at the points anew, and the core is not asked for them: a core
// that puts one in a wrong place would else be judged by its own numbers.

#include "keep.hpp"

namespace kernel {

namespace {

// Where the points j of an axis are for a function with this centre: in r the shortest way round the box, in k the difference.
double place_of(const Box& box, Space space, int d, long j, double centre) {
    const int n = box.n[d] > 1 ? box.n[d] : 1;
    if (n == 1) {
        return space == kK ? -centre : 0.0;
    }
    return space == kK ? 2.0 * std::acos(-1.0) * static_cast<double>(2 * j < n ? j : j - n) / box.L[d] - centre
                       : std::remainder((static_cast<double>(j) / n - 0.5) * box.L[d] - centre, box.L[d]);
}
// A function at the points, number after number of those it gives, each over all points with the first axis running fastest.
bool function_write(const Box& box, long points, const Term& t, double time, std::FILE* f) {
    double par[kMaxPar + kAxes], x[kAxes][kBlock];
    std::memcpy(par, t.par, sizeof t.par);
    std::memcpy(par + kMaxPar, t.centre, sizeof t.centre);
    for (int k = 0; k < t.laws; ++k) {
        par[t.law[k].par] = law_at(t.law[k], time);
    }
    cplx v[kMaxFill][kBlock];
    bool good = true;
    for (int q = 0; q < t.gives; ++q) {
        for (long i = 0; good && i < points; i += kBlock) {
            const long some = points - i < kBlock ? points - i : kBlock;
            for (long e = 0; e < kBlock; ++e) {
                long rest = (i + e) % points;
                for (int d = 0; d < kAxes; ++d) {
                    const int n = box.n[d] > 1 ? box.n[d] : 1;
                    x[d][e] = place_of(box, t.space, d, rest % n, par[kMaxPar + d]);
                    rest /= n;
                }
            }
            if (t.map == nullptr) {
                t.f->at(x, par, v);
            }
            good = std::fwrite(t.map == nullptr ? v[q] : t.map + q * t.points + i, sizeof(cplx), static_cast<std::size_t>(some), f) == static_cast<std::size_t>(some);
        }
    }
    return good;
}

}  // namespace

bool claim_write(Setup& s, const Job& j, double E, double r, std::FILE* f) {
    long points = 1;
    std::fprintf(f, "claim %s\np %d\naxes %d\nn", j.name, s.box.p, kAxes);
    for (int d = 0; d < kAxes; ++d) {
        const int n = s.box.n[d] > 1 ? s.box.n[d] : 1;
        std::fprintf(f, " %d", n);
        points *= n;
    }
    const Operator& H = s.H[j.of];
    std::fprintf(f, "\nE %.17g\nsaid %.17g\nproducts %d\n", E, r, H.n);
    for (int k = 0; k < H.n; ++k) {
        std::fprintf(f, "product %.17g %.17g %d\n", H.s[k].by.re, H.s[k].by.im, H.s[k].n);
        for (int q = 0; q < H.s[k].n; ++q) {
            const Term& t = *H.s[k].f[q];
            std::fprintf(f, "function %c %d %d %d", t.space == kK ? 'k' : 'r', t.adjoint ? 1 : 0, t.gives, t.rows);
            for (int a = 0; a < t.rows; ++a) {
                std::fprintf(f, " %d %.17g %.17g", t.row[a], t.on[a].re, t.on[a].im);
            }
            std::fprintf(f, "\n");
        }
    }
    std::fprintf(f, "bytes\n");
    bool good = true;
    for (int k = 0; k < H.n; ++k) {
        for (int q = 0; q < H.s[k].n; ++q) {
            good = good && function_write(s.box, points, *H.s[k].f[q], 0.0, f);
        }
    }
    const long all = state_out(*s.core, j.of + 1, nullptr), one = all / (j.of + 1);
    cplx* const psi = static_cast<cplx*>(std::malloc(static_cast<std::size_t>(all)));
    if (psi == nullptr) {
        return wrong(s, "claims", "out of memory");
    }
    state_out(*s.core, j.of + 1, psi);
    good = good && std::fwrite(reinterpret_cast<const char*>(psi) + all - one, 1, static_cast<std::size_t>(one), f) == static_cast<std::size_t>(one);
    std::free(psi);
    return good || wrong(s, "claims", "the file could not be written");
}

}  // namespace kernel
