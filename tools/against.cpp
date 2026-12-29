// One run made by src/ (dirac_sim) and by the kernel (dirac), number by number.
//
//   dirac_against OLD.csv NEW.csv LIMIT
//
// What the kernel answers is < psi | O | psi > itself; a mean, a width and the share taken by an absorber are made of
// them here. A difference is measured against the largest value of its column, or against one if that is less. Printed are
// the largest one and the columns that are over the limit. Exit code: 0 within the limit, 1 over it, 2 trouble.

#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <string>

namespace {

constexpr int kColumns = 80, kText = 4096;
struct Table {
    char head[kText];
    const char* name[kColumns];
    int columns;
    long rows;
    double* v;
};
[[noreturn]] void trouble(const char* what, const char* about) {
    std::fprintf(stderr, "dirac_against: %s %s\n", what, about);
    std::exit(2);
}
Table read(const char* path) {
    Table t{};
    static char text[kText];
    std::FILE* const f = std::fopen(path, "r");
    if (f == nullptr || std::fgets(t.head, kText, f) == nullptr) {
        trouble("cannot read", path);
    }
    long room = 0;
    while (std::fgets(text, kText, f) != nullptr) {
        int k = 0;
        for (char* s = std::strtok(text, ",\n"); s != nullptr; s = std::strtok(nullptr, ",\n")) {
            const long at = t.rows * kColumns + k++;
            if (at >= room) {
                room = 2 * room + 64 * kColumns;
                t.v = static_cast<double*>(std::realloc(t.v, static_cast<std::size_t>(room) * sizeof(double)));
            }
            if (t.v == nullptr || k > kColumns) {
                trouble("too much in", path);
            }
            t.v[at] = std::strtod(s, nullptr);
        }
        ++t.rows;
    }
    std::fclose(f);
    return t;
}
void split(Table& t) {  // after the table stands where it stays
    for (char* s = std::strtok(t.head, ",\n"); s != nullptr && t.columns < kColumns; s = std::strtok(nullptr, ",\n")) {
        t.name[t.columns++] = s;
    }
}
double at(const Table& t, const char* name, long row) {
    for (int k = 0; k < t.columns; ++k) {
        if (std::strcmp(t.name[k], name) == 0) {
            return t.v[row * kColumns + k];
        }
    }
    return NAN;
}

// The columns of src/ and what they are here. sort: 0 the number itself, 1 a mean, 2 the width along an axis, 3 what the
// norm has lost. A column that is not there stands for zero.
const struct {
    const char *old, *now;
    int sort;
} kPairs[] = {{"t", "t", 0}, {"norm", "density", 0}, {"energy", "energy", 1}, {"kinetic", "kinetic_energy", 1}, {"potential", "potential_energy", 1},
              {"x", "x 1", 1}, {"y", "x 2", 1}, {"z", "x 3", 1}, {"wx", "x 1", 2}, {"wy", "x 2", 2}, {"wz", "x 3", 2},
              {"vx", "current 1", 1}, {"vy", "current 2", 1}, {"vz", "current 3", 1}, {"sx", "spin 1", 1}, {"sy", "spin 2", 1}, {"sz", "spin 3", 1},
              {"mx", "spin_at_rest 1", 1}, {"my", "spin_at_rest 2", 1}, {"mz", "spin_at_rest 3", 1},
              {"lx", "orbital 1", 1}, {"ly", "orbital 2", 1}, {"lz", "orbital 3", 1},
              {"n1", "density standard 1", 1}, {"n2", "density standard 2", 1}, {"n3", "density standard 3", 1}, {"n4", "density standard 4", 1},
              {"e1", "density energy 1", 1}, {"e2", "density energy 2", 1}, {"e3", "density energy 3", 1}, {"e4", "density energy 4", 1},
              {"probe_norm", "behind", 0}, {"probe_sz", "behind_s3", 0}, {"probe_flux", "inflow", 0}, {"absorbed", "density", 3}};

}  // namespace

int main(int argc, char** argv) {
    if (argc != 4) {
        trouble("OLD.csv NEW.csv LIMIT are wanted,", "nothing else");
    }
    static Table a, b;
    a = read(argv[1]), b = read(argv[2]);
    split(a), split(b);
    if (a.rows != b.rows || a.rows == 0) {
        trouble("not the same rows in", argv[2]);
    }
    const double limit = std::strtod(argv[3], nullptr);
    double most = 0.0;
    const char* where = "none";
    char over[1024] = "";
    for (const auto& p : kPairs) {
        double off = 0.0, size = 1.0;
        for (long r = 0; r < a.rows; ++r) {
            const double was = at(a, p.old, r), norm = at(b, "density", r);
            double is = at(b, p.now, r);
            if (p.sort == 1) {
                is /= norm;
            } else if (p.sort == 2) {
                const std::string twice = std::string("x_squared ") + p.now[2];
                is = std::sqrt(std::fabs(at(b, twice.c_str(), r) / norm - is * is / (norm * norm)));
            } else if (p.sort == 3) {
                is = at(b, "density", 0) - norm;
            }
            is = std::isnan(is) ? 0.0 : is;
            size = std::fmax(size, std::fabs(was));
            off = std::isnan(was) ? INFINITY : std::fmax(off, std::fabs(is - was));
        }
        off /= size;
        if (off > most) {
            most = off, where = p.old;
        }
        if (off > limit) {
            const std::size_t n = std::strlen(over);
            std::snprintf(over + n, sizeof over - n, " %s %.1e", p.old, off);
        }
    }
    std::printf("%.1e in %s%s%s\n", most, where, over[0] != '\0' ? "   OVER:" : "", over);
    return over[0] != '\0' ? 1 : 0;
}
