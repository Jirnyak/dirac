// dirac_check FILE: the second checker. Is what a program claims a level of the equation?
//
// The file has numbers alone: psi, the functions of the equation at the points, the energy claimed and what the core has found.
// Here they are multiplied once more, with matrices and a transform of its own, and |H psi - E psi| / |psi| is found anew.
// Nothing of kernel/ is included, and no module is known. It cannot say that the problem was the one that was meant.
//
// Exit code: 0 the two agree for every claim, 1 they do not, 2 the file is broken.

#include <cmath>
#include <complex>
#include <cstdio>
#include <cstdlib>
#include <vector>

namespace {

using Number = std::complex<double>;
using Field = std::vector<Number>;  // component after component, each over all points

[[noreturn]] void broken(const char* what) {
    std::fprintf(stderr, "dirac_check: %s\n", what);
    std::exit(2);
}
struct Function {
    char over;  // r or k
    int adjoint, gives, rows;
    std::vector<int> row;
    Field on, v;
};
struct Product {
    Number by;
    std::vector<Function> f;
};

// The entry (a, b) of a product of Pauli matrices; the digits of `row` in base four name them, the last one acts on the lowest bit.
Number entry(int row, int p, int a, int b) {
    const Number i(0, 1), sigma[4][2][2] = {{{1, 0}, {0, 1}}, {{0, 1}, {1, 0}}, {{0, -i}, {i, 0}}, {{1, 0}, {0, -1}}};
    Number z = 1;
    for (int digit = 0; digit < p; ++digit, row /= 4, a /= 2, b /= 2) z *= sigma[row % 4][a % 2][b % 2];
    return z;
}
// How much rounding has come into a field, component by component: a sum of squares, like its length. It is spread over the points
// evenly, as a transform leaves it.
using Noise = std::vector<double>;
constexpr double kUnit = 0x1p-53;

void put(const Function& f, int p, long points, Field& psi, Noise& noise) {
    const int d = 1 << p;
    Noise before = noise;
    std::fill(noise.begin(), noise.end(), 0.0);
    std::vector<Field> matrix;  // of every row
    for (int q = 0; q < f.rows; ++q) {
        matrix.emplace_back(static_cast<std::size_t>(d * d));
        for (int a = 0; a < d; ++a)
            for (int b = 0; b < d; ++b) matrix.back()[static_cast<std::size_t>(a * d + b)] = entry(f.row[static_cast<std::size_t>(q)], p, a, b);
    }
    Field m(static_cast<std::size_t>(d * d)), in(static_cast<std::size_t>(d));
    for (long i = 0; i < points; ++i) {
        std::fill(m.begin(), m.end(), Number(0));
        for (int q = 0; q < f.rows; ++q) {
            const Number c = f.on[static_cast<std::size_t>(q)] * f.v[static_cast<std::size_t>((f.gives == 1 ? 0 : q) * points + i)];
            for (std::size_t k = 0; k < m.size(); ++k) m[k] += c * matrix[static_cast<std::size_t>(q)][k];
        }
        for (int a = 0; a < d; ++a) in[static_cast<std::size_t>(a)] = psi[static_cast<std::size_t>(a * points + i)];
        for (int a = 0; a < d; ++a) {
            Number sum = 0;
            for (int b = 0; b < d; ++b) {
                const Number z = f.adjoint != 0 ? std::conj(m[static_cast<std::size_t>(b * d + a)]) : m[static_cast<std::size_t>(a * d + b)], part = z * in[static_cast<std::size_t>(b)];
                sum += part;
                noise[static_cast<std::size_t>(a)] += std::norm(z) * before[static_cast<std::size_t>(b)] / static_cast<double>(points) + std::norm(4.0 * d * kUnit * part);
            }
            psi[static_cast<std::size_t>(a * points + i)] = sum;
        }
    }
}

// sum_j x_j e^{-+ 2 pi i j k / n}: the even ones, the odd ones, and the two together.
void transform(Number* x, long n, double sign) {
    if (n == 1) return;
    Field half[2];
    for (long j = 0; j < n; ++j) half[j % 2].push_back(x[j]);
    transform(half[0].data(), n / 2, sign), transform(half[1].data(), n / 2, sign);
    for (long k = 0; k < n / 2; ++k) {
        const std::size_t at = static_cast<std::size_t>(k);
        const Number odd = std::polar(1.0, sign * 2.0 * std::acos(-1.0) * static_cast<double>(k) / static_cast<double>(n)) * half[1][at];
        x[k] = half[0][at] + odd, x[k + n / 2] = half[0][at] - odd;
    }
}
void go(const std::vector<long>& n, Field& psi, bool to_k, Noise& noise) {
    long stride = 1;
    for (const long count : n) {
        Field line(static_cast<std::size_t>(count));
        for (long first = 0; count > 1 && first < static_cast<long>(psi.size()); ++first) {
            if (first / stride % count != 0) continue;  // where a line begins
            for (long j = 0; j < count; ++j) line[static_cast<std::size_t>(j)] = psi[static_cast<std::size_t>(first + j * stride)];
            transform(line.data(), count, to_k ? -1.0 : 1.0);
            for (long j = 0; j < count; ++j) psi[static_cast<std::size_t>(first + j * stride)] = line[static_cast<std::size_t>(j)] / (to_k ? 1.0 : static_cast<double>(count));
        }
        stride *= count;
    }
    const double levels = std::log2(static_cast<double>(stride));  // five operations each
    for (std::size_t a = 0; a < noise.size(); ++a) {
        double size = 0.0;
        for (std::size_t i = 0; i < static_cast<std::size_t>(stride); ++i) size += std::norm(psi[a * static_cast<std::size_t>(stride) + i]);
        noise[a] = noise[a] * (to_k ? static_cast<double>(stride) : 1.0 / static_cast<double>(stride)) + std::pow(5.0 * levels * kUnit, 2) * size;
    }
}
double length(const Field& f) {
    double sum = 0.0;
    for (const Number& z : f) sum += std::norm(z);
    return std::sqrt(sum);
}
void take(std::FILE* f, Field& v, long count) {
    v.resize(static_cast<std::size_t>(count));
    if (std::fread(v.data(), sizeof(Number), v.size(), f) != v.size()) broken("the file ends before its numbers do");
}

}  // namespace

int main(int argc, char** argv) {
    std::FILE* const f = argc == 2 ? std::fopen(argv[1], "rb") : nullptr;
    if (f == nullptr) broken("the file of a claim is wanted: dirac_check FILE, written by a run with the line claims = FILE");
    char name[64];
    int claims = 0, wrong = 0;
    while (std::fscanf(f, " claim %63s", name) == 1) {
        int p = 0, axes = 0, products = 0;
        double E = 0.0, said = 0.0;
        long points = 1;
        if (std::fscanf(f, " p %d axes %d n", &p, &axes) != 2 || p < 0 || p > 8 || axes < 1 || axes > 16) broken("no claim is written like this");
        std::vector<long> n(static_cast<std::size_t>(axes));
        for (long& count : n) {
            if (std::fscanf(f, " %ld", &count) != 1 || count < 1 || (count & (count - 1)) != 0) broken("the points of an axis are a power of two");
            points *= count;
        }
        if (std::fscanf(f, " E %lf said %lf products %d", &E, &said, &products) != 3) broken("no claim is written like this");
        std::vector<Product> H(static_cast<std::size_t>(products));
        for (Product& t : H) {
            double re = 0.0, im = 0.0;
            int functions = 0;
            if (std::fscanf(f, " product %lf %lf %d", &re, &im, &functions) != 3) broken("no product is written like this");
            t.by = Number(re, im);
            t.f.resize(static_cast<std::size_t>(functions));
            for (Function& g : t.f) {
                if (std::fscanf(f, " function %c %d %d %d", &g.over, &g.adjoint, &g.gives, &g.rows) != 4) broken("no function is written like this");
                for (int q = 0; q < g.rows; ++q) {
                    int row = 0;
                    if (std::fscanf(f, " %d %lf %lf", &row, &re, &im) != 3) broken("no row is written like this");
                    g.row.push_back(row), g.on.emplace_back(re, im);
                }
            }
        }
        if (std::fscanf(f, " byte%*c") != 0 || std::fgetc(f) != '\n') broken("no numbers behind the claim");
        for (Product& t : H)
            for (Function& g : t.f) take(f, g.v, g.gives * points);
        Field psi, sum;
        take(f, psi, points << p);

        // H psi - E psi, and the rounding in it
        const double norm = length(psi);
        double rounding = 4.0 * kUnit * std::fabs(E) * norm;
        for (const Number& z : psi) sum.push_back(-E * z);
        for (const Product& t : H) {
            Field g = psi;
            Noise noise(std::size_t(1) << p, 0.0);
            char now = 'r';
            for (std::size_t k = t.f.size(); k-- > 0; now = t.f[k].over) {  // the last one acts first
                if (t.f[k].over != now) go(n, g, now == 'r', noise);
                put(t.f[k], p, points, g, noise);
            }
            if (now == 'k') go(n, g, false, noise);
            for (std::size_t i = 0; i < g.size(); ++i) sum[i] += t.by * g[i];
            double all = 0.0;
            for (const double e : noise) all += e;
            rounding += std::abs(t.by) * std::sqrt(all);
        }
        rounding *= 2.0 / norm;  // there is as much of it in the other program
        const double found = length(sum) / norm;
        const bool agree = std::fabs(found - said) <= rounding;
        std::printf("%s: E = %.15g, |H psi - E psi| = %.6g here, %.6g by the core, rounding up to %.1g: %s\n", name, E, found, said, rounding, agree ? "the two agree" : "THE TWO DO NOT AGREE");
        ++claims, wrong += agree ? 0 : 1;
    }
    if (claims == 0 || std::fgetc(f) != EOF) broken("no claim in it, or something behind the last one");
    std::fclose(f);
    return wrong == 0 ? 0 : 1;
}
