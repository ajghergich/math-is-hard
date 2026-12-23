// Method C. A labeled census of order N = M + 1 that uses only a certified list of M-vertex graphs.
//
//   border M ORBITS_M.tsv OUT_PREFIX THREADS [STRIDE OFFSET]
//
// Coverage. A labeled symmetric binary matrix of order N is exactly one triple (A, v, d): its leading
// block A of order M, the border vector v in {0,1}^M and the last diagonal entry d. Relabeling the
// first M indices maps the triples over a representative graph bijectively onto the triples over any
// graph in its orbit, and keeps the determinant and the score. So the sum over all labeled matrices is
// the sum over listed M-vertex graphs of orbit size times the sum over all 2^M masks, 2^M vectors v and
// both d. There is no graph list, isomorphism test or orbit count at order N.
//
// Arithmetic. The Faddeev-LeVerrier recursion gives integers c_k and integer matrices M_k with
// det(tI + A) = sum c_k t^k and adj(tI + A) = sum M_k t^k, for singular A as well. Then
//   g(t) = det(tI + [A v; v^T d]) = (d + t) det(tI + A) - v^T adj(tI + A) v,
// so g(0), g'(0) and g''(0)/2 come from three integer quadratic forms in v, tabulated over all v by
// doubling. H = g'(0)^2 - 2 g(0) (g''(0)/2) and the score is H / g(0)^2.
//
// Bounds for N = 10. |g(0)| <= 521, |g'(0)| <= 1950, |g''(0)/2| <= 45*76, H < 2^23 and the
// 1,024-term sums of |g(0)| and g(0)^2 are below 2^29. Labeled totals use 128 bits.
#include <algorithm>
#include <array>
#include <atomic>
#include <chrono>
#include <cstdint>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <mutex>
#include <numeric>
#include <sstream>
#include <stdexcept>
#include <string>
#include <thread>
#include <vector>

namespace {
using Wide = __int128;

void require(bool ok, const std::string& why) {
    if (!ok) throw std::runtime_error(why);
}

std::string text_of(Wide v) {
    if (v == 0) return "0";
    std::string s;
    const bool negative = v < 0;
    for (; v != 0; v /= 10) s.insert(s.begin(), char('0' + std::abs(int(v % 10))));
    return negative ? "-" + s : s;
}

struct Row { std::string graph6; std::int64_t orbit; };

std::vector<Row> read_table(const char* path, int m) {
    std::ifstream in(path);
    require(bool(in), "cannot open orbit table");
    std::string line;
    require(bool(std::getline(in, line)) && line.rfind("line\tgraph6\tautomorphisms\torbit_size", 0) == 0, "orbit table header");
    std::int64_t factorial = 1, total = 0;
    for (int i = 2; i <= m; ++i) factorial *= i;
    std::vector<Row> rows;
    while (std::getline(in, line)) {
        std::istringstream fields(line);
        std::int64_t number, automorphisms, orbit;
        std::string graph6;
        require(bool(fields >> number >> graph6 >> automorphisms >> orbit), "orbit table row");
        require(number == std::int64_t(rows.size()) + 1 && automorphisms * orbit == factorial, "orbit table arithmetic");
        rows.push_back({graph6, orbit});
        total += orbit;
    }
    require(total == std::int64_t{1} << (m * (m - 1) / 2), "orbits do not cover the labeled graphs");
    return rows;
}

struct Hit { int line, mask, v, d, g0, h; };
struct Totals {
    Wide labeled = 0, invertible = 0, odd = 0, sum = 0, squares = 0, winners = 0;
    std::int64_t cases = 0, good = 0, hits = 0, best_h = 0, best_d2 = 1;
    int widest = 0;
    std::vector<Hit> sample;
};
constexpr std::size_t sample_limit = 100000;

template <int M> struct Border {
    static constexpr int span = 1 << M;
    using Square = std::array<std::array<int, M>, M>;

    static std::array<int, M> decode(const std::string& s) {
        std::array<int, M> g{};
        require(int(s.size()) == 1 + (M * (M - 1) / 2 + 5) / 6 && s[0] - 63 == M, "graph6 order or length");
        int bit = 0;
        for (int j = 1; j < M; ++j)
            for (int i = 0; i < j; ++i, ++bit) {
                const int c = s[1 + bit / 6] - 63;
                require(c >= 0 && c < 64, "graph6 digit");
                if (c & (32 >> (bit % 6))) {
                    g[i] |= 1 << j;
                    g[j] |= 1 << i;
                }
            }
        return g;
    }

    // c[k] and coefficient[k] for k = 0, 1, 2, zero above the degree.
    static void leverrier(const std::array<int, M>& rows, std::array<int, 3>& c, std::array<Square, 3>& coefficient) {
        c = {0, 0, 0};
        for (auto& s : coefficient) for (auto& r : s) r.fill(0);
        if (M < 3) c[M] = 1;
        Square current{};
        for (int i = 0; i < M; ++i) current[i][i] = 1;
        for (int k = M - 1; k >= 0; --k) {
            if (k < 3) coefficient[k] = current;
            Square product{};
            for (int i = 0; i < M; ++i)
                for (int left = rows[i]; left; left &= left - 1) {
                    const auto& source = current[__builtin_ctz(unsigned(left))];
                    for (int j = 0; j < M; ++j) product[i][j] += source[j];
                }
            int trace = 0;
            for (int i = 0; i < M; ++i) trace += product[i][i];
            if (trace % (M - k)) throw std::logic_error("inexact Leverrier division");
            const int ck = trace / (M - k);
            if (k < 3) c[k] = ck;
            for (int i = 0; i < M; ++i)
                for (int j = 0; j < M; ++j) current[i][j] = (i == j ? ck : 0) - product[i][j];
        }
        // The recursion closes with A adj(A) = det(A) I, i.e. a zero final matrix.
        int residue = 0;
        for (const auto& r : current) for (int e : r) residue |= e;
        if (residue) throw std::logic_error("Leverrier identity failed");
    }

    // values[v] = v^T S v for every v in {0,1}^M.
    static void form(const Square& s, std::array<int, span>& values) {
        std::array<int, span> linear;
        values[0] = 0;
        for (int j = 0; j < M; ++j) {
            const int half = 1 << j;
            linear[0] = s[j][j];
            for (int i = 0; i < j; ++i)
                for (int v = 0; v < 1 << i; ++v) linear[v + (1 << i)] = linear[v] + 2 * s[i][j];
            for (int v = 0; v < half; ++v) values[v + half] = values[v] + linear[v];
        }
    }

    static void graph(int line, const Row& row, Totals& t) {
        const auto base = decode(row.graph6);
        std::array<int, 3> c;
        std::array<Square, 3> k;
        std::array<std::array<int, span>, 3> q;
        std::int64_t good = 0, odd = 0, sum = 0, squares = 0;
        for (int mask = 0; mask < span; ++mask) {
            auto rows = base;
            for (int i = 0; i < M; ++i) rows[i] |= mask & (1 << i);
            leverrier(rows, c, k);
            for (int p = 0; p < 3; ++p) form(k[p], q[p]);
            for (int d = 0; d < 2; ++d) {
                const int a0 = d * c[0], a1 = c[0] + d * c[1], a2 = c[1] + d * c[2];
                const std::uint32_t top_h = std::uint32_t(t.best_h), top_d2 = std::uint32_t(t.best_d2);
                int n_good = 0, n_odd = 0, s1 = 0, s2 = 0, widest = 0, invalid = 0, candidate = 0;
                for (int v = 0; v < span; ++v) {
                    const int g0 = a0 - q[0][v], g1 = a1 - q[1][v], g2 = a2 - q[2][v];
                    const int d2 = g0 * g0, h = g1 * g1 - 2 * g0 * g2;
                    n_good += g0 != 0;
                    n_odd += g0 & 1;
                    s1 += g0;
                    s2 += d2;
                    widest = std::max(widest, std::abs(g0));
                    invalid |= (g0 != 0) & (h <= 0);
                    candidate |= (g0 != 0) & (std::uint64_t(std::uint32_t(h)) * top_d2 >= std::uint64_t(top_h) * std::uint32_t(d2));
                }
                if (invalid || widest > 521) throw std::logic_error("value outside proved bounds");
                t.widest = std::max(t.widest, widest);
                good += n_good;
                odd += n_odd;
                sum += s1;
                squares += s2;
                if (!candidate) continue;
                for (int v = 0; v < span; ++v) {
                    const int g0 = a0 - q[0][v], g1 = a1 - q[1][v], g2 = a2 - q[2][v];
                    if (!g0) continue;
                    const std::int64_t h = std::int64_t(g1) * g1 - 2 * std::int64_t(g0) * g2, d2 = std::int64_t(g0) * g0;
                    const std::int64_t delta = h * t.best_d2 - t.best_h * d2;
                    if (delta > 0) {
                        t.best_h = h;
                        t.best_d2 = d2;
                        t.hits = 0;
                        t.winners = 0;
                        t.sample.clear();
                    }
                    if (delta >= 0) {
                        ++t.hits;
                        t.winners += row.orbit;
                        if (t.sample.size() < sample_limit) t.sample.push_back({line, mask, v, d, g0, int(h)});
                    }
                }
            }
        }
        const std::int64_t cases = std::int64_t{2} * span * span;
        t.cases += cases;
        t.good += good;
        t.labeled += Wide(cases) * row.orbit;
        t.invertible += Wide(good) * row.orbit;
        t.odd += Wide(odd) * row.orbit;
        t.sum += Wide(sum) * row.orbit;
        t.squares += Wide(squares) * row.orbit;
    }

    static void run(char** argv, int stride, int offset) {
        const auto rows = read_table(argv[2], M);
        const std::string prefix = argv[3];
        const int threads = std::stoi(argv[4]), chunk = 32, chunks = (int(rows.size()) + chunk - 1) / chunk;
        require(threads > 0 && stride > 0 && offset >= 0 && offset < stride, "invalid settings");
        std::vector<Totals> part(threads);
        std::vector<std::string> trouble(threads);
        std::atomic<int> ticket{0};
        std::atomic<std::int64_t> visited{0};
        const auto started = std::chrono::steady_clock::now();
        auto job = [&](int id) {
            try {
                for (int b; (b = ticket++) < chunks;) {
                    if (b % stride != offset) continue;
                    for (int i = b * chunk; i < std::min(int(rows.size()), (b + 1) * chunk); ++i) {
                        graph(i + 1, rows[i], part[id]);
                        ++visited;
                    }
                }
            } catch (const std::exception& e) {
                trouble[id] = e.what();
                ticket = chunks;
            }
        };
        std::vector<std::thread> pool;
        for (int id = 0; id < threads; ++id) pool.emplace_back(job, id);
        for (auto& p : pool) p.join();
        for (const auto& s : trouble) require(s.empty(), s);
        const double seconds = std::chrono::duration<double>(std::chrono::steady_clock::now() - started).count();
        Totals all;
        for (auto& p : part) {
            all.labeled += p.labeled;
            all.invertible += p.invertible;
            all.odd += p.odd;
            all.sum += p.sum;
            all.squares += p.squares;
            all.cases += p.cases;
            all.good += p.good;
            all.widest = std::max(all.widest, p.widest);
            const Wide delta = Wide(p.best_h) * all.best_d2 - Wide(all.best_h) * p.best_d2;
            if (delta > 0) {
                all.best_h = p.best_h;
                all.best_d2 = p.best_d2;
                all.hits = 0;
                all.winners = 0;
                all.sample.clear();
            }
            if (delta >= 0) {
                all.hits += p.hits;
                all.winners += p.winners;
                all.sample.insert(all.sample.end(), p.sample.begin(), p.sample.end());
            }
        }
        std::sort(all.sample.begin(), all.sample.end(), [](const Hit& a, const Hit& b) {
            return std::array<int, 4>{a.line, a.mask, a.v, a.d} < std::array<int, 4>{b.line, b.mask, b.v, b.d};
        });
        const auto g = std::gcd(all.best_h, all.best_d2);
        std::ofstream out(prefix + ".summary.txt");
        out << "order " << M + 1 << "\ncomplete " << (visited == std::int64_t(rows.size()) ? "yes" : "no") << "\nbase_graphs " << visited
            << "\ncases " << all.cases << "\nnonsingular_cases " << all.good << "\nlabeled_total " << text_of(all.labeled)
            << "\nlabeled_invertible " << text_of(all.invertible) << "\nlabeled_singular " << text_of(all.labeled - all.invertible)
            << "\nlabeled_odd_determinant " << text_of(all.odd) << "\nlabeled_determinant_sum " << text_of(all.sum)
            << "\nlabeled_determinant_square_sum " << text_of(all.squares) << "\nlargest_absolute_determinant " << all.widest
            << "\nmaximum " << all.best_h / g << '/' << all.best_d2 / g << "\nwinning_cases " << all.hits << "\nlabeled_winners "
            << text_of(all.winners) << "\nlisted_cases " << all.sample.size() << '\n';
        for (const auto& h : all.sample)
            out << "winner base_line " << h.line << " mask " << h.mask << " v " << h.v << " d " << h.d << " determinant " << h.g0
                << " H " << h.h << '\n';
        out.close();
        require(bool(out), "output failed");
        std::cerr << "method C order " << M + 1 << " base graphs " << visited << " threads " << threads << " census_seconds " << seconds
                  << '\n';
    }
};

template <int M> void dispatch(int m, char** argv, int stride, int offset) {
    if (m == M) Border<M>::run(argv, stride, offset);
    else if constexpr (M > 1) dispatch<M - 1>(m, argv, stride, offset);
    else throw std::runtime_error("base order must be from 1 to 9");
}
}  // namespace

int main(int argc, char** argv) {
    try {
        require(argc == 5 || argc == 7, "usage: border M ORBITS_M.tsv OUT_PREFIX THREADS [STRIDE OFFSET]");
        dispatch<9>(std::stoi(argv[1]), argv, argc == 7 ? std::stoi(argv[5]) : 1, argc == 7 ? std::stoi(argv[6]) : 0);
        return 0;
    } catch (const std::exception& e) {
        std::cerr << "FAIL " << e.what() << '\n';
        return 1;
    }
}
