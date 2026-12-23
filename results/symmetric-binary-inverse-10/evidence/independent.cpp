// Method B. A second exact census of the same records, from adjugate matrices.
//
//   independent N GRAPHS.g6 OUT_PREFIX BLOCK THREADS [STRIDE OFFSET]
//
// Generalizes order-nine/independent/census.cpp to N <= 10. Seeds are inverted by Gauss-Jordan
// elimination modulo the prime 1049. A binary determinant of order 10 has absolute value at most
// 11^5.5 / 2^10 < 522, and a cofactor at most 10^5 / 2^9 < 196, so each is the unique
// integer in [-524, 524] with its residue. Every other nonsingular mask is reached by toggling one
// diagonal bit: B = A + s e_k e_k^T has det(B) = d' = d + s C_kk and adj(B) = (d' C - s v v^T) / d
// with C = adj(A), v = C e_k. Each division is checked. H is the plain sum of all N^2 squared
// adjugate entries. This program never uses characteristic polynomials or finite differences.
#include <CommonCrypto/CommonDigest.h>
#include <algorithm>
#include <array>
#include <atomic>
#include <chrono>
#include <cstdint>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <iterator>
#include <mutex>
#include <numeric>
#include <sstream>
#include <stdexcept>
#include <string>
#include <thread>
#include <vector>

namespace {
constexpr int prime = 1049;
std::array<int, prime> inverse_of;

void require(bool ok, const std::string& why) {
    if (!ok) throw std::runtime_error(why);
}
int centered(int x) { return x > prime / 2 ? x - prime : x; }

struct Digest {
    CC_SHA256_CTX state;
    Digest() { CC_SHA256_Init(&state); }
    void add(const void* p, std::size_t size) { CC_SHA256_Update(&state, p, CC_LONG(size)); }
    std::array<unsigned char, 32> finish() {
        std::array<unsigned char, 32> out;
        CC_SHA256_Final(out.data(), &state);
        return out;
    }
};
std::string hex(const std::array<unsigned char, 32>& bytes) {
    std::ostringstream s;
    for (unsigned b : bytes) s << std::hex << std::setw(2) << std::setfill('0') << b;
    return s.str();
}

struct Record { int det; unsigned h; };
struct Hit { long line; int mask; Record value; };

template <int N> struct Solver {
    static constexpr int masks = 1 << N;
    using Matrix = std::array<std::array<int, N>, N>;
    using Graph = std::array<int, N>;
    std::vector<Matrix> adj = std::vector<Matrix>(masks);
    std::array<Record, masks> values;
    std::array<bool, masks> seen;

    static Graph decode(const std::string& row) {
        const int pairs = N * (N - 1) / 2;
        require(int(row.size()) == 1 + (pairs + 5) / 6 && row[0] == char(N + 63), "bad graph6 header or length");
        Graph g{};
        int right = 1, left = 0;
        for (std::size_t p = 1; p < row.size(); ++p) {
            require(row[p] >= 63 && row[p] <= 126, "bad graph6 digit");
            for (int value = row[p] - 63, probe = 32; probe; probe >>= 1) {
                if (right == N) {
                    require(!(value & probe), "nonzero padding");
                    continue;
                }
                if (value & probe) {
                    g[left] |= 1 << right;
                    g[right] |= 1 << left;
                }
                if (++left == right) {
                    left = 0;
                    ++right;
                }
            }
        }
        require(right == N || N == 1, "short graph6 record");
        return g;
    }

    static int eliminate(const Graph& g, int mask, Matrix& out) {
        int a[N][2 * N]{};
        for (int i = 0; i < N; ++i) {
            for (int j = 0; j < N; ++j) a[i][j] = i == j ? (mask >> i) & 1 : (g[i] >> j) & 1;
            a[i][N + i] = 1;
        }
        int d = 1;
        for (int k = 0; k < N; ++k) {
            int p = k;
            while (p < N && !a[p][k]) ++p;
            if (p == N) return 0;
            if (p != k) {
                std::swap(a[p], a[k]);
                d = prime - d;
            }
            d = d * a[k][k] % prime;
            const int inv = inverse_of[a[k][k]];
            for (int j = k; j < 2 * N; ++j) a[k][j] = a[k][j] * inv % prime;
            for (int i = 0; i < N; ++i)
                if (i != k && a[i][k]) {
                    const int f = prime - a[i][k];
                    for (int j = k; j < 2 * N; ++j) a[i][j] = (a[i][j] + f * a[k][j]) % prime;
                }
        }
        for (int i = 0; i < N; ++i)
            for (int j = 0; j < N; ++j) out[i][j] = centered(d * a[i][N + j] % prime);
        return centered(d);
    }

    static unsigned norm(const Matrix& c) {
        unsigned h = 0;
        for (const auto& row : c)
            for (int e : row) h += unsigned(e * e);
        return h;
    }

    // Search one-bit diagonal changes from each nonsingular seed. Any mask not yet reached is
    // eliminated directly, so disconnected and singular masks are all decided.
    void solve(const Graph& g) {
        int queue[masks], head = 0, tail = 0;
        seen.fill(false);
        values.fill({0, 0});
        for (int seed = 0; seed < masks; ++seed) {
            if (seen[seed]) continue;
            seen[seed] = true;
            const int start = eliminate(g, seed, adj[seed]);
            if (!start) continue;
            values[seed] = {start, norm(adj[seed])};
            queue[tail++] = seed;
            while (head < tail) {
                const int mask = queue[head++], d = values[mask].det;
                const Matrix& c = adj[mask];
                for (int k = 0; k < N; ++k) {
                    const int other = mask ^ (1 << k);
                    if (seen[other]) continue;
                    seen[other] = true;
                    const int s = (mask >> k) & 1 ? -1 : 1, e = d + s * c[k][k];
                    if (!e) continue;
                    Matrix& b = adj[other];
                    int inexact = 0;
                    for (int i = 0; i < N; ++i)
                        for (int j = 0; j < N; ++j) {
                            const int numerator = e * c[i][j] - s * c[k][i] * c[k][j], q = numerator / d;
                            inexact |= numerator - q * d;
                            b[i][j] = q;
                        }
                    if (inexact) throw std::logic_error("inexact adjugate update");
                    values[other] = {e, norm(b)};
                    queue[tail++] = other;
                }
            }
        }
    }
};

template <int N> void census(char** argv, int stride, int offset) {
    constexpr int masks = 1 << N;
    std::vector<std::string> rows;
    {
        std::ifstream in(argv[2]);
        require(bool(in), "cannot open graphs");
        for (std::string row; std::getline(in, row);) rows.push_back(row);
        require(in.eof() && !rows.empty(), "graph read error");
    }
    const std::string prefix = argv[3];
    const long block = std::stol(argv[4]), graphs = long(rows.size()), blocks = (graphs + block - 1) / block;
    const int threads = std::stoi(argv[5]);
    require(block > 0 && threads > 0 && stride > 0 && offset >= 0 && offset < stride, "invalid settings");
    struct Line { bool done = false; long invertible = 0; std::array<unsigned char, 32> sha{}; };
    std::vector<Line> table(blocks);
    std::vector<std::vector<Hit>> hits(threads);
    std::vector<std::pair<std::int64_t, std::int64_t>> best(threads, {0, 1});
    std::vector<std::string> trouble(threads);
    std::atomic<long> ticket{0};
    const auto started = std::chrono::steady_clock::now();
    auto job = [&](int id) {
        try {
            Solver<N> solver;
            std::vector<unsigned char> bytes(8 * masks);
            auto& [top_h, top_den] = best[id];
            for (long b; (b = ticket++) < blocks;) {
                if (b % stride != offset) continue;
                Digest sha;
                for (long line = b * block + 1; line <= std::min(graphs, (b + 1) * block); ++line) {
                    solver.solve(Solver<N>::decode(rows[line - 1]));
                    for (int mask = 0; mask < masks; ++mask) {
                        const Record r = solver.values[mask];
                        const std::uint32_t pair[2] = {std::uint32_t(r.det), r.h};
                        for (int w = 0; w < 2; ++w)
                            for (int k = 0; k < 4; ++k) bytes[8 * mask + 4 * w + k] = (unsigned char)(pair[w] >> (8 * k));
                        if (!r.det) continue;
                        ++table[b].invertible;
                        const std::int64_t den = std::int64_t(r.det) * r.det, cmp = r.h * top_den - top_h * den;
                        if (cmp > 0) {
                            top_h = r.h;
                            top_den = den;
                            hits[id].clear();
                        }
                        if (cmp >= 0) hits[id].push_back({line, mask, r});
                    }
                    sha.add(bytes.data(), bytes.size());
                }
                table[b].sha = sha.finish();
                table[b].done = true;
            }
        } catch (const std::exception& e) {
            trouble[id] = e.what();
            ticket = blocks;
        }
    };
    std::vector<std::thread> pool;
    for (int id = 0; id < threads; ++id) pool.emplace_back(job, id);
    for (auto& t : pool) t.join();
    for (const auto& t : trouble) require(t.empty(), t);
    const double seconds = std::chrono::duration<double>(std::chrono::steady_clock::now() - started).count();

    int lead = 0;
    for (int id = 1; id < threads; ++id)
        if (__int128(best[id].first) * best[lead].second > __int128(best[lead].first) * best[id].second) lead = id;
    std::vector<Hit> all;
    for (int id = 0; id < threads; ++id)
        if (__int128(best[id].first) * best[lead].second == __int128(best[lead].first) * best[id].second)
            all.insert(all.end(), hits[id].begin(), hits[id].end());
    std::sort(all.begin(), all.end(), [](const Hit& a, const Hit& b) { return std::pair(a.line, a.mask) < std::pair(b.line, b.mask); });

    std::ofstream list(prefix + ".blocks.txt"), out(prefix + ".summary.txt");
    Digest root;
    long covered = 0, invertible = 0, done = 0;
    for (long b = 0; b < blocks; ++b)
        if (table[b].done) {
            const long size = std::min(graphs, (b + 1) * block) - b * block;
            list << b << ' ' << b * block + 1 << ' ' << size << ' ' << table[b].invertible << ' ' << hex(table[b].sha) << '\n';
            root.add(table[b].sha.data(), 32);
            covered += size;
            invertible += table[b].invertible;
            ++done;
        }
    const auto g = std::gcd(best[lead].first, best[lead].second);
    out << "order " << N << "\ncomplete " << (covered == graphs ? "yes" : "no") << "\ngraphs " << covered << "\nrecords "
        << covered * masks << "\ninvertible " << invertible << "\nsingular " << covered * masks - invertible << "\nmaximum "
        << best[lead].first / g << '/' << best[lead].second / g << "\nwinning_records " << all.size() << "\nblock_size " << block
        << "\nblocks " << done << "\nstream_bytes " << covered * masks * 8 << "\nblock_digest_root " << hex(root.finish()) << '\n';
    for (const auto& w : all)
        out << "winner line " << w.line << " mask " << w.mask << " determinant " << w.value.det << " H " << w.value.h << '\n';
    out.close();
    list.close();
    require(bool(out) && bool(list), "output failed");
    std::cerr << "method B order " << N << " graphs " << covered << " threads " << threads << " census_seconds " << seconds << '\n';
}

template <int N> void dispatch(int n, char** argv, int stride, int offset) {
    if (n == N) census<N>(argv, stride, offset);
    else if constexpr (N > 1) dispatch<N - 1>(n, argv, stride, offset);
    else throw std::runtime_error("order must be from 1 to 10");
}
}  // namespace

int main(int argc, char** argv) {
    try {
        require(argc == 6 || argc == 8, "usage: independent N GRAPHS.g6 OUT_PREFIX BLOCK THREADS [STRIDE OFFSET]");
        inverse_of[1] = 1;
        for (int a = 2; a < prime; ++a) inverse_of[a] = (prime - (prime / a) * inverse_of[prime % a] % prime) % prime;
        for (int a = 1; a < prime; ++a) require(a * inverse_of[a] % prime == 1, "modular inverse table");
        dispatch<10>(std::stoi(argv[1]), argv, argc == 8 ? std::stoi(argv[6]) : 1, argc == 8 ? std::stoi(argv[7]) : 0);
        return 0;
    } catch (const std::exception& e) {
        std::cerr << "FAIL " << e.what() << '\n';
        return 1;
    }
}
