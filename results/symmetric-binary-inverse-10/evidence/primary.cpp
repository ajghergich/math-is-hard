// Method A. Exact inverse scores of symmetric binary matrices of order N <= 10, one graph
// representative at a time with all 2^N diagonals.
//
//   primary N GRAPHS.g6 ORBITS.u32le OUT_PREFIX BLOCK THREADS [STRIDE OFFSET]
//
// Arithmetic. For the zero-diagonal matrix B of a graph, the coefficient of prod_{i in S} x_i in
// det(B + diag x) is the principal minor of B on the complement of S. Summing coefficients over
// subsets gives det at every diagonal mask. The polynomial is multiaffine, so finite differences give
// g'(0) and g''(0) for g(t) = det(A + tI), and the sum of squared adjugate entries of a
// nonsingular symmetric A is H = g'(0)^2 - g(0) g''(0). The score is H / det(A)^2.
//
// Bounds. A binary k by k determinant has absolute value at most (k+1)^((k+1)/2) / 2^k, which is
// below 522, 196 and 77 at k = 10, 9, 8. So |g| <= 521, |g'| <= 10*195 and |g''| <= 90*76, every
// table entry fits in int, H <= 1950^2 + 521*6840 < 2^23, and score cross products are below 2^42.
//
// Output. Each graph contributes 2^N eight-byte records in mask order (signed determinant, then H,
// both little-endian 32-bit, zero for singular). Records are hashed per block of BLOCK graphs and
// never stored. STRIDE and OFFSET select blocks with index = OFFSET mod STRIDE for a pilot.
#include <CommonCrypto/CommonDigest.h>
#include <algorithm>
#include <array>
#include <atomic>
#include <chrono>
#include <cstdint>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <iostream>
#include <iterator>
#include <mutex>
#include <numeric>
#include <stdexcept>
#include <string>
#include <thread>
#include <vector>

namespace {
constexpr int det_bound = 521;

void require(bool ok, const std::string& message) {
    if (!ok) throw std::runtime_error(message);
}

std::string slurp(const std::string& path) {
    std::ifstream in(path, std::ios::binary);
    require(bool(in), "cannot open " + path);
    std::string data((std::istreambuf_iterator<char>(in)), {});
    require(!in.bad(), "read error on " + path);
    return data;
}

std::string hex(const unsigned char* bytes) {
    static const char digit[] = "0123456789abcdef";
    std::string s;
    for (int i = 0; i < CC_SHA256_DIGEST_LENGTH; ++i) {
        s += digit[bytes[i] >> 4];
        s += digit[bytes[i] & 15];
    }
    return s;
}

std::string wide(__int128 v) {
    if (v == 0) return "0";
    const bool negative = v < 0;
    std::string s;
    for (; v != 0; v /= 10) s += char('0' + std::abs(int(v % 10)));
    if (negative) s += '-';
    return {s.rbegin(), s.rend()};
}

// Fraction-free elimination on a zero-diagonal graph given by its upper-triangle code.
int bareiss(int size, std::uint64_t edges) {
    if (size == 0) return 1;
    std::int64_t a[10][10]{};
    for (int j = 1; j < size; ++j)
        for (int i = 0; i < j; ++i, edges >>= 1) a[i][j] = a[j][i] = std::int64_t(edges & 1);
    int sign = 1;
    std::int64_t previous = 1;
    for (int k = 0; k + 1 < size; ++k) {
        int row = k;
        while (row < size && a[row][k] == 0) ++row;
        if (row == size) return 0;
        if (row != k) {
            for (int j = k; j < size; ++j) std::swap(a[k][j], a[row][j]);
            sign = -sign;
        }
        const auto pivot = a[k][k];
        for (int i = k + 1; i < size; ++i)
            for (int j = k + 1; j < size; ++j) {
                const auto numerator = pivot * a[i][j] - a[i][k] * a[k][j];
                if (numerator % previous) throw std::logic_error("inexact Bareiss division");
                a[i][j] = numerator / previous;
            }
        previous = pivot;
    }
    return int(sign * a[size - 1][size - 1]);
}

template <int N> struct Census {
    static constexpr int masks = 1 << N, full = masks - 1, small_top = N < 7 ? N : 7;
    using Table = std::array<int, masks>;
    struct Winner { std::int64_t line; int mask, det, h; };

    std::vector<std::array<std::uint16_t, masks>> compact{std::vector<std::array<std::uint16_t, masks>>(masks)};
    std::array<std::vector<int>, 8> small;

    Census() {
        for (int s = 1; s < masks; ++s) {
            const int low = s & -s;
            for (int nb = 0; nb < masks; ++nb)
                compact[s][nb] = std::uint16_t((compact[s ^ low][nb] << 1) | ((nb & low) != 0));
        }
        for (int k = 0; k <= small_top; ++k) {
            small[k].resize(std::size_t{1} << (k * (k - 1) / 2));
            for (std::size_t e = 0; e < small[k].size(); ++e) small[k][e] = bareiss(k, e);
        }
    }

    static std::array<int, N> decode(const char* text) {
        constexpr int pairs = N * (N - 1) / 2, digits = (pairs + 5) / 6;
        require(text[0] == char(63 + N), "wrong graph6 order");
        std::array<int, N> g{};
        int bit = 0;
        for (int j = 1; j < N; ++j)
            for (int i = 0; i < j; ++i, ++bit) {
                const int word = int(static_cast<unsigned char>(text[1 + bit / 6])) - 63;
                require(word >= 0 && word < 64, "invalid graph6 character");
                if ((word >> (5 - bit % 6)) & 1) {
                    g[i] |= 1 << j;
                    g[j] |= 1 << i;
                }
            }
        if constexpr (digits > 0)
            require(((text[digits] - 63) & ((1 << (6 * digits - pairs)) - 1)) == 0, "nonzero graph6 padding");
        return g;
    }

    void determinants(const std::array<int, N>& g, Table& det) const {
        std::array<std::uint64_t, masks> code;
        code[0] = 0;
        det[full] = 1;  // the empty minor
        for (int s = 1; s < masks; ++s) {
            const int v = 31 - __builtin_clz(unsigned(s)), rest = s ^ (1 << v), k = __builtin_popcount(unsigned(rest));
            code[s] = code[rest] | (std::uint64_t(compact[rest][g[v]]) << (k * (k - 1) / 2));
            det[full ^ s] = k + 1 <= small_top ? small[k + 1][code[s]] : bareiss(k + 1, code[s]);
        }
        for (int bit = 1; bit < masks; bit *= 2)
            for (int start = 0; start < masks; start += 2 * bit)
                for (int i = start; i < start + bit; ++i) det[i + bit] += det[i];
    }

    static void derivative(const Table& f, Table& out) {
        out.fill(0);
        for (int bit = 1; bit < masks; bit *= 2)
            for (int start = 0; start < masks; start += 2 * bit)
                for (int i = start; i < start + bit; ++i) {
                    const int step = f[i + bit] - f[i];
                    out[i] += step;
                    out[i + bit] += step;
                }
    }

    void run(const std::string& graph_path, const std::string& orbit_path, const std::string& prefix, int block,
             int threads, int stride, int offset) {
        const std::string data = slurp(graph_path), weights = slurp(orbit_path);
        constexpr int width = 2 + (N * (N - 1) / 2 + 5) / 6;
        require(!data.empty() && data.size() % width == 0, "graph file is not a whole number of records");
        const std::int64_t graphs = std::int64_t(data.size() / width);
        require(weights.size() == std::size_t(graphs) * 4, "orbit table length");
        require(block > 0 && threads > 0 && stride > 0 && offset >= 0 && offset < stride, "invalid run settings");
        const std::int64_t blocks = (graphs + block - 1) / block;

        std::vector<std::array<unsigned char, 32>> digest(blocks);
        std::vector<std::int64_t> block_good(blocks);
        std::vector<char> done(blocks);
        std::vector<std::uint16_t> good(graphs);
        std::vector<std::uint64_t> histogram(2 * det_bound + 1);
        std::vector<Winner> winners;
        std::int64_t best_h = 0, best_d2 = 1;
        std::atomic<std::int64_t> next{0};
        std::mutex lock;
        std::string failure;
        const auto started = std::chrono::steady_clock::now();

        auto work = [&] {
            try {
                std::vector<std::uint64_t> hist(2 * det_bound + 1);
                std::vector<Winner> mine;
                std::int64_t top_h = 0, top_d2 = 1;
                Table det, first, second;
                std::array<std::int32_t, 2 * masks> record;
                for (;;) {
                    const std::int64_t b = next.fetch_add(1);
                    if (b >= blocks) break;
                    if (b % stride != offset) continue;
                    CC_SHA256_CTX sha;
                    CC_SHA256_Init(&sha);
                    for (std::int64_t g = b * block; g < std::min(graphs, (b + 1) * block); ++g) {
                        const char* text = data.data() + g * width;
                        require(text[width - 1] == '\n', "record is not newline terminated");
                        std::uint32_t weight;
                        std::memcpy(&weight, weights.data() + 4 * g, 4);
                        determinants(decode(text), det);
                        derivative(det, first);
                        derivative(first, second);
                        int count = 0, widest = 0, invalid = 0;
                        for (int m = 0; m < masks; ++m) {
                            const int d = det[m], h = d ? first[m] * first[m] - d * second[m] : 0;
                            record[2 * m] = d;
                            record[2 * m + 1] = h;
                            count += d != 0;
                            widest = std::max(widest, std::abs(d));
                            invalid |= (d != 0) & (h <= 0);
                        }
                        require(widest <= det_bound && !invalid, "record outside proved bounds");
                        for (int m = 0; m < masks; ++m) hist[record[2 * m] + det_bound] += weight;
                        int candidate = 0;
                        for (int m = 0; m < masks; ++m) {
                            const std::int64_t d2 = std::int64_t(record[2 * m]) * record[2 * m];
                            candidate |= (d2 != 0) & (record[2 * m + 1] * top_d2 >= top_h * d2);
                        }
                        if (candidate)
                            for (int m = 0; m < masks; ++m) {
                                const int d = record[2 * m], h = record[2 * m + 1];
                                if (!d) continue;
                                const std::int64_t d2 = std::int64_t(d) * d, delta = h * top_d2 - top_h * d2;
                                if (delta > 0) {
                                    top_h = h;
                                    top_d2 = d2;
                                    mine.clear();
                                }
                                if (delta >= 0) mine.push_back({g + 1, m, d, h});
                            }
                        good[g] = std::uint16_t(count);
                        block_good[b] += count;
                        CC_SHA256_Update(&sha, record.data(), CC_LONG(sizeof record));
                    }
                    CC_SHA256_Final(digest[b].data(), &sha);
                    done[b] = 1;
                }
                std::lock_guard<std::mutex> hold(lock);
                for (std::size_t i = 0; i < hist.size(); ++i) histogram[i] += hist[i];
                const auto delta = __int128(top_h) * best_d2 - __int128(best_h) * top_d2;
                if (delta > 0) {
                    best_h = top_h;
                    best_d2 = top_d2;
                    winners.clear();
                }
                if (delta >= 0) winners.insert(winners.end(), mine.begin(), mine.end());
            } catch (const std::exception& e) {
                std::lock_guard<std::mutex> hold(lock);
                failure = e.what();
                next = blocks;
            }
        };
        std::vector<std::thread> pool;
        for (int t = 0; t < threads; ++t) pool.emplace_back(work);
        for (auto& t : pool) t.join();
        require(failure.empty(), failure);
        const double seconds = std::chrono::duration<double>(std::chrono::steady_clock::now() - started).count();

        std::sort(winners.begin(), winners.end(),
                  [](const Winner& a, const Winner& b) { return a.line != b.line ? a.line < b.line : a.mask < b.mask; });
        std::int64_t graphs_done = 0, invertible = 0, blocks_done = 0;
        CC_SHA256_CTX tree;
        CC_SHA256_Init(&tree);
        std::ofstream list(prefix + ".blocks.txt");
        for (std::int64_t b = 0; b < blocks; ++b) {
            if (!done[b]) continue;
            const std::int64_t begin = b * block, size = std::min(graphs, begin + block) - begin;
            list << b << ' ' << begin + 1 << ' ' << size << ' ' << block_good[b] << ' ' << hex(digest[b].data()) << '\n';
            CC_SHA256_Update(&tree, digest[b].data(), 32);
            graphs_done += size;
            invertible += block_good[b];
            ++blocks_done;
        }
        unsigned char root[32];
        CC_SHA256_Final(root, &tree);
        __int128 moment1 = 0, moment2 = 0;
        std::uint64_t labeled = 0, labeled_good = 0, labeled_odd = 0, labeled_winners = 0;
        std::ofstream hist_file(prefix + ".determinants.txt");
        for (int d = -det_bound; d <= det_bound; ++d) {
            const std::uint64_t c = histogram[d + det_bound];
            if (!c) continue;
            hist_file << d << ' ' << c << '\n';
            labeled += c;
            if (d) labeled_good += c;
            if (d & 1) labeled_odd += c;
            moment1 += __int128(c) * d;
            moment2 += __int128(c) * d * d;
        }
        for (const auto& w : winners) {
            std::uint32_t weight;
            std::memcpy(&weight, weights.data() + 4 * (w.line - 1), 4);
            labeled_winners += weight;
        }
        const std::int64_t common = std::gcd(best_h, best_d2);
        std::ofstream out(prefix + ".summary.txt");
        out << "order " << N << "\ncomplete " << (graphs_done == graphs ? "yes" : "no") << "\ngraphs " << graphs_done
            << "\nrecords " << graphs_done * masks << "\ninvertible " << invertible << "\nsingular "
            << graphs_done * masks - invertible << "\nlabeled_total " << labeled << "\nlabeled_invertible " << labeled_good
            << "\nlabeled_singular " << labeled - labeled_good << "\nlabeled_odd_determinant " << labeled_odd
            << "\nlabeled_determinant_sum " << wide(moment1) << "\nlabeled_determinant_square_sum " << wide(moment2)
            << "\nmaximum " << best_h / common << '/' << best_d2 / common << "\nwinning_records " << winners.size()
            << "\nlabeled_winners " << labeled_winners << "\nblock_size " << block << "\nblocks " << blocks_done
            << "\nstream_bytes " << graphs_done * masks * 8 << "\nblock_digest_root " << hex(root) << '\n';
        for (const auto& w : winners)
            out << "winner line " << w.line << " mask " << w.mask << " determinant " << w.det << " H " << w.h << '\n';
        out.close();
        list.close();
        hist_file.close();
        require(bool(out) && bool(list) && bool(hist_file), "output failed");
        if (graphs_done == graphs) {
            std::ofstream counts(prefix + ".invertible.u16le", std::ios::binary);
            counts.write(reinterpret_cast<const char*>(good.data()), std::streamsize(good.size() * 2));
            counts.close();
            require(bool(counts), "count output failed");
        }
        std::cerr << "method A order " << N << " graphs " << graphs_done << " threads " << threads << " census_seconds "
                  << seconds << '\n';
    }
};

template <int N> void dispatch(int n, char** argv, int stride, int offset) {
    if (n == N) Census<N>().run(argv[2], argv[3], argv[4], std::stoi(argv[5]), std::stoi(argv[6]), stride, offset);
    else if constexpr (N > 1) dispatch<N - 1>(n, argv, stride, offset);
    else throw std::runtime_error("order must be from 1 to 10");
}
}  // namespace

int main(int argc, char** argv) {
    try {
        require(argc == 7 || argc == 9, "usage: primary N GRAPHS.g6 ORBITS.u32le OUT_PREFIX BLOCK THREADS [STRIDE OFFSET]");
        dispatch<10>(std::stoi(argv[1]), argv, argc == 9 ? std::stoi(argv[7]) : 1, argc == 9 ? std::stoi(argv[8]) : 0);
        return 0;
    } catch (const std::exception& e) {
        std::cerr << "FAIL " << e.what() << '\n';
        return 1;
    }
}
