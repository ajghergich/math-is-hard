// Compute exact inverse scores of symmetric binary matrices on nine vertices.
#include <algorithm>
#include <array>
#include <cstdint>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <limits>
#include <numeric>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace {
constexpr int n = 9;
constexpr int masks = 1 << n;
constexpr int full = masks - 1;
constexpr int graph_count = 274668;
using Table = std::array<int, masks>;
using Graph = std::array<int, n>;

void require(bool ok, const char* message) {
    if (!ok) throw std::runtime_error(message);
}

Graph decode(const std::string& line) {
    require(line.size() == 7 && line[0] == 'H', "expected an order-nine graph6 row");
    Graph graph{};
    int bit = 0;
    for (int j = 1; j < n; ++j) {
        for (int i = 0; i < j; ++i, ++bit) {
            int word = static_cast<unsigned char>(line[1 + bit / 6]) - 63;
            require(word >= 0 && word < 64, "invalid graph6 character");
            if ((word >> (5 - bit % 6)) & 1) {
                graph[i] |= 1 << j;
                graph[j] |= 1 << i;
            }
        }
    }
    return graph;
}

// Fraction-free elimination on a zero-diagonal induced subgraph.
int bareiss(int size, std::uint64_t edges) {
    if (size == 0) return 1;
    std::int64_t a[n][n]{};
    for (int j = 1; j < size; ++j)
        for (int i = 0; i < j; ++i, edges >>= 1)
            a[i][j] = a[j][i] = edges & 1;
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
        for (int i = k + 1; i < size; ++i) {
            for (int j = k + 1; j < size; ++j) {
                const auto numerator = pivot * a[i][j] - a[i][k] * a[k][j];
                require(numerator % previous == 0, "inexact Bareiss division");
                a[i][j] = numerator / previous;
            }
        }
        previous = pivot;
    }
    return static_cast<int>(sign * a[size - 1][size - 1]);
}

struct Subgraphs {
    std::array<std::array<std::uint16_t, masks>, masks> compact{};
    std::array<std::vector<int>, 8> small;
    static constexpr int unknown = std::numeric_limits<int>::max();
    Subgraphs() {
        for (int s = 1; s < masks; ++s) {
            int low = s & -s;
            for (int neighbors = 0; neighbors < masks; ++neighbors)
                compact[s][neighbors] = (compact[s ^ low][neighbors] << 1) | ((neighbors & low) != 0);
        }
        for (int k = 0; k <= 7; ++k) small[k].assign(1u << (k*(k-1)/2), unknown);
    }
    int determinant(int size, std::uint64_t edges) {
        if (size > 7) return bareiss(size, edges);
        auto& value = small[size][edges];
        if (value == unknown) value = bareiss(size, edges);
        return value;
    }
    Table diagonal_determinants(const Graph& graph) {
        std::array<std::uint64_t, masks> codes{};
        Table det{};
        det[full] = 1;  // determinant of the empty complementary minor
        for (int s = 1; s < masks; ++s) {
            int vertex = 31 - __builtin_clz(static_cast<unsigned>(s));
            int rest = s ^ (1 << vertex);
            int k = __builtin_popcount(static_cast<unsigned>(rest));
            codes[s] = codes[rest] | (std::uint64_t(compact[rest][graph[vertex]]) << (k*(k-1)/2));
            det[full ^ s] = determinant(k+1, codes[s]);
        }
        // Sum all coefficients supported on the desired diagonal mask.
        for (int bit = 1; bit < masks; bit *= 2)
            for (int start = 0; start < masks; start += 2*bit)
                for (int i = start; i < start + bit; ++i) det[i+bit] += det[i];
        return det;
    }
};

Table derivative(const Table& values) {
    Table result{};
    for (int bit = 1; bit < masks; bit *= 2)
        for (int start = 0; start < masks; start += 2*bit)
            for (int i = start; i < start+bit; ++i) {
                int difference = values[i+bit] - values[i];
                result[i] += difference;
                result[i+bit] += difference;
            }
    return result;
}

struct Record {
    int det;
    std::int64_t h;
};
std::array<Record, masks> evaluate(Subgraphs& memo, const Graph& graph) {
    const auto det = memo.diagonal_determinants(graph);
    const auto first = derivative(det);
    const auto second = derivative(first);
    std::array<Record, masks> result{};
    for (int mask = 0; mask < masks; ++mask) {
        if (!det[mask]) continue;
        auto h = std::int64_t(first[mask])*first[mask] - std::int64_t(det[mask])*second[mask];
        require(std::abs(det[mask]) <= 19683, "determinant exceeds Hadamard bound");
        require(h > 0 && h <= 81LL*4096*4096, "adjugate norm outside bounds");
        result[mask] = {det[mask], h};
    }
    return result;
}

void controls(Subgraphs& memo) {
    auto empty = evaluate(memo, decode("H??????"));
    require(empty[full].det == 1 && empty[full].h == 9, "identity control");
    for (int mask = 0; mask < full; ++mask)
        require(!empty[mask].det && !empty[mask].h, "singular diagonal control");
    auto edge = evaluate(memo, decode("H_?????"));
    require(edge[508].det == -1 && edge[508].h == 9, "transposition and seven identities");
    require(edge[509].det == -1 && edge[509].h == 10, "single loop control");
    require(edge[511].det == 0 && edge[511].h == 0, "repeated row control");
    // GCRdrs with one isolated ninth vertex. The last two padding bits
    // in its order-eight graph6 become two zero edge bits at order nine.
    auto padded = evaluate(memo, decode("HCRdrs?"));
    require(padded[15+256].det == -1 && padded[15+256].h == 2671, "padded order-eight winner");
    require(padded[15].det == 0, "zero ninth row");
}

void put_u32(unsigned char* out, std::uint32_t value) {
    for (int j = 0; j < 4; ++j) out[j] = static_cast<unsigned char>(value >> (8*j));
}

void census(Subgraphs& memo, const char* input, int limit, const char* summary_path, const char* counts_path) {
    require(limit >= 1 && limit <= graph_count, "invalid graph limit");
    std::ifstream file(input);
    std::ofstream counts(counts_path, std::ios::binary);
    require(file.good() && counts.good(), "could not open census files");
    std::int64_t invertible = 0, best_h = 0, best_d2 = 1;
    std::vector<std::pair<int,int>> winners;
    std::string graph;
    for (int line = 1; line <= limit; ++line) {
        require(bool(std::getline(file, graph)), "truncated graph file");
        const auto table = evaluate(memo, decode(graph));
        std::array<unsigned char, masks*8> bytes{};
        int good = 0;
        for (int mask = 0; mask < masks; ++mask) {
            auto [det, h] = table[mask];
            put_u32(bytes.data()+mask*8, static_cast<std::uint32_t>(det));
            put_u32(bytes.data()+mask*8+4, static_cast<std::uint32_t>(h));
            if (!det) continue;
            ++good;
            std::int64_t d2 = std::int64_t(det)*det;
            auto delta = h*best_d2 - best_h*d2;
            if (delta > 0) {
                auto divisor = std::gcd(h, d2);
                best_h = h/divisor;
                best_d2 = d2/divisor;
                winners.clear();
            }
            if (delta >= 0) winners.emplace_back(line, mask);
        }
        invertible += good;
        counts.put(static_cast<char>(good & 255));
        counts.put(static_cast<char>(good >> 8));
        std::cout.write(reinterpret_cast<const char*>(bytes.data()),bytes.size());
        if (line % 50000 == 0) std::cerr << "graphs_completed " << line << '\n';
    }
    if (limit == graph_count) require(!std::getline(file, graph) && file.eof(), "extra graph rows or input error");
    counts.close();
    std::cout.flush();
    require(bool(counts) && bool(std::cout), "census output failed");
    std::ofstream summary(summary_path);
    summary << "graphs " << limit << "\nmasks_per_graph " << masks << "\ntotal " << limit*masks
            << "\ninvertible " << invertible << "\nsingular " << limit*masks-invertible
            << "\nmaximum " << best_h << '/' << best_d2 << "\nwinners " << winners.size() << '\n';
    for (const auto& pair : winners) summary << "winner " << pair.first << ' ' << pair.second << '\n';
    summary.close();
    require(bool(summary), "could not write summary");
}
}  // namespace

int main(int argc, char** argv) {
    try {
        std::ios::sync_with_stdio(false);
        Subgraphs memo;
        controls(memo);
        if (argc == 2 && std::string(argv[1]) == "controls") {
            std::cout << "PASS identity, singular, edge, loop and padded order-eight controls\n";
        } else {
            require(argc == 5, "use: primary graph9.g6 limit summary.txt counts.u16le");
            census(memo, argv[1], std::stoi(argv[2]), argv[3], argv[4]);
        }
        return 0;
    } catch (const std::exception& err) {
        std::cerr << err.what() << '\n';
        return 1;
    }
}
