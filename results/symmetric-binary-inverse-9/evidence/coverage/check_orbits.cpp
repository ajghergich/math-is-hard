#include <algorithm>
#include <array>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <limits>
#include <numeric>
#include <set>
#include <stdexcept>
#include <string>
#include <vector>

namespace {
constexpr int max_order = 9;
using Integer = std::uint64_t;
using Vertices = std::array<int, max_order>;
using Graph = std::array<std::array<bool, max_order>, max_order>;

Graph decode(const std::string& row, int n) {
    const int pairs = n * (n - 1) / 2;
    if (row.size() != static_cast<std::size_t>(1 + (pairs + 5) / 6) ||
        static_cast<unsigned char>(row[0]) != n + 63) {
        throw std::runtime_error("incorrect graph6 order or record length");
    }
    for (unsigned char ch : row) {
        if (ch < 63 || ch > 126) throw std::runtime_error("invalid graph6 character");
    }
    const int padding = (6 - pairs % 6) % 6;
    if (((row.back() - 63) & ((1 << padding) - 1)) != 0) {
        throw std::runtime_error("nonzero graph6 padding");
    }
    Graph graph{};
    int bit = 0;
    for (int right = 1; right < n; ++right) {
        for (int left = 0; left < right; ++left, ++bit) {
            const int chunk = row[1 + bit / 6] - 63;
            graph[left][right] = graph[right][left] = (chunk >> (5 - bit % 6)) & 1;
        }
    }
    return graph;
}

Vertices stable_colors(const Graph& graph, int n) {
    Vertices color{};
    int classes = 1;
    for (;;) {
        using Signature = std::array<int, max_order + 1>;
        std::array<Signature, max_order> signatures{};
        for (int v = 0; v < n; ++v) {
            signatures[v][0] = color[v];
            for (int w = 0; w < n; ++w) {
                if (graph[v][w]) ++signatures[v][1 + color[w]];
            }
        }
        Vertices vertices{};
        std::iota(vertices.begin(), vertices.begin() + n, 0);
        std::sort(vertices.begin(), vertices.begin() + n, [&](int a, int b) {
            return signatures[a] < signatures[b];
        });
        int new_classes = 1;
        for (int i = 0; i < n; ++i) {
            if (i && signatures[vertices[i]] != signatures[vertices[i - 1]]) ++new_classes;
            color[vertices[i]] = new_classes - 1;
        }
        if (new_classes == classes) return color;
        classes = new_classes;
    }
}

struct Canonical {
    Integer key = std::numeric_limits<Integer>::max();
    int count = 0;
};

void enumerate(const Graph& graph, int n, const Vertices& colors,
               Vertices& order, int start, Canonical& best) {
    if (start == n) {
        Integer code = 0;
        for (int right = 1; right < n; ++right)
            for (int left = 0; left < right; ++left)
                code = (code << 1) | graph[order[left]][order[right]];
        if (code < best.key) best = {code, 1};
        else if (code == best.key) ++best.count;
        return;
    }
    int end = start + 1;
    while (end < n && colors[order[end]] == colors[order[start]]) ++end;
    // This cell starts in label order and next_permutation restores it at the end.
    do {
        enumerate(graph, n, colors, order, end, best);
    } while (std::next_permutation(order.begin() + start, order.begin() + end));
}

Canonical canonical(const Graph& graph, int n) {
    const auto colors = stable_colors(graph, n);
    Vertices order{};
    std::iota(order.begin(), order.begin() + n, 0);
    std::stable_sort(order.begin(), order.begin() + n, [&](int a, int b) {
        return colors[a] < colors[b];
    });
    Canonical best{};
    enumerate(graph, n, colors, order, 0, best);
    return best;
}

struct Record {
    std::string graph6;
    int automorphisms;
    int orbit;
    Integer key;
};

void check(int n, const char* input, const char* output) {
    if (n < 1 || n > max_order) throw std::runtime_error("expected 1 <= order <= 9");
    std::ifstream source(input);
    if (!source) throw std::runtime_error("could not open graph6 input");
    int factorial = 1;
    for (int i = 2; i <= n; ++i) factorial *= i;
    std::set<Integer> distinct;
    std::vector<Record> records;
    std::string row;
    Integer total = 0;
    while (std::getline(source, row)) {
        if (!row.empty() && row.back() == '\r') row.pop_back();
        try {
            const auto result = canonical(decode(row, n), n);
            if (!distinct.insert(result.key).second)
                throw std::runtime_error("duplicate canonical key " + std::to_string(result.key));
            if (result.count <= 0 || factorial % result.count)
                throw std::runtime_error("invalid automorphism count");
            const int orbit = factorial / result.count;
            total += orbit;
            records.push_back({row, result.count, orbit, result.key});
        } catch (const std::exception& e) {
            throw std::runtime_error("line " + std::to_string(records.size() + 1) + ": " + e.what());
        }
    }
    if (source.bad() || !source.eof()) throw std::runtime_error("input read error");
    const Integer expected = Integer{1} << (n * (n - 1) / 2);
    if (total != expected)
        throw std::runtime_error("labeled graph count " + std::to_string(total) +
                                 ", expected " + std::to_string(expected));
    std::ofstream table(output);
    table << "line\tgraph6\tautomorphisms\torbit_size\tcanonical_key\n";
    for (std::size_t i = 0; i < records.size(); ++i) {
        const auto& r = records[i];
        table << i + 1 << '\t' << r.graph6 << '\t' << r.automorphisms << '\t'
              << r.orbit << '\t' << r.key << '\n';
    }
    table.close();
    if (!table) throw std::runtime_error("could not write output table");
    const Integer masks = Integer{1} << n;
    std::cout << "PASS n=" << n << " distinct_graph_keys=" << records.size()
              << " labeled_graphs=" << total << " masks_per_graph=" << masks
              << " representative_mask_pairs=" << masks * records.size()
              << " labeled_symmetric_matrices=" << masks * total << '\n';
}
}  // namespace

int main(int argc, char** argv) {
    try {
        if (argc != 4 || std::string(argv[1]).size() != 1 ||
            argv[1][0] < '1' || argv[1][0] > '9') {
            throw std::runtime_error("usage: check_orbits ORDER INPUT.g6 OUTPUT.tsv");
        }
        check(argv[1][0] - '0', argv[2], argv[3]);
        return 0;
    } catch (const std::exception& e) {
        std::cerr << "FAIL " << e.what() << '\n';
        return 1;
    }
}
