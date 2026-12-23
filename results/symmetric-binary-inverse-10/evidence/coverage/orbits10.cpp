// Orbit certificate for a proposed list of simple graphs on n <= 10 vertices.
//
//   orbits10 check  N INPUT.g6 OUT_PREFIX THREADS   writes PREFIX.orbit.u32le and PREFIX.key.u64le
//   orbits10 extend N INPUT.g6 OUTPUT.g6            one-vertex extensions of an (N-1)-vertex list,
//                                                   one representative per canonical key (small N controls)
//
// Canonical key: refine vertex colors by (old color, neighbor count in each old color) until stable,
// keep the color classes in color order, try every order inside each class, and take the least
// upper-triangle bit string. The number of orders attaining it is the automorphism count a, so the
// labeled orbit has n!/a graphs. Distinct keys mean disjoint orbits. Orbit sizes summing to
// 2^(n(n-1)/2) therefore certify that every labeled graph lies in exactly one listed orbit.
#include <algorithm>
#include <array>
#include <atomic>
#include <cstdint>
#include <cstdio>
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
constexpr int top = 10;
using Key = std::uint64_t;
using Rows = std::array<std::uint16_t, top>;
using Order = std::array<int, top>;

void require(bool ok, const std::string& why) {
    if (!ok) throw std::runtime_error(why);
}

int record_length(int n) { return 1 + (n * (n - 1) / 2 + 5) / 6; }

Rows decode(const char* text, int n) {
    const int pairs = n * (n - 1) / 2, digits = (pairs + 5) / 6;
    require(static_cast<unsigned char>(text[0]) == n + 63, "wrong graph6 order");
    for (int i = 1; i <= digits; ++i) require(text[i] >= 63 && text[i] <= 126, "invalid graph6 character");
    if (digits) require(((text[digits] - 63) & ((1 << (6 * digits - pairs)) - 1)) == 0, "nonzero graph6 padding");
    Rows g{};
    int bit = 0;
    for (int right = 1; right < n; ++right)
        for (int left = 0; left < right; ++left, ++bit)
            if (((text[1 + bit / 6] - 63) >> (5 - bit % 6)) & 1) {
                g[left] |= std::uint16_t(1 << right);
                g[right] |= std::uint16_t(1 << left);
            }
    return g;
}

std::string encode(const Rows& g, int n) {
    const int pairs = n * (n - 1) / 2;
    std::string text(1 + (pairs + 5) / 6, char(63));
    text[0] = char(63 + n);
    int bit = 0;
    for (int right = 1; right < n; ++right)
        for (int left = 0; left < right; ++left, ++bit)
            if ((g[left] >> right) & 1) text[1 + bit / 6] = char(text[1 + bit / 6] + (1 << (5 - bit % 6)));
    return text;
}

// Stable colors. A color's class is a vertex bit set. Signatures sort by old color first, so a
// later round only splits classes, and any isomorphism carries colors to colors.
Order stable_colors(const Rows& g, int n) {
    Order color{};
    int classes = 1;
    for (;;) {
        std::array<int, top> members{};
        for (int v = 0; v < n; ++v) members[color[v]] |= 1 << v;
        std::array<Key, top> signature{};
        for (int v = 0; v < n; ++v) {
            Key s = Key(color[v]);
            for (int c = 0; c < classes; ++c) s = (s << 4) | Key(__builtin_popcount(unsigned(g[v] & members[c])));
            signature[v] = s;  // at most 4 + 40 bits: counts are at most 9
        }
        Order by{};
        std::iota(by.begin(), by.begin() + n, 0);
        std::sort(by.begin(), by.begin() + n, [&](int a, int b) { return signature[a] < signature[b]; });
        int now = 1;
        for (int i = 0; i < n; ++i) {
            if (i && signature[by[i]] != signature[by[i - 1]]) ++now;
            color[by[i]] = now - 1;
        }
        if (now == classes) return color;
        classes = now;
    }
}

struct Canonical {
    Key key = ~Key{0};
    std::uint32_t count = 0;
};

void leaves(const Rows& g, int n, const Order& color, Order& order, int start, Canonical& best) {
    if (start == n) {
        Key code = 0;
        for (int right = 1; right < n; ++right)
            for (int left = 0; left < right; ++left) code = (code << 1) | ((g[order[left]] >> order[right]) & 1);
        if (code < best.key) best = {code, 1};
        else if (code == best.key) ++best.count;
        return;
    }
    int end = start + 1;
    while (end < n && color[order[end]] == color[order[start]]) ++end;
    do leaves(g, n, color, order, end, best);
    while (std::next_permutation(order.begin() + start, order.begin() + end));
}

Canonical canonical(const Rows& g, int n) {
    const Order color = stable_colors(g, n);
    Order order{};
    std::iota(order.begin(), order.begin() + n, 0);
    std::stable_sort(order.begin(), order.begin() + n, [&](int a, int b) { return color[a] < color[b]; });
    Canonical best;
    leaves(g, n, color, order, 0, best);
    return best;
}

std::string slurp(const std::string& path) {
    std::ifstream in(path, std::ios::binary);
    require(bool(in), "cannot open " + path);
    std::string data((std::istreambuf_iterator<char>(in)), {});
    require(!in.bad(), "read error on " + path);
    return data;
}

std::size_t rows_in(const std::string& data, int n) {
    const std::size_t width = record_length(n) + 1;
    require(!data.empty() && data.size() % width == 0, "input length is not a whole number of records");
    for (std::size_t i = width - 1; i < data.size(); i += width) require(data[i] == '\n', "record is not newline terminated");
    return data.size() / width;
}

template <class T> void dump(const std::string& path, const std::vector<T>& v) {
    std::ofstream out(path, std::ios::binary);
    out.write(reinterpret_cast<const char*>(v.data()), std::streamsize(v.size() * sizeof(T)));
    out.close();
    require(bool(out), "write failed for " + path);
}

void check(int n, const std::string& input, const std::string& prefix, int threads) {
    const std::string data = slurp(input);
    const std::size_t rows = rows_in(data, n), width = record_length(n) + 1;
    std::uint32_t factorial = 1;
    for (int i = 2; i <= n; ++i) factorial *= std::uint32_t(i);
    std::vector<std::uint32_t> orbit(rows);
    std::vector<Key> key(rows);
    std::atomic<std::size_t> next{0};
    std::mutex lock;
    std::string failure;
    auto work = [&] {
        try {
            for (;;) {
                const std::size_t begin = next.fetch_add(1024);
                if (begin >= rows) return;
                for (std::size_t i = begin; i < std::min(rows, begin + 1024); ++i) {
                    const Canonical c = canonical(decode(&data[i * width], n), n);
                    require(c.count && factorial % c.count == 0, "bad automorphism count on line " + std::to_string(i + 1));
                    orbit[i] = factorial / c.count;
                    key[i] = c.key;
                }
            }
        } catch (const std::exception& e) {
            std::lock_guard<std::mutex> hold(lock);
            failure = e.what();
            next = rows;
        }
    };
    std::vector<std::thread> pool;
    for (int t = 0; t < threads; ++t) pool.emplace_back(work);
    for (auto& t : pool) t.join();
    require(failure.empty(), failure);
    std::vector<Key> sorted(key);
    std::sort(sorted.begin(), sorted.end());
    require(std::adjacent_find(sorted.begin(), sorted.end()) == sorted.end(), "duplicate canonical key");
    Key total = 0;
    for (auto o : orbit) total += o;
    const Key expected = Key{1} << (n * (n - 1) / 2);
    require(total == expected, "labeled graph count " + std::to_string(total) + ", expected " + std::to_string(expected));
    dump(prefix + ".orbit.u32le", orbit);
    dump(prefix + ".key.u64le", key);
    std::cout << "PASS n=" << n << " distinct_graph_keys=" << rows << " labeled_graphs=" << total
              << " masks_per_graph=" << (1 << n) << " representative_mask_pairs=" << (Key(rows) << n)
              << " labeled_symmetric_matrices=" << (total << n) << '\n';
}

void extend(int n, const std::string& input, const std::string& output) {
    std::vector<Key> keys;
    if (n == 1) {
        keys.push_back(0);
    } else {
        const std::string data = slurp(input);
        const std::size_t rows = rows_in(data, n - 1), width = record_length(n - 1) + 1;
        for (std::size_t i = 0; i < rows; ++i) {
            const Rows base = decode(&data[i * width], n - 1);
            for (int s = 0; s < 1 << (n - 1); ++s) {
                Rows g = base;
                g[n - 1] = std::uint16_t(s);
                for (int v = 0; v < n - 1; ++v)
                    if ((s >> v) & 1) g[v] |= std::uint16_t(1 << (n - 1));
                keys.push_back(canonical(g, n).key);
            }
        }
    }
    std::sort(keys.begin(), keys.end());
    keys.erase(std::unique(keys.begin(), keys.end()), keys.end());
    std::ofstream out(output, std::ios::binary);
    for (Key k : keys) {
        Rows g{};
        int bit = n * (n - 1) / 2 - 1;
        for (int right = 1; right < n; ++right)
            for (int left = 0; left < right; ++left, --bit)
                if ((k >> bit) & 1) {
                    g[left] |= std::uint16_t(1 << right);
                    g[right] |= std::uint16_t(1 << left);
                }
        out << encode(g, n) << '\n';
    }
    out.close();
    require(bool(out), "write failed for " + output);
    std::cout << "wrote " << keys.size() << " graphs on " << n << " vertices\n";
}
}  // namespace

int main(int argc, char** argv) {
    try {
        const std::string mode = argc > 1 ? argv[1] : "";
        const int n = argc > 2 ? std::stoi(argv[2]) : 0;
        require(n >= 1 && n <= top, "usage: orbits10 check|extend N INPUT OUTPUT [THREADS]");
        if (mode == "check" && argc == 6) check(n, argv[3], argv[4], std::stoi(argv[5]));
        else if (mode == "extend" && argc == 5) extend(n, argv[3], argv[4]);
        else throw std::runtime_error("usage: orbits10 check|extend N INPUT OUTPUT [THREADS]");
        return 0;
    } catch (const std::exception& e) {
        std::cerr << "FAIL " << e.what() << '\n';
        return 1;
    }
}
