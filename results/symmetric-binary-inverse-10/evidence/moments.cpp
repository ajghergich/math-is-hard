// Exact sums of det(A) and det(A)^2 over all labeled symmetric binary matrices of order n <= 10,
// derived from permutation expansions. No matrix, graph or census output is read.
//
// Over uniform independent entries, E det = sum_s sgn(s) 2^-e(s), where e(s) is the number of distinct
// unordered index pairs {i,s(i)}. E det^2 = sum_{s,t} sgn(s) sgn(t) 2^-e(s,t), with e(s,t) the number of
// distinct pairs in {i,s(i)} and {i,t(i)}. The inner sum over t depends only on the cycle type of s,
// so one s per cycle type is enough, weighted by the class size. Totals are multiplied by 2^(n(n+1)/2).
#include <algorithm>
#include <array>
#include <cstdint>
#include <iostream>
#include <map>
#include <numeric>
#include <string>
#include <vector>
using Wide = __int128;
static std::string text(Wide v) {
    if (v == 0) return "0";
    bool negative = v < 0; std::string s;
    for (; v != 0; v /= 10) { int r = int(v % 10); s.insert(s.begin(), char('0' + (r < 0 ? -r : r))); }
    return negative ? "-" + s : s;
}
int main(int argc, char** argv) {
    const int n = argc == 2 ? std::stoi(argv[1]) : 0;
    if (n < 1 || n > 10) { std::cerr << "usage: moments N\n"; return 1; }
    const int bits = n * (n + 1) / 2;
    int id[10][10];
    for (int i = 0, k = 0; i < n; ++i) for (int j = 0; j <= i; ++j, ++k) id[i][j] = id[j][i] = k;
    auto pairs = [&](const std::array<int, 10>& s) { std::uint64_t m = 0; for (int i = 0; i < n; ++i) m |= 1ull << id[i][s[i]]; return m; };
    auto type = [&](const std::array<int, 10>& s) {
        std::vector<int> t; int seen = 0;
        for (int i = 0; i < n; ++i) if (!(seen >> i & 1)) { int c = 0; for (int j = i; !(seen >> j & 1); j = s[j]) { seen |= 1 << j; ++c; } t.push_back(c); }
        std::sort(t.begin(), t.end()); return t;
    };
    struct Class { std::array<int, 10> s; std::int64_t size; };
    std::map<std::vector<int>, Class> classes;
    std::vector<std::pair<std::uint64_t, int>> all;
    std::array<int, 10> p{}; std::iota(p.begin(), p.end(), 0);
    Wide first = 0;
    do {
        auto t = type(p); const int sign = (n - int(t.size())) & 1 ? -1 : 1; const auto m = pairs(p);
        first += Wide(sign) << (bits - __builtin_popcountll(m));
        all.push_back({m, sign});
        auto [it, fresh] = classes.try_emplace(t, Class{p, 0}); ++it->second.size;
    } while (std::next_permutation(p.begin(), p.begin() + n));
    Wide second = 0;
    for (const auto& [t, c] : classes) {
        const auto m = pairs(c.s); const int sign = (n - int(t.size())) & 1 ? -1 : 1;
        std::array<std::int64_t, 64> tally{};
        for (const auto& [q, s] : all) tally[__builtin_popcountll(m | q)] += s;
        Wide inner = 0;
        for (int e = 0; e <= bits; ++e) inner += Wide(tally[e]) << (bits - e);
        second += inner * sign * c.size;
    }
    std::cout << "order " << n << "\nlabeled_determinant_sum " << text(first) << "\nlabeled_determinant_square_sum " << text(second) << '\n';
}
