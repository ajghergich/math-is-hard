#include <algorithm>
#include <array>
#include <charconv>
#include <chrono>
#include <cstdint>
#include <cstdio>
#include <exception>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <string>

namespace {
constexpr int max_side = 13;
using Word = std::uint64_t;

struct Mask {
    Word lo = 0, mid = 0, hi = 0;
    void add(int bit) {
        const auto b = Word(1) << (bit % 64);
        if (bit < 64) lo |= b;
        else if (bit < 128) mid |= b;
        else hi |= b;
    }
    bool has(int bit) const {
        return ((bit < 64 ? lo : bit < 128 ? mid : hi) >> (bit % 64)) & 1;
    }
    bool meets(const Mask &other) const {
        return ((lo & other.lo) | (mid & other.mid) | (hi & other.hi)) != 0;
    }
    Mask joined(const Mask &other) const {
        return {lo | other.lo, mid | other.mid, hi | other.hi};
    }
    Mask shifted(int displacement) const {
        const int shift = displacement % 64;
        const Word a = lo << shift;
        const Word b = (mid << shift) | (shift ? lo >> (64-shift) : 0);
        const Word c = (hi << shift) | (shift ? mid >> (64-shift) : 0);
        if (displacement >= 128) return {0, 0, a};
        if (displacement >= 64) return {0, a, b};
        return {a, b, c};
    }
    bool operator==(const Mask &other) const {
        return lo == other.lo && mid == other.mid && hi == other.hi;
    }
    bool operator<(const Mask &other) const {
        if (hi != other.hi) return hi < other.hi;
        if (mid != other.mid) return mid < other.mid;
        return lo < other.lo;
    }
};

struct Point { int row, col; };
struct Orientation {
    Mask cells;
    int height, width;
    std::array<Point, max_side> points;
};

class Reader {
public:
    Reader(int side, int height, int width, FILE *input, bool limited, Word first, Word end) :
        n(side), h(height), w(width), file(input), shard(limited), lower(first), upper(end) {}
    void run() {
        points[0] = 0;
        combinations(n-1, h*w, 1);
        if (std::getc(file) != EOF) fail("trailing byte after final root");
        if (std::ferror(file)) fail("input read error");
    }
    Word roots = 0, nodes = 0;

private:
    int n, h, w;
    FILE *file;
    bool shard;
    Word lower, upper;
    std::array<int, max_side> points{};
    std::array<Orientation, 8> orientations;
    int orientation_count = 0;

    [[noreturn]] void fail(const std::string &why) const {
        std::string root;
        for (int i = 0; i < n; ++i) {
            root += (i ? "," : "") + std::to_string(points[i]);
        }
        throw std::runtime_error(why + " (roots_started=" + std::to_string(roots)
                + ", bytes_consumed=" + std::to_string(nodes)
                + ", current_box_bits=[" + root + "])");
    }

    void increment(Word &count) {
        if (count == std::numeric_limits<Word>::max()) fail("counter limit");
        ++count;
    }

    // Choose the largest as-yet-unassigned bit first, from smallest to largest.
    void combinations(int left, int limit, Word prefix) {
        if (left >= limit) return;  // Bit zero is already in the prefix.
        if (shard) {
            const Word packed = (Word(1) << left)-1;
            // Complete the prefix with the left lowest or highest possible bits.
            if ((prefix | (packed << 1)) >= upper ||
                (prefix | (packed << (limit-left))) < lower) return;
        }
        if (!left) { visit_root(); return; }
        for (int high = left; high < limit; ++high) {
            points[left] = high;
            combinations(left-1, high, shard ? prefix | (Word(1) << high) : 0);
        }
    }

    void visit_root() {
        bool last_row = false, last_col = false;
        int excess = 0;
        for (int i = 0; i < n; ++i) {
            const int r = points[i] / w, c = points[i] % w;
            last_row |= r == h-1;
            last_col |= c == w-1;
            excess += (r+c) % 2 ? -1 : 1;
        }
        if (!last_row || !last_col || (n%2 && excess != 1 && excess != -1)) return;

        increment(roots);
        orientation_count = 0;
        for (int swap = 0; swap <= 1; ++swap) {
            const int height = swap ? w : h, width = swap ? h : w;
            for (int reflect_r = 0; reflect_r <= 1; ++reflect_r) {
                for (int reflect_c = 0; reflect_c <= 1; ++reflect_c) {
                    auto &out = orientations[orientation_count];
                    out.height = height;
                    out.width = width;
                    out.cells = {};
                    for (int i = 0; i < n; ++i) {
                        const int r = points[i] / w, c = points[i] % w;
                        int y = swap ? c : r, x = swap ? r : c;
                        if (reflect_r) y = height-1-y;
                        if (reflect_c) x = width-1-x;
                        out.points[i] = {y,x};
                        out.cells.add(y*n+x);
                    }
                    bool fresh = true;
                    for (int i = 0; i < orientation_count; ++i)
                        if (orientations[i].cells == out.cells) fresh = false;
                    if (fresh) ++orientation_count;
                }
            }
        }
        // The first orientation is the supplied root, with no transform or shift.
        visit_node(orientations[0].cells, 1);
    }

    void visit_node(Mask occupied, int count) {
        // Every child adds exactly n uncovered cells inside the board.
        if (count == n) fail("full tiling reached");
        const int pivot = std::getc(file);
        if (pivot == EOF) fail(std::ferror(file) ? "input read error" : "incomplete proof");
        increment(nodes);
        if (pivot >= n*n) fail("pivot outside board: " + std::to_string(pivot));
        if (occupied.has(pivot)) fail("pivot already covered: " + std::to_string(pivot));
        const int row = pivot/n, col = pivot%n;
        // Mapping any chosen point to the pivot determines the translation.
        std::array<Mask, 8*max_side> children;
        int length = 0;
        for (int i = 0; i < orientation_count; ++i) {
            const auto &o = orientations[i];
            for (int j = 0; j < n; ++j) {
                const int dy = row-o.points[j].row, dx = col-o.points[j].col;
                if (dy < 0 || dy+o.height > n || dx < 0 || dx+o.width > n) continue;
                const Mask placement = o.cells.shifted(dy*n+dx);
                if (!occupied.meets(placement)) children[length++] = placement;
            }
        }
        std::sort(children.begin(), children.begin()+length);
        for (int i = 0; i < length; ++i) {
            if (i && children[i] == children[i-1]) continue;
            visit_node(occupied.joined(children[i]), count+1);
        }
    }
};

Word mask_bound(const char *arg) {
    const std::string s(arg);
    Word value = 0;
    const auto result = std::from_chars(s.data(), s.data()+s.size(), value);
    if (result.ec != std::errc{} || result.ptr != s.data()+s.size())
        throw std::runtime_error("invalid decimal mask bound: " + s);
    return value;
}

int dimension(const char *arg) {
    const std::string s(arg);
    int value = 0;
    const auto result = std::from_chars(s.data(), s.data()+s.size(), value);
    if (result.ec != std::errc{} || result.ptr != s.data()+s.size()
        || value < 1 || value > max_side) throw std::runtime_error("invalid dimension: " + s);
    return value;
}
}

int main(int argc, char **argv) {
    if (argc != 5 && argc != 7) {
        std::cerr << "usage: replay N HEIGHT WIDTH RAW_TREE_OR_DASH [FIRST_MASK END_MASK]\n";
        return 2;
    }
    try {
        const int n = dimension(argv[1]), h = dimension(argv[2]), w = dimension(argv[3]);
        if (h > n || w > n) throw std::runtime_error("box exceeds board");
        const bool shard = argc == 7;
        Word lower = 0, upper = 0;
        if (shard) {
            lower = mask_bound(argv[5]);
            upper = mask_bound(argv[6]);
            if (h*w > 62) throw std::runtime_error("mask bounds require h*w <= 62");
            if (lower > upper || upper > (Word(1) << (h*w)))
                throw std::runtime_error("mask bounds outside allowed half-open range");
        }
        FILE *file = std::string(argv[4]) == "-" ? stdin : std::fopen(argv[4], "rb");
        if (!file) throw std::runtime_error("cannot open tree file");
        auto start = std::chrono::steady_clock::now();
        Reader verifier(n, h, w, file, shard, lower, upper);
        verifier.run();
        const double elapsed = std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count();
        std::cout << "VERIFIED n=" << n << " h=" << h << " w=" << w
                  << " roots=" << verifier.roots << " nodes=" << verifier.nodes
                  << " solutions=0 seconds=" << elapsed;
        if (shard) std::cout << " first_mask=" << lower << " end_mask=" << upper;
        std::cout << "\n";
        return 0;
    } catch (const std::exception &e) {
        std::cerr << "REJECT: " << e.what() << "\n";
        return 1;
    }
}
