#include <algorithm>
#include <array>
#include <bit>
#include <charconv>
#include <chrono>
#include <cstdint>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <limits>
#include <map>
#include <sstream>
#include <stdexcept>
#include <string>
#include <unordered_map>
#include <utility>
#include <vector>
#include <sys/resource.h>
#include <unistd.h>

namespace {
using Mask = std::uint32_t;
constexpr int max_leaves = 19;
constexpr int max_vertices = max_leaves - 1;
constexpr int scale = 1 << max_vertices;
constexpr int no_cost = -1;
std::int64_t memory_limit = 0;

void require(bool condition, const std::string& error) {
    if (!condition) throw std::runtime_error(error);
}

int integer(const std::string& text) {
    int value = 0;
    const auto result = std::from_chars(text.data(), text.data() + text.size(), value);
    require(result.ec == std::errc() && result.ptr == text.data() + text.size(),
            "invalid integer " + text);
    return value;
}

void guard_memory() {
    if (memory_limit == 0) return;
    rusage usage{};
    require(getrusage(RUSAGE_SELF, &usage) == 0, "cannot read peak resident memory");
    std::int64_t bytes = usage.ru_maxrss;
#ifndef __APPLE__
    bytes *= 1024;
#endif
    require(bytes < memory_limit, "peak resident memory limit reached");
}

Mask low_bits(int count) { return (Mask{1} << count) - 1; }

struct Shape {
    int first, second, size, odd_columns;
};

struct Shapes {
    std::vector<Shape> data{{-1, -1, 1, 0}};
    std::map<std::pair<int, int>, int> names;

    int read_node(const std::string& text, std::size_t& position) {
        const char token = text.at(position++);
        if (token == 'x') return 0;
        require(token == '(', "expected x or ( in shape");
        int a = read_node(text, position);
        int b = read_node(text, position);
        require(text.at(position++) == ')', "expected ) in shape");
        if (std::pair(data[b].size, b) < std::pair(data[a].size, a)) std::swap(a, b);
        const auto [entry, inserted] = names.try_emplace(std::pair(a, b), data.size());
        if (inserted) {
            const int size = data[a].size + data[b].size;
            const int odd = data[a].odd_columns + data[b].odd_columns
                            + ((data[a].size * data[b].size) % 2);
            require(size <= max_leaves, "shape exceeds 19 leaves");
            data.push_back({a, b, size, odd});
        }
        return entry->second;
    }

    int read(const std::string& text) {
        require(text.size() <= 3 * max_leaves - 2, "shape text is too long");
        std::size_t position = 0;
        const int shape = read_node(text, position);
        require(position == text.size(), "trailing shape text");
        return shape;
    }

    std::string render(int id, const std::array<int, max_leaves>& labels, int& next) const {
        if (id == 0) return std::to_string(labels[next++]);
        const Shape vertex = data[id];
        const auto first = render(vertex.first, labels, next);
        const auto second = render(vertex.second, labels, next);
        return "(" + first + "," + second + ")";
    }
};

struct Split {
    Mask first, second;
};

struct Column {
    std::array<std::int8_t, max_vertices> coefficient{};
    int left_cherries = 0;
};

// Slot recursion and cherry elimination build on n13/census/check/slot-cpp/census.cpp.
// The mask representatives, subset-sum mean and partial maximum are separate.
class Exclusion {
public:
    Exclusion(const Shapes& shapes, int left, int right, int cap)
        : shapes(shapes), left(left), right(right), n(shapes.data[left].size),
          all(low_bits(n)), cap(cap), canonical(shapes.data.size()),
          choices(shapes.data.size()), minima(shapes.data.size()) {
        int label = 0;
        build_rows(left, label);
        build_canonical(left);
    }

    bool run(int line) {
        const int floor = minimum(right, all);
        pending[0] = {right, all, 0};
        std::cout << "pair " << line << " n=" << n << " cap=" << cap
                  << " mean_min=" << floor << "/" << scale << std::endl;
        const bool found = floor <= cap * scale && search(1, 0, 0, floor);
        std::cout << (found ? "SURVIVOR" : "EXCLUDED") << " pair=" << line
                  << " dp_states=" << dp_states << " dp_splits=" << dp_splits
                  << " means=" << mean_cache.size() << " branches=" << branches
                  << " partial_prunes=" << partial_prunes << " complete=" << complete
                  << " sign_vectors=" << sign_vectors << std::endl;
        return found;
    }

private:
    const Shapes& shapes;
    const int left, right, n;
    const Mask all;
    const int cap;
    std::vector<Split> rows;
    Mask cherry_first = 0;
    std::vector<std::vector<Mask>> canonical;
    std::vector<std::unordered_map<Mask, std::vector<Mask>>> choices;
    std::vector<std::vector<int>> minima;
    std::unordered_map<std::string, int> mean_cache;
    std::uint64_t dp_states = 0, dp_splits = 0, branches = 0;
    std::uint64_t partial_prunes = 0, complete = 0, sign_vectors = 0;
    struct Task { int shape; Mask leaves; int start; };
    std::array<Task, max_leaves> pending{};
    std::array<Column, max_vertices> fixed{};
    std::array<std::array<int, max_vertices>, max_leaves> starting_net{};
    std::array<int, max_leaves> labels{};

    Mask build_rows(int id, int& next) {
        if (id == 0) return Mask{1} << next++;
        const Shape vertex = shapes.data[id];
        const Mask a = build_rows(vertex.first, next);
        const Mask b = build_rows(vertex.second, next);
        if (vertex.size == 2) cherry_first |= a;
        else rows.push_back({a, b});
        return a | b;
    }

    void build_canonical(int id) {
        auto& table = canonical[id];
        if (!table.empty()) return;
        if (id == 0) {
            table = {0, 1};
            return;
        }
        const Shape node = shapes.data[id];
        build_canonical(node.first);
        build_canonical(node.second);
        const int width = shapes.data[node.first].size;
        const Mask low = low_bits(width);
        table.resize(Mask{1} << node.size);
        for (Mask value = 0; value < table.size(); ++value) {
            Mask a = canonical[node.first][value & low];
            Mask b = canonical[node.second][value >> width];
            if (node.first == node.second && a > b) std::swap(a, b);
            table[value] = a | (b << width);
        }
    }

    template<class Visitor>
    void for_representative_split(int id, Mask inside, int count, Visitor&& visit) {
        // The mask is canonical. Equal child masks allow a swap in its stabilizer.
        if (count == 0 || count == std::popcount(inside)) {
            visit(count == 0 ? 0u : inside);
            return;
        }
        const Shape node = shapes.data[id];
        const int width = shapes.data[node.first].size;
        const Mask first = inside & low_bits(width);
        const Mask second = inside >> width;
        const bool symmetric = node.first == node.second && first == second;
        const int lower = std::max(0, count - std::popcount(second));
        const int upper = std::min(count, std::popcount(first));
        for (int p = lower; p <= upper; ++p) {
            const int q = count - p;
            if (symmetric && p > q) continue;
            const auto& left_options = representatives(node.first, first, p);
            const auto& right_options = representatives(node.second, second, q);
            for (Mask a : left_options) {
                for (Mask b : right_options) {
                    if (!symmetric || p < q || a <= b) visit(a | (b << width));
                }
            }
        }
    }

    const std::vector<Mask>& representatives(int id, Mask inside, int count) {
        const Mask key = (inside << 5) | static_cast<Mask>(count);
        const auto [entry, inserted] = choices[id].try_emplace(key);
        auto& answer = entry->second;
        if (inserted) {
            for_representative_split(id, inside, count, [&](Mask value) { answer.push_back(value); });
        }
        return answer;
    }

    Column coefficients(Mask a, Mask b) const {
        Column col;
        col.left_cherries = std::popcount(cherry_first & ((a & (b >> 1)) | (b & (a >> 1))));
        for (int i = 0; i < std::ssize(rows); ++i) {
            const Split row = rows[i];
            col.coefficient[i] =
                std::popcount(row.first & a) * std::popcount(row.second & b)
                - std::popcount(row.first & b) * std::popcount(row.second & a);
        }
        return col;
    }

    int scaled_mean(const Column& col) {
        std::string sizes;
        for (int i = 0; i < std::ssize(rows); ++i) {
            const int weight = std::abs(col.coefficient[i]);
            if (weight) sizes.push_back(static_cast<char>(weight));
        }
        std::sort(sizes.begin(), sizes.end());
        const auto [entry, inserted] = mean_cache.try_emplace(sizes, 0);
        if (inserted) {
            std::array<int, max_leaves * max_leaves / 4 + 1> mass{};
            mass[0] = 1;
            int sum = 0;
            for (unsigned char weight : sizes) {
                for (int i = sum; i >= 0; --i) mass[i + weight] += mass[i];
                sum += weight;
            }
            int total = 0;
            for (int i = 0; i <= sum; ++i) total += std::abs(2 * i - sum) * mass[i];
            entry->second = total * (scale >> sizes.size());
        }
        return col.left_cherries * scale + entry->second;
    }

    int minimum(int id, Mask inside) {
        const Shape node = shapes.data[id];
        if (node.size <= 2) return (node.size - 1) * scale;
        inside = canonical[left][inside];
        auto& table = minima[id];
        if (table.empty()) table.resize(all + 1, no_cost);
        int& result = table[inside];
        if (result != no_cost) return result;
        ++dp_states;
        result = std::numeric_limits<int>::max();
        const int count = shapes.data[node.first].size;
        for_representative_split(left, inside, count, [&](Mask a) {
            ++dp_splits;
            if ((dp_splits & 65535) == 0) guard_memory();
            const Mask b = inside ^ a;
            const int cost = scaled_mean(coefficients(a, b))
                             + minimum(node.first, a) + minimum(node.second, b);
            result = std::min(result, cost);
        });
        return result;
    }

    // For the already placed columns, optimize all left signs for each right
    // sign vector. A passive right cherry has already contributed one.
    int maximum(int active, int stop_above) {
        if (active == 0) return 0;
        int largest = 0;
        Mask gray = 0;
        auto net = starting_net[active];
        const Mask count = Mask{1} << (active - 1);
        for (Mask step = 0; step < count; ++step) {
            if (step != 0) {
                const int bit = std::countr_zero(step);
                gray ^= Mask{1} << bit;
                const int change = (gray & (Mask{1} << bit)) ? -2 : 2;
                for (int i = 0; i < std::ssize(rows); ++i) {
                    net[i] += change * fixed[bit + 1].coefficient[i];
                }
            }
            int score = 0;
            for (int i = 0; i < std::ssize(rows); ++i) score += std::abs(net[i]);
            ++sign_vectors;
            largest = std::max(largest, score);
            if (largest > stop_above) break;
        }
        return largest;
    }

    int unavoidable(int tasks) const {
        int lower = 0;
        for (int i = 0; i < tasks; ++i) {
            const Task task = pending[i];
            const int inside_cherries = std::popcount(cherry_first & task.leaves & (task.leaves >> 1));
            lower += std::max(inside_cherries, shapes.data[task.shape].odd_columns);
        }
        return lower;
    }

    void witness(int agreement) const {
        std::array<int, max_leaves> left_labels{};
        for (int i = 0; i < n; ++i) left_labels[i] = i;
        int a = 0, b = 0;
        const auto first = shapes.render(left, left_labels, a);
        const auto second = shapes.render(right, labels, b);
        const int crossings = (n * (n - 1) / 2 - agreement) / 2;
        std::cout << "witness agreement=" << agreement << " crossings=" << crossings << std::endl;
        std::cout << n << " " << crossings << " " << first << " " << second << std::endl;
    }

    bool search(int tasks, int active, int constants, int spare_cost) {
        if (tasks == 0) {
            ++complete;
            const int agreement = constants + maximum(active, cap - constants);
            if (agreement > cap) return false;
            witness(agreement);
            return true;
        }
        int selected = tasks - 1;
        auto width = [&](int index) {
            const Shape node = shapes.data[pending[index].shape];
            if (node.size == 1) return 0;
            return shapes.data[node.first].size * shapes.data[node.second].size;
        };
        for (int i = 0; i + 1 < tasks; ++i) {
            if (width(i) > width(selected)) selected = i;
        }
        std::swap(pending[selected], pending[tasks - 1]);
        const bool found = resolve_task(tasks, active, constants, spare_cost);
        std::swap(pending[selected], pending[tasks - 1]);
        return found;
    }

    bool resolve_task(int tasks, int active, int constants, int spare_cost) {
        const Task task = pending[tasks - 1];
        const Shape node = shapes.data[task.shape];
        const Mask inside = task.leaves;
        if (node.size <= 2) {
            labels[task.start] = std::countr_zero(inside);
            if (node.size == 2) labels[task.start + 1] = std::bit_width(inside) - 1;
            const int cost = (node.size - 1) * scale;
            used_mean += cost;
            const bool found = search(tasks - 1, active, constants + node.size - 1,
                                      spare_cost - cost);
            used_mean -= cost;
            pending[tasks - 1] = task;
            return found;
        }
        const int count = shapes.data[node.first].size;
        const int other = spare_cost - minimum(task.shape, inside);
        bool found = false;
        auto visit = [&](Mask a) {
            if (found) return;
            const Mask b = inside ^ a;
            ++branches;
            if ((branches & 65535) == 0) guard_memory();
            Column column = coefficients(a, b);
            const int cost = scaled_mean(column);
            const int remaining = other + minimum(node.first, a) + minimum(node.second, b);
            if (cost + remaining + used_mean > cap * scale) return;
            pending[tasks - 1] = {node.second, b, task.start + count};
            pending[tasks] = {node.first, a, task.start};
            int plus = 0, minus = 0;
            for (int i = 0; i < std::ssize(rows); ++i) {
                plus += std::abs(starting_net[active][i] + column.coefficient[i]);
                minus += std::abs(starting_net[active][i] - column.coefficient[i]);
            }
            for (int i = 0; i < std::ssize(rows); ++i) {
                if (minus > plus) column.coefficient[i] = -column.coefficient[i];
                starting_net[active + 1][i] = starting_net[active][i] + column.coefficient[i];
            }
            fixed[active] = column;
            const int next_constants = constants + column.left_cherries;
            const int threshold = cap - next_constants - unavoidable(tasks + 1);
            if (threshold < 0 || maximum(active + 1, threshold) > threshold) {
                ++partial_prunes;
                return;
            }
            used_mean += cost;
            found = search(tasks + 1, active + 1, next_constants, remaining);
            used_mean -= cost;
        };
        if (inside == all) {
            for_representative_split(left, all, count, visit);
        } else {
            for (Mask a = (inside - 1) & inside; a != 0 && !found; a = (a - 1) & inside) {
                if (std::popcount(a) != count) continue;
                const Mask b = inside ^ a;
                // A source cherry wholly inside this task may be exchanged.
                if (cherry_first & b & (a >> 1)) continue;
                visit(a);
            }
        }
        pending[tasks - 1] = task;
        return found;
    }

    int used_mean = 0;
};

// Labels and leaf-order bits provide a direct check of a supplied matching.
using Bits = std::array<std::uint64_t, 3>;
struct Order {
    std::vector<int> leaves;
    std::vector<Split> splits;
    Mask used = 0;
};

Mask parse_order_node(const std::string& text, std::size_t& position, int n, Order& order) {
    if (text.at(position) == '(') {
        ++position;
        const Mask a = parse_order_node(text, position, n, order);
        require(text.at(position++) == ',', "expected , in matching tree");
        const Mask b = parse_order_node(text, position, n, order);
        require(text.at(position++) == ')', "expected ) in matching tree");
        order.splits.push_back({a, b});
        return a | b;
    }
    const auto first = position;
    while (position < text.size() && text[position] >= '0' && text[position] <= '9') ++position;
    const int label = integer(text.substr(first, position - first));
    require(0 <= label && label < n, "leaf label outside matching range");
    const Mask bit = Mask{1} << label;
    require((order.used & bit) == 0, "repeated leaf label " + std::to_string(label));
    order.used |= bit;
    order.leaves.push_back(label);
    return bit;
}

Order parse_order(const std::string& text, int n) {
    Order order;
    std::size_t position = 0;
    const Mask labels = parse_order_node(text, position, n, order);
    require(position == text.size() && labels == low_bits(n), "wrong matching tree labels");
    return order;
}

using Index = std::array<int, max_leaves>;

Index ranks(const Order& tree) {
    Index rank{};
    for (int index = 0; index < std::ssize(tree.leaves); ++index) rank[tree.leaves[index]] = index;
    return rank;
}

void set_bit(Bits& bits, int index) { bits[index / 64] |= std::uint64_t{1} << (index % 64); }

std::vector<Bits> flip_masks(const Order& tree, int n) {
    std::vector<Bits> masks;
    for (const Split split : tree.splits) {
        Bits bits{};
        int index = 0;
        for (int i = 0; i < n; ++i) {
            for (int j = i + 1; j < n; ++j, ++index) {
                const Mask first = Mask{1} << i;
                const Mask second = Mask{1} << j;
                if (((first & split.first) && (second & split.second))
                    || ((first & split.second) && (second & split.first))) set_bit(bits, index);
            }
        }
        masks.push_back(bits);
    }
    return masks;
}

int bit_count(const Bits& bits) {
    return std::popcount(bits[0]) + std::popcount(bits[1]) + std::popcount(bits[2]);
}

int crossing_minimum(const Order& left, const Order& right, int n) {
    if (n < 2) return 0;
    const auto l = ranks(left), r = ranks(right);
    Bits crossed{};
    int index = 0;
    for (int i = 0; i < n; ++i) {
        for (int j = i + 1; j < n; ++j, ++index) {
            if ((l[i] < l[j]) != (r[i] < r[j])) set_bit(crossed, index);
        }
    }
    const auto lmask = flip_masks(left, n), rmask = flip_masks(right, n);
    std::vector<int> size;
    for (const auto& bits : rmask) size.push_back(bit_count(bits));
    int best = n * (n - 1) / 2;
    // Fix the last left split, since global order reversal on both sides is an equivalence.
    const Mask layouts = Mask{1} << (n - 2);
    for (Mask step = 0; step < layouts; ++step) {
        if (step) {
            const Bits& change = lmask[std::countr_zero(step)];
            for (int word = 0; word < 3; ++word) crossed[word] ^= change[word];
        }
        int cost = 0;
        for (int j = 0; j < std::ssize(rmask); ++j) {
            Bits both{};
            for (int word = 0; word < 3; ++word) both[word] = crossed[word] & rmask[j][word];
            const int crossed_here = bit_count(both);
            cost += std::min(crossed_here, size[j] - crossed_here);
        }
        best = std::min(best, cost);
    }
    return best;
}

int check_witness(const std::string& filename) {
    std::ifstream input(filename);
    require(static_cast<bool>(input), "cannot read matching file");
    int n, expected;
    std::string l, r, extra;
    require((input >> n >> expected >> l >> r) && !(input >> extra), "bad matching file");
    require(1 <= n && n <= max_leaves, "matching file has an invalid leaf count");
    const Order left = parse_order(l, n), right = parse_order(r, n);
    const int value = crossing_minimum(left, right, n);
    std::cout << "matching n=" << n << " crossings=" << value
              << " agreement=" << n * (n - 1) / 2 - 2 * value << std::endl;
    require(value == expected, "matching has a different crossing minimum");
    return 0;
}

int check_pairs(const std::string& filename, int cap, int begin, int end) {
    require(-1 <= cap && cap <= max_leaves * (max_leaves - 1) / 2, "invalid cap");
    require(1 <= begin && begin <= end, "invalid row range");
    std::ifstream input(filename);
    require(static_cast<bool>(input), "cannot read pair file");
    int rows = 0, survivors = 0;
    std::string line;
    for (int line_number = 1; std::getline(input, line); ++line_number) {
        if (line_number < begin) continue;
        if (line_number > end) break;
        const auto start = std::chrono::steady_clock::now();
        std::istringstream fields(line);
        std::string l, r, ignored, also_ignored, extra;
        require((fields >> l >> r >> ignored >> also_ignored) && !(fields >> extra),
                "invalid pair row " + std::to_string(line_number));
        integer(ignored);
        integer(also_ignored);
        Shapes shapes;
        const int left = shapes.read(l), right = shapes.read(r);
        require(shapes.data[left].size == shapes.data[right].size,
                "unequal leaf counts on row " + std::to_string(line_number));
        Exclusion check(shapes, left, right, cap);
        ++rows;
        const bool survived = check.run(line_number);
        guard_memory();
        const auto seconds = std::chrono::duration<double>(std::chrono::steady_clock::now() - start);
        std::cout << "elapsed pair=" << line_number << " seconds=" << seconds.count() << std::endl;
        if (survived) {
            ++survivors;
            break;
        }
    }
    require(rows != 0, "no selected pairs");
    std::cout << "checked_pairs=" << rows << " survivors=" << survivors << std::endl;
    return survivors == 0 ? 0 : 2;
}
}  // namespace

int main(int argc, char** argv) {
    try {
        if (const char* limit = std::getenv("CHECK_MEMORY_MB")) {
            memory_limit = 1000000ll * integer(limit);
            require(memory_limit > 0, "invalid CHECK_MEMORY_MB");
        }
        if (const char* limit = std::getenv("CHECK_SECONDS")) {
            const int seconds = integer(limit);
            require(seconds > 0, "invalid CHECK_SECONDS");
            alarm(static_cast<unsigned>(seconds));
        }
        if (argc == 3 && std::string(argv[1]) == "--witness") return check_witness(argv[2]);
        require(argc >= 3 && argc <= 5,
                "usage: check PAIRS CAP [FIRST [LAST]] or check --witness MATCHING");
        const int begin = argc > 3 ? integer(argv[3]) : 1;
        const int end = argc > 4 ? integer(argv[4]) : std::numeric_limits<int>::max();
        return check_pairs(argv[1], integer(argv[2]), begin, end);
    } catch (const std::exception& error) {
        std::cerr << error.what() << std::endl;
        return 1;
    }
}
