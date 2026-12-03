// Exhaustively compare the supplied marked families under signed column permutations.
#include <algorithm>
#include <array>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <map>
#include <set>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

struct Word {
    unsigned zeros = 0;
    unsigned ones = 0;
};

using Family = std::vector<Word>;
using Catalog = std::map<std::string, Family>;
using Key = std::array<std::uint16_t, 8>;
using OrbitIndex = std::map<Key, std::string>;

void require(bool condition, const std::string& message) {
    if (!condition) {
        throw std::runtime_error(message);
    }
}

unsigned count_bits(unsigned value) {
    unsigned count = 0;
    while (value != 0) {
        value &= value - 1;
        ++count;
    }
    return count;
}

bool compatible(Word a, Word b) {
    const unsigned conflicts = (a.zeros & b.ones) | (a.ones & b.zeros);
    const unsigned distance = count_bits(conflicts);
    return distance == 1 || distance == 2;
}

Word parse(const std::string& text) {
    require(text.size() == 8, "wrong word length");
    Word word;
    for (int column = 0; column < 8; ++column) {
        if (text[column] == '0') {
            word.zeros |= 1U << column;
        } else if (text[column] == '1') {
            word.ones |= 1U << column;
        } else {
            require(text[column] == '*', "invalid word symbol");
        }
    }
    require(count_bits(word.zeros | word.ones) == 6, "mark does not fix six bits");
    return word;
}

Catalog read_catalog(const std::string& name, unsigned size, unsigned marks) {
    std::ifstream input(name);
    require(input.is_open(), "cannot open " + name);
    Catalog cases;
    for (std::string line; std::getline(input, line);) {
        std::istringstream row(line);
        std::string label;
        require(static_cast<bool>(row >> label), "missing case ID in " + name);
        Family family;
        for (std::string literal; row >> literal;) {
            Word word = parse(literal);
            for (Word mark : family) {
                require(compatible(mark, word), "incompatible marks at " + label);
            }
            family.push_back(word);
        }
        require(family.size() == marks, "wrong number of marks at " + label);
        require(cases.emplace(label, family).second, "duplicate case " + label);
    }
    require(input.eof() && cases.size() == size, "wrong number of cases in " + name);
    return cases;
}

// The row order is fixed here. A column is the unordered pair of the row
// masks for its zeros and ones. Sorting the columns removes their order.
Key ordered_key(const Family& family) {
    Key key{};
    for (int column = 0; column < 8; ++column) {
        unsigned zeros = 0;
        unsigned ones = 0;
        for (unsigned row = 0; row < family.size(); ++row) {
            if (family[row].zeros & (1U << column)) {
                zeros |= 1U << row;
            }
            if (family[row].ones & (1U << column)) {
                ones |= 1U << row;
            }
        }
        key[column] = static_cast<std::uint16_t>((std::min(zeros, ones) << 8) |
                                                  std::max(zeros, ones));
    }
    std::sort(key.begin(), key.end());
    return key;
}

OrbitIndex index_orbits(const Catalog& cases) {
    OrbitIndex index;
    for (const auto& [label, family] : cases) {
        std::vector<unsigned> order;
        for (unsigned i = 0; i < family.size(); ++i) {
            order.push_back(i);
        }
        Family reordered(family.size());
        do {
            for (unsigned i = 0; i < order.size(); ++i) {
                reordered[i] = family[order[i]];
            }
            auto [where, added] = index.emplace(ordered_key(reordered), label);
            require(added || where->second == label, "duplicate orbit at " + label);
        } while (std::next_permutation(order.begin(), order.end()));
    }
    return index;
}

Family six_fixed_words() {
    Family pool;
    for (unsigned fixed = 0; fixed < 256; ++fixed) {
        if (count_bits(fixed) != 6) {
            continue;
        }
        for (unsigned ones = fixed;; ones = (ones - 1) & fixed) {
            pool.push_back(Word{fixed ^ ones, ones});
            if (ones == 0) {
                break;
            }
        }
    }
    require(pool.size() == 1792, "wrong size for six-fixed universe");
    return pool;
}

void check_extensions(const Catalog& parents, const Catalog& children, const Family& pool) {
    const OrbitIndex parent_index = index_orbits(parents);
    const OrbitIndex child_index = index_orbits(children);
    std::set<std::string> reached;
    unsigned accepted = 0;
    unsigned rejected = 0;
    for (const auto& parent_case : parents) {
        const Family& parent = parent_case.second;
        for (Word extra : pool) {
            if (!std::all_of(parent.begin(), parent.end(),
                             [&](Word mark) { return compatible(mark, extra); })) {
                continue;
            }
            Family child = parent;
            child.push_back(extra);
            bool eligible = true;
            // Removing the last row recovers the parent. Check every other deletion.
            for (auto mark = child.begin(); mark != child.end() - 1; ++mark) {
                Family deleted = child;
                deleted.erase(deleted.begin() + (mark - child.begin()));
                if (parent_index.count(ordered_key(deleted)) == 0) {
                    eligible = false;
                    break;
                }
            }
            const auto found = child_index.find(ordered_key(child));
            if (eligible) {
                require(found != child_index.end(), "eligible extension is missing");
                reached.insert(found->second);
                ++accepted;
            } else {
                require(found == child_index.end(), "ineligible extension is listed");
                ++rejected;
            }
        }
    }
    require(reached.size() == children.size(), "some listed case was never reached");
    std::cout << "PASS orbits " << parents.size() << " -> " << reached.size()
              << "; accepted literal extensions " << accepted
              << "; rejected by deletion " << rejected << '\n';
}

int main(int argc, char** argv) {
    try {
        require(argc == 2, "usage: orbits DATA_DIRECTORY");
        const std::string dir = std::string(argv[1]) + "/";
        const Family pool = six_fixed_words();
        const Family root{parse("**000000")};
        Catalog pairs;
        std::set<Key> seen;
        for (Word extra : pool) {
            if (compatible(root[0], extra)) {
                Family pair{root[0], extra};
                if (seen.insert(ordered_key(pair)).second) {
                    pairs.emplace(std::to_string(pairs.size()), pair);
                    auto flipped_rows = Family{pair[1], pair[0]};
                    seen.insert(ordered_key(flipped_rows));
                }
            }
        }
        require(pairs.size() == 6, "wrong number of pair orbits");
        check_extensions(pairs, read_catalog(dir + "triples.txt", 74, 3), pool);
        check_extensions(read_catalog(dir + "triple-survivors.txt", 66, 3),
                         read_catalog(dir + "quartets.txt", 1642, 4), pool);
        Catalog four = read_catalog(dir + "quartet-survivors.txt", 419, 4);
        require(four.erase("q102") == 1 && four.erase("q225") == 1,
                "missing required-partner case");
        Catalog five = read_catalog(dir + "quintets.txt", 951, 5);
        check_extensions(four, five, pool);
        check_extensions(read_catalog(dir + "quintet-survivors.txt", 135, 5),
                         read_catalog(dir + "sextets.txt", 37, 6), pool);
        check_extensions(read_catalog(dir + "sextet-survivors.txt", 10, 6), {}, pool);
        five.erase(five.begin());
        try {
            check_extensions(four, five, pool);
        } catch (const std::runtime_error& error) {
            if (std::string(error.what()) == "eligible extension is missing") {
                std::cout << "PASS missing quintet rejected\n";
                return 0;
            }
            throw;
        }
        throw std::runtime_error("accepted a catalog with a missing quintet");
    } catch (const std::exception& error) {
        std::cerr << "FAIL " << error.what() << '\n';
        return 1;
    }
}
