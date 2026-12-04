#include <array>
#include <cstdint>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <numeric>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

using Matrix = std::array<std::array<int, 8>, 8>;
constexpr unsigned prime = 65537;
std::array<unsigned, prime> reciprocal{};

unsigned times_mod(unsigned a, unsigned b) {
    return static_cast<std::uint64_t>(a) * b % prime;
}

int signed_residue(unsigned x) {
    return x <= prime / 2 ? static_cast<int>(x) : static_cast<int>(x) - static_cast<int>(prime);
}

void build_field() {
    for (unsigned d = 2; d * d <= prime; ++d)
        if (prime % d == 0) throw std::logic_error("modulus is composite");
    reciprocal[1] = 1;
    for (unsigned x = 2; x < prime; ++x) {
        reciprocal[x] = prime - times_mod(prime / x, reciprocal[prime % x]);
        if (times_mod(x, reciprocal[x]) != 1) throw std::logic_error("invalid reciprocal");
    }
}

struct Score {
    int determinant{};
    std::int64_t sum_squares{};
    Matrix adjugate{};
};

Score evaluate(const Matrix& a) {
    std::array<std::array<unsigned, 16>, 8> augmented{};
    for (int i = 0; i < 8; ++i) {
        for (int j = 0; j < 8; ++j) augmented[i][j] = a[i][j];
        augmented[i][8 + i] = 1;
    }
    unsigned det = 1;
    for (int k = 0; k < 8; ++k) {
        int pivot = k;
        while (pivot < 8 && augmented[pivot][k] == 0) ++pivot;
        if (pivot == 8) return {};
        if (pivot != k) {
            std::swap(augmented[k], augmented[pivot]);
            det = prime - det;
        }
        unsigned diagonal = augmented[k][k];
        det = times_mod(det, diagonal);
        for (int j = k + 1; j < 16; ++j)
            augmented[k][j] = times_mod(augmented[k][j], reciprocal[diagonal]);
        augmented[k][k] = 1;
        for (int i = 0; i < 8; ++i) {
            if (i == k || augmented[i][k] == 0) continue;
            unsigned factor = augmented[i][k];
            for (int j = k + 1; j < 16; ++j) {
                unsigned value = augmented[i][j] + prime - times_mod(factor, augmented[k][j]);
                augmented[i][j] = value < prime ? value : value - prime;
            }
            augmented[i][k] = 0;
        }
    }

    Score result;
    result.determinant = signed_residue(det);
    if (std::abs(result.determinant) > 4096) throw std::logic_error("determinant bound failed");
    for (int i = 0; i < 8; ++i) {
        for (int j = 0; j < 8; ++j) {
            int entry = signed_residue(times_mod(det, augmented[i][8 + j]));
            if (std::abs(entry) > 907) throw std::logic_error("cofactor bound failed");
            result.adjugate[i][j] = entry;
            result.sum_squares += entry * entry;
        }
    }
    // Check the exact integer product on every invertible input.
    Matrix product{};
    for (int i = 0; i < 8; ++i)
        for (int k = 0; k < 8; ++k)
            if (a[i][k])
                for (int j = 0; j < 8; ++j) product[i][j] += result.adjugate[k][j];
    for (int i = 0; i < 8; ++i)
        for (int j = 0; j < 8; ++j)
            if (product[i][j] != (i == j ? result.determinant : 0))
                throw std::logic_error("integer adjugate product failed");
    return result;
}

Matrix decode_graph(const std::string& line) {
    if (line.size() != 6 || line[0] != 'G') throw std::invalid_argument("expected size-8 graph6");
    for (int k = 1; k < 6; ++k)
        if (line[k] < 63 || line[k] > 126) throw std::invalid_argument("invalid graph6 byte");
    if ((line[5] - 63) % 4 != 0) throw std::invalid_argument("nonzero graph6 padding");
    Matrix a{};
    int bit = 0;
    for (int j = 1; j < 8; ++j)
        for (int i = 0; i < j; ++i, ++bit)
            a[i][j] = a[j][i] = ((line[1 + bit / 6] - 63) >> (5 - bit % 6)) & 1;
    return a;
}

void insert_diagonal(Matrix& a, int mask) {
    for (int i = 0; i < 8; ++i) a[i][i] = (mask >> i) & 1;
}

void matrix_output(const Matrix& a) {
    auto result = evaluate(a);
    std::cout << "det " << result.determinant << '\n';
    if (!result.determinant) return;
    std::cout << "H " << result.sum_squares << '\n';
    for (const auto& row : result.adjugate) {
        std::cout << "adj";
        for (auto x : row) std::cout << ' ' << x;
        std::cout << '\n';
    }
}

Matrix parse_matrix(char** rows) {
    Matrix a{};
    for (int i = 0; i < 8; ++i) {
        std::string row = rows[i];
        if (row.size() != 8 || row.find_first_not_of("01") != std::string::npos)
            throw std::invalid_argument("expected eight binary entries per row");
        for (int j = 0; j < 8; ++j) a[i][j] = row[j] - '0';
    }
    for (int i = 0; i < 8; ++i)
        for (int j = 0; j < i; ++j)
            if (a[i][j] != a[j][i]) throw std::invalid_argument("matrix is asymmetric");
    return a;
}

void census(const char* graph_file, const char* score_file, const char* matrix_file) {
    std::ifstream input(graph_file);
    std::ofstream scores(score_file, std::ios::binary), matrices(matrix_file, std::ios::binary);
    if (!input || !scores || !matrices) throw std::runtime_error("cannot open census files");
    int graph = 0, singular = 0, invertible = 0;
    std::int64_t numerator = 0, denominator = 1;
    std::vector<std::pair<int, int>> winners;
    std::string line;
    while (std::getline(input, line)) {
        if (graph == 12346) throw std::invalid_argument("too many graph rows");
        auto a = decode_graph(line);
        for (int mask = 0; mask < 256; ++mask) {
            insert_diagonal(a, mask);
            for (const auto& row : a) {
                unsigned char byte = 0;
                for (int j = 0; j < 8; ++j) byte |= row[j] << j;
                matrices.write(reinterpret_cast<const char*>(&byte), 1);
            }
            auto result = evaluate(a);
            if (!result.determinant) {
                ++singular;
                scores << "S\n";
                continue;
            }
            ++invertible;
            scores << result.determinant << ',' << result.sum_squares << '\n';
            std::int64_t square_det = result.determinant * result.determinant;
            auto difference = result.sum_squares * denominator - numerator * square_det;
            if (difference > 0) {
                numerator = result.sum_squares;
                denominator = square_det;
                winners.clear();
            }
            if (difference >= 0) winners.emplace_back(graph, mask);
        }
        ++graph;
    }
    if (input.bad() || graph != 12346) throw std::runtime_error("expected 12346 complete graphs");
    scores.close();
    matrices.close();
    if (!scores || !matrices) throw std::runtime_error("could not write complete streams");
    const auto divisor = std::gcd(numerator, denominator);
    std::cout << "graphs " << graph << "\nmasks_per_graph 256\ntotal " << invertible + singular
              << "\nsingular " << singular << "\ninvertible " << invertible << "\nmaximum "
              << numerator / divisor << '/' << denominator / divisor << "\nwinners " << winners.size() << '\n';
    for (auto [index, mask] : winners) std::cout << "winner " << index << ' ' << mask << '\n';
}

int main(int argc, char** argv) {
    try {
        static_assert(sizeof(int) >= 4);
        build_field();
        if (argc == 10 && std::string(argv[1]) == "matrix") {
            matrix_output(parse_matrix(argv + 2));
        } else if (argc == 5 && std::string(argv[1]) == "census") {
            census(argv[2], argv[3], argv[4]);
        } else if (argc == 4 && std::string(argv[1]) == "decode") {
            auto a = decode_graph(argv[2]);
            auto mask = std::stoi(argv[3]);
            if (mask < 0 || mask > 255) throw std::invalid_argument("expected mask 0..255");
            insert_diagonal(a, mask);
            for (const auto& row : a) {
                for (int x : row) std::cout << x;
                std::cout << '\n';
            }
        } else {
            throw std::invalid_argument("use matrix <8 rows>, decode <graph6> <mask>, or census <graphs> <scores> <matrices>");
        }
        return 0;
    } catch (const std::exception& error) {
        std::cerr << error.what() << '\n';
        return 1;
    }
}
