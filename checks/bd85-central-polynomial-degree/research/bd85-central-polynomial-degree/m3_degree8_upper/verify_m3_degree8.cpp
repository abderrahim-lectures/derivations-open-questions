// Independent exact certificate for the BD-14 degree-8 central polynomial on M_3.
//
// No floating point, randomness, numerical rank, or external library is used.
// Every basis matrix has at most one nonzero entry, equal to +1 or -1, in each
// row. Thus a signed matrix unit times a basis matrix is at most one signed
// matrix unit. A word beginning with a two-diagonal basis matrix therefore has
// at most two signed matrix units in its value. Every accumulated entry of w
// has absolute value at most 2*360 = 720, so the integer arithmetic is safe.
//
// Build and run (from this directory):
//   g++ -O2 -std=c++17 verify_m3_degree8.cpp -o verify_m3_degree8
//   ./verify_m3_degree8

#include <algorithm>
#include <array>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <map>
#include <numeric>
#include <sstream>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

using Word = std::vector<int>;
using Poly = std::map<Word, int>;  // integer coefficients, canonical word order
using Matrix9 = std::array<long long, 9>;

static void require(bool condition, const std::string& message) {
    if (!condition) throw std::runtime_error(message);
}

static Poly read_poly(const std::string& path, int arity) {
    std::ifstream in(path);
    require(static_cast<bool>(in), "cannot open " + path);
    Poly result;
    std::string line;
    while (std::getline(in, line)) {
        const auto first = line.find_first_not_of(" \t\r\n");
        if (first == std::string::npos || line[first] == '#') continue;
        std::istringstream ss(line.substr(first));
        int coefficient;
        require(static_cast<bool>(ss >> coefficient), "missing coefficient in " + path);
        require(coefficient == 1 || coefficient == -1,
                "a coefficient is not +1 or -1 in " + path);
        Word word(arity);
        for (int& x : word) require(static_cast<bool>(ss >> x), "short word in " + path);
        std::string extra;
        require(!(ss >> extra), "extra field in " + path);
        Word sorted = word;
        std::sort(sorted.begin(), sorted.end());
        Word expected(arity);
        std::iota(expected.begin(), expected.end(), 0);
        require(sorted == expected, "word is not multilinear in " + path);
        require(result.count(word) == 0, "duplicate word in " + path);
        result.emplace(word, coefficient);
    }
    return result;
}

static Poly negate(const Poly& p) {
    Poly out;
    for (const auto& [word, coefficient] : p) out[word] = -coefficient;
    return out;
}

static Poly relabel(const Poly& p, const Word& mapping) {
    Poly out;
    for (const auto& [word, coefficient] : p) {
        Word image;
        for (int x : word) image.push_back(mapping.at(x));
        out[image] += coefficient;
    }
    for (auto it = out.begin(); it != out.end();) {
        if (it->second == 0) it = out.erase(it);
        else ++it;
    }
    return out;
}

static int permutation_sign(Word p) {
    int inversions = 0;
    for (size_t i = 0; i < p.size(); ++i)
        for (size_t j = i + 1; j < p.size(); ++j)
            inversions += (p[i] > p[j]);
    return inversions % 2 ? -1 : 1;
}

static Poly from_twenty_seeds() {
    // Each pair is (seed word, its coefficient). Apply all three cyclic
    // relabelings of 0,1,2 and all six signed relabelings of 3,4,5.
    const std::vector<std::pair<std::string, int>> seeds = {
        {"012345", 1}, {"013425", 1}, {"023145", 1}, {"023451", 1},
        {"032145", -1}, {"032415", 1}, {"032451", -1}, {"034125", 1},
        {"034251", 1}, {"034521", -1}, {"301245", -1}, {"301452", -1},
        {"302415", -1}, {"304215", 1}, {"304251", -1}, {"304512", -1},
        {"340125", 1}, {"340251", 1}, {"340521", -1}, {"345012", -1}
    };
    Poly out;
    Word strong = {0, 1, 2};
    do {
        const int strong_sign = permutation_sign(strong);
        for (int shift = 0; shift < 3; ++shift) {
            Word mapping(6);
            for (int x = 0; x < 3; ++x) mapping[x] = (x + shift) % 3;
            for (int x = 0; x < 3; ++x) mapping[3 + x] = 3 + strong[x];
            for (const auto& [digits, coefficient] : seeds) {
                Word seed;
                for (char ch : digits) seed.push_back(ch - '0');
                Word image;
                for (int x : seed) image.push_back(mapping[x]);
                out[image] += coefficient * strong_sign;
            }
        }
    } while (std::next_permutation(strong.begin(), strong.end()));
    for (auto it = out.begin(); it != out.end();) {
        if (it->second == 0) it = out.erase(it);
        else ++it;
    }
    return out;
}

static void expand_weak_word(const Word& source, size_t position, int coefficient,
                             Word& target, Poly& f) {
    if (position == source.size()) {
        f[target] += coefficient;
        return;
    }
    const int x = source[position];
    if (x == 0) {
        target.push_back(0);
        expand_weak_word(source, position + 1, coefficient, target, f);
        target.pop_back();
    } else if (x == 1 || x == 2) {
        const int u = (x == 1 ? 1 : 3);
        const int v = u + 1;
        target.push_back(u); target.push_back(v);
        expand_weak_word(source, position + 1, coefficient, target, f);
        target.pop_back(); target.pop_back();
        target.push_back(v); target.push_back(u);
        expand_weak_word(source, position + 1, -coefficient, target, f);
        target.pop_back(); target.pop_back();
    } else {
        target.push_back(x + 2);
        expand_weak_word(source, position + 1, coefficient, target, f);
        target.pop_back();
    }
}

static Poly substitute_commutators(const Poly& w) {
    Poly f;
    for (const auto& [word, coefficient] : w) {
        Word target;
        expand_weak_word(word, 0, coefficient, target, f);
    }
    for (auto it = f.begin(); it != f.end();) {
        if (it->second == 0) it = f.erase(it);
        else ++it;
    }
    return f;
}

static Poly razmyslov_transform(const Poly& f) {
    Poly c;
    for (const auto& [word, coefficient] : f) {
        const auto pivot = std::find(word.begin(), word.end(), 0);
        require(pivot != word.end(), "f has a word without the pivot variable");
        Word image(pivot + 1, word.end());  // right-hand side
        image.push_back(0);                 // then the pivot itself
        image.insert(image.end(), word.begin(), pivot);  // then left-hand side
        c[image] += coefficient;
    }
    for (auto it = c.begin(); it != c.end();) {
        if (it->second == 0) it = c.erase(it);
        else ++it;
    }
    return c;
}

struct Step {
    int column = -1;  // -1 means the product is zero
    int sign = 0;
};

struct State {
    int row;
    int column;
    int sign;
};

struct States {
    std::array<State, 2> values{};
    int count = 0;
};

struct Mat {
    std::array<Step, 3> right{};  // E(a,b) * M = sign * E(a,column)
    std::vector<State> initial;
};

static Mat make_mat(const std::vector<std::pair<int, int>>& entries) {
    Mat m;
    bool row_seen[3] = {false, false, false};
    for (const auto& [flat, value] : entries) {
        require(0 <= flat && flat < 9 && (value == 1 || value == -1),
                "invalid sparse matrix entry");
        const int row = flat / 3, column = flat % 3;
        require(!row_seen[row], "matrix has two nonzeros in one row");
        row_seen[row] = true;
        m.right[row] = {column, value};
        m.initial.push_back({row, column, value});
    }
    require(m.initial.size() <= 2, "matrix has more than two nonzeros");
    return m;
}

static States multiply_by_letter(const States& input, const Mat& m) {
    States out;
    for (int i = 0; i < input.count; ++i) {
        const State& s = input.values[i];
        const Step& step = m.right[s.column];
        if (step.column >= 0) {
            require(out.count < 2, "internal sparsity bound failed");
            out.values[out.count++] = {s.row, step.column, s.sign * step.sign};
        }
    }
    return out;
}

struct Evaluation {
    Matrix9 matrix{};
    long long nonzero_words = 0;
    long long entry_absolute_bound = 0;
    long long maximum_entry_seen = 0;
};

static Evaluation evaluate(const Poly& p, const std::array<const Mat*, 8>& mats) {
    Evaluation result;
    for (const auto& [word, coefficient] : p) {
        States states;
        const Mat& first = *mats.at(word[0]);
        for (const State& s : first.initial) {
            require(states.count < 2, "initial sparsity bound failed");
            states.values[states.count++] = s;
        }
        for (size_t k = 1; k < word.size() && states.count; ++k)
            states = multiply_by_letter(states, *mats.at(word[k]));
        if (states.count) ++result.nonzero_words;
        result.entry_absolute_bound += std::abs(coefficient) * states.count;
        for (int i = 0; i < states.count; ++i) {
            const State& s = states.values[i];
            long long& entry = result.matrix[3 * s.row + s.column];
            entry += coefficient * s.sign;
            result.maximum_entry_seen = std::max(result.maximum_entry_seen,
                                                 std::llabs(entry));
        }
    }
    return result;
}

static Evaluation evaluate_on_matrix_units(const Poly& p,
                                           const std::array<int, 8>& indices,
                                           bool print_contributions = false) {
    // Independent of Mat/evaluate above: E(a,b)E(c,d) is E(a,d) when b=c,
    // and is zero otherwise. Every input coefficient here is an integer.
    Evaluation result;
    for (const auto& [word, coefficient] : p) {
        int flat = indices.at(word[0]);
        const int row = flat / 3;
        int column = flat % 3;
        bool nonzero = true;
        for (size_t k = 1; k < word.size(); ++k) {
            flat = indices.at(word[k]);
            if (column != flat / 3) {
                nonzero = false;
                break;
            }
            column = flat % 3;
        }
        if (!nonzero) continue;
        ++result.nonzero_words;
        result.entry_absolute_bound += std::abs(coefficient);
        long long& entry = result.matrix[3 * row + column];
        entry += coefficient;
        result.maximum_entry_seen = std::max(result.maximum_entry_seen, std::llabs(entry));
        if (print_contributions) {
            std::cout << "  word ";
            for (int x : word) std::cout << x;
            std::cout << "  coefficient " << coefficient << "  value E" << row + 1 << column + 1 << '\n';
        }
    }
    return result;
}

static std::string matrix_string(const Matrix9& a) {
    std::ostringstream out;
    out << "[[" << a[0] << "," << a[1] << "," << a[2] << "], ["
        << a[3] << "," << a[4] << "," << a[5] << "], ["
        << a[6] << "," << a[7] << "," << a[8] << "]]";
    return out.str();
}

int main() {
    try {
        const Poly w = read_poly("w_terms.tsv", 6);
        const Poly c_file = read_poly("c_terms.tsv", 8);
        require(w.size() == 360, "w does not have 360 terms");
        require(c_file.size() == 1440, "c does not have 1440 terms");
        std::cout << "PASS input: 360 terms in w and 1440 terms in c; all words multilinear, coefficients +/-1\n";

        const Poly compressed = from_twenty_seeds();
        require(compressed == w, "the 20-seed formula does not reconstruct w");
        std::cout << "PASS compression: 20 seeds x (3 weak cycles) x (6 signed strong permutations) reconstruct w exactly\n";

        for (int shift : {1, 2}) {
            Word mapping = {0, 1, 2, 3, 4, 5};
            for (int x = 0; x < 3; ++x) mapping[x] = (x + shift) % 3;
            require(relabel(w, mapping) == w, "weak cyclic symmetry failed");
        }
        for (const auto& pair : {std::pair<int, int>{3, 4}, {3, 5}, {4, 5}}) {
            Word mapping = {0, 1, 2, 3, 4, 5};
            std::swap(mapping[pair.first], mapping[pair.second]);
            require(relabel(w, mapping) == negate(w), "strong alternation failed");
        }
        Word identify = {0, 1, 2, 3, 3, 5};
        require(relabel(w, identify).empty(), "w does not vanish on repeated strong variables");
        std::cout << "PASS symmetries over Z: weak 3-cycles; strong alternation; repeated strong variables give zero\n";

        const Poly f = substitute_commutators(w);
        require(f.size() == 1440, "commutator substitution did not give 1440 terms");
        const Poly c = razmyslov_transform(f);
        require(c == c_file, "Razmyslov transform does not match c_terms.tsv");
        for (const auto& pair : {std::pair<int, int>{5, 6}, {5, 7}, {6, 7}}) {
            Word mapping = {0, 1, 2, 3, 4, 5, 6, 7};
            std::swap(mapping[pair.first], mapping[pair.second]);
            require(relabel(c, mapping) == negate(c), "c strong alternation failed");
        }
        std::cout << "PASS construction: c = f* for f=w(x0,[x1,x2],[x3,x4],x5,x6,x7), term by term over Z\n";

        // The ordered weak basis is D1,D2,E01,E10,E02,E20,E12,E21.
        std::vector<Mat> weak;
        weak.push_back(make_mat({{0, 1}, {4, -1}}));  // E11-E22 (zero-based)
        weak.push_back(make_mat({{4, 1}, {8, -1}}));  // E22-E33
        for (const auto& [i, j] : {std::pair<int, int>{0, 1}, {1, 0}, {0, 2},
                                   {2, 0}, {1, 2}, {2, 1}})
            weak.push_back(make_mat({{3 * i + j, 1}}));
        std::vector<Mat> units;
        for (int flat = 0; flat < 9; ++flat) units.push_back(make_mat({{flat, 1}}));
        require(weak.size() == 8 && units.size() == 9, "basis construction failed");

        long long tuples = 0;
        long long monomials = 0;
        long long maximum_entry = 0;
        for (int a = 0; a < 8; ++a) for (int b = 0; b < 8; ++b) for (int d = 0; d < 8; ++d)
            for (int i = 0; i < 9; ++i) for (int j = i + 1; j < 9; ++j)
                for (int k = j + 1; k < 9; ++k) {
                    const std::array<const Mat*, 8> mats = {
                        &weak[a], &weak[b], &weak[d],
                        &units[i], &units[j], &units[k], nullptr, nullptr
                    };
                    const Evaluation value = evaluate(w, mats);
                    ++tuples;
                    monomials += w.size();
                    maximum_entry = std::max(maximum_entry, value.maximum_entry_seen);
                    require(value.entry_absolute_bound <= 720, "proved overflow bound failed");
                    if (value.matrix != Matrix9{}) {
                        std::ostringstream message;
                        message << "nonzero weak evaluation at weak indices " << a << "," << b << "," << d
                                << " and strong indices " << i << "," << j << "," << k
                                << ": " << matrix_string(value.matrix);
                        throw std::runtime_error(message.str());
                    }
                }
        require(tuples == 43008, "wrong tuple count");
        std::cout << "PASS weak identity over Z: all " << tuples << " basis tuples and "
                  << monomials << " word evaluations are zero\n";
        std::cout << "CERT sparsity/overflow: at most 2 signed matrix units per word; global entry bound 720; maximum actually seen "
                  << maximum_entry << "\n";

        const Matrix9 identity = {1, 0, 0, 0, 1, 0, 0, 0, 1};
        const Matrix9 minus_identity = {-1, 0, 0, 0, -1, 0, 0, 0, -1};
        const std::array<int, 8> indices1 = {2, 0, 3, 6, 0, 0, 1, 8};
        const std::array<int, 8> indices2 = {2, 0, 3, 6, 0, 0, 1, 4};
        // A second, independent matrix-unit evaluator computes the witnesses.
        const Evaluation witness1 = evaluate_on_matrix_units(c, indices1);
        const Evaluation witness2 = evaluate_on_matrix_units(c, indices2);
        require(witness1.matrix == identity, "first non-PI witness failed: " + matrix_string(witness1.matrix));
        require(witness2.matrix == minus_identity, "second witness failed: " + matrix_string(witness2.matrix));
        // Cross-check the sparse evaluator used in the exhaustive weak-identity run.
        std::array<const Mat*, 8> sparse_mats1{};
        std::array<const Mat*, 8> sparse_mats2{};
        for (int q = 0; q < 8; ++q) {
            sparse_mats1[q] = &units[indices1[q]];
            sparse_mats2[q] = &units[indices2[q]];
        }
        require(evaluate(c, sparse_mats1).matrix == witness1.matrix, "sparse/direct witness mismatch 1");
        require(evaluate(c, sparse_mats2).matrix == witness2.matrix, "sparse/direct witness mismatch 2");
        std::cout << "PASS non-PI witness over Z: c(E13,E11,E21,E31,E11,E11,E12,E33)=I and last E22 gives -I\n";
        std::cout << "CERT first witness: all " << witness1.nonzero_words << " nonzero contributions follow\n";
        (void)evaluate_on_matrix_units(c, indices1, true);
        std::cout << "CERT second witness: all " << witness2.nonzero_words << " nonzero contributions follow\n";
        (void)evaluate_on_matrix_units(c, indices2, true);
        std::cout << "ALL EXACT M3 DEGREE-8 UPPER-BOUND CHECKS PASSED\n";
        return EXIT_SUCCESS;
    } catch (const std::exception& error) {
        std::cerr << "FAIL: " << error.what() << '\n';
        return EXIT_FAILURE;
    }
}
