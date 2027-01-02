#include <array>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <string>
#include <vector>

// Independent direct evaluator for the coefficient list reported by swarm member m11.
// All operations are exact GF(2) bit operations. No linear-algebra code from the
// scanner is used here.

static uint16_t multiply_slow(uint16_t A, uint16_t B) {
    uint16_t C = 0;
    for (int i = 0; i < 3; ++i) {
        for (int j = 0; j < 3; ++j) {
            unsigned entry = 0;
            for (int k = 0; k < 3; ++k) {
                const unsigned aik = (A >> (3*i+k)) & 1U;
                const unsigned bkj = (B >> (3*k+j)) & 1U;
                entry ^= aik & bkj;
            }
            C |= static_cast<uint16_t>(entry << (3*i+j));
        }
    }
    return C;
}

static std::string matrix_string(uint16_t A) {
    std::string out = "[";
    for (int i = 0; i < 3; ++i) {
        out += (i == 0 ? "[" : ",[");
        for (int j = 0; j < 3; ++j) {
            out += static_cast<char>('0' + ((A >> (3*i+j)) & 1U));
            if (j != 2) out += ',';
        }
        out += "]";
    }
    return out + "]";
}

static bool is_scalar(uint16_t A) {
    for (int i = 0; i < 3; ++i)
        for (int j = 0; j < 3; ++j)
            if (i != j && ((A >> (3*i+j)) & 1U)) return false;
    return ((A >> 0) & 1U) == ((A >> 4) & 1U) &&
           ((A >> 0) & 1U) == ((A >> 8) & 1U);
}

int main(int argc, char** argv) {
    const std::string path = argc > 1 ? argv[1] : "coefficients-from-m11.txt";
    std::ifstream input(path);
    if (!input) {
        std::cerr << "cannot open " << path << "\n";
        return 2;
    }
    std::string line;
    std::getline(input, line); // coefficient-format comment
    std::vector<std::string> terms;
    while (std::getline(input, line)) {
        if (!line.empty() && line.back() == '\r') line.pop_back();
        if (!line.empty()) terms.push_back(line);
    }
    if (terms.size() != 28) {
        std::cerr << "expected 28 terms, got " << terms.size() << "\n";
        return 2;
    }
    int degree6 = 0, degree7 = 0;
    for (const auto& word : terms) {
        if (word.size() == 6) ++degree6;
        else if (word.size() == 7) ++degree7;
        else {
            std::cerr << "unexpected degree for word " << word << "\n";
            return 2;
        }
        for (char variable : word)
            if (variable != '0' && variable != '1') {
                std::cerr << "unexpected variable in " << word << "\n";
                return 2;
            }
    }
    if (degree6 != 8 || degree7 != 20) {
        std::cerr << "unexpected degree counts " << degree6 << ", " << degree7 << "\n";
        return 2;
    }

    static uint16_t multiplication[512][512];
    for (int A = 0; A < 512; ++A)
        for (int B = 0; B < 512; ++B)
            multiplication[A][B] = multiply_slow(static_cast<uint16_t>(A),
                                                  static_cast<uint16_t>(B));

    // Independent spot checks of the table against a second direct formula.
    for (int A = 0; A < 512; ++A) {
        if (multiplication[A][0] != 0 || multiplication[0][A] != 0) return 3;
        const uint16_t identity = (1U << 0) | (1U << 4) | (1U << 8);
        if (multiplication[A][identity] != A || multiplication[identity][A] != A) return 3;
    }

    uint64_t pairs = 0, nonscalar = 0, nonzero = 0, identity_values = 0;
    uint16_t firstA = 0, firstB = 0, firstValue = 0;
    bool haveWitness = false;
    for (int ai = 0; ai < 512; ++ai) {
        for (int bi = 0; bi < 512; ++bi) {
            const uint16_t A = static_cast<uint16_t>(ai);
            const uint16_t B = static_cast<uint16_t>(bi);
            uint16_t value = 0;
            for (const auto& word : terms) {
                uint16_t termValue = word[0] == '0' ? A : B;
                for (std::size_t k = 1; k < word.size(); ++k) {
                    const uint16_t next = word[k] == '0' ? A : B;
                    termValue = multiplication[termValue][next];
                }
                value ^= termValue; // every coefficient is 1 in GF(2)
            }
            ++pairs;
            if (!is_scalar(value)) {
                ++nonscalar;
                if (nonscalar == 1)
                    std::cerr << "first nonscalar at " << matrix_string(A) << ", "
                              << matrix_string(B) << " -> " << matrix_string(value) << "\n";
            }
            if (value != 0) {
                ++nonzero;
                if (!haveWitness) {
                    haveWitness = true;
                    firstA = A; firstB = B; firstValue = value;
                }
            }
            const uint16_t identity = (1U << 0) | (1U << 4) | (1U << 8);
            if (value == identity) ++identity_values;
        }
    }

    std::cout << "terms=28 degree6=8 degree7=20\n";
    std::cout << "matrix pairs exhaustively evaluated=" << pairs << "\n";
    std::cout << "nonscalar evaluations=" << nonscalar << "\n";
    std::cout << "nonzero evaluations=" << nonzero << "\n";
    std::cout << "identity evaluations=" << identity_values << "\n";
    if (haveWitness)
        std::cout << "first nonzero witness A=" << matrix_string(firstA)
                  << " B=" << matrix_string(firstB)
                  << " value=" << matrix_string(firstValue) << "\n";

    if (pairs != 262144 || nonscalar != 0 || nonzero == 0) {
        std::cerr << "CERTIFICATE FAILED\n";
        return 1;
    }
    std::cout << "PASS: the 28-term degree-7 polynomial is central and non-PI over M_3(F_2)\n";
    std::cout << "ALL INDEPENDENT M3(F2) DEGREE-7 CHECKS PASSED\n";
    return 0;
}
