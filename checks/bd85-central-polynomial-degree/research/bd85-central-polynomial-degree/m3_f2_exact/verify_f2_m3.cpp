// Exact certificate for m_3(F_2)=7.
// All matrix entries and all linear algebra are over F_2. No sampling is used
// in either existential certificate; rank certificates use only recorded tuples.
#include <algorithm>
#include <array>
#include <bitset>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <numeric>
#include <sstream>
#include <set>
#include <stdexcept>
#include <string>
#include <vector>
using Mat = std::uint16_t; // nine row-major bits
constexpr int WORD_CAP = 1920;
constexpr Mat ID3 = (1u << 0) | (1u << 4) | (1u << 8);
using Bits = std::bitset<WORD_CAP>;
static Mat product_table[512][512];
[[noreturn]] void fail(const std::string &s) { throw std::runtime_error(s); }
Mat multiply(Mat a, Mat b) {
    Mat c = 0;
    for (int i = 0; i < 3; ++i) for (int j = 0; j < 3; ++j) {
        unsigned entry = 0;
        for (int k = 0; k < 3; ++k)
            entry ^= ((a >> (3*i+k)) & 1u) & ((b >> (3*k+j)) & 1u);
        c |= static_cast<Mat>(entry << (3*i+j));
    }
    return c;
}
void build_products() {
    for (int a=0; a<512; ++a) for (int b=0; b<512; ++b)
        product_table[a][b] = multiply(static_cast<Mat>(a), static_cast<Mat>(b));
}
inline Mat mul(Mat a, Mat b) { return product_table[a][b]; }
Mat eval_word(const std::vector<int> &w, const std::vector<Mat> &args) {
    if (w.empty()) fail("empty word");
    Mat value = args.at(w[0]);
    for (std::size_t i=1; i<w.size(); ++i) value = mul(value, args.at(w[i]));
    return value;
}
bool scalar(Mat a) {
    constexpr int off[] = {1,2,3,5,6,7};
    for (int i : off) if ((a >> i) & 1u) return false;
    return ((a ^ (a >> 4)) & 1u) == 0 && (((a >> 4) ^ (a >> 8)) & 1u) == 0;
}
std::vector<Mat> decode_args(const std::vector<int> &v) {
    std::vector<Mat> out;
    for (int x : v) {
        if (x < 0 || x >= 512) fail("matrix id outside 0..511");
        out.push_back(static_cast<Mat>(x));
    }
    return out;
}
struct SupportCertificate {
    int n = 0;
    std::vector<std::vector<int>> words;
    std::vector<std::vector<int>> tuples;
};
SupportCertificate read_certificate(const std::string &path) {
    std::ifstream in(path);
    if (!in) fail("cannot open " + path);
    int nw,d,q,check;
    std::string line;
    SupportCertificate C;
    in >> nw >> C.n >> d >> q >> check;
    if (d != 3 || q != 2 || check != nw || nw > WORD_CAP) fail("bad certificate header " + path);
    std::getline(in,line);
    C.words.resize(nw);
    for (int i=0; i<nw; ++i) {
        if (!std::getline(in,line)) fail("truncated word list " + path);
        std::stringstream ss(line);
        int index,v;
        ss >> index;
        if (index != i) fail("nonconsecutive word index " + path);
        while (ss >> v) {
            if (v < 0 || v >= C.n) fail("bad variable in word " + path);
            C.words[i].push_back(v);
        }
        if (C.words[i].empty() || C.words[i].size() > 6) fail("bad word length " + path);
        unsigned mask=0;
        for (int x : C.words[i]) mask |= 1u << x;
        if (mask != (1u << C.n)-1) fail("word does not have full support " + path);
    }
    // Prove that the file is the complete full-support word basis, not merely
    // a subset having the right size. There are at most 6^6 words to enumerate.
    std::set<std::vector<int>> distinct(C.words.begin(), C.words.end());
    if (static_cast<int>(distinct.size()) != nw) fail("duplicate words " + path);
    std::size_t expected = 0;
    for (int len=C.n; len<=6; ++len) {
        int total=1;
        for (int i=0; i<len; ++i) total *= C.n;
        for (int code=0; code<total; ++code) {
            int z=code;
            unsigned mask=0;
            for (int i=0; i<len; ++i) { mask |= 1u << (z % C.n); z /= C.n; }
            if (mask == (1u << C.n)-1) ++expected;
        }
    }
    if (expected != static_cast<std::size_t>(nw)) fail("incomplete full-support basis " + path);
    int nt;
    in >> nt;
    if (nt < 0) fail("negative tuple count " + path);
    for (int i=0; i<nt; ++i) {
        std::vector<int> tuple(C.n);
        for (int &x : tuple) in >> x;
        if (!in) fail("truncated tuple list " + path);
        decode_args(tuple);
        C.tuples.push_back(tuple);
    }
    return C;
}
struct Gaussian {
    int n;
    int rank = 0;
    std::array<Bits,WORD_CAP> pivot_row;
    std::array<bool,WORD_CAP> occupied{};
    explicit Gaussian(int n_) : n(n_) {}
    void add(Bits row) {
        for (int c=n-1; c>=0; --c) {
            if (!row[c]) continue;
            if (occupied[c]) row ^= pivot_row[c];
            else {
                occupied[c]=true;
                pivot_row[c]=row;
                ++rank;
                return;
            }
        }
    }
};
void check_support_certificate(int n) {
    const std::string path = "data/f2_m3_deg6_support_n" + std::to_string(n) + ".txt";
    SupportCertificate C=read_certificate(path);
    const int nw=static_cast<int>(C.words.size());
    Gaussian G(nw);
    Bits all;
    for (int i=0; i<nw; ++i) all.set(i);
    bool standard_row_check=true;
    constexpr int off[]={1,2,3,5,6,7};
    for (const auto &encoded : C.tuples) {
        std::vector<Mat> args=decode_args(encoded);
        std::vector<Mat> values(nw);
        for (int i=0; i<nw; ++i) values[i]=eval_word(C.words[i],args);
        std::array<Bits,8> rows;
        for (int i=0; i<nw; ++i) {
            Mat a=values[i];
            for (int k=0; k<6; ++k) if ((a >> off[k]) & 1u) rows[k].set(i);
            if (((a >> 0)&1u) != ((a >> 4)&1u)) rows[6].set(i);
            if (((a >> 4)&1u) != ((a >> 8)&1u)) rows[7].set(i);
        }
        for (const Bits &row : rows) {
            if (n==6 && ((row & all).count() & 1u)) standard_row_check=false;
            G.add(row);
        }
    }
    if (n<6) {
        if (G.rank != nw) fail("rank is not full for n=" + std::to_string(n));
        std::cout << "degree<=6 full support n=" << n << ": words=" << nw
                  << ", recorded tuples=" << C.tuples.size() << ", rank=" << G.rank << " (full)\n";
    } else {
        if (G.rank != 719 || !standard_row_check) fail("degree-6 standard-kernel certificate failed");
        std::cout << "degree<=6 full support n=6: words=720, recorded tuples=" << C.tuples.size()
                  << ", rank=" << G.rank << "; all-ones vector is in the kernel\n";
    }
}
void check_standard_s6() {
    // Matrix units suffice because s_6 is multilinear.
    std::array<std::array<int,6>,720> perms;
    std::array<int,6> p{0,1,2,3,4,5};
    int np=0;
    do { perms[np++]=p; } while (std::next_permutation(p.begin(),p.end()));
    if (np != 720) fail("permutation generation failed");
    Mat units[9];
    for (int a=0; a<3; ++a) for (int b=0; b<3; ++b) units[3*a+b]=static_cast<Mat>(1u << (3*a+b));
    std::uint64_t tuple_count=0;
    for (int code=0; code<531441; ++code) {
        int z=code, chosen[6];
        for (int i=0; i<6; ++i) { chosen[i]=z%9; z/=9; }
        Mat sum=0;
        for (const auto &sigma : perms) {
            Mat value=units[chosen[sigma[0]]];
            for (int i=1; i<6 && value; ++i) value=mul(value,units[chosen[sigma[i]]]);
            sum ^= value;
        }
        if (sum != 0) fail("s_6 failed at matrix-unit tuple " + std::to_string(code));
        ++tuple_count;
    }
    std::cout << "s_6 identity: all " << tuple_count << " matrix-unit tuples vanish\n";
}
void check_degree7_example() {
    std::ifstream in("data/f2_m3_central_deg7.txt");
    if (!in) fail("cannot open degree-7 example");
    int nt;
    in >> nt;
    std::string line;
    std::getline(in,line);
    if (nt != 28) fail("expected 28 terms");
    std::vector<std::vector<int>> words;
    int n6=0,n7=0;
    while (std::getline(in,line)) {
        if (line.empty()) continue;
        std::stringstream ss(line);
        std::vector<int> w;
        int v;
        while (ss >> v) {
            if (v != 0 && v != 1) fail("bad variable in example");
            w.push_back(v);
        }
        if (w.size()==6) ++n6;
        else if (w.size()==7) ++n7;
        else fail("bad term length in example");
        if (std::count(w.begin(),w.end(),0) != 3) fail("example is not in stated multidegree");
        words.push_back(w);
    }
    if (static_cast<int>(words.size()) != nt || n6 != 8 || n7 != 20) fail("example term census failed");
    std::uint64_t tuples=0,nonzero=0;
    int first_A=-1,first_B=-1,split_A=-1,split_B=-1;
    Mat first_value=0;
    for (int ai=0; ai<512; ++ai) for (int bi=0; bi<512; ++bi) {
        std::vector<Mat> args{static_cast<Mat>(ai),static_cast<Mat>(bi)};
        Mat value6=0,value7=0;
        for (const auto &w : words) {
            Mat value=eval_word(w,args);
            if (w.size()==6) value6 ^= value;
            else value7 ^= value;
        }
        Mat total=value6 ^ value7;
        if (!scalar(total)) {
            std::ostringstream ss;
            ss << "degree-7 example not central at A=" << ai << ", B=" << bi << ", value=" << total;
            fail(ss.str());
        }
        if (total && first_A<0) { first_A=ai; first_B=bi; first_value=total; }
        if (total) ++nonzero;
        if (!scalar(value6) && split_A<0) { split_A=ai; split_B=bi; }
        ++tuples;
    }
    if (first_A<0) fail("degree-7 example is an identity");
    std::cout << "degree-7 example: all " << tuples << " matrix pairs are scalar; nonzero at "
              << nonzero << " pairs; first witness A=" << first_A << ", B=" << first_B
              << ", value=" << first_value << " (I_3=" << ID3 << ")\n";
    if (split_A>=0) std::cout << "mixed-degree check: degree-6 part alone is nonscalar at A=" << split_A
                              << ", B=" << split_B << "; degree-7 part is necessary\n";
}
int main() {
    try {
        build_products();
        std::cout << "Independent exact certificate for M_3(F_2)\n";
        for (int n=1; n<=6; ++n) check_support_certificate(n);
        check_standard_s6();
        check_degree7_example();
        std::cout << "ALL CHECKS PASSED: m_3(F_2)=7 (support reduction in report.md)\n";
        return 0;
    } catch (const std::exception &e) {
        std::cerr << "CERTIFICATE FAILED: " << e.what() << "\n";
        return 1;
    }
}
