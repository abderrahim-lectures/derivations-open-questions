// Exhaustive exact matrix-unit simple-cross bridge search.
// All evaluations use integer matrix-unit multiplication; no floating point.
#include <bits/stdc++.h>
using namespace std;

static int mul_unit(int a, int b) {
    if (a < 0 || b < 0) return -1;
    int r = a / 3, c = a % 3, s = b / 3, t = b % 3;
    return c == s ? 3 * r + t : -1;
}

int main(int argc, char **argv) {
    if (argc < 2) {
        cerr << "usage: search_bridges SUPPORT_FILE [c_size] [max_records]\n";
        return 2;
    }
    int csize = argc > 2 ? stoi(argv[2]) : 4;
    int max_records = argc > 3 ? stoi(argv[3]) : 100;
    ifstream in(argv[1]);
    vector<int> support;
    int x;
    while (in >> x) support.push_back(x);
    if ((int)support.size() < csize || csize <= 0) return 2;
    const int N = 120;
    vector<array<int,5>> perms;
    array<int,5> p{0,1,2,3,4};
    do { perms.push_back(p); } while (next_permutation(p.begin(), p.end()));
    if ((int)perms.size() != N) return 2;
    vector<char> in_support(N, 0), in_c(N, 0);
    for (int i = 0; i < (int)support.size(); ++i) {
        if (support[i] < 0 || support[i] >= N || in_support[support[i]]) return 2;
        in_support[support[i]] = 1;
        if (i < csize) in_c[support[i]] = 1;
    }
    const int A = 9 * 9 * 9 * 9 * 9;
    vector<array<signed char,N>> eval(A);
    array<int,5> u{};
    for (int code = 0; code < A; ++code) {
        int q = code;
        for (int k = 0; k < 5; ++k) { u[k] = q % 9; q /= 9; }
        for (int w = 0; w < N; ++w) {
            int cur = -2; // identity sentinel
            for (int k = 0; k < 5; ++k) {
                int unit = u[(int)perms[w][k]];
                if (cur == -2) cur = unit;
                else cur = mul_unit(cur, unit);
                if (cur == -1) break;
            }
            eval[code][w] = (signed char)cur;
        }
    }
    auto code_of = [](const array<int,5> &a) {
        int code = 0, mul = 1;
        for (int k = 0; k < 5; ++k) { code += a[k] * mul; mul *= 9; }
        return code;
    };
    int records = 0;
    long long pairs = 0;
    for (int j = 0; j < 5; ++j) {
        array<int,5> base{};
        // Enumerate the four non-flex coordinates in base-9.
        for (int other = 0; other < 9 * 9 * 9 * 9; ++other) {
            int q = other;
            for (int k = 0; k < 5; ++k) if (k != j) {
                base[k] = q % 9; q /= 9;
            }
            for (int a = 0; a < 9; ++a) for (int b = 0; b < 9; ++b) {
                if (a == b) continue;
                array<int,5> ua = base, ub = base;
                ua[j] = a; ub[j] = b;
                int ca = code_of(ua), cb = code_of(ub);
                ++pairs;
                int wa = -1, wb = -1, ea = -2, eb = -2;
                bool ok = true;
                for (int w : support) {
                    int va = eval[ca][w], vb = eval[cb][w];
                    if (va >= 0) {
                        if (wa != -1) { ok = false; break; }
                        wa = w; ea = va;
                    }
                    if (vb >= 0) {
                        if (wb != -1) { ok = false; break; }
                        wb = w; eb = vb;
                    }
                }
                if (!ok || wa == -1 || wb == -1 || ea != eb) continue;
                if (in_c[wa] == in_c[wb]) continue;
                cout << "CROSS j " << j << " E " << ea
                     << " word_u " << wa << " word_v " << wb
                     << " u"; for (int k = 0; k < 5; ++k) cout << " " << ua[k];
                cout << " v"; for (int k = 0; k < 5; ++k) cout << " " << ub[k];
                cout << " component_u " << (in_c[wa] ? "C" : "T")
                     << " component_v " << (in_c[wb] ? "C" : "T") << "\n";
                if (++records >= max_records) {
                    cerr << "stopped at record cap after " << pairs << " pairs\n";
                    return 0;
                }
            }
        }
    }
    cerr << "searched " << pairs << " ordered slice pairs; records " << records << "\n";
    return records ? 0 : 1;
}
