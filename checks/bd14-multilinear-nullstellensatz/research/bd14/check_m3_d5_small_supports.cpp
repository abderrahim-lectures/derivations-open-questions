// Exhaustive combinatorial check for degree-5 multilinear polynomials on M_3.
// Builds the symmetric Cayley graph on S_5 whose connection set is the 38
// verified pair-template deltas plus inverses (42 deltas). For every subset S
// of S_5 of size 3 or 4, checks that either G[S] is connected or some deletion
// map D_j (substitute x_j = I) is injective on S.  In either case, for any
// field, a zero-set inclusion Z(f) subseteq Z(g) forces g=lambda f whenever
// supp(f)=S (see results/bd14-multilinear-nullstellensatz.md).  Size 1 and 2
// are handled by support inclusion and the deletion argument respectively.
#include <algorithm>
#include <array>
#include <fstream>
#include <iostream>
#include <queue>
#include <set>
#include <sstream>
#include <string>
#include <vector>
using namespace std;

int main(int argc, char **argv) {
    const char *tsv = (argc > 1) ? argv[1] : "research/bd14/templates_m3_d5.tsv";
    vector<array<int, 5>> P;
    array<int, 5> a = {0, 1, 2, 3, 4};
    do { P.push_back(a); } while (next_permutation(a.begin(), a.end()));
    if (P.size() != 120) return 2;

    set<array<int, 5>> A;
    ifstream in(tsv);
    string line;
    getline(in, line); // header
    int rows = 0;
    while (getline(in, line)) {
        if (line.empty()) continue;
        stringstream ss(line);
        string ds;
        ss >> ds;
        if (ds.size() != 5) return 3;
        array<int, 5> d{};
        for (int k = 0; k < 5; ++k) d[k] = ds[k] - '0';
        A.insert(d);
        ++rows;
    }
    if (rows != 38) { cerr << "expected 38 template rows, got " << rows << "\n"; return 4; }
    for (auto d : vector<array<int, 5>>(A.begin(), A.end())) {
        array<int, 5> inv{};
        for (int k = 0; k < 5; ++k) inv[d[k]] = k;
        A.insert(inv);
    }
    if (A.size() != 42) { cerr << "expected 42 symmetric deltas, got " << A.size() << "\n"; return 5; }

    bool adj[120][120] = {};
    for (int i = 0; i < 120; ++i) for (int k = 0; k < 120; ++k) if (i != k) {
        int inv[5];
        for (int r = 0; r < 5; ++r) inv[P[i][r]] = r;
        array<int, 5> d{};
        for (int r = 0; r < 5; ++r) d[r] = inv[P[k][r]];
        if (A.count(d)) adj[i][k] = true;
    }

    int delcode[120][5];
    for (int i = 0; i < 120; ++i) for (int j = 0; j < 5; ++j) {
        int code = 0;
        for (int r = 0; r < 5; ++r) {
            int x = P[i][r];
            if (x == j) continue;
            code = code * 5 + x;
        }
        delcode[i][j] = code;
    }

    auto good = [&](const int *S, int n) -> bool {
        bool seen[120] = {};
        queue<int> q;
        q.push(S[0]); seen[S[0]] = true; int cnt = 0;
        while (!q.empty()) {
            int u = q.front(); q.pop(); ++cnt;
            for (int i = 0; i < n; ++i) {
                int v = S[i];
                if (!seen[v] && adj[u][v]) { seen[v] = true; q.push(v); }
            }
        }
        if (cnt == n) return true; // connected pair graph
        for (int j = 0; j < 5; ++j) { // some D_j injective on S
            bool ok = true;
            for (int x = 0; x < n && ok; ++x)
                for (int y = x + 1; y < n; ++y)
                    if (delcode[S[x]][j] == delcode[S[y]][j]) { ok = false; break; }
            if (ok) return true;
        }
        return false;
    };

    long long total3 = 0, bad3 = 0, total4 = 0, bad4 = 0;
    int S[4];
    for (int a0 = 0; a0 < 120; ++a0)
        for (int a1 = a0 + 1; a1 < 120; ++a1)
            for (int a2 = a1 + 1; a2 < 120; ++a2) {
                S[0] = a0; S[1] = a1; S[2] = a2;
                ++total3; if (!good(S, 3)) ++bad3;
            }
    for (int a0 = 0; a0 < 120; ++a0)
        for (int a1 = a0 + 1; a1 < 120; ++a1)
            for (int a2 = a1 + 1; a2 < 120; ++a2)
                for (int a3 = a2 + 1; a3 < 120; ++a3) {
                    S[0] = a0; S[1] = a1; S[2] = a2; S[3] = a3;
                    ++total4; if (!good(S, 4)) ++bad4;
                }
    cout << "M3 degree-5 small-support combinatorial check\n";
    cout << "symmetric delta set size: " << A.size() << "\n";
    cout << "size-3 supports checked: " << total3 << ", uncovered: " << bad3 << "\n";
    cout << "size-4 supports checked: " << total4 << ", uncovered: " << bad4 << "\n";
    if (bad3 || bad4) return 1;
    // The already-proved size 1-4 cases are unconditional.  Count the first
    // support size where this sufficient criterion leaves cases uncovered.
    long long total5 = 0, uncovered5 = 0;
    int U[5], shown = 0;
    for (int b0 = 0; b0 < 116; ++b0)
        for (int b1 = b0 + 1; b1 < 117; ++b1)
            for (int b2 = b1 + 1; b2 < 118; ++b2)
                for (int b3 = b2 + 1; b3 < 119; ++b3)
                    for (int b4 = b3 + 1; b4 < 120; ++b4) {
                        U[0] = b0; U[1] = b1; U[2] = b2; U[3] = b3; U[4] = b4;
                        ++total5;
                        if (!good(U, 5)) {
                            ++uncovered5;
                            if (shown < 5) {
                                ++shown;
                                cout << "uncovered size-5 example:";
                                for (int i = 0; i < 5; ++i) {
                                    for (int k = 0; k < 5; ++k) cout << P[U[i]][k];
                                    cout << (i == 4 ? "\n" : " ");
                                }
                            }
                        }
                    }
    cout << "size-5 supports checked: " << total5 << ", uncovered by these two criteria: " << uncovered5 << "\n";
    cout << "every support of size 3 or 4 is graph-connected or has an injective D_j\n";
    cout << "ALL SMALL-SUPPORT CHECKS PASSED (size 5 is the documented wall)\n";
    return 0;
}
