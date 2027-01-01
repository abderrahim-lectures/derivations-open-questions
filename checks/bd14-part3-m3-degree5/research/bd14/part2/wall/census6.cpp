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
    getline(in, line);
    int rows = 0;
    while (getline(in, line)) {
        if (line.empty()) continue;
        stringstream ss(line); string ds; ss >> ds;
        if (ds.size() != 5) return 3;
        array<int, 5> d{};
        for (int k = 0; k < 5; ++k) d[k] = ds[k] - '0';
        A.insert(d); ++rows;
    }
    if (rows != 38) return 4;
    for (auto d : vector<array<int, 5>>(A.begin(), A.end())) {
        array<int, 5> inv{};
        for (int k = 0; k < 5; ++k) inv[d[k]] = k;
        A.insert(inv);
    }
    if (A.size() != 42) return 5;
    bool adj[120][120] = {};
    for (int i = 0; i < 120; ++i) for (int k = 0; k < 120; ++k) if (i != k) {
        int inv[5]; for (int r = 0; r < 5; ++r) inv[P[i][r]] = r;
        array<int, 5> d{}; for (int r = 0; r < 5; ++r) d[r] = inv[P[k][r]];
        if (A.count(d)) adj[i][k] = true;
    }
    int delcode[120][5];
    for (int i = 0; i < 120; ++i) for (int j = 0; j < 5; ++j) {
        int rem[4], n = 0;
        for (int r = 0; r < 5; ++r) if (P[i][r] != j) rem[n++] = P[i][r];
        sort(rem, rem + 4);
        int code = 0;
        for (int r = 0; r < 5; ++r) if (P[i][r] != j) {
            int x = lower_bound(rem, rem + 4, P[i][r]) - rem;
            code = code * 4 + x;
        }
        delcode[i][j] = code;
    }
    auto components = [&](const int *S, int n, int *comp) {
        fill(comp, comp + n, -1);
        int nc = 0;
        for (int i = 0; i < n; ++i) if (comp[i] < 0) {
            queue<int> q; q.push(i); comp[i] = nc;
            while (!q.empty()) {
                int u = q.front(); q.pop();
                for (int v = 0; v < n; ++v) if (comp[v] < 0 && adj[S[u]][S[v]]) {
                    comp[v] = nc; q.push(v);
                }
            }
            ++nc;
        }
        return nc;
    };
    auto oldgood = [&](const int *S, int n) {
        int comp[120]; int nc = components(S, n, comp);
        if (nc == 1) return true;
        for (int j = 0; j < 5; ++j) {
            bool ok = true;
            for (int x = 0; x < n && ok; ++x) for (int y = x + 1; y < n; ++y)
                if (delcode[S[x]][j] == delcode[S[y]][j]) { ok = false; break; }
            if (ok) return true;
        }
        return false;
    };
    // If every component is linked through singleton deletion fibers, all
    // component ratios are equal. This uses only the degree-4 theorem and
    // pair relations, with all alpha_s nonzero on the exact support.
    auto extendedgood = [&](const int *S, int n) {
        int comp[120]; int nc = components(S, n, comp);
        if (nc == 1) return true;
        bool link[120][120] = {};
        for (int j = 0; j < 5; ++j) {
            int singletonComponent[256]; // deletion code is base-4, <256
            fill(singletonComponent, singletonComponent + 256, -2);
            for (int i = 0; i < n; ++i) {
                int code = delcode[S[i]][j];
                if (singletonComponent[code] == -2) singletonComponent[code] = comp[i];
                else singletonComponent[code] = -1; // non-singleton fiber
            }
            int first = -1;
            for (int code = 0; code < 256; ++code) if (singletonComponent[code] >= 0) {
                int c = singletonComponent[code];
                if (first < 0) first = c;
                else { link[first][c] = link[c][first] = true; }
            }
        }
        bool seen[120] = {}; queue<int> q; q.push(0); seen[0] = true; int count = 0;
        while (!q.empty()) {
            int u = q.front(); q.pop(); ++count;
            for (int v = 0; v < nc; ++v) if (!seen[v] && link[u][v]) {
                seen[v] = true; q.push(v);
            }
        }
        return count == nc;
    };
    long long total6 = 0, oldbad = 0, extendedbad = 0;
    int U[6], shown = 0;
    ofstream badout("bad6.txt");
    for (int b0 = 0; b0 < 115; ++b0)
        for (int b1 = b0 + 1; b1 < 116; ++b1)
            for (int b2 = b1 + 1; b2 < 117; ++b2)
                for (int b3 = b2 + 1; b3 < 118; ++b3)
                    for (int b4 = b3 + 1; b4 < 119; ++b4)
                        for (int b5 = b4 + 1; b5 < 120; ++b5) {
                            U[0] = b0; U[1] = b1; U[2] = b2; U[3] = b3; U[4] = b4; U[5] = b5;
                            ++total6;
                            if (!oldgood(U, 6)) {
                                ++oldbad;
                                if (!extendedgood(U, 6)) {
                                    ++extendedbad;
                                    for (int i = 0; i < 6; ++i) {
                                        for (int k = 0; k < 5; ++k) badout << P[U[i]][k];
                                        badout << (i == 5 ? '\n' : ' ');
                                    }
                                    if (shown < 20) {
                                        ++shown;
                                        cout << "remaining:";
                                        for (int i = 0; i < 6; ++i) {
                                            for (int k = 0; k < 5; ++k) cout << P[U[i]][k];
                                            cout << (i == 5 ? "\n" : " ");
                                        }
                                    }
                                }
                            }
                        }
    cout << "size-6 supports checked: " << total6 << "\n";
    cout << "uncovered by old criteria: " << oldbad << "\n";
    cout << "uncovered by singleton-fiber component linkage: " << extendedbad << "\n";
    return 0;
}
