// Exact computation of dim Z = dim span{u tensor v : uv = 0},
// dim J = dim span{u tensor v : uv = vu = 0}, and dim K = dim(ker mu cap ker mu^op)
// for a finite-dimensional associative algebra over F_p (p = 2 or 3).
// Input file: n, then n^2 rows of n structure constants mult[i][j][k] in basis e_0..e_{n-1}.
// Output: one line "dimZ dimJ dimK".
#include <bits/stdc++.h>
using namespace std;

int P, N;
vector<vector<vector<int>>> mult;

vector<vector<int>> nullspace(vector<vector<int>> A, int n) {
    int m = (int)A.size();
    vector<int> pivots;
    int rk = 0;
    for (int c = 0; c < n; c++) {
        int piv = -1;
        for (int i = rk; i < m; i++) if (A[i][c] % P) { piv = i; break; }
        if (piv < 0) continue;
        swap(A[rk], A[piv]);
        int inv = 1;
        while ((A[rk][c] * inv) % P != 1) inv++;
        for (int j = 0; j < n; j++) A[rk][j] = A[rk][j] * inv % P;
        for (int i = 0; i < m; i++) if (i != rk && A[i][c] % P) {
            int f = A[i][c];
            for (int j = 0; j < n; j++) {
                A[i][j] = (A[i][j] - f * A[rk][j]) % P;
                if (A[i][j] < 0) A[i][j] += P;
            }
        }
        pivots.push_back(c);
        rk++;
        if (rk == m) break;
    }
    vector<int> ispiv(n, 0);
    for (int c : pivots) ispiv[c] = 1;
    vector<vector<int>> basis;
    for (int f = 0; f < n; f++) if (!ispiv[f]) {
        vector<int> v(n, 0);
        v[f] = 1;
        for (int i = 0; i < rk; i++) {
            int c = pivots[i];
            v[c] = (P - A[i][f]) % P;
        }
        basis.push_back(v);
    }
    return basis;
}

struct Basis {
    int L;
    vector<vector<int>> rows;
    vector<int> piv;
    explicit Basis(int L) : L(L) {}
    bool add(vector<int> v) {
        for (size_t i = 0; i < rows.size(); i++) {
            int c = piv[i];
            if (v[c] % P) {
                int f = v[c];
                const vector<int>& r = rows[i];
                for (int j = 0; j < L; j++) {
                    v[j] = (v[j] - f * r[j]) % P;
                    if (v[j] < 0) v[j] += P;
                }
            }
        }
        int c = -1;
        for (int j = 0; j < L; j++) if (v[j] % P) { c = j; break; }
        if (c < 0) return false;
        int inv = 1;
        while ((v[c] * inv) % P != 1) inv++;
        for (int j = 0; j < L; j++) v[j] = v[j] * inv % P;
        rows.push_back(v);
        piv.push_back(c);
        return true;
    }
    int dim() const { return (int)rows.size(); }
};

int main(int argc, char** argv) {
    if (argc < 3) { cerr << "usage: analyze p table-file\n"; return 1; }
    P = atoi(argv[1]);
    ifstream in(argv[2]);
    in >> N;
    mult.assign(N, vector<vector<int>>(N, vector<int>(N, 0)));
    for (int i = 0; i < N; i++)
        for (int j = 0; j < N; j++)
            for (int k = 0; k < N; k++) in >> mult[i][j][k];

    int n = N;
    vector<vector<int>> mu(n, vector<int>(n * n, 0)), muop(n, vector<int>(n * n, 0));
    for (int i = 0; i < n; i++) for (int j = 0; j < n; j++) for (int k = 0; k < n; k++) {
        int c = mult[i][j][k] % P;
        if (c) {
            mu[k][i * n + j] = (mu[k][i * n + j] + c) % P;
            muop[k][j * n + i] = (muop[k][j * n + i] + c) % P;
        }
    }
    vector<vector<int>> stacked = mu;
    stacked.insert(stacked.end(), muop.begin(), muop.end());
    int dimK = (int)nullspace(stacked, n * n).size();

    long long total = 1;
    for (int i = 0; i < n; i++) total *= P;
    Basis BZ(n * n), BJ(n * n);
    vector<int> u(n);
    for (long long code = 1; code < total; code++) {
        long long t = code;
        for (int i = 0; i < n; i++) { u[i] = (int)(t % P); t /= P; }
        vector<vector<int>> rows1(n, vector<int>(n, 0)), rows2(n, vector<int>(n, 0));
        for (int k = 0; k < n; k++) for (int j = 0; j < n; j++) {
            long long s1 = 0, s2 = 0;
            for (int i = 0; i < n; i++) if (u[i]) {
                s1 += (long long)u[i] * mult[i][j][k];
                s2 += (long long)u[i] * mult[j][i][k];
            }
            rows1[k][j] = (int)(s1 % P);
            rows2[k][j] = (int)(s2 % P);
        }
        for (const auto& vv : nullspace(rows1, n)) {
            vector<int> ten(n * n);
            for (int i = 0; i < n; i++) for (int j = 0; j < n; j++) ten[i * n + j] = u[i] * vv[j] % P;
            BZ.add(ten);
        }
        rows1.insert(rows1.end(), rows2.begin(), rows2.end());
        for (const auto& vv : nullspace(rows1, n)) {
            vector<int> ten(n * n);
            for (int i = 0; i < n; i++) for (int j = 0; j < n; j++) ten[i * n + j] = u[i] * vv[j] % P;
            BJ.add(ten);
        }
    }
    cout << BZ.dim() << " " << BJ.dim() << " " << dimK << endl;
    return 0;
}
