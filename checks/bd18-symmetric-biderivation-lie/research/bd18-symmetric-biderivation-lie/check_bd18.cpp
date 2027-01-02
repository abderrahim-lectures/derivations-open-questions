// Exact modular linear algebra for BD-18:
// computes dim Der(L) and the dimension of the space of symmetric
// biderivations L x L -> L for finite-dimensional Lie algebras over F_p.
// All arithmetic is exact over F_p; no floating point and no randomness.
#include <bits/stdc++.h>
using namespace std;

int P;

int modinv(int a) {
    a %= P; if (a < 0) a += P;
    for (int x = 1; x < P; ++x) if ((a * x) % P == 1) return x;
    return 0;
}

struct Alg {
    int n;
    vector<vector<vector<pair<int,int>>>> f; // [i][j] = (k, coeff) of [e_i,e_j]
    Alg(int n = 0) : n(n), f(n, vector<vector<pair<int,int>>>(n)) {}
};

vector<vector<int>> matmul(const vector<vector<int>>& A, const vector<vector<int>>& B) {
    int r = A.size(), c = B[0].size(), m = B.size();
    vector<vector<int>> C(r, vector<int>(c, 0));
    for (int i = 0; i < r; ++i)
        for (int t = 0; t < m; ++t) if (A[i][t])
            for (int j = 0; j < c; ++j)
                C[i][j] = (C[i][j] + A[i][t] * B[t][j]) % P;
    return C;
}

// Builds structure constants from matrix generators; if extra != nullptr,
// the generators are taken modulo the span of *extra (used for psl_n).
Alg from_basis(const vector<vector<vector<int>>>& basis,
               const vector<vector<int>>* extra = nullptr) {
    int n = basis.size();
    int d = basis[0].size(), e = basis[0][0].size();
    int M = d * e;
    int nc = n + (extra ? 1 : 0);
    vector<vector<int>> aug(M, vector<int>(nc + M, 0));
    auto fillcol = [&](int c, const vector<vector<int>>& mat) {
        int r = 0;
        for (int i = 0; i < d; ++i)
            for (int j = 0; j < e; ++j)
                aug[r++][c] = ((mat[i][j] % P) + P) % P;
    };
    for (int c = 0; c < n; ++c) fillcol(c, basis[c]);
    if (extra) fillcol(n, *extra);
    for (int r = 0; r < M; ++r) aug[r][nc + r] = 1;
    int rr = 0;
    for (int col = 0; col < nc; ++col) {
        int piv = -1;
        for (int i = rr; i < M; ++i) if (aug[i][col] % P) { piv = i; break; }
        if (piv < 0) { cerr << "dependent generators\n"; exit(1); }
        swap(aug[rr], aug[piv]);
        int inv = modinv(aug[rr][col]);
        for (int j = 0; j < nc + M; ++j) aug[rr][j] = (aug[rr][j] * inv) % P;
        for (int i = 0; i < M; ++i) if (i != rr && aug[i][col] % P) {
            int fac = aug[i][col] % P;
            for (int j = 0; j < nc + M; ++j) {
                aug[i][j] = (aug[i][j] - fac * aug[rr][j]) % P;
                if (aug[i][j] < 0) aug[i][j] += P;
            }
        }
        rr++;
    }
    auto coord = [&](const vector<vector<int>>& C) {
        vector<int> rhs(M);
        int idx = 0;
        for (int i = 0; i < d; ++i)
            for (int j = 0; j < e; ++j)
                rhs[idx++] = ((C[i][j] % P) + P) % P;
        vector<int> x(nc, 0);
        for (int i = 0; i < nc; ++i) {
            long long s = 0;
            for (int r = 0; r < M; ++r) s += 1LL * aug[i][nc + r] * rhs[r];
            x[i] = s % P;
        }
        return x;
    };
    Alg A(n);
    for (int i = 0; i < n; ++i) for (int j = 0; j < n; ++j) {
        auto X = matmul(basis[i], basis[j]);
        auto Y = matmul(basis[j], basis[i]);
        vector<vector<int>> C(d, vector<int>(e, 0));
        for (int a = 0; a < d; ++a)
            for (int b = 0; b < e; ++b)
                C[a][b] = ((X[a][b] - Y[a][b]) % P + P) % P;
        auto cs = coord(C);
        for (int k = 0; k < n; ++k) if (cs[k] % P) A.f[i][j].push_back({k, cs[k] % P});
    }
    return A;
}

Alg make_sl(int n) {
    vector<vector<vector<int>>> basis;
    for (int i = 0; i < n; ++i) for (int j = 0; j < n; ++j) if (i != j) {
        vector<vector<int>> M(n, vector<int>(n, 0)); M[i][j] = 1; basis.push_back(M);
    }
    for (int i = 0; i + 1 < n; ++i) {
        vector<vector<int>> M(n, vector<int>(n, 0));
        M[i][i] = 1; M[i+1][i+1] = P - 1; basis.push_back(M);
    }
    return from_basis(basis);
}

Alg make_psl(int n) { // valid when P divides n
    vector<vector<vector<int>>> basis;
    for (int i = 0; i < n; ++i) for (int j = 0; j < n; ++j) if (i != j) {
        vector<vector<int>> M(n, vector<int>(n, 0)); M[i][j] = 1; basis.push_back(M);
    }
    for (int k = 0; k < n - 2; ++k) {
        vector<vector<int>> M(n, vector<int>(n, 0));
        M[k][k] = 1; M[k+1][k+1] = P - 1; basis.push_back(M);
    }
    vector<vector<int>> I(n, vector<int>(n, 0));
    for (int i = 0; i < n; ++i) I[i][i] = 1;
    return from_basis(basis, &I);
}

Alg make_so(int n) {
    vector<vector<vector<int>>> basis;
    for (int i = 0; i < n; ++i) for (int j = i + 1; j < n; ++j) {
        vector<vector<int>> M(n, vector<int>(n, 0));
        M[i][j] = 1; M[j][i] = P - 1; basis.push_back(M);
    }
    return from_basis(basis);
}

Alg make_sp(int r) { // sp_{2r}
    int n = 2 * r;
    vector<vector<vector<int>>> basis;
    for (int i = 0; i < r; ++i) {
        vector<vector<int>> M(n, vector<int>(n, 0));
        M[i][i] = 1; M[r+i][r+i] = P - 1; basis.push_back(M);
    }
    for (int i = 0; i < r; ++i) for (int j = 0; j < r; ++j) if (i != j) {
        vector<vector<int>> M(n, vector<int>(n, 0));
        M[i][j] = 1; M[r+j][r+i] = P - 1; basis.push_back(M);
    }
    for (int i = 0; i < r; ++i) for (int j = i; j < r; ++j) {
        vector<vector<int>> M(n, vector<int>(n, 0));
        M[i][r+j] = 1; if (i != j) M[j][r+i] = 1; basis.push_back(M);
    }
    for (int i = 0; i < r; ++i) for (int j = i; j < r; ++j) {
        vector<vector<int>> M(n, vector<int>(n, 0));
        M[r+i][j] = 1; if (i != j) M[r+j][i] = 1; basis.push_back(M);
    }
    return from_basis(basis);
}

// Truncated Witt algebra W(n;m): derivations of F_p[x_1,...,x_n]/(x_i^{p^m})
Alg make_W(int n, int m) {
    int q = 1; for (int i = 0; i < m; ++i) q *= P;
    vector<vector<int>> alphas;
    vector<int> cur(n, 0);
    function<void(int)> gen = [&](int pos) {
        if (pos == n) { alphas.push_back(cur); return; }
        for (int v = 0; v < q; ++v) { cur[pos] = v; gen(pos + 1); }
    };
    gen(0);
    int A = alphas.size(), nn = n * A;
    auto idx = [&](const vector<int>& a, int i) {
        long long id = 0;
        for (int k = 0; k < n; ++k) id = id * q + a[k];
        return (int)id * n + i;
    };
    Alg res(nn);
    for (int e1 = 0; e1 < A; ++e1) for (int i = 0; i < n; ++i) {
        auto a = alphas[e1]; int I = e1 * n + i;
        for (int e2 = 0; e2 < A; ++e2) for (int j = 0; j < n; ++j) {
            auto b = alphas[e2]; int J = e2 * n + j;
            auto addterm = [&](int coeff, vector<int> ex, int di, int sign) {
                int c = ((coeff % P) + P) % P;
                if (!c) return;
                if (sign < 0) c = (P - c) % P;
                for (int k = 0; k < n; ++k) if (ex[k] >= q) return;
                int K = idx(ex, di);
                res.f[I][J].push_back({K, c});
            };
            if (b[i] % P) {
                vector<int> ex = a;
                for (int k = 0; k < n; ++k) ex[k] += b[k];
                ex[i] -= 1;
                addterm(b[i], ex, j, 1);
            }
            if (a[j] % P) {
                vector<int> ex = a;
                for (int k = 0; k < n; ++k) ex[k] += b[k];
                ex[j] -= 1;
                addterm(a[j], ex, i, -1);
            }
        }
    }
    for (int i = 0; i < nn; ++i) for (int j = 0; j < nn; ++j) {
        // merge equal output indices and remove zero coefficients
        vector<int> acc(nn, 0);
        for (auto [k, c] : res.f[i][j]) acc[k] = (acc[k] + c) % P;
        res.f[i][j].clear();
        for (int k = 0; k < nn; ++k) if (acc[k]) res.f[i][j].push_back({k, acc[k]});
    }
    return res;
}

// sl_2 tensor F_p[t]/(t^N), basis e_i tensor t^r with index i*N+r.
Alg make_sl2_trunc(int N) {
    int n = 3 * N;
    Alg A(n);
    int f[3][3][3] = {};
    f[0][1][2] = 1; f[1][0][2] = P - 1;
    f[2][0][0] = 2 % P; f[0][2][0] = (P - 2 % P) % P;
    f[2][1][1] = (P - 2 % P) % P; f[1][2][1] = 2 % P;
    for (int i = 0; i < 3; ++i) for (int r = 0; r < N; ++r)
        for (int j = 0; j < 3; ++j) for (int s = 0; s < N; ++s) {
            if (r + s >= N) continue;
            int I = i * N + r, J = j * N + s;
            for (int k = 0; k < 3; ++k) if (f[i][j][k] % P)
                A.f[I][J].push_back({k * N + r + s, f[i][j][k] % P});
        }
    return A;
}

void check_lie_axioms(const Alg& A) {
    int n = A.n;
    vector<vector<int>> mat(n, vector<int>(n * n, 0));
    for (int i = 0; i < n; ++i) for (int j = 0; j < n; ++j)
        for (auto [k, c] : A.f[i][j]) mat[k][i * n + j] = (mat[k][i * n + j] + c) % P;
    auto get = [&](int i, int j, int k) { // coefficient of e_k in [e_i,e_j]
        int v = 0;
        for (auto [kk, c] : A.f[i][j]) if (kk == k) v = (v + c) % P;
        return v;
    };
    for (int i = 0; i < n; ++i) for (int j = 0; j < n; ++j)
        for (int k = 0; k < n; ++k) {
            int a = get(i, j, k), b = get(j, i, k);
            if ((a + b) % P != 0) { cerr << "antisymmetry failed\n"; exit(1); }
        }
    for (int i = 0; i < n; ++i) for (int j = 0; j < n; ++j)
        for (int l = 0; l < n; ++l) {
            vector<int> sum(n, 0);
            for (int k = 0; k < n; ++k) {
                int c1 = get(i, j, k), c2 = get(j, l, k), c3 = get(l, i, k);
                if (c1) for (auto [m, c] : A.f[k][l]) sum[m] = (sum[m] + c1 * c) % P;
                if (c2) for (auto [m, c] : A.f[k][i]) sum[m] = (sum[m] + c2 * c) % P;
                if (c3) for (auto [m, c] : A.f[k][j]) sum[m] = (sum[m] + c3 * c) % P;
            }
            for (int m = 0; m < n; ++m) if (sum[m] % P) { cerr << "Jacobi failed\n"; exit(1); }
        }
}

pair<int, vector<vector<unsigned char>>> rref_and_null(vector<vector<unsigned char>> A) {
    int m = A.size();
    if (!m) return {0, {}};
    int n = A[0].size();
    int rank = 0;
    vector<int> pivcol;
    for (int col = 0; col < n && rank < m; ++col) {
        int piv = -1;
        for (int i = rank; i < m; ++i) if (A[i][col]) { piv = i; break; }
        if (piv < 0) continue;
        swap(A[rank], A[piv]);
        int inv = modinv(A[rank][col]);
        if (inv != 1) for (int j = col; j < n; ++j) A[rank][j] = (A[rank][j] * inv) % P;
        for (int i = rank + 1; i < m; ++i) if (A[i][col]) {
            int fac = A[i][col];
            for (int j = col; j < n; ++j) {
                int v = A[i][j] - fac * A[rank][j] % P;
                if (v < 0) v += P;
                A[i][j] = v;
            }
        }
        pivcol.push_back(col);
        rank++;
    }
    for (int r = rank - 1; r >= 0; --r) {
        int pc = pivcol[r];
        for (int i = 0; i < r; ++i) if (A[i][pc]) {
            int fac = A[i][pc];
            for (int j = pc; j < n; ++j) {
                int v = A[i][j] - fac * A[r][j] % P;
                if (v < 0) v += P;
                A[i][j] = v;
            }
        }
    }
    vector<bool> ispiv(n, false);
    for (int c : pivcol) ispiv[c] = true;
    vector<vector<unsigned char>> nullbasis;
    for (int fc = 0; fc < n; ++fc) if (!ispiv[fc]) {
        vector<unsigned char> v(n, 0);
        v[fc] = 1;
        for (int r = 0; r < rank; ++r) {
            int pc = pivcol[r], s = 0;
            for (int j = pc + 1; j < n; ++j)
                if (A[r][j] && v[j]) s = (s + (int)A[r][j] * v[j]) % P;
            v[pc] = (P - s) % P;
        }
        nullbasis.push_back(v);
    }
    return {rank, nullbasis};
}

vector<vector<unsigned char>> derivation_rows(const Alg& A) {
    int n = A.n, N = n * n;
    vector<vector<unsigned char>> rows;
    for (int x = 0; x < n; ++x) for (int y = 0; y < n; ++y)
        for (int out = 0; out < n; ++out) {
            vector<unsigned char> row(N, 0);
            bool nz = false;
            for (auto [s, c] : A.f[x][y]) {
                int vi = out * n + s, v = row[vi] + c;
                if (v >= P) v -= P;
                row[vi] = v; if (v) nz = true;
            }
            for (int i = 0; i < n; ++i)
                for (auto [k, c] : A.f[i][y]) if (k == out) {
                    int vi = i * n + x, v = row[vi] - c;
                    if (v < 0) v += P;
                    row[vi] = v; if (v) nz = true;
                }
            for (int i = 0; i < n; ++i)
                for (auto [k, c] : A.f[x][i]) if (k == out) {
                    int vi = i * n + y, v = row[vi] - c;
                    if (v < 0) v += P;
                    row[vi] = v; if (v) nz = true;
                }
            if (nz) rows.push_back(move(row));
        }
    return rows;
}

int symmetric_biderivation_dim(const Alg& A, int& derdim) {
    int n = A.n;
    auto rr = rref_and_null(derivation_rows(A));
    derdim = rr.second.size();
    int d = derdim;
    // A symmetric biderivation is the same as a symmetric bilinear B with
    // y -> B(x,y) a derivation for every x. Write B(x,y)=sum_a phi_a(x) D_a(y),
    // where D_a is a basis of Der(A). Variables phi_a(e_j), size d*n.
    int Nvar = d * n;
    if (Nvar == 0) return 0;
    vector<vector<unsigned char>> rows;
    for (int i = 0; i < n; ++i) for (int j = i + 1; j < n; ++j)
        for (int out = 0; out < n; ++out) {
            vector<unsigned char> row(Nvar, 0);
            bool nz = false;
            for (int a = 0; a < d; ++a) {
                int val = rr.second[a][out * n + j];
                if (val) {
                    int vi = a * n + i, v = row[vi] + val;
                    if (v >= P) v -= P;
                    row[vi] = v; if (v) nz = true;
                }
                val = rr.second[a][out * n + i];
                if (val) {
                    int vi = a * n + j, v = row[vi] - val;
                    if (v < 0) v += P;
                    row[vi] = v; if (v) nz = true;
                }
            }
            if (nz) rows.push_back(move(row));
        }
    auto res = rref_and_null(rows);
    return Nvar - res.first;
}

void run(const string& name, const Alg& A) {
    check_lie_axioms(A);
    int dd = 0;
    int bd = symmetric_biderivation_dim(A, dd);
    cout << name << " | dim=" << A.n << " | dim Der=" << dd
         << " | dim SymBiDer=" << bd << "\n";
    if (bd != 0) { cerr << "NONZERO symmetric biderivation found for " << name << "\n"; exit(1); }
}

int main() {
    cout << "BD-18 finite-field exact checks\n";
    cout << "Format: algebra | dim | dim Der | dim SymBiDer (all dimensions over F_p)\n";
    struct Spec { string name, type; int n, m, p; };
    vector<Spec> specs = {
        {"sl_2(F_3)", "sl", 2, 0, 3},
        {"sl_2(F_5)", "sl", 2, 0, 5},
        {"sl_2(F_7)", "sl", 2, 0, 7},
        {"sl_4(F_3)", "sl", 4, 0, 3},
        {"sl_4(F_5)", "sl", 4, 0, 5},
        {"sp_4(F_3)", "sp", 2, 0, 3},
        {"sp_4(F_5)", "sp", 2, 0, 5},
        {"sp_6(F_3)", "sp", 3, 0, 3},
        {"so_5(F_3)", "so", 5, 0, 3},
        {"so_6(F_3)", "so", 6, 0, 3},
        {"so_7(F_3)", "so", 7, 0, 3},
        {"psl_3(F_3)", "psl", 3, 0, 3},
        {"psl_5(F_5)", "psl", 5, 0, 5},
        {"W(1;1)_F_3", "W", 1, 1, 3},
        {"W(1;1)_F_5", "W", 1, 1, 5},
        {"W(1;1)_F_7", "W", 1, 1, 7},
        {"W(1;2)_F_3", "W", 1, 2, 3},
        {"W(2;1)_F_3", "W", 2, 1, 3},
        {"sl_2 tensor F_3[t]/(t^2)", "cur", 2, 0, 3},
        {"sl_2 tensor F_3[t]/(t^3)", "cur", 3, 0, 3},
        {"sl_2 tensor F_5[t]/(t^2)", "cur", 2, 0, 5},
        {"sl_2 tensor F_5[t]/(t^3)", "cur", 3, 0, 5},
        {"sl_2 tensor F_5[t]/(t^4)", "cur", 4, 0, 5}
    };
    for (auto &s : specs) {
        P = s.p;
        Alg A;
        if (s.type == "sl") A = make_sl(s.n);
        else if (s.type == "psl") A = make_psl(s.n);
        else if (s.type == "sp") A = make_sp(s.n);
        else if (s.type == "so") A = make_so(s.n);
        else if (s.type == "W") A = make_W(s.n, s.m);
        else if (s.type == "cur") A = make_sl2_trunc(s.n);
        run(s.name, A);
    }
    cout << "ALL BD-18 FINITE CHECKS PASSED\n";
    return 0;
}
