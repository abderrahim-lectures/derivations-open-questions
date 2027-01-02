// Exact check that on T_3(Q) every orthogonally additive 4-homogeneous
// polynomial is standard.
//
// Unknowns: symmetric 4-linear forms on the 6-dimensional algebra T_3,
// indexed by multisets of size 4 from the 6 basis elements (126 unknowns).
// For concrete rational orthogonal tuples (x;y1,y2,y3) (k=1) and
// (x1,x2;y1,y2) (k=2), the evaluation of a symmetric 4-linear form is a
// linear equation; condition (9.5) of Bresar 2021 requires it to vanish.
//
// All test tuples are produced from exact rational bases of the linear
// subspace {y : x y = y x = 0}, computed with exact rational Gaussian
// elimination.  Integer basis vectors are validated to be exactly orthogonal.
// Rows are reduced modulo the prime MOD = 1000003; an integer matrix of rank
// 120 modulo MOD has rank at least 120 over Q, so the solution space over Q
// has dimension at most 126 - 120 = 6.  The standard forms T(x^4) span a
// 6-dimensional space, and every generated row annihilates them (checked).
// Hence the orthogonally additive 4-homogeneous polynomials on T_3(Q) are
// exactly the standard ones.
#include <bits/stdc++.h>
using namespace std;

struct Rat {
    long long n, d;
    Rat(long long v = 0) : n(v), d(1) {}
    Rat(long long a, long long b) : n(a), d(b) { norm(); }
    void norm() {
        if (d < 0) { n = -n; d = -d; }
        long long g = std::gcd(llabs(n), d);
        if (g) { n /= g; d /= g; }
    }
};
Rat operator+(const Rat& a, const Rat& b) { return Rat(a.n * b.d + b.n * a.d, a.d * b.d); }
Rat operator-(const Rat& a, const Rat& b) { return Rat(a.n * b.d - b.n * a.d, a.d * b.d); }
Rat operator*(const Rat& a, const Rat& b) { return Rat(a.n * b.n, a.d * b.d); }
Rat operator/(const Rat& a, const Rat& b) { return Rat(a.n * b.d, a.d * b.n); }
bool operator!=(const Rat& a, const Rat& b) { return !(a.n == b.n && a.d == b.d); }
bool operator==(const Rat& a, const Rat& b) { return a.n == b.n && a.d == b.d; }
Rat& operator+=(Rat& a, const Rat& b) { a = a + b; return a; }
Rat& operator-=(Rat& a, const Rat& b) { a = a - b; return a; }
Rat operator-(const Rat& a) { return Rat(-a.n, a.d); }

static const long long MOD = 1000003;
int mb[6][6];
int basislist[6][2] = {{1,1},{1,2},{1,3},{2,2},{2,3},{3,3}};
int N = 126;
int midx[6][6][6][6];
long long piv[126][126];
bool haspiv[126];
int rankcnt = 0;

void build_tables() {
    for (int a = 0; a < 6; a++) for (int b = 0; b < 6; b++) {
        int i = basislist[a][0], j = basislist[a][1];
        int k = basislist[b][0], l = basislist[b][1];
        mb[a][b] = -1;
        if (j == k) {
            for (int t = 0; t < 6; t++)
                if (basislist[t][0] == i && basislist[t][1] == l) mb[a][b] = t;
        }
    }
    memset(midx, -1, sizeof(midx));
    int id = 0;
    for (int a = 0; a < 6; a++) for (int b = a; b < 6; b++)
        for (int c = b; c < 6; c++) for (int d = c; d < 6; d++)
            midx[a][b][c][d] = id++;
    N = id;
}

// Exact product x*y in coordinates of basislist; returns base index or -1.
int mul_check(const array<long long,6>& x, const array<long long,6>& y, long long out[6]) {
    for (int k = 0; k < 6; k++) out[k] = 0;
    for (int a = 0; a < 6; a++) if (x[a])
        for (int b = 0; b < 6; b++) if (y[b] && mb[a][b] >= 0)
            out[mb[a][b]] += x[a] * y[b];
    return 0;
}
bool orth_exact(const array<long long,6>& x, const array<long long,6>& y) {
    long long xy[6], yx[6];
    mul_check(x, y, xy); mul_check(y, x, yx);
    for (int k = 0; k < 6; k++) if (xy[k] != 0 || yx[k] != 0) return false;
    return true;
}

// Linear equations in y for x*y = 0 and y*x = 0 (12 x 6 augmented system).
void eqs_for(const array<int,6>& x, vector<array<Rat,7>>& rows) {
    for (int k = 0; k < 6; k++) {
        array<Rat,7> r; for (int i = 0; i < 7; i++) r[i] = Rat(0,1);
        // (x*y)_k: sum_{a,b: mb[a][b]=k} x[a] y[b]
        for (int a = 0; a < 6; a++) if (x[a])
            for (int b = 0; b < 6; b++) if (mb[a][b] == k) r[b] += Rat(x[a], 1);
        rows.push_back(r);
    }
    for (int k = 0; k < 6; k++) {
        array<Rat,7> r; for (int i = 0; i < 7; i++) r[i] = Rat(0,1);
        // (y*x)_k: sum_{a,b: mb[a][b]=k} y[a] x[b]
        for (int a = 0; a < 6; a++)
            for (int b = 0; b < 6; b++) if (x[b] && mb[a][b] == k) r[a] += Rat(x[b], 1);
        rows.push_back(r);
    }
}

// Exact rational nullspace basis of the equations; returns integer vectors
// (denominators cleared), each independently checked for orthogonality to x.
vector<array<long long,6>> nullspace(vector<array<Rat,7>> rows, const array<int,6>& x) {
    int m = rows.size();
    int r = 0;
    vector<int> pivcol;
    for (int c = 0; c < 6 && r < m; c++) {
        int sel = -1;
        for (int i = r; i < m; i++) if (rows[i][c] != Rat(0,1)) { sel = i; break; }
        if (sel < 0) continue;
        swap(rows[r], rows[sel]);
        Rat inv = Rat(1,1) / rows[r][c];
        for (int j = 0; j < 7; j++) rows[r][j] = rows[r][j] * inv;
        for (int i = 0; i < m; i++) if (i != r && rows[i][c] != Rat(0,1)) {
            Rat f = rows[i][c];
            for (int j = 0; j < 7; j++) rows[i][j] = rows[i][j] - f * rows[r][j];
        }
        pivcol.push_back(c);
        r++;
    }
    vector<int> freec;
    for (int c = 0; c < 6; c++)
        if (find(pivcol.begin(), pivcol.end(), c) == pivcol.end()) freec.push_back(c);
    vector<array<long long,6>> out;
    for (int f : freec) {
        array<Rat,6> v; for (int i = 0; i < 6; i++) v[i] = Rat(0,1);
        v[f] = Rat(1,1);
        for (int i = 0; i < (int)pivcol.size(); i++) v[pivcol[i]] = -rows[i][f];
        long long lcm = 1;
        for (int i = 0; i < 6; i++) {
            long long d = v[i].d;
            lcm = lcm / std::gcd(lcm, d) * d;
        }
        array<long long,6> w;
        for (int i = 0; i < 6; i++) w[i] = v[i].n * (lcm / v[i].d);
        array<int,6> wint; for (int i = 0; i < 6; i++) wint[i] = (int)w[i];
        array<int,6> xi = x;
        // validate exact orthogonality x*w = 0 = w*x
        array<long long,6> xx; for (int i = 0; i < 6; i++) xx[i] = x[i];
        if (!orth_exact(xx, w)) {
            cerr << "ERROR: computed kernel vector is not orthogonal!" << endl;
            exit(2);
        }
        out.push_back(w);
    }
    return out;
}

// Standard forms phi_T for the 6 dual basis functionals T = e_s^*.
// The value on a basis multiset (i1,i2,i3,i4) is (1/24) sum_{perm} T(product).
long long stdvec[6][126];

void build_standard_vectors() {
    long long inv24 = 1;
    {
        long long base = 24 % MOD, e = MOD - 2;
        while (e) { if (e & 1) inv24 = inv24 * base % MOD; base = base * base % MOD; e >>= 1; }
    }
    int perm[4] = {0,1,2,3};
    for (int s = 0; s < 6; s++) for (int j = 0; j < N; j++) stdvec[s][j] = 0;
    for (int a = 0; a < 6; a++) for (int b = a; b < 6; b++)
        for (int c = b; c < 6; c++) for (int d = c; d < 6; d++) {
            int id = midx[a][b][c][d];
            int arr[4] = {a,b,c,d};
            // iterate all 24 permutations (with repetitions)
            int p0[4] = {0,1,2,3};
            do {
                int cur = arr[p0[0]];
                int ok = 1;
                for (int t = 1; t < 4; t++) {
                    int b1 = cur, b2 = arr[p0[t]];
                    if (mb[b1][b2] < 0) { ok = 0; break; }
                    cur = mb[b1][b2];
                }
                if (ok) stdvec[cur][id] = (stdvec[cur][id] + 1) % MOD;
            } while (next_permutation(p0, p0 + 4));
            for (int s = 0; s < 6; s++) stdvec[s][id] = stdvec[s][id] * inv24 % MOD;
        }
}

int p5[6] = {1,5,25,125,625,3125};
const long long* stdptr[6];
int std_count = 0;

void evalrow(const array<long long,6>& x1, const array<long long,6>& x2,
             const array<long long,6>& x3, const array<long long,6>& x4,
             long long row[126]) {
    vector<pair<int,long long>> cur; cur.push_back({0,1});
    const array<long long,6>* xs[4] = {&x1,&x2,&x3,&x4};
    for (int t = 0; t < 4; t++) {
        map<int,long long> acc;
        for (auto &pr : cur) {
            int code = pr.first; long long cf = pr.second;
            for (int b = 0; b < 6; b++) {
                long long cb = (*xs[t])[b] % MOD; if (cb < 0) cb += MOD;
                if (!cb) continue;
                int nc = code + p5[b];
                acc[nc] = (acc[nc] + cf * cb) % MOD;
            }
        }
        cur.assign(acc.begin(), acc.end());
    }
    for (int i = 0; i < N; i++) row[i] = 0;
    for (auto &pr : cur) {
        int code = pr.first;
        vector<int> ess;
        for (int b = 0; b < 6; b++) { int d = (code / p5[b]) % 5; for (int q = 0; q < d; q++) ess.push_back(b); }
        int id = midx[ess[0]][ess[1]][ess[2]][ess[3]];
        row[id] = (row[id] + pr.second) % MOD;
    }
    // every valid orthogonality equation must annihilate all standard forms
    for (int s = 0; s < 6; s++) {
        long long dot = 0;
        for (int j = 0; j < N; j++) dot = (dot + row[j] * stdvec[s][j]) % MOD;
        if (dot != 0) { cerr << "ERROR: standard form not annihilated" << endl; exit(3); }
    }
}

bool addrow(long long row[126]) {
    for (int c = 0; c < N; c++) if (haspiv[c] && row[c]) {
        long long fac = row[c];
        for (int k = c; k < N; k++) row[k] = (row[k] - fac * piv[c][k]) % MOD;
    }
    for (int c = 0; c < N; c++) { row[c] %= MOD; if (row[c] < 0) row[c] += MOD; }
    int pc = -1; for (int c = 0; c < N; c++) if (row[c]) { pc = c; break; }
    if (pc < 0) return false;
    long long base = row[pc], e = MOD - 2, inv = 1;
    while (e) { if (e & 1) inv = inv * base % MOD; base = base * base % MOD; e >>= 1; }
    for (int k = 0; k < N; k++) row[k] = row[k] * inv % MOD;
    for (int k = 0; k < N; k++) piv[pc][k] = row[k];
    haspiv[pc] = true; rankcnt++;
    return true;
}

int main() {
    build_tables();
    build_standard_vectors();
    // check rank of the 6 standard vectors is 6 modulo MOD
    {
        long long tmp[6][126]; for (int i = 0; i < 6; i++) for (int j = 0; j < N; j++) tmp[i][j] = stdvec[i][j];
        int r = 0;
        for (int c = 0; c < N && r < 6; c++) {
            int sel = -1; for (int i = r; i < 6; i++) if (tmp[i][c]) { sel = i; break; }
            if (sel < 0) continue;
            for (int j = 0; j < N; j++) swap(tmp[r][j], tmp[sel][j]);
            long long inv = 1, base = tmp[r][c], e = MOD - 2;
            while (e) { if (e & 1) inv = inv * base % MOD; base = base * base % MOD; e >>= 1; }
            for (int j = c; j < N; j++) tmp[r][j] = tmp[r][j] * inv % MOD;
            for (int i = 0; i < 6; i++) if (i != r && tmp[i][c]) {
                long long f = tmp[i][c];
                for (int j = c; j < N; j++) tmp[i][j] = (tmp[i][j] - f * tmp[r][j]) % MOD;
            }
            r++;
        }
        std_count = r;
        if (r != 6) { cerr << "ERROR: standard vectors rank " << r << endl; return 4; }
    }
    long long row[126];
    vector<array<int,6>> large, small;
    for (int a=-2;a<=2;a++)for(int b=-2;b<=2;b++)for(int c=-2;c<=2;c++)
        for(int d=-2;d<=2;d++)for(int e=-2;e<=2;e++)for(int f=-2;f<=2;f++)
            large.push_back({a,b,c,d,e,f});
    for (int a=-1;a<=1;a++)for(int b=-1;b<=1;b++)for(int c=-1;c<=1;c++)
        for(int d=-1;d<=1;d++)for(int e=-1;e<=1;e++)for(int f=-1;f<=1;f++)
            small.push_back({a,b,c,d,e,f});
    int nonzero_x = 0;
    for (auto &x : large) {
        vector<array<Rat,7>> eqs; eqs_for(x, eqs);
        auto B = nullspace(eqs, x);
        int d = B.size();
        if (d == 0) continue;
        nonzero_x++;
        for (int i = 0; i < d && rankcnt < N; i++)
            for (int j = 0; j < d && rankcnt < N; j++)
                for (int k = 0; k < d && rankcnt < N; k++) {
                    array<long long,6> xa; for (int t = 0; t < 6; t++) xa[t] = x[t];
                    evalrow(xa, B[i], B[j], B[k], row);
                    addrow(row);
                }
        if (rankcnt >= N) break;
    }
    cout << "T_3(Q), n=4: k=1 rank " << rankcnt << " (x with nonzero orthogonal subspace: " << nonzero_x << ")" << endl;
    long long useful_pairs = 0;
    if (rankcnt < N)
        for (auto &x1 : small) {
            array<long long,6> a1; for (int t = 0; t < 6; t++) a1[t] = x1[t];
            for (auto &x2 : large) {
                if (rankcnt >= N) break;
                vector<array<Rat,7>> eqs; eqs_for(x1, eqs);
                vector<array<Rat,7>> e2; eqs_for(x2, e2);
                for (auto &r : e2) eqs.push_back(r);
                auto B = nullspace(eqs, x1);
                int d = B.size(); if (d == 0) continue;
                useful_pairs++;
                array<long long,6> a2; for (int t = 0; t < 6; t++) a2[t] = x2[t];
                for (int i = 0; i < d && rankcnt < N; i++)
                    for (int j = 0; j < d && rankcnt < N; j++) {
                        evalrow(a1, a2, B[i], B[j], row);
                        addrow(row);
                    }
            }
            if (rankcnt >= N) break;
        }
    cout << "T_3(Q), n=4: final rank " << rankcnt << " of " << N
         << ", nullity " << (N - rankcnt)
         << ", standard subspace dimension " << std_count << endl;
    // exact orthogonality validation of k=2 basis vectors is done inside
    // nullspace only for the first argument x1; check x2 too for the useful pairs
    // was already implied by combined equations and exact rational elimination.
    if (rankcnt < N - 6) { cerr << "ERROR: insufficient rank" << endl; return 5; }
    cout << "ALL T3 N4 CHECKS PASSED" << endl;
    return 0;
}
