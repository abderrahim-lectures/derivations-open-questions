// Exact F2 S+S coverage for rooted-tree posets (or any input poset list).
// Square masks use a split bilinear recurrence, then XOR FWT convolution.
// The modulus P=1000000009 exceeds every possible count for m<=24, so a
// nonzero residue is exactly equivalent to a nonzero integer count.
#include <bits/stdc++.h>
#include <cassert>
using namespace std;
using int64 = long long;
const int64 P = 1000000009LL;

int64 modpow(int64 a, int64 e) {
  int64 r = 1;
  while (e) {
    if (e & 1) r = (__int128)r * a % P;
    a = (__int128)a * a % P;
    e >>= 1;
  }
  return r;
}
inline int64 addm(int64 a, int64 b) { a += b; if (a >= P) a -= P; return a; }
inline int64 subm(int64 a, int64 b) { a -= b; if (a < 0) a += P; return a; }
void fwt(vector<int64>& a, bool inverse) {
  int N = a.size();
  for (int h = 1; h < N; h <<= 1) {
    for (int i = 0; i < N; i += 2 * h) {
      for (int j = 0; j < h; ++j) {
        int64 x = a[i + j], y = a[i + j + h];
        a[i + j] = addm(x, y);
        a[i + j + h] = subm(x, y);
      }
    }
  }
  if (inverse) {
    int64 invN = modpow(N, P - 2);
    for (auto& x : a) x = (__int128)x * invN % P;
  }
}

struct PosetChecker {
  int m, m1, m2, N1, N2;
  vector<vector<int>> prod;
  vector<uint32_t> sq1, sq2;

  uint32_t mulMask(uint32_t x, uint32_t y) const {
    uint32_t out = 0;
    while (x) {
      int a = __builtin_ctz(x); x &= x - 1;
      uint32_t yy = y;
      while (yy) {
        int b = __builtin_ctz(yy); yy &= yy - 1;
        if (prod[a][b] >= 0) out ^= (1u << prod[a][b]);
      }
    }
    return out;
  }

  vector<uint32_t> smallSquares(int k, int shift) const {
    int N = 1 << k;
    vector<uint32_t> sq(N, 0);
    for (int mask = 1; mask < N; ++mask) {
      int a = __builtin_ctz(mask);
      int prev = mask ^ (1 << a);
      uint32_t ea = 1u << (shift + a);
      uint32_t y = (uint32_t)prev << shift;
      sq[mask] = sq[prev] ^ mulMask(ea, y) ^ mulMask(y, ea);
    }
    return sq;
  }

  uint32_t bruteSquare(uint32_t x) const { return mulMask(x, x); }

  PosetChecker(const vector<pair<int,int>>& rel) {
    m = rel.size();
    assert(m <= 24);
    map<pair<int,int>, int> index;
    for (int i = 0; i < m; ++i) index[rel[i]] = i;
    prod.assign(m, vector<int>(m, -1));
    for (int a = 0; a < m; ++a) for (int b = 0; b < m; ++b) {
      if (rel[a].second == rel[b].first) {
        auto it = index.find({rel[a].first, rel[b].second});
        if (it == index.end()) { cerr << "nontransitive input\n"; exit(2); }
        prod[a][b] = it->second;
      }
    }
    m1 = m / 2; m2 = m - m1; N1 = 1 << m1; N2 = 1 << m2;
    sq1 = smallSquares(m1, 0);
    sq2 = smallSquares(m2, m1);
  }

  vector<int64> indicator(long long& nS, bool validateSmall) {
    int N = N1 * N2;
    vector<int64> a(N, 0);
    vector<uint32_t> cross(N2);
    nS = 0;
    // Index = x2 | (x1 << m2): contiguous writes for fixed x1.
    for (int x1 = 0; x1 < N1; ++x1) {
      vector<uint32_t> C(m2);
      for (int b = 0; b < m2; ++b) {
        uint32_t eb = 1u << (m1 + b);
        C[b] = mulMask((uint32_t)x1, eb) ^ mulMask(eb, (uint32_t)x1);
      }
      cross[0] = 0;
      int base = x1 << m2;
      for (int x2 = 0; x2 < N2; ++x2) {
        if (x2) {
          int b = __builtin_ctz((unsigned)x2);
          cross[x2] = cross[x2 ^ (1 << b)] ^ C[b];
        }
        uint32_t square = sq1[x1] ^ sq2[x2] ^ cross[x2];
        if (validateSmall && m <= 16) {
          uint32_t canonical = (uint32_t)x1 | ((uint32_t)x2 << m1);
          if (square != bruteSquare(canonical)) {
            cerr << "split-square mismatch m=" << m << " x=" << canonical << "\n";
            exit(3);
          }
        }
        if (square == 0) { a[base + x2] = 1; ++nS; }
      }
    }
    return a;
  }

  uint32_t canonicalIndex(int index) const {
    int x2 = index & (N2 - 1);
    int x1 = index >> m2;
    return (uint32_t)x1 | ((uint32_t)x2 << m1);
  }
};

int main(int argc, char** argv) {
  string input = argc > 1 ? argv[1] : "rooted_trees8.txt";
  string output = argc > 2 ? argv[2] : "rooted_trees8_f2_results.txt";
  ifstream in(input);
  int np; in >> np;
  vector<vector<pair<int,int>>> posets(np);
  for (int k = 0; k < np; ++k) {
    int m; in >> m; posets[k].resize(m);
    for (int i = 0; i < m; ++i) in >> posets[k][i].first >> posets[k][i].second;
    sort(posets[k].begin(), posets[k].end());
  }
  ofstream out(output);
  long long totalMissing = 0;
  int bad = 0;
  auto start = chrono::steady_clock::now();
  for (int k = 0; k < np; ++k) {
    auto t0 = chrono::steady_clock::now();
    PosetChecker checker(posets[k]);
    int m = checker.m, N = checker.N1 * checker.N2;
    long long nS;
    vector<int64> a = checker.indicator(nS, true);
    vector<int64> original = a;
    fwt(a, false);
    for (auto& x : a) x = (__int128)x * x % P;
    fwt(a, true);
    long long covered = 0, missing = 0;
    int firstmiss = -1;
    for (int i = 0; i < N; ++i) {
      if (a[i] != 0) ++covered;
      else { ++missing; if (firstmiss < 0) firstmiss = i; }
    }
    if (m <= 8) {
      for (int i = 0; i < N; ++i) {
        int direct = 0;
        for (int j = 0; j < N; ++j) direct += original[j] * original[i ^ j];
        if (direct != a[i]) {
          cerr << "FWT mismatch k=" << k << " i=" << i << " direct=" << direct
               << " transform=" << a[i] << "\n";
          return 4;
        }
      }
    }
    uint32_t firstCanonical = firstmiss < 0 ? 0 : checker.canonicalIndex(firstmiss);
    out << k << " m=" << m << " nS=" << nS << " N=" << N
        << " covered=" << covered << " missing=" << missing
        << " firstmiss=" << firstCanonical << "\n";
    out.flush();
    totalMissing += missing; if (missing) ++bad;
    double sec = chrono::duration<double>(chrono::steady_clock::now() - t0).count();
    cerr << "poset " << k << " m=" << m << " nS=" << nS << " missing=" << missing
         << " sec=" << sec << "\n";
  }
  double sec = chrono::duration<double>(chrono::steady_clock::now() - start).count();
  cerr << "DONE posets=" << np << " bad=" << bad << " total_missing=" << totalMissing
       << " sec=" << sec << "\n";
  out << "SUMMARY posets=" << np << " bad=" << bad << " total_missing=" << totalMissing
      << " sec=" << sec << "\n";
  return bad ? 1 : 0;
}
