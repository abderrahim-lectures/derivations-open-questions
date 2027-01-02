// Exact low-boundary census for connected 5-sets (boundary <= 75) and
// connected 6-sets (boundary <= 74) containing word 0.  Every connected
// k-set is a left-S5 translate of one containing 0.  Exact integer bitmasks.
#include <bits/stdc++.h>
using namespace std;
struct Mask { uint64_t lo = 0, hi = 0; };
static inline Mask bor(Mask a, Mask b) { return {a.lo | b.lo, a.hi | b.hi}; }
static inline Mask band(Mask a, Mask b) { return {a.lo & b.lo, a.hi & b.hi}; }
static inline Mask andnot(Mask a, Mask b) { return {a.lo & ~b.lo, a.hi & ~b.hi}; }
static inline Mask bit(int i) { return i < 64 ? Mask{1ULL << i, 0} : Mask{0, 1ULL << (i - 64)}; }
static inline bool empty(Mask a) { return !a.lo && !a.hi; }
static inline int popc(Mask a) { return __builtin_popcountll(a.lo) + __builtin_popcountll(a.hi); }
static inline int take(Mask& a) {
    if (a.lo) { int i = __builtin_ctzll(a.lo); a.lo &= a.lo - 1; return i; }
    int i = 64 + __builtin_ctzll(a.hi); a.hi &= a.hi - 1; return i;
}
static Mask adj[120];
static bool connected(Mask m) {
    if (empty(m)) return false;
    Mask seen = m;
    int s = take(seen);
    Mask reached = bit(s), front = reached;
    while (!empty(front)) {
        Mask nb{}, f = front;
        while (!empty(f)) nb = bor(nb, adj[take(f)]);
        Mask nxt = andnot(band(nb, m), reached);
        reached = bor(reached, nxt);
        front = nxt;
    }
    return popc(reached) == popc(m);
}
static int external(Mask m) {
    Mask nb{}, t = m;
    while (!empty(t)) nb = bor(nb, adj[take(t)]);
    return popc(andnot(nb, m));
}
int main(int argc, char** argv) {
    string path = argc > 1 ? argv[1] : ".scratch/bd14-part7-build/adjacency46.txt";
    static int A[120][120];
    ifstream in(path);
    if (!in) { cerr << "cannot open adjacency46.txt\n"; return 2; }
    for (int i = 0; i < 120; ++i) for (int j = 0; j < 120; ++j) {
        if (!(in >> A[i][j])) return 2;
        if (A[i][j]) adj[i] = bor(adj[i], bit(j));
    }
    long long total5 = 0;
    map<int, long long> hist5;
    for (int a = 1; a < 120; ++a)
      for (int b = a + 1; b < 120; ++b)
        for (int c = b + 1; c < 120; ++c)
          for (int d = c + 1; d < 120; ++d) {
              Mask m = bor(bor(bit(0), bit(a)), bor(bor(bit(b), bit(c)), bit(d)));
              if (!connected(m)) continue;
              ++total5;
              int e = external(m);
              if (e <= 78) hist5[e]++;
              if (e <= 79) {
                  cout << "LOW5"; Mask t = m;
                  while (!empty(t)) cout << " " << take(t);
                  cout << " ext " << e << "\n";
              }
          }
    cout << "HIST5 total=" << total5;
    for (auto [e, c] : hist5) cout << " " << e << ":" << c;
    cout << "\n";

    struct Key { uint64_t a, b; bool operator==(Key const& o) const { return a == o.a && b == o.b; } };
    auto addv = [](Key k, int v) { return v < 64 ? Key{k.a | (1ULL << v), k.b} : Key{k.a, k.b | (1ULL << (v - 64))}; };
    auto conn6 = [&](int vs[6]) {
        int seen = 1;
        while (true) {
            int ns = seen;
            for (int i = 0; i < 6; ++i) if ((seen >> i) & 1)
                for (int j = 0; j < 6; ++j) if (A[vs[i]][vs[j]]) ns |= 1 << j;
            if (ns == seen) break;
            seen = ns;
        }
        return seen == 63;
    };
    auto ext6 = [&](Key k) {
        int vs[6], z = 0;
        for (uint64_t t = k.a; t; t &= t - 1) vs[z++] = __builtin_ctzll(t);
        for (uint64_t t = k.b; t; t &= t - 1) vs[z++] = 64 + __builtin_ctzll(t);
        Mask m{}, nb{};
        for (int i = 0; i < 6; ++i) { m = bor(m, bit(vs[i])); nb = bor(nb, adj[vs[i]]); }
        return popc(andnot(nb, m));
    };
    long long total6 = 0;
    map<int, long long> hist6;
    int vs[6]; vs[0] = 0;
    for (int a = 1; a < 120; ++a) { vs[1] = a;
      for (int b = a + 1; b < 120; ++b) { vs[2] = b;
        for (int c = b + 1; c < 120; ++c) { vs[3] = c;
          for (int d = c + 1; d < 120; ++d) { vs[4] = d;
            for (int e = d + 1; e < 120; ++e) { vs[5] = e;
              if (!conn6(vs)) continue;
              ++total6;
              Key k{0, 0};
              for (int z = 0; z < 6; ++z) k = addv(k, vs[z]);
              int ex = ext6(k);
              if (ex <= 78) hist6[ex]++;
              if (ex <= 79) {
                  cout << "LOW6";
                  for (int z = 0; z < 6; ++z) cout << " " << vs[z];
                  cout << " ext " << ex << "\n";
              }
            }}}}}
    cout << "HIST6 total=" << total6;
    for (auto [e, c] : hist6) cout << " " << e << ":" << c;
    cout << "\n";
    return 0;
}
