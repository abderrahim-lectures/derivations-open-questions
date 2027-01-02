// Exact connected low-boundary census proving:
//   e_9 = 82; every connected 10-set of boundary <= 82 containing 0 has
//   boundary exactly 82 (10 such sets); and every vertex in N(C) has a
//   neighbour in R = V\(C union N(C)) for all 90 boundary-82 9-sets and all
//   10 boundary-82 10-sets containing 0.
// Exact integer bitmask arithmetic only.
#include <bits/stdc++.h>
using namespace std;

struct Key { uint64_t a, b; bool operator==(Key const& o) const { return a == o.a && b == o.b; } };
struct KeyHash {
    size_t operator()(Key const& k) const {
        uint64_t x = k.a * 11995408973635179863ULL;
        uint64_t y = k.b + 0x9e3779b97f4a7c15ULL + ((k.a << 6) + (k.a >> 2));
        return size_t(x ^ y);
    }
};
static inline Key addv(Key k, int v) {
    return v < 64 ? Key{k.a | (1ULL << v), k.b} : Key{k.a, k.b | (1ULL << (v - 64))};
}

int main(int argc, char** argv) {
    string path = argc > 1 ? argv[1] : "adjacency46.txt";
    ifstream f(path);
    if (!f) { cerr << "cannot open " << path << "\n"; return 2; }
    static int adj[120][120];
    for (int i = 0; i < 120; ++i) for (int j = 0; j < 120; ++j)
        if (!(f >> adj[i][j]) || (adj[i][j] != 0 && adj[i][j] != 1)) return 2;
    uint64_t lo[120] = {}, hi[120] = {};
    for (int i = 0; i < 120; ++i) for (int j = 0; j < 120; ++j)
        if (adj[i][j]) { if (j < 64) lo[i] |= 1ULL << j; else hi[i] |= 1ULL << (j - 64); }

    auto verts = [&](Key k) {
        vector<int> vs;
        for (uint64_t t = k.a; t; t &= t - 1) vs.push_back(__builtin_ctzll(t));
        for (uint64_t t = k.b; t; t &= t - 1) vs.push_back(64 + __builtin_ctzll(t));
        return vs;
    };
    auto extk = [&](Key k) {
        uint64_t uL = 0, uH = 0;
        for (int v : verts(k)) { uL |= lo[v]; uH |= hi[v]; }
        return __builtin_popcountll(uL & ~k.a) + __builtin_popcountll(uH & ~k.b);
    };
    auto extmask = [&](Key k) {
        uint64_t uL = 0, uH = 0;
        for (int v : verts(k)) { uL |= lo[v]; uH |= hi[v]; }
        return Key{uL & ~k.a, uH & ~k.b};
    };
    auto candidates = [&](Key k) { return extmask(k); };
    auto extend_keep = [&](const unordered_set<Key, KeyHash>& src, int cut) {
        unordered_set<Key, KeyHash> dst;
        for (Key k : src) {
            Key cd = candidates(k);
            for (uint64_t t = cd.a; t; t &= t - 1) {
                Key k2 = addv(k, __builtin_ctzll(t));
                if (extk(k2) <= cut) dst.insert(k2);
            }
            for (uint64_t t = cd.b; t; t &= t - 1) {
                Key k2 = addv(k, 64 + __builtin_ctzll(t));
                if (extk(k2) <= cut) dst.insert(k2);
            }
        }
        return dst;
    };
    auto connected6 = [&](int vs[6]) {
        int seen = 1;
        while (true) {
            int ns = seen;
            for (int i = 0; i < 6; ++i) if ((seen >> i) & 1)
                for (int j = 0; j < 6; ++j) if (adj[vs[i]][vs[j]]) ns |= 1 << j;
            if (ns == seen) break;
            seen = ns;
        }
        return seen == 63;
    };

    // Every connected k-set can be left-translated (S_5 acts transitively
    // and preserves G_46) to contain vertex 0.  Leaf removal not hitting 0
    // gives the cutoffs 86,85,84,83,82 for sizes 6..10.
    unordered_set<Key, KeyHash> S6;
    long long connected6_count = 0;
    int min6 = 999; int vs[6]; vs[0] = 0;
    for (int a = 1; a < 120; ++a) { vs[1] = a;
      for (int b = a + 1; b < 120; ++b) { vs[2] = b;
        for (int c = b + 1; c < 120; ++c) { vs[3] = c;
          for (int d = c + 1; d < 120; ++d) { vs[4] = d;
            for (int e = d + 1; e < 120; ++e) { vs[5] = e;
              if (!connected6(vs)) continue;
              ++connected6_count;
              Key k = {0, 0};
              for (int z = 0; z < 6; ++z) k = addv(k, vs[z]);
              int ex = extk(k);
              min6 = min(min6, ex);
              if (ex <= 86) S6.insert(k);
            }}}}}
    if (connected6_count != 84753910LL || min6 != 74 || S6.size() != 19294) {
        cerr << "size-6 mismatch " << connected6_count << " " << min6 << " " << S6.size() << "\n";
        return 1;
    }
    auto S7 = extend_keep(S6, 85);
    auto S8 = extend_keep(S7, 84);
    auto S9 = extend_keep(S8, 83);
    auto S10 = extend_keep(S9, 82);
    if (S7.size() != 7021 || S8.size() != 1580 || S9.size() != 108 || S10.size() != 10) {
        cerr << "level mismatch " << S7.size() << " " << S8.size() << " " << S9.size() << " " << S10.size() << "\n";
        return 1;
    }

    uint64_t allL = ~0ULL, allH = (1ULL << 56) - 1;
    int hist9[130] = {}, hist10[130] = {};
    int maxsstar9 = -1, maxsstar10 = -1, maxreach10 = -1;
    for (Key k : S9) {
        int e = extk(k);
        hist9[e]++;
        if (e == 82) { cout << "LOW9"; for (int v : verts(k)) cout << " " << v; cout << " ext " << e << "\n"; }
        Key N = extmask(k);
        Key closed = {k.a | N.a, k.b | N.b};
        Key R = {allL & ~closed.a, allH & ~closed.b};
        int ss = 0;
        for (int w : verts(N))
            if (!(lo[w] & R.a) && !(hi[w] & R.b)) ss++;
        maxsstar9 = max(maxsstar9, ss);
    }
    for (Key k : S10) {
        int e = extk(k);
        hist10[e]++;
        if (e == 82) { cout << "LOW10"; for (int v : verts(k)) cout << " " << v; cout << " ext " << e << "\n"; }
        Key N = extmask(k);
        Key closed = {k.a | N.a, k.b | N.b};
        Key R = {allL & ~closed.a, allH & ~closed.b};
        int ss = 0;
        vector<int> cand;
        for (int w : verts(N)) {
            if (!(lo[w] & R.a) && !(hi[w] & R.b)) { ss++; cand.push_back(w); }
        }
        maxsstar10 = max(maxsstar10, ss);
        // Reachable vertices in C union cand (all additions preserving
        // connectedness and zero boundary increase).
        bool inr[120] = {};
        vector<int> reach = verts(k);
        for (int x : reach) inr[x] = true;
        queue<int> q;
        for (int x : reach) q.push(x);
        while (!q.empty()) {
            int u = q.front(); q.pop();
            for (int w : cand) if (!inr[w] && adj[u][w]) {
                inr[w] = true; reach.push_back(w); q.push(w);
            }
        }
        maxreach10 = max(maxreach10, (int)reach.size() - 10);
    }
    int tot9=0, tot10=0; for(int z=0;z<130;z++){tot9+=hist9[z];tot10+=hist10[z];}
    int low9=0,low10=0; for(int z=0;z<82;z++){low9+=hist9[z];low10+=hist10[z];}
    if (low9 != 0 || low10 != 0 || tot9 != 108 || tot10 != 10 || hist9[82] != 90 || hist9[83] != 18 || hist10[82] != 10 ||
        maxsstar9 != 0 || maxsstar10 != 0 || maxreach10 != 0) {
        cerr << "boundary-level assertion failed\n";
        return 1;
    }
    cout << "connected6_containing0 " << connected6_count << " min6 " << min6 << "\n";
    cout << "S6_le86 " << S6.size() << " S7_le85 " << S7.size()
         << " S8_le84 " << S8.size() << " S9_le83 " << S9.size()
         << " S10_le82 " << S10.size() << "\n";
    cout << "S9_boundary82 " << hist9[82] << " boundary83 " << hist9[83]
         << " S10_boundary82 " << hist10[82] << "\n";
    cout << "max_sstar_boundary82_9sets " << maxsstar9
         << " max_sstar_boundary82_10sets " << maxsstar10
         << " max_reachable_after_delta0_10sets " << maxreach10 << "\n";
    cout << "BOUNDARY LEVELS 9 (e9=82) AND 10 (e10=82) CERTIFIED\n";
    return 0;
}
