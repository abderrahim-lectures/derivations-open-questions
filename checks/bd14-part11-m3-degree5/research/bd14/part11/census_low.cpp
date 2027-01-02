// Exact connected low-boundary census printing all sets containing word 0
// down to boundary B, via leaf-removal extension from a complete 6-set census
// with cutoff T6. Exact integer bitmasks only.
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
static inline Key addv(Key k, int v) { return v < 64 ? Key{k.a | (1ULL << v), k.b} : Key{k.a, k.b | (1ULL << (v - 64))}; }
int main(int argc, char** argv) {
    if (argc < 5) { cerr << "usage: census_low adj T6 B maxk\n"; return 2; }
    ifstream f(argv[1]);
    int T6 = stoi(argv[2]); int B = stoi(argv[3]); int MAXK = stoi(argv[4]);
    if (!f) { cerr << "cannot open adjacency\n"; return 2; }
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
    auto extend_keep = [&](const unordered_set<Key, KeyHash>& src, int cut) {
        unordered_set<Key, KeyHash> dst;
        dst.reserve(src.size() * 8 + 100);
        for (Key k : src) {
            Key cd = extmask(k);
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
    unordered_set<Key, KeyHash> S;
    long long cnt6 = 0; int min6 = 999;
    int vs[6]; vs[0] = 0;
    for (int a = 1; a < 120; ++a) { vs[1] = a;
      for (int b = a + 1; b < 120; ++b) { vs[2] = b;
        for (int c = b + 1; c < 120; ++c) { vs[3] = c;
          for (int d = c + 1; d < 120; ++d) { vs[4] = d;
            for (int e = d + 1; e < 120; ++e) { vs[5] = e;
              if (!connected6(vs)) continue;
              ++cnt6;
              Key k = {0, 0};
              for (int z = 0; z < 6; ++z) k = addv(k, vs[z]);
              int ex = extk(k);
              min6 = min(min6, ex);
              if (ex <= T6) S.insert(k);
            }}}}}
    if (cnt6 != 84753910LL || min6 != 74) { cerr << "size-6 census mismatch\n"; return 1; }
    cerr << "S6 census connected=" << cnt6 << " min=" << min6 << " kept=" << S.size() << "\n";
    for (int k = 6; k <= MAXK; ++k) {
        if (S.empty()) { cerr << "EMPTY level=" << k << " cutoff=" << T6 - (k - 6) << "\n"; break; }
        int mn = 999, mx = -1; long long cntB = 0;
        vector<pair<Key,int>> low;
        for (Key x : S) { int e = extk(x); mn = min(mn, e); mx = max(mx, e); if (e <= B) { cntB++; low.push_back({x,e}); } }
        cerr << "LEVEL k=" << k << " cutoff=" << T6 - (k - 6)
             << " size=" << S.size() << " min=" << mn << " max=" << mx << " lowBD=" << cntB << "\n";
        for (auto &pr : low) {
            cout << "LOW" << k;
            for (int v : verts(pr.first)) cout << " " << v;
            cout << " ext " << pr.second << "\n";
        }
        int nextcut = T6 - (k + 1 - 6);
        S = extend_keep(S, nextcut);
        if (S.size() > 80000000ULL) { cerr << "level set too large\n"; return 1; }
    }
    return 0;
}
