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
static inline Key add_vertex(Key k, int v) {
    return v < 64 ? Key{k.a | (1ULL << v), k.b} : Key{k.a, k.b | (1ULL << (v - 64))};
}

int main(int argc, char** argv) {
    if (argc < 2) { cerr << "usage: low_boundary adjacency46.txt\n"; return 2; }
    ifstream f(argv[1]);
    static int adj[120][120];
    for (int i = 0; i < 120; ++i) for (int j = 0; j < 120; ++j)
        if (!(f >> adj[i][j])) return 2;
    uint64_t lo[120] = {}, hi[120] = {};
    for (int i = 0; i < 120; ++i) for (int j = 0; j < 120; ++j)
        if (adj[i][j]) { if (j < 64) lo[i] |= 1ULL << j; else hi[i] |= 1ULL << (j - 64); }

    auto vertices = [&](Key k) {
        vector<int> vs;
        for (uint64_t t = k.a; t; t &= t - 1) vs.push_back(__builtin_ctzll(t));
        for (uint64_t t = k.b; t; t &= t - 1) vs.push_back(64 + __builtin_ctzll(t));
        return vs;
    };
    auto ext_key = [&](Key k) {
        uint64_t uL = 0, uH = 0;
        for (int v : vertices(k)) { uL |= lo[v]; uH |= hi[v]; }
        return __builtin_popcountll(uL & ~k.a) + __builtin_popcountll(uH & ~k.b);
    };
    auto connected6 = [&](int vs[6]) {
        int seen = 1;
        while (true) {
            int nseen = seen;
            for (int i = 0; i < 6; ++i) if ((seen >> i) & 1)
                for (int j = 0; j < 6; ++j) if (adj[vs[i]][vs[j]]) nseen |= 1 << j;
            if (nseen == seen) break;
            seen = nseen;
        }
        return seen == 63;
    };
    auto candidates = [&](Key k) {
        uint64_t uL = 0, uH = 0;
        for (int v : vertices(k)) { uL |= lo[v]; uH |= hi[v]; }
        return Key{uL & ~k.a, uH & ~k.b};
    };
    auto extend_keep = [&](const unordered_set<Key, KeyHash>& src, int cut) {
        unordered_set<Key, KeyHash> dst;
        for (Key k : src) {
            Key cd = candidates(k);
            for (uint64_t t = cd.a; t; t &= t - 1) {
                Key k2 = add_vertex(k, __builtin_ctzll(t));
                if (ext_key(k2) <= cut) dst.insert(k2);
            }
            for (uint64_t t = cd.b; t; t &= t - 1) {
                Key k2 = add_vertex(k, 64 + __builtin_ctzll(t));
                if (ext_key(k2) <= cut) dst.insert(k2);
            }
        }
        return dst;
    };
    auto min_extension = [&](const unordered_set<Key, KeyHash>& src) {
        int mn = 999; Key arg{0, 0};
        auto consider = [&](Key k) { int e = ext_key(k); if (e < mn) { mn = e; arg = k; } };
        for (Key k : src) {
            Key cd = candidates(k);
            for (uint64_t t = cd.a; t; t &= t - 1) consider(add_vertex(k, __builtin_ctzll(t)));
            for (uint64_t t = cd.b; t; t &= t - 1) consider(add_vertex(k, 64 + __builtin_ctzll(t)));
        }
        return pair<int, Key>{mn, arg};
    };

    // Complete connected 6-subset census containing 0 (transitivity of G46).
    unordered_set<Key, KeyHash> S6_84;
    long long connected6_count = 0;
    int min6 = 999, arg6[6] = {};
    int vs[6]; vs[0] = 0;
    for (int a = 1; a < 120; ++a) { vs[1] = a;
      for (int b = a + 1; b < 120; ++b) { vs[2] = b;
        for (int c = b + 1; c < 120; ++c) { vs[3] = c;
          for (int d = c + 1; d < 120; ++d) { vs[4] = d;
            for (int e = d + 1; e < 120; ++e) { vs[5] = e;
              if (!connected6(vs)) continue;
              ++connected6_count;
              Key k = {0, 0};
              for (int z = 0; z < 6; ++z) k = add_vertex(k, vs[z]);
              int ex = ext_key(k);
              if (ex < min6) { min6 = ex; memcpy(arg6, vs, sizeof(arg6)); }
              if (ex <= 84) S6_84.insert(k);
            }
          }
        }
      }
    }
    if (connected6_count != 84753910LL || min6 != 74 || S6_84.size() != 6001) {
        cerr << "size-6 census mismatch: " << connected6_count << " " << min6 << " " << S6_84.size() << "\n";
        return 1;
    }

    // μ7 and μ8: complete low-boundary levels at cutoffs 80 and 81.
    auto S6_81 = S6_84; // filter below
    for (auto it = S6_81.begin(); it != S6_81.end(); ) it = ext_key(*it) <= 81 ? next(it) : S6_81.erase(it);
    auto S7_80 = extend_keep(S6_81, 80);
    for (Key k : S7_80) {
        int ex = ext_key(k);
        if (ex <= 80) { cout << "LOW7"; auto vs = vertices(k); for (int v : vs) cout << " " << v; cout << " ext " << ex << "\n"; }
    }
    int min7 = 999;
    for (Key k : S7_80) min7 = min(min7, ext_key(k));
    auto [min8, arg8] = min_extension(S7_80);
    if (S6_81.size() != 1071 || S7_80.size() != 224 || min7 != 78 || min8 != 80) {
        cerr << "mu7/mu8 recursion mismatch: " << S6_81.size() << " " << S7_80.size()
             << " " << min7 << " " << min8 << "\n";
        return 1;
    }

    // μ9: every connected 9-set of boundary <=81 leaf-reduces to a connected
    // 8-set containing 0 of boundary <=82, and so on down to S6_84.
    auto S7_83 = extend_keep(S6_84, 83);
    auto S8_82 = extend_keep(S7_83, 82);
    auto [min9, arg9] = min_extension(S8_82);
    if (S7_83.size() != 1736 || S8_82.size() != 392 || min9 != 82) {
        cerr << "mu9 recursion mismatch: " << S7_83.size() << " " << S8_82.size() << " " << min9 << "\n";
        return 1;
    }

    cout << "connected6 containing identity: " << connected6_count
         << " min_external " << min6 << " arg";
    for (int v : arg6) cout << " " << v;
    cout << "\n";
    cout << "low-boundary sets: S6(<=81)=" << S6_81.size()
         << " S7(<=80)=" << S7_80.size() << " min_external7=" << min7 << "\n";
    cout << "connected8 extension minimum: " << min8 << " arg";
    for (int v : vertices(arg8)) cout << " " << v;
    cout << "\n";
    cout << "mu9 recursion: S6(<=84)=" << S6_84.size() << " S7(<=83)=" << S7_83.size()
         << " S8(<=82)=" << S8_82.size() << " connected9 extension minimum=" << min9 << " arg";
    for (int v : vertices(arg9)) cout << " " << v;
    cout << "\n";
    cout << "EXTERNAL BOUNDARY MINIMA mu6=74 mu7=78 mu8=80 mu9=82 VERIFIED\n";
    return 0;
}
