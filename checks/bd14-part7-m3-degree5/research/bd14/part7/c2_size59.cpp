// Exact size-59 c=2 branch certificate: S_5-left orbit representatives,
// exhaustive 57-subset enumeration inside V\N(C), exact integer masks.
#include <bits/stdc++.h>
using namespace std;
struct Mask { uint64_t lo = 0, hi = 0; };
static inline Mask bor(Mask a, Mask b) { return {a.lo | b.lo, a.hi | b.hi}; }
static inline Mask band(Mask a, Mask b) { return {a.lo & b.lo, a.hi & b.hi}; }
static inline Mask andnot(Mask a, Mask b) { return {a.lo & ~b.lo, a.hi & ~b.hi}; }
static inline Mask bit(int i) { return i < 64 ? Mask{1ULL << i, 0} : Mask{0, 1ULL << (i - 64)}; }
static inline bool empty(Mask a) { return !a.lo && !a.hi; }
static inline int popc(Mask a) { return __builtin_popcountll(a.lo) + __builtin_popcountll(a.hi); }
static inline bool has(Mask a, int i) { return i < 64 ? ((a.lo >> i) & 1ULL) : ((a.hi >> (i - 64)) & 1ULL); }
static inline int take(Mask &a) {
    if (a.lo) { int i = __builtin_ctzll(a.lo); a.lo &= a.lo - 1; return i; }
    int i = 64 + __builtin_ctzll(a.hi); a.hi &= a.hi - 1; return i;
}
static Mask full_mask() { return {~0ULL, (1ULL << 56) - 1}; }
static const int N = 120;
static Mask adj[N];
static Mask fibre[5][N];
static int sigtab[5][N];
static array<int, 5> PERMS[N];
static int act[120][N];

static unsigned long long choose_exact(int n, int k) {
    if (k < 0 || k > n) return 0;
    k = min(k, n - k);
    unsigned long long r = 1;
    for (int i = 1; i <= k; ++i) {
        __int128 num = (__int128)r * (n - k + i);
        if (num % i) throw runtime_error("binomial not exact");
        r = (unsigned long long)(num / i);
    }
    return r;
}
static bool connected(Mask T) {
    if (empty(T)) return false;
    Mask unseen = T;
    int start = take(unseen);
    Mask front = bit(start);
    while (!empty(front)) {
        Mask near{}, scan = front;
        while (!empty(scan)) near = bor(near, adj[take(scan)]);
        Mask nxt = band(near, unseen);
        unseen = andnot(unseen, nxt);
        front = nxt;
    }
    return empty(unseen);
}
static array<int, 5> compose(const array<int, 5> &g, const array<int, 5> &p) {
    array<int, 5> q{}; for (int k = 0; k < 5; ++k) q[k] = g[p[k]]; return q;
}
static array<int, 4> deletion(const array<int, 5> &p, int j) {
    array<int, 4> q{}; int z = 0;
    for (int k = 0; k < 5; ++k) if (p[k] != j) q[z++] = p[k];
    return q;
}

int main(int argc, char **argv) {
    try {
        string path = argc > 1 ? argv[1] : "adjacency46.txt";
        ifstream f(path);
        if (!f) { cerr << "cannot open " << path << "\n"; return 2; }
        for (int i = 0; i < N; ++i) for (int j = 0; j < N; ++j) {
            int x; if (!(f >> x) || (x != 0 && x != 1)) return 2;
            if (x) adj[i] = bor(adj[i], bit(j));
        }
        for (int i = 0; i < N; ++i) {
            if (has(adj[i], i) || popc(adj[i]) != 46) { cerr << "not 46-regular\n"; return 2; }
            for (int j = 0; j < N; ++j) if (has(adj[i], j) != has(adj[j], i)) return 2;
        }
        array<int, 5> p = {0, 1, 2, 3, 4}; int pc = 0;
        do { PERMS[pc++] = p; } while (next_permutation(p.begin(), p.end()));
        if (pc != N) return 2;
        map<array<int, 5>, int> widx;
        for (int i = 0; i < N; ++i) widx[PERMS[i]] = i;
        for (int g = 0; g < N; ++g) for (int i = 0; i < N; ++i)
            act[g][i] = widx[compose(PERMS[g], PERMS[i])];
        for (int j = 0; j < 5; ++j) {
            map<array<int, 4>, int> mp;
            vector<array<int, 4>> sigs(N);
            for (int i = 0; i < N; ++i) {
                array<int, 4> s{}; int q = 0;
                for (int k = 0; k < 5; ++k) if (PERMS[i][k] != j) s[q++] = PERMS[i][k];
                sigs[i] = s; mp[s] = 0;
            }
            int id = 0; for (auto &kv : mp) kv.second = id++;
            if (id != 24) return 2;
            for (int i = 0; i < N; ++i) sigtab[j][i] = mp[sigs[i]];
        }
        for (int j = 0; j < 5; ++j) for (int v = 0; v < N; ++v)
            for (int w = 0; w < N; ++w) if (sigtab[j][v] == sigtab[j][w])
                fibre[j][v] = bor(fibre[j][v], bit(w));
        // S_5 action preserves adjacency and indexed deletion fibres.
        for (int g = 0; g < N; ++g) {
            int gj[5]; for (int j = 0; j < 5; ++j) {
                // g(j) is the symbol image of symbol j
                gj[j] = PERMS[g][j];
            }
            for (int i = 0; i < N; ++i) {
                Mask target{}; Mask scan = adj[i];
                while (!empty(scan)) target = bor(target, bit(act[g][take(scan)]));
                if (target.lo != adj[act[g][i]].lo || target.hi != adj[act[g][i]].hi) {
                    cerr << "action not graph automorphism\n"; return 2;
                }
                for (int j = 0; j < 5; ++j) {
                    Mask ft{}; Mask q = fibre[j][i];
                    while (!empty(q)) ft = bor(ft, bit(act[g][take(q)]));
                    int jj = gj[j], vv = act[g][i];
                    if (ft.lo != fibre[jj][vv].lo || ft.hi != fibre[jj][vv].hi) {
                        cerr << "action not fibre-preserving\n"; return 2;
                    }
                }
            }
        }
        // Sibling lemma: any deletion sibling is G46-adjacent.
        for (int j = 0; j < 5; ++j) for (int i = 0; i < N; ++i) {
            Mask q = fibre[j][i];
            while (!empty(q)) {
                int k = take(q);
                if (k != i && !has(adj[i], k)) { cerr << "sibling not adjacent\n"; return 1; }
            }
        }
        vector<pair<int,int>> edges;
        for (int a = 0; a < N; ++a) for (int b = a + 1; b < N; ++b)
            if (has(adj[a], b)) edges.push_back({a, b});
        if (edges.size() != 2760) return 1;
        set<pair<int,int>> edge_set(edges.begin(), edges.end());
        map<pair<int,int>, int> edge_pos;
        for (int i = 0; i < (int)edges.size(); ++i) edge_pos[edges[i]] = i;
        vector<char> done(edges.size(), 0);
        struct Rec { int a, b, ext, mult, usize, omit; unsigned long long per_edge, direct, trans; long long cfail, lfail; };
        vector<Rec> recs;
        auto edge_ext = [&](int a, int b) {
            Mask C = bor(bit(a), bit(b));
            Mask Nm = andnot(bor(adj[a], adj[b]), C);
            return popc(Nm);
        };
        for (auto [a0, b0] : edges) {
            if (done[edge_pos[{a0, b0}]]) continue;
            set<pair<int,int>> orb;
            for (int g = 0; g < N; ++g) {
                int x = act[g][a0], y = act[g][b0]; if (x > y) swap(x, y);
                if (!edge_set.count({x, y})) { cerr << "action leaves edges\n"; return 1; }
                orb.insert({x, y});
            }
            int a = orb.begin()->first, b = orb.begin()->second;
            int ext = edge_ext(a, b);
            if (ext > 61) continue; // only eligible edges are partitioned below
            for (auto [x, y] : orb) {
                if (edge_ext(x, y) != ext) { cerr << "ext not preserved\n"; return 1; }
                int q = edge_pos[{x, y}];
                if (done[q]) { cerr << "overlap orbit\n"; return 1; }
                done[q] = 1;
            }
            Rec rec{}; rec.a = a; rec.b = b; rec.ext = ext; rec.mult = (int)orb.size();
            Mask C = bor(bit(a), bit(b));
            Mask Nm = andnot(bor(adj[a], adj[b]), C);
            Mask U = andnot(full_mask(), bor(C, Nm));
            rec.usize = popc(U);
            if (rec.usize != 118 - ext) { cerr << "bad U size\n"; return 1; }
            rec.omit = rec.usize - 57;
            rec.per_edge = choose_exact(rec.usize, 57);
            // J = contractions where some vertex of C has singleton fibre in C.
            // For a 2-word edge this means the two signatures differ.
            vector<int> J;
            for (int j = 0; j < 5; ++j) {
                bool sing = false;
                for (int c : {a, b}) {
                    int cnt = 0; Mask q = C;
                    while (!empty(q)) if (sigtab[j][take(q)] == sigtab[j][c]) ++cnt;
                    if (cnt == 1) sing = true;
                }
                if (sing) J.push_back(j);
            }
            vector<int> verts;
            { Mask q = U; while (!empty(q)) verts.push_back(take(q)); }
            vector<int> omitted(rec.omit);
            function<void(int,int)> rec_enum = [&](int pos, int start) {
                if (pos == rec.omit) {
                    Mask T = U;
                    for (int v : omitted) T = andnot(T, bit(v));
                    Mask S = bor(C, T);
                    rec.direct++;
                    if (!connected(T)) { rec.cfail++; return; }
                    bool linked = false;
                    for (int j : J) {
                        Mask scan = T;
                        while (!empty(scan)) {
                            int v = take(scan);
                            if (popc(band(fibre[j][v], S)) == 1) { linked = true; break; }
                        }
                        if (linked) break;
                    }
                    if (!linked) rec.lfail++;
                    return;
                }
                for (int z = start; z <= (int)verts.size() - (rec.omit - pos); ++z) {
                    omitted[pos] = verts[z];
                    rec_enum(pos + 1, z + 1);
                }
            };
            rec_enum(0, 0);
            if (rec.direct != rec.per_edge) { cerr << "enumeration count mismatch\n"; return 1; }
            rec.trans = rec.per_edge * (unsigned long long)rec.mult;
            recs.push_back(rec);
        }
        long long elig_edges = 0; unsigned long long direct = 0, trans = 0;
        long long cfail = 0, lfail = 0;
        for (auto &r : recs) {
            if (r.cfail || r.lfail) { cerr << "support failure\n"; return 1; }
            elig_edges += r.mult; direct += r.direct; trans += r.trans;
            cfail += r.cfail; lfail += r.lfail;
            cout << "ORBIT_REP " << r.a << " " << r.b << " ext " << r.ext
                 << " orbit_size " << r.mult << " U " << r.usize << " omit " << r.omit
                 << " per_edge " << r.per_edge << " direct " << r.direct
                 << " transported " << r.trans << " cfail " << r.cfail
                 << " lfail " << r.lfail << "\n";
        }
        if (elig_edges != 540 || trans != 780637200ULL) {
            cerr << "total mismatch " << elig_edges << " " << trans << "\n"; return 1;
        }
        cout << "SIZE59_C2 orbits " << recs.size() << " eligible_edges " << elig_edges
             << " direct_reps_supports " << direct << " transported_supports " << trans
             << " component_failures " << cfail << " linkage_failures " << lfail << "\n";
        cout << "ALL SIZE-59 C=2 SUPPORTS CERTIFIED (EXACT S5 TRANSPORT)\n";
        return 0;
    } catch (const exception &e) {
        cerr << "ERROR: " << e.what() << "\n"; return 2;
    }
}
