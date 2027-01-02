// Exact singleton-closure cores and capped vertex-connectivity certificates
// for all S_5-left-orbits of G_46 edges with external boundary <= 64.
// Exact integer bitmask + Dinic max-flow arithmetic only.
#include <bits/stdc++.h>
using namespace std;
struct Mask { uint64_t lo = 0, hi = 0; };
static inline Mask bor(Mask a, Mask b) { return {a.lo | b.lo, a.hi | b.hi}; }
static inline Mask band(Mask a, Mask b) { return {a.lo & b.lo, a.hi & b.hi}; }
static inline Mask bit(int i) { return i < 64 ? Mask{1ULL << i, 0} : Mask{0, 1ULL << (i - 64)}; }
static inline bool empty(Mask a) { return !a.lo && !a.hi; }
static inline int popc(Mask a) { return __builtin_popcountll(a.lo) + __builtin_popcountll(a.hi); }
static inline bool has(Mask a, int i) { return i < 64 ? ((a.lo >> i) & 1ULL) : ((a.hi >> (i - 64)) & 1ULL); }
static inline int take(Mask &a) {
    if (a.lo) { int i = __builtin_ctzll(a.lo); a.lo &= a.lo - 1; return i; }
    int i = 64 + __builtin_ctzll(a.hi); a.hi &= a.hi - 1; return i;
}
static const int N = 120;
static Mask adj[N];
static int sigtab[5][N];
static array<int, 5> PERMS[N];
static int act[120][N];

struct Dinic {
    struct E { int to, rev, cap; };
    int n; vector<vector<E>> g; vector<int> level, it;
    explicit Dinic(int n_) : n(n_), g(n_), level(n_), it(n_) {}
    void add_edge(int s, int t, int cap) {
        E a{t, (int)g[t].size(), cap};
        E b{s, (int)g[s].size(), 0};
        g[s].push_back(a); g[t].push_back(b);
    }
    bool bfs(int s, int t) {
        fill(level.begin(), level.end(), -1);
        queue<int> q; q.push(s); level[s] = 0;
        while (!q.empty()) {
            int v = q.front(); q.pop();
            for (auto const &e : g[v]) if (e.cap > 0 && level[e.to] < 0) {
                level[e.to] = level[v] + 1; q.push(e.to);
            }
        }
        return level[t] >= 0;
    }
    int dfs(int v, int t, int up) {
        if (v == t) return up;
        for (int &i = it[v]; i < (int)g[v].size(); ++i) {
            E &e = g[v][i];
            if (e.cap <= 0 || level[e.to] != level[v] + 1) continue;
            int got = dfs(e.to, t, min(up, e.cap));
            if (got > 0) { e.cap -= got; g[e.to][e.rev].cap += got; return got; }
        }
        return 0;
    }
    int flow(int s, int t, int limit) {
        int out = 0;
        while (out < limit && bfs(s, t)) {
            fill(it.begin(), it.end(), 0);
            while (out < limit) {
                int got = dfs(s, t, limit - out);
                if (!got) break;
                out += got;
            }
        }
        return out;
    }
};

static vector<int> vertices(Mask m) {
    vector<int> out; Mask t = m;
    while (!empty(t)) out.push_back(take(t));
    return out;
}
static array<int, 5> inverse_perm(const array<int, 5> &p) {
    array<int, 5> q{}; for (int i = 0; i < 5; ++i) q[p[i]] = i; return q;
}
static array<int, 5> compose(const array<int, 5> &g, const array<int, 5> &p) {
    array<int, 5> q{}; for (int k = 0; k < 5; ++k) q[k] = g[p[k]]; return q;
}

int main(int argc, char **argv) {
    string path = argc > 1 ? argv[1] : "adjacency46.txt";
    ifstream f(path);
    if (!f) { cerr << "cannot open " << path << "\n"; return 2; }
    for (int i = 0; i < N; ++i) for (int j = 0; j < N; ++j) {
        int x; if (!(f >> x) || (x != 0 && x != 1)) return 2;
        if (x) adj[i] = bor(adj[i], bit(j));
    }
    for (int i = 0; i < N; ++i) {
        if (has(adj[i], i) || popc(adj[i]) != 46) { cerr << "not 46-regular simple\n"; return 2; }
        for (int j = 0; j < N; ++j) if (has(adj[i], j) != has(adj[j], i)) { cerr << "asymmetric\n"; return 2; }
    }
    array<int, 5> p = {0, 1, 2, 3, 4}; int pc = 0;
    do { PERMS[pc++] = p; } while (next_permutation(p.begin(), p.end()));
    if (pc != N) return 2;
    map<array<int, 5>, int> widx;
    for (int i = 0; i < N; ++i) widx[PERMS[i]] = i;
    for (int g = 0; g < N; ++g) for (int i = 0; i < N; ++i)
        act[g][i] = widx[compose(PERMS[g], PERMS[i])];
    // Left S_5 action preserves adjacency.
    for (int g = 0; g < N; ++g) for (int i = 0; i < N; ++i) {
        Mask target{}; Mask scan = adj[i];
        while (!empty(scan)) target = bor(target, bit(act[g][take(scan)]));
        if (target.lo != adj[act[g][i]].lo || target.hi != adj[act[g][i]].hi) {
            cerr << "action does not preserve adjacency\n"; return 2;
        }
    }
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
    // Global deletion-sibling lemma: any two distinct words sharing a D_j
    // signature are G_46-adjacent.
    long long sibling_checks = 0;
    for (int j = 0; j < 5; ++j) for (int i = 0; i < N; ++i) for (int k = i + 1; k < N; ++k)
        if (sigtab[j][i] == sigtab[j][k]) {
            ++sibling_checks;
            if (!has(adj[i], k)) { cerr << "sibling not adjacent\n"; return 1; }
        }
    if (sibling_checks != 1200) { cerr << "sibling count\n"; return 1; }

    // All unordered edges and their S_5 left orbits.
    vector<pair<int,int>> edges;
    for (int a = 0; a < N; ++a) for (int b = a + 1; b < N; ++b) if (has(adj[a], b)) edges.push_back({a, b});
    if (edges.size() != 2760) { cerr << "edge count " << edges.size() << "\n"; return 1; }
    set<pair<int,int>> edge_set(edges.begin(), edges.end());
    vector<char> done(edges.size(), 0);
    map<pair<int,int>, int> edge_pos;
    for (int i = 0; i < (int)edges.size(); ++i) edge_pos[edges[i]] = i;

    struct Orbit {
        int a, b, ext, mult, usize, core_size, flow_cap, flow_min;
        vector<int> J;
        Mask U, core;
    };
    vector<Orbit> orbits;
    map<int, long long> ext_hist_all;
    auto ext_of = [&](int a, int b) {
        Mask C = bor(bit(a), bit(b));
        Mask Nm = band(bor(adj[a], adj[b]), Mask{~C.lo, ~C.hi});
        return popc(Nm);
    };
    for (auto [a0, b0] : edges) {
        int pos = edge_pos[{a0, b0}];
        if (done[pos]) continue;
        set<pair<int,int>> orb;
        for (int g = 0; g < N; ++g) {
            int x = act[g][a0], y = act[g][b0];
            if (x > y) swap(x, y);
            if (!edge_set.count({x, y})) { cerr << "edge action leaves edge set\n"; return 1; }
            orb.insert({x, y});
        }
        int a = orb.begin()->first, b = orb.begin()->second;
        // use lexicographically smallest edge as canonical representative
        int ext = ext_of(a, b);
        for (auto [x, y] : orb) {
            if (ext_of(x, y) != ext) { cerr << "ext not preserved\n"; return 1; }
            int q = edge_pos[{x, y}];
            if (done[q]) { cerr << "overlapping edge orbits\n"; return 1; }
            done[q] = 1;
        }
        ext_hist_all[ext]++;
        Orbit rec; rec.a = a; rec.b = b; rec.ext = ext; rec.mult = (int)orb.size();
        Mask C = bor(bit(a), bit(b));
        Mask Nm = band(bor(adj[a], adj[b]), Mask{~C.lo, ~C.hi});
        rec.flow_cap = 65 - ext; // connectivity strictly greater than 64-ext
        rec.flow_min = -1; rec.usize = 0; rec.core_size = 0;
        if (ext <= 64) {
            Mask U = Mask{~(C.lo | Nm.lo), (1ULL << 56) - 1 & ~(C.hi | Nm.hi)};
            if (U.hi & ~((1ULL << 56) - 1)) { cerr << "bad mask\n"; return 1; }
            rec.U = U; rec.usize = popc(U);
            for (int j = 0; j < 5; ++j) {
                bool has_single = false;
                for (int c : {a, b}) {
                    int cnt = 0;
                    Mask scan = C;
                    while (!empty(scan)) if (sigtab[j][take(scan)] == sigtab[j][c]) ++cnt;
                    if (cnt == 1) has_single = true;
                }
                if (has_single) rec.J.push_back(j);
            }
            Mask cur = U;
            while (true) {
                Mask del{};
                Mask scan = cur;
                while (!empty(scan)) {
                    int v = take(scan);
                    bool forced = false;
                    for (int j : rec.J) {
                        int cnt = 0;
                        Mask t = cur;
                        while (!empty(t)) if (sigtab[j][take(t)] == sigtab[j][v]) ++cnt;
                        if (cnt == 1) { forced = true; break; }
                    }
                    if (forced) del = bor(del, bit(v));
                }
                if (empty(del)) break;
                cur = Mask{cur.lo & ~del.lo, cur.hi & ~del.hi};
            }
            rec.core = cur; rec.core_size = popc(cur);
            // Capped local vertex-connectivity of U: every nonadjacent pair
            // has flow >= flow_cap, hence kappa(U) >= flow_cap.
            vector<int> vs = vertices(U);
            int m = (int)vs.size();
            int mn = 1e9; bool computed = false;
            for (int s = 0; s < m; ++s) for (int t = s + 1; t < m; ++t) {
                if (has(adj[vs[s]], vs[t])) continue;
                Dinic D(2 * m);
                const int INF = 1000;
                for (int i = 0; i < m; ++i) D.add_edge(2 * i, 2 * i + 1, 1);
                for (int i = 0; i < m; ++i) for (int j = 0; j < m; ++j)
                    if (i != j && has(adj[vs[i]], vs[j])) D.add_edge(2 * i + 1, 2 * j, INF);
                int fl = D.flow(2 * s + 1, 2 * t, rec.flow_cap);
                mn = min(mn, fl);
                computed = true;
                if (mn < rec.flow_cap) { cerr << "connectivity cap failure\n"; return 1; }
            }
            rec.flow_min = computed ? mn : m - 1; // complete graph case
            if (rec.flow_min < rec.flow_cap) { cerr << "flow below cap\n"; return 1; }
        }
        orbits.push_back(rec);
    }
    if (orbits.size() != 31) { cerr << "orbit count " << orbits.size() << "\n"; return 1; }
    long long mult_sum = 0; for (auto &o : orbits) mult_sum += o.mult;
    if (mult_sum != 2760) { cerr << "multiplicity sum\n"; return 1; }

    // Boundary histogram over all edges must match the exact census.
    map<int, int> expected_hist = {{56,120},{58,120},{60,180},{61,120},{62,60},{64,240},
                                   {66,360},{68,480},{69,240},{70,600},{75,120},{84,120}};
    map<int, int> actual_hist;
    for (auto &o : orbits) actual_hist[o.ext] += o.mult;
    if (actual_hist != expected_hist) { cerr << "edge boundary histogram mismatch\n"; return 1; }

    int eligible_mult = 0;
    for (auto &o : orbits) if (o.ext <= 64) {
        eligible_mult += o.mult;
        bool small = o.core_size < 54;
        bool residual = o.core_size == 54;
        if (!small && !residual) { cerr << "unexpected core size\n"; return 1; }
        if (o.usize < 54) { cerr << "U too small\n"; return 1; }
        if (o.flow_min < o.flow_cap) { cerr << "flow cap\n"; return 1; }
        cout << "ORBIT " << o.a << " " << o.b << " ext " << o.ext << " mult " << o.mult
             << " U " << o.usize << " J";
        for (int j : o.J) cout << " " << j;
        cout << " core " << o.core_size << " kappa_lb " << o.flow_cap << "\n";
    }
    if (eligible_mult != 840) { cerr << "eligible multiplicity " << eligible_mult << "\n"; return 1; }
    cout << "EDGE_ORBITS 31 EDGES 2760 SIBLING_CHECKS " << sibling_checks
         << " ELIGIBLE_EXT_LE_64 " << eligible_mult << "\n";
    cout << "EDGE CORES AND CONNECTIVITY CAPS CERTIFIED\n";
    return 0;
}
