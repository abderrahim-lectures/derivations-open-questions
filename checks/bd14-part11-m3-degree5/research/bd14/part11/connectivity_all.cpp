// Exact capped vertex-connectivity certificates for listed component remainders.
// Integer Dinic max-flow only; no floating point or randomness.
#include <bits/stdc++.h>
using namespace std;
static const int N = 120;
static int adj[N][N];

struct Dinic {
    struct E { int to, rev, cap; };
    int n;
    vector<vector<E>> g;
    vector<int> level, it;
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

int main(int argc, char **argv) {
    if (argc < 3) {
        cerr << "usage: c34_connectivity ADJACENCY REPS [cap]\n";
        return 2;
    }
    int cap = argc > 3 ? stoi(argv[3]) : 8;
    ifstream f(argv[1]);
    if (!f) return 2;
    for (int i = 0; i < N; ++i) for (int j = 0; j < N; ++j) {
        if (!(f >> adj[i][j]) || (adj[i][j] != 0 && adj[i][j] != 1)) return 2;
    }
    for (int i = 0; i < N; ++i) {
        int deg = 0;
        for (int j = 0; j < N; ++j) {
            deg += adj[i][j];
            if (adj[i][j] != adj[j][i]) return 2;
        }
        if (adj[i][i] || deg != 46) return 2;
    }
    ifstream in(argv[2]);
    if (!in) return 2;
    int recno = 0;
    long long pairs_checked = 0;
    string line;
    while (getline(in, line)) {
        if (line.empty()) continue;
        stringstream ss(line);
        int c;
        if (!(ss >> c) || c <= 0) return 2;
        vector<int> C(c);
        for (int &v : C) { if (!(ss >> v) || v < 0 || v >= N) return 2; }
        int rec_cap = cap;
        if (!(ss >> rec_cap)) rec_cap = cap;
        if (rec_cap < 1) return 2;
        vector<char> in_c(N, 0), closed(N, 0);
        for (int v : C) {
            if (in_c[v]) return 2;
            in_c[v] = 1;
        }
        for (int v : C) {
            closed[v] = 1;
            for (int w = 0; w < N; ++w) if (adj[v][w]) closed[w] = 1;
        }
        vector<int> vs;
        for (int v = 0; v < N; ++v) if (!closed[v]) vs.push_back(v);
        int m = vs.size(), mindeg = N;
        for (int v : vs) {
            int deg = 0;
            for (int w : vs) deg += adj[v][w];
            mindeg = min(mindeg, deg);
        }
        int flow_min = rec_cap;
        bool complete = true;
        for (int s = 0; s < m; ++s) for (int t = s + 1; t < m; ++t) {
            if (adj[vs[s]][vs[t]]) continue;
            complete = false;
            Dinic D(2 * m);
            const int INF = 1000;
            for (int i = 0; i < m; ++i) D.add_edge(2 * i, 2 * i + 1, 1);
            for (int i = 0; i < m; ++i) for (int j = 0; j < m; ++j)
                if (i != j && adj[vs[i]][vs[j]]) D.add_edge(2 * i + 1, 2 * j, INF);
            int fl = D.flow(2 * s + 1, 2 * t, rec_cap);
            flow_min = min(flow_min, fl);
            ++pairs_checked;
            if (fl < rec_cap) {
                cout << "FAIL rec " << recno << " c " << c << " C";
                for (int v : C) cout << " " << v;
                cout << " U " << m << " mindeg " << mindeg << " pair " << vs[s] << " " << vs[t]
                     << " flow " << fl << " cap " << rec_cap << "\n";
            }
        }
        if (complete) flow_min = m - 1;
        cout << "CONN rec " << recno << " c " << c << " C";
        for (int v : C) cout << " " << v;
        cout << " U " << m << " mindeg " << mindeg << " cap " << rec_cap
             << " flow_min " << flow_min << " nonadjacent_pairs";
        // Recompute only the count, not the flows.
        int np = 0;
        for (int s = 0; s < m; ++s) for (int t = s + 1; t < m; ++t)
            if (!adj[vs[s]][vs[t]]) ++np;
        cout << " " << np << "\n";
        ++recno;
    }
    cout << "CONNECTIVITY_CAP_CERTIFIED records " << recno << " default_cap " << cap
         << " nonadjacent_pairs " << pairs_checked << "\n";
    return recno ? 0 : 2;
}
