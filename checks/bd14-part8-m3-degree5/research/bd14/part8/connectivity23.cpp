#include <bits/stdc++.h>
using namespace std;

struct Dinic {
    struct E { int to, rev, cap; };
    int n;
    vector<vector<E>> g;
    vector<int> level, it;
    Dinic(int n): n(n), g(n), level(n), it(n) {}
    void add_edge(int s, int t, int cap) {
        E a{t, (int)g[t].size(), cap};
        E b{s, (int)g[s].size(), 0};
        g[s].push_back(a); g[t].push_back(b);
    }
    bool bfs(int s, int t) {
        fill(level.begin(), level.end(), -1);
        queue<int> q; level[s] = 0; q.push(s);
        while (!q.empty()) {
            int v = q.front(); q.pop();
            for (auto const& e : g[v]) if (e.cap > 0 && level[e.to] < 0) {
                level[e.to] = level[v] + 1; q.push(e.to);
            }
        }
        return level[t] >= 0;
    }
    int dfs(int v, int t, int up) {
        if (v == t) return up;
        for (int& i = it[v]; i < (int)g[v].size(); ++i) {
            E& e = g[v][i];
            if (e.cap <= 0 || level[e.to] != level[v] + 1) continue;
            int got = dfs(e.to, t, min(up, e.cap));
            if (got > 0) {
                e.cap -= got;
                g[e.to][e.rev].cap += got;
                return got;
            }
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

int main(int argc, char** argv) {
    if (argc < 2) { cerr << "usage: connectivity10 adjacency46.txt\n"; return 2; }
    ifstream f(argv[1]);
    static int adj[120][120];
    for (int i = 0; i < 120; ++i)
        for (int j = 0; j < 120; ++j)
            if (!(f >> adj[i][j])) return 2;
    vector<int> C;
    for (int j = 1; j < 120; ++j) if (!adj[0][j]) C.push_back(j);
    if ((int)C.size() != 73) { cerr << "Nbar46(0) size " << C.size() << "\n"; return 1; }
    const int N = C.size(), INF = 1000, NEED = 23;
    int min_local = 999, min_pair[2] = {-1, -1};
    long long pairs_checked = 0;
    for (int s = 0; s < N; ++s) for (int t = s + 1; t < N; ++t) {
        // Only nonadjacent pairs are needed: a vertex cut <=22 leaving two
        // vertices in different components makes them nonadjacent in H.
        if (adj[C[s]][C[t]]) continue;
        ++pairs_checked;
        Dinic D(2 * N);
        auto vin = [](int i){ return 2*i; };
        auto vout = [](int i){ return 2*i + 1; };
        for (int i = 0; i < N; ++i) D.add_edge(vin(i), vout(i), 1);
        for (int i = 0; i < N; ++i) for (int j = 0; j < N; ++j)
            if (i != j && adj[C[i]][C[j]]) D.add_edge(vout(i), vin(j), INF);
        int fl = D.flow(vout(s), vin(t), NEED);
        if (fl < min_local) { min_local = fl; min_pair[0] = C[s]; min_pair[1] = C[t]; }
        if (fl < NEED) {
            cerr << "vertex cut < " << NEED << " between local "
                 << s << " and " << t << " flow " << fl << "\n";
            return 1;
        }
    }
    cout << "H=Nbar46(identity) has " << N << " vertices; nonadjacent pairs checked "
         << pairs_checked << "\n";
    cout << "local vertex-connectivity lower bound >= " << NEED
         << " certified for every nonadjacent pair; min_flow_capped_at_23="
         << min_local << " witness_global_vertices " << min_pair[0] << " "
         << min_pair[1] << "\n";
    cout << "H MINUS ANY <= 22 VERTICES IS CONNECTED (VERTEX CONNECTIVITY >= 23)\n";
    return 0;
}
