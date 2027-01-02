#include <array>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <string>
#include <vector>

// Independent exhaustive census of ALL subsets of sizes 1..5.  This does not
// use the canonical connected-subset DFS from the earlier exploratory code.
struct Mask {
    uint64_t lo = 0, hi = 0;
};

static Mask bor(Mask a, Mask b) { return {a.lo | b.lo, a.hi | b.hi}; }
static Mask band(Mask a, Mask b) { return {a.lo & b.lo, a.hi & b.hi}; }
static Mask andnot(Mask a, Mask b) { return {a.lo & ~b.lo, a.hi & ~b.hi}; }
static Mask bit(int i) {
    return i < 64 ? Mask{1ULL << i, 0} : Mask{0, 1ULL << (i - 64)};
}
static bool empty(Mask a) { return a.lo == 0 && a.hi == 0; }
static int popcount(Mask a) {
    return __builtin_popcountll(a.lo) + __builtin_popcountll(a.hi);
}
static int take_one(Mask &a) {
    if (a.lo) {
        int i = __builtin_ctzll(a.lo);
        a.lo &= a.lo - 1;
        return i;
    }
    int i = 64 + __builtin_ctzll(a.hi);
    a.hi &= a.hi - 1;
    return i;
}

static const int N = 120;
static std::array<Mask, N> adj;
static std::array<unsigned long long, 6> examined{};
static std::array<unsigned long long, 6> connected_count{};
static std::array<int, 6> best{};
static std::array<Mask, 6> best_mask{};

static inline bool is_connected(Mask mask) {
    Mask remaining = mask;
    int first = take_one(remaining);
    Mask reached = bit(first);
    Mask frontier = reached;
    while (!empty(frontier)) {
        Mask copy = frontier;
        int v = take_one(copy);
        frontier = copy;
        Mask reached_now = band(adj[v], mask);
        reached_now = andnot(reached_now, reached);
        reached = bor(reached, reached_now);
        frontier = bor(frontier, reached_now);
    }
    return popcount(reached) == popcount(mask);
}

static inline void process(Mask mask, int depth) {
    examined[depth]++;
    if (!is_connected(mask)) return;
    connected_count[depth]++;
    Mask remaining = mask;
    Mask union_adj{};
    while (!empty(remaining)) {
        int v = take_one(remaining);
        union_adj = bor(union_adj, adj[v]);
    }
    int external = popcount(andnot(union_adj, mask));
    if (external < best[depth]) {
        best[depth] = external;
        best_mask[depth] = mask;
    }
}

static inline Mask mask2(int a, int b) { return bor(bit(a), bit(b)); }
static inline Mask mask3(int a, int b, int c) { return bor(mask2(a, b), bit(c)); }
static inline Mask mask4(int a, int b, int c, int d) { return bor(mask3(a, b, c), bit(d)); }
static inline Mask mask5(int a, int b, int c, int d, int e) { return bor(mask4(a, b, c, d), bit(e)); }

int main(int argc, char **argv) {
    std::string path = argc > 1 ? argv[1] : "build/adjacency46.txt";
    std::ifstream input(path);
    if (!input) {
        std::cerr << "cannot open " << path << "\n";
        return 2;
    }
    for (int i = 0; i < N; ++i) {
        int value;
        for (int j = 0; j < N; ++j) {
            if (!(input >> value) || (value != 0 && value != 1)) {
                std::cerr << "bad adjacency entry at " << i << "," << j << "\n";
                return 2;
            }
            if (value) adj[i] = bor(adj[i], bit(j));
        }
        if (popcount(adj[i]) != 46) {
            std::cerr << "row " << i << " is not 46-regular\n";
            return 2;
        }
    }
    for (int i = 0; i < N; ++i) {
        for (int j = 0; j < N; ++j) {
            bool ij = !empty(band(adj[i], bit(j)));
            bool ji = !empty(band(adj[j], bit(i)));
            if (ij != ji) {
                std::cerr << "asymmetry at " << i << "," << j << "\n";
                return 2;
            }
        }
    }
    best.fill(N + 1);

    for (int a = 0; a < N; ++a) process(bit(a), 1);
    for (int a = 0; a < N; ++a)
        for (int b = a + 1; b < N; ++b) process(mask2(a, b), 2);
    for (int a = 0; a < N; ++a)
        for (int b = a + 1; b < N; ++b)
            for (int c = b + 1; c < N; ++c) process(mask3(a, b, c), 3);
    for (int a = 0; a < N; ++a)
        for (int b = a + 1; b < N; ++b)
            for (int c = b + 1; c < N; ++c)
                for (int d = c + 1; d < N; ++d) process(mask4(a, b, c, d), 4);
    for (int a = 0; a < N - 4; ++a)
        for (int b = a + 1; b < N - 3; ++b)
            for (int c = b + 1; c < N - 2; ++c)
                for (int d = c + 1; d < N - 1; ++d)
                    for (int e = d + 1; e < N; ++e) process(mask5(a, b, c, d, e), 5);

    for (int depth = 1; depth <= 5; ++depth) {
        std::cout << "depth " << depth << " examined " << examined[depth]
                  << " connected " << connected_count[depth]
                  << " min_external " << best[depth] << " mask";
        Mask remaining = best_mask[depth];
        while (!empty(remaining)) std::cout << " " << take_one(remaining);
        std::cout << "\n";
    }
    return 0;
}
