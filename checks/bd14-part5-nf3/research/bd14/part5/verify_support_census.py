#!/usr/bin/env python3
"""BD-14 part 5 (m12/d8): exact matrix-unit evaluation-support census.

For a tuple T=(E_{a_i,b_i})_{i=0}^{m-1} on M_3, let N(T) be the set of
words with nonzero evaluation.  Nonzero words are exactly labelled Eulerian
trails in the directed multigraph with edges a_i->b_i.  Every tuple is
represented, after variable relabelling, by one of the nine-type multiplicity
vectors enumerated below.  Two independent exact algorithms count N(T) for
every vector in degrees 7 and 8.  For every minimizing tuple, a third plain
DFS enumerates all words and checks that their output matrix units coincide.

Only integer arithmetic and deterministic enumeration are used.  The matrix
unit law E_ij E_kl = delta_jk E_il is the same over every field, so the
resulting statements are field-independent.
"""
from collections import Counter

EDGES = tuple((i, j) for i in range(3) for j in range(3))

EXPECTED = {
    7: {0: 5163, 4: 54, 6: 54, 8: 120, 12: 222, 14: 15, 16: 78,
        18: 18, 20: 18, 24: 264, 28: 36, 36: 78, 42: 27, 48: 84,
        56: 24, 72: 6, 84: 30, 96: 12, 108: 6, 120: 42, 144: 18,
        168: 21, 240: 12, 252: 6, 336: 6, 720: 12, 840: 6, 5040: 3},
    8: {0: 10644, 8: 18, 12: 108, 16: 48, 24: 324, 32: 51, 36: 150,
        40: 18, 48: 399, 56: 12, 60: 36, 64: 30, 72: 180, 96: 213,
        108: 48, 120: 84, 128: 18, 144: 111, 160: 3, 192: 69,
        240: 84, 288: 33, 384: 24, 432: 12, 480: 12, 576: 15,
        720: 54, 768: 6, 864: 3, 960: 15, 1152: 9, 1440: 12,
        1920: 6, 5040: 12, 5760: 6, 40320: 3},
}
MINIMUM = {7: 4, 8: 8}
MINIMUM_COUNT = {7: 54, 8: 18}
TOTAL = {7: 6435, 8: 12870}


def compositions(m, n=9, prefix=()):
    """Yield all n-tuples of nonnegative integers with sum m."""
    if n == 1:
        yield prefix + (m,)
        return
    for k in range(m + 1):
        yield from compositions(m - k, n - 1, prefix + (k,))


def edges_for(mult):
    return tuple(e for e, n in enumerate(mult) for _ in range(n))


def count_backward(edges):
    """Recursive subset DP: number of completions from (vertex, used mask)."""
    m = len(edges)
    full = (1 << m) - 1
    memo = {}

    def dfs(v, mask):
        if mask == full:
            return 1
        key = (v, mask)
        if key in memo:
            return memo[key]
        total = 0
        for k, e in enumerate(edges):
            if not (mask >> k & 1) and EDGES[e][0] == v:
                total += dfs(EDGES[e][1], mask | (1 << k))
        memo[key] = total
        return total

    return sum(dfs(start, 0) for start in range(3))


def count_forward(edges):
    """Independent forward DP over (used mask, current endpoint)."""
    m = len(edges)
    size = 1 << m
    dp = [[0] * 3 for _ in range(size)]
    for k, e in enumerate(edges):
        dp[1 << k][EDGES[e][1]] += 1
    for mask in range(1, size):
        row = dp[mask]
        if not any(row):
            continue
        for k, e in enumerate(edges):
            bit = 1 << k
            if mask & bit:
                continue
            tail, head = EDGES[e]
            target = dp[mask | bit]
            target[head] += row[tail]
    return sum(dp[-1])


def enumerate_trails(edges):
    """Plain deterministic DFS, independent of both counting DPs."""
    m = len(edges)
    outgoing = [[] for _ in range(3)]
    for k, e in enumerate(edges):
        outgoing[EDGES[e][0]].append(k)
    used = [False] * m
    path = []
    answer = []

    def dfs(v):
        if len(path) == m:
            answer.append(tuple(path))
            return
        for k in outgoing[v]:
            if not used[k]:
                used[k] = True
                path.append(k)
                dfs(EDGES[edges[k]][1])
                path.pop()
                used[k] = False

    for start in range(3):
        dfs(start)
    return answer


def output_unit(edges, word):
    return EDGES[edges[word[0]]][0], EDGES[edges[word[-1]]][1]


def hand_checks():
    e01 = EDGES.index((0, 1))
    e10 = EDGES.index((1, 0))
    e12 = EDGES.index((1, 2))
    e20 = EDGES.index((2, 0))
    cases = [((e01,), 1), ((e01, e01), 0), ((e01, e10), 2),
             ((e01, e12), 1), ((e01, e12, e20), 3)]
    for edges, expected in cases:
        assert count_backward(edges) == expected
        assert count_forward(edges) == expected
        assert len(enumerate_trails(edges)) == expected
    print(f"hand checks passed: {len(cases)} small directed multigraphs")


def main():
    hand_checks()
    for m in (7, 8):
        hist = Counter()
        minima = []
        best = None
        vectors = 0
        for mult in compositions(m):
            vectors += 1
            edges = edges_for(mult)
            backward = count_backward(edges)
            forward = count_forward(edges)
            assert backward == forward, (m, mult, backward, forward)
            hist[backward] += 1
            if backward and (best is None or backward < best):
                best = backward
                minima = [(mult, edges)]
            elif backward == best and backward:
                minima.append((mult, edges))
        assert vectors == TOTAL[m]
        assert dict(sorted(hist.items())) == EXPECTED[m]
        assert best == MINIMUM[m]
        assert len(minima) == MINIMUM_COUNT[m]
        witness = None
        for mult, edges in minima:
            words = enumerate_trails(edges)
            assert len(words) == best
            assert len(set(words)) == best
            assert all(sorted(w) == list(range(m)) for w in words)
            outputs = {output_unit(edges, w) for w in words}
            assert len(outputs) == 1, (m, mult, outputs)
            if witness is None:
                witness = (mult, edges, words, next(iter(outputs)))
        print(f"m={m}: vectors={vectors}; two DP counts agree on every vector")
        print(f"  histogram={dict(sorted(hist.items()))}")
        print(f"  minimum |N(T)|={best}; minimizing vectors={len(minima)}; "
              f"all minimizing patterns have one output matrix unit")
        mult, edges, words, output = witness
        print(f"  witness multiplicities={mult}")
        print(f"  witness edges={[EDGES[e] for e in edges]}")
        print(f"  witness words={words}; common output E{output}")
    print("ALL DEGREE-7/8 MATRIX-UNIT EVALUATION-SUPPORT CHECKS PASSED (EVERY FIELD)")


if __name__ == "__main__":
    main()
