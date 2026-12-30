#!/usr/bin/env python3
"""Compare low-rank line configurations of T4 candidate spaces exactly."""
import sys
from collections import Counter
sys.path.insert(0, __import__("os").path.dirname(__import__("os").path.abspath(__file__)))
from spectrum_incidence import Incidence, all_abelian_subspaces, elements, rref
from rank_locus import CASES


def quotient_elements(A, E):
    out = set()
    for a in elements(E, A.p, A.N):
        c = a[A.diag[0]] % A.p
        q = tuple((a[k] - c * A.unit[k]) % A.p for k in range(A.N))
        out.add(q)
    return sorted(out)


def line_key(q, p):
    first = next(x for x in q if x % p)
    inv = pow(first, -1, p)
    return tuple(x * inv % p for x in q)


def signature(A, E, ranks):
    Q = quotient_elements(A, E)
    rank_counts = Counter(ranks[q] for q in Q)
    lines = {}
    for q in Q:
        r = ranks[q]
        if any(q) and r <= 2:
            lines.setdefault(line_key(q, A.p), r)
    line_ranks = tuple(sorted(Counter(lines.values()).items()))
    def quotient_vector(v):
        c = v[A.diag[0]] % A.p
        q = tuple((v[k] - c * A.unit[k]) % A.p for k in range(A.N))
        return q[:A.diag[0]] + q[A.diag[0] + 1:]
    Q = [quotient_vector(q) for q in Q]
    R = [0] * A.N; R[A.idx[(0, 2)]] = 1
    P = []
    for k in (A.diag[3], A.idx[(0, 3)] if (0, 3) in A.idx else A.idx[(3, 2)]):
        v = [0] * A.N; v[k] = 1; P.append(tuple(v))
    def intersection_dim(gens):
        gens = [quotient_vector(g) for g in gens]
        rows = [list(q) for q in Q] + [list(g) for g in gens]
        return (len(rref(Q, A.p, A.N - 1)) + len(rref(gens, A.p, A.N - 1))
                - len(rref(rows, A.p, A.N - 1)))
    return (tuple(sorted(rank_counts.items())), line_ranks,
            intersection_dim([tuple(R)]), intersection_dim(P))


def main():
    p = int(sys.argv[1]) if len(sys.argv) > 1 else 2
    A = Incidence(p, 4, CASES["T4a"])
    spaces = all_abelian_subspaces(A, 4)
    ranks = {a: A.N - A.centralizer_dim(a) for a in elements(tuple(A.basis), p, A.N)}
    target = tuple(sorted(ranks[a] for a in elements(A.D, p, A.N)))
    print("D signature", signature(A, A.D, ranks))
    summaries = Counter()
    examples = {}
    for E in spaces:
        selfc = A.N - len(rref(A.centralizer_rows(E), p, A.N)) == 4
        if not selfc:
            continue
        spectrum = tuple(sorted(ranks[a] for a in elements(E, p, A.N))) == target
        bad = False
        for pair in ((0, 1), (1, 2)):
            x, y = pair; k = A.idx[pair]
            if all((a[A.diag[x]] - a[A.diag[y]]) % p == 0 for a in E) and any(a[k] % p for a in E):
                bad = True
        sig = signature(A, E, ranks)
        summaries[(spectrum, bad, sig)] += 1
        examples.setdefault((spectrum, bad, sig), E)
    for (spectrum, bad, sig), count in sorted(summaries.items(), key=lambda row: str(row[0])):
        print("count", count, "spectrum", spectrum, "bad", bad, "signature", sig)
        print(" example", examples[(spectrum, bad, sig)])


if __name__ == "__main__":
    main()
