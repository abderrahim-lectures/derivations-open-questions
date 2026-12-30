#!/usr/bin/env python3
"""Search for non-q-potent-completable elements not excluded by D's spectrum."""
import sys
from itertools import product
from spectrum_incidence import Incidence, elements


def posets(n):
    pairs = [(i, j) for i in range(n) for j in range(n) if i != j]
    seen = set()
    for mask in range(1 << len(pairs)):
        rel = {pairs[k] for k in range(len(pairs)) if mask >> k & 1}
        changed = True
        cycle = False
        while changed and not cycle:
            changed = False
            for i, j in list(rel):
                for k, l in list(rel):
                    if j == k and (i, l) not in rel:
                        if i == l:
                            cycle = True
                            break
                        rel.add((i, l))
                        changed = True
                if cycle:
                    break
        if cycle:
            continue
        rel = frozenset(rel)
        if rel in seen:
            continue
        seen.add(rel)
        # connectivity of the comparability graph
        adj = [set() for _ in range(n)]
        for i, j in rel:
            adj[i].add(j)
            adj[j].add(i)
        reached = {0}
        stack = [0]
        while stack:
            for j in adj[stack.pop()]:
                if j not in reached:
                    reached.add(j)
                    stack.append(j)
        if len(reached) == n:
            yield sorted(rel)


def power(A, a, q):
    out = a
    for _ in range(q - 1):
        out = A.mul(out, a)
    return out


def completable(A, r, q):
    for lam in product(range(q), repeat=A.n):
        c = tuple((r[k] + A.diagonal(lam)[k]) % q for k in range(A.N))
        if power(A, c, q) == c:
            return True
    return False


def main(n, q):
    total = 0
    suspicious = []
    for rel in posets(n):
        A = Incidence(q, n, rel)
        total += 1
        dspec = {A.centralizer_dim(d) for d in elements(A.D, q, A.N)}
        for r in elements(A.J, q, A.N):
            if completable(A, r, q):
                continue
            for d in elements(A.D, q, A.N):
                a = tuple((r[k] + d[k]) % q for k in range(A.N))
                cd = A.centralizer_dim(a)
                if cd in dspec:
                    suspicious.append((rel, r, A.diagonal_values(a), cd, sorted(dspec)))
                    print("SUSPICIOUS", suspicious[-1], flush=True)
    print("connected labeled posets", total, "suspicious", len(suspicious))


if __name__ == "__main__":
    main(int(sys.argv[1]), int(sys.argv[2]))
