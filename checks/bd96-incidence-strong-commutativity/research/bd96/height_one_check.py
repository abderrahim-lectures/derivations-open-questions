#!/usr/bin/env python3
"""Verify the height-one constructor on exhaustive strong-map censuses."""
from itertools import product, permutations
import json

from spectrum_incidence import Incidence
from height_one import normalize_height_one
import v_f2_exact as V


def check_v():
    A = Incidence(2, 3, [(0, 1), (0, 2)])
    c4 = [a for a in V.ELTS if V.CDIM[a] == 4]
    strong = []
    for eb, eab, eac, ec in product(c4, repeat=4):
        ea = V.add(V.DELTA, V.add(eb, ec))
        if V.CDIM[ea] != 3:
            continue
        cols = (ea, eab, eac, eb, ec)
        if V.rank(cols) == V.D and V.is_strong(cols):
            strong.append(cols)
    for cols in strong:
        E = [cols[j] for j in V.DIAG]
        normalize_height_one(A, V.REL[1:3], E)
    return {"poset": "V", "field": "F_2", "strong_maps": len(strong),
            "constructively_normalized": len(strong)}


def crown_q_maps():
    """All strong linear automorphisms of Q for the K_{2,2} crown over F_2."""
    p = 2
    n = 4
    edges = [(0, 2), (0, 3), (1, 2), (1, 3)]
    m = 4
    q = 7

    def tvec(a):
        d = list(a[:3]) + [0]
        return tuple((d[x] - d[y]) % p for x, y in edges)

    def comm(a, b):
        ta, tb = tvec(a), tvec(b)
        return tuple((ta[k] * b[3 + k] - tb[k] * a[3 + k]) % p
                     for k in range(m))

    def rank(cols):
        rows = [[cols[c][r] for c in range(q)] for r in range(q)]
        r = 0
        for c in range(q):
            pivot = next((i for i in range(r, q) if rows[i][c]), None)
            if pivot is None:
                continue
            rows[r], rows[pivot] = rows[pivot], rows[r]
            for i in range(q):
                if i != r and rows[i][c]:
                    rows[i] = [(x - y) % p for x, y in zip(rows[i], rows[r])]
            r += 1
        return r

    bas = [tuple(int(i == j) for i in range(q)) for j in range(q)]
    elts = list(product(range(p), repeat=q))
    zero = (0,) * m

    def cdim(a):
        cols = [comm(b, a) for b in bas]
        rows = [[cols[j][i] for j in range(q)] for i in range(m)]
        r = 0
        for c in range(q):
            pivot = next((i for i in range(r, m) if rows[i][c]), None)
            if pivot is None:
                continue
            rows[r], rows[pivot] = rows[pivot], rows[r]
            for i in range(m):
                if i != r and rows[i][c]:
                    rows[i] = [(x - y) % p for x, y in zip(rows[i], rows[r])]
            r += 1
            if r == m:
                break
        return q - r

    cds = {a: cdim(a) for a in elts}
    radicals = [a for a in elts if cds[a] == 6]
    diags = [a for a in elts if cds[a] == 5]
    assert len(radicals) == 4 and len(diags) == 30
    strong = []
    for perm in permutations(range(4)):
        rimgs = [bas[3 + perm[j]] for j in range(4)]
        candidates = []
        for i in range(3):
            cc = []
            for a in diags:
                if all((comm(bas[i], bas[3 + j]) == zero) ==
                       (comm(a, rimgs[j]) == zero) for j in range(4)):
                    cc.append(a)
            candidates.append(cc)
        for imgs in product(*candidates):
            cols = tuple(imgs + tuple(rimgs))
            if rank(cols) != q:
                continue
            if any((comm(bas[i], bas[j]) == zero) !=
                   (comm(cols[i], cols[j]) == zero)
                   for i in range(q) for j in range(q)):
                continue
            images = [tuple(sum(a[k] * cols[k][i] for k in range(q)) % p
                            for i in range(q)) for a in elts]
            if all((comm(a, b) == zero) ==
                   (comm(images[i], images[j]) == zero)
                   for i, a in enumerate(elts) for j, b in enumerate(elts)):
                strong.append(cols)
    return strong


def check_crown():
    edges = [(0, 2), (0, 3), (1, 2), (1, 3)]
    A = Incidence(2, 4, edges)
    strong = crown_q_maps()

    def lift(q):
        a = [0] * A.N
        for i in range(3):
            a[A.diag[i]] = q[i]
        # q uses d_3=0 as its quotient representative.
        a[A.diag[3]] = 0
        for k, b in enumerate(A.rad):
            a[b] = q[3 + k]
        return tuple(a)

    sample = None
    for cols in strong:
        # D = Z(A) plus the three quotient representatives d_0,d_1,d_2.
        E = [A.unit] + [lift(cols[i]) for i in range(3)]
        alpha, unit, transformed = normalize_height_one(A, edges, E)
        if sample is None:
            sample = {"shift": [list(a) for a in alpha], "unit": list(unit),
                      "transformed": [list(a) for a in transformed]}
    return {"poset": "crown K_{2,2}", "field": "F_2",
            "strong_quotient_maps": len(strong),
            "constructively_normalized": len(strong), "sample": sample}


def main():
    out = {"V": check_v(), "crown": check_crown()}
    print(json.dumps(out, indent=2))


if __name__ == "__main__":
    main()
