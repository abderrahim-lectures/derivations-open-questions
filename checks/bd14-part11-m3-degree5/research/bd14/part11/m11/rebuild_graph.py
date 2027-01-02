#!/usr/bin/env python3
"""Rebuild G46 from the accepted exact templates and check all transport laws."""
from __future__ import annotations

import csv
import hashlib
import json
import math
from pathlib import Path

import bd14 as b

HERE = Path(__file__).resolve().parent


def inverse(p):
    q = [0] * len(p)
    for i, v in enumerate(p):
        q[v] = i
    return tuple(q)


def relative(p, q):
    ip = inverse(p)
    return tuple(ip[v] for v in q)


def primitive_scalar_multiple(M, V):
    if all(v == 0 for row in M for v in row):
        return 0
    for i in range(3):
        for j in range(3):
            if V[i][j] != 0:
                if M[i][j] % V[i][j]:
                    return None
                s = M[i][j] // V[i][j]
                if all(M[a][c] == s * V[a][c] for a in range(3) for c in range(3)):
                    return s
                return None
    return None


def main():
    with (HERE / "inputs" / "templates_m3_d5.tsv").open() as fh:
        rows = list(csv.DictReader(fh, delimiter="\t"))
    assert len(rows) == 38
    D42 = {tuple(map(int, r["delta"])) for r in rows}
    D42 |= {inverse(d) for d in list(D42)}
    assert len(D42) == 42
    D46 = set(D42)
    new_records = json.loads((HERE / "inputs" / "new_templates.json").read_text())
    assert len(new_records) == 4
    for r in new_records:
        TX, TY = r["TX"], r["TY"]
        flex = r["flexible"]
        a, bword = r["word0"], r["word1"]
        delta = tuple(map(int, r["delta"]))
        assert [k for k in range(5) if TX[k] != TY[k]] == [flex]
        assert relative(tuple(map(int, a)), tuple(map(int, bword))) == delta
        ex = {w: b.eval_word_int(w, TX) for w in b.WORDS}
        ey = {w: b.eval_word_int(w, TY) for w in b.WORDS}
        nz = [M for M in list(ex.values()) + list(ey.values()) if any(v for row in M for v in row)]
        first = nz[0]
        g0 = 0
        for row in first:
            for val in row:
                g0 = math.gcd(g0, abs(val))
        V = [[val // g0 for val in row] for row in first]
        assert math.gcd(*[abs(val) for row in V for val in row]) == 1
        cXa = cXb = cYa = cYb = 0
        for w in b.WORDS:
            sx = primitive_scalar_multiple(ex[w], V)
            sy = primitive_scalar_multiple(ey[w], V)
            assert sx is not None and sy is not None
            if w == a:
                cXa, cYa = sx, sy
            elif w == bword:
                cXb, cYb = sx, sy
            else:
                assert sx == 0 and sy == 0
        det = cXa * cYb - cYa * cXb
        assert abs(det) == 1 and det == r["det"]
        D46.add(delta)
        D46.add(inverse(delta))
    assert len(D46) == 46
    adj = [0] * b.N
    for i, p in enumerate(b.PERMS):
        for j, q in enumerate(b.PERMS):
            if i != j and relative(p, q) in D46:
                adj[i] |= 1 << j
    assert adj == b.ADJ
    assert all(a.bit_count() == 46 for a in adj)
    assert all(((adj[i] >> j) & 1) == ((adj[j] >> i) & 1)
               for i in range(b.N) for j in range(b.N))

    sibling_checks = 0
    for gi, g in enumerate(b.PERMS):
        invg = inverse(g)
        for i, p in enumerate(b.PERMS):
            qi = b.ACT[gi][i]
            q = b.PERMS[qi]
            # If ug[g[k]]=u[k], then ug[q[k]]=u[p[k]].  This proves
            # evaluation transport for every matrix-unit tuple at once.
            assert all(q[k] == g[p[k]] for k in range(5))
            assert all(invg[q[k]] == p[k] for k in range(5))
            assert b.transform_mask(b.ADJ[i], gi) == b.ADJ[qi]
            for j in range(5):
                assert b.transform_mask(b.FIBRE[j][i], gi) == b.FIBRE[g[j]][qi]
    for j in range(5):
        for i in range(b.N):
            for k in range(i + 1, b.N):
                if b.SIG[j][i] == b.SIG[j][k]:
                    sibling_checks += 1
                    assert (b.ADJ[i] >> k) & 1
    assert sibling_checks == 1200

    text = "\n".join(" ".join("1" if (adj[i] >> j) & 1 else "0" for j in range(b.N))
                     for i in range(b.N)) + "\n"
    out = HERE / "inputs" / "adjacency46.txt"
    assert text == out.read_text()
    print("G46 rebuilt from 38+4 determinant-+1 templates: 120 vertices, 46-regular")
    print("left-S5 adjacency/fibre/evaluation transport verified; 1200 sibling checks passed")
    print("adjacency sha256", hashlib.sha256(text.encode()).hexdigest())


if __name__ == "__main__":
    main()
