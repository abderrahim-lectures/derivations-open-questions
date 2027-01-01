#!/usr/bin/env python3
"""Exact check of 38 strong pair templates for degree-5 multilinear polynomials on M_3(F).

Each row of templates_m3_d5.tsv gives integer matrices C0,C1,C2,C3,X,Y and
indices w0,w1 of two permutations in S_5. Evaluation at the tuple
(C0,C1,C2,C3,X) and (C0,C1,C2,C3,Y) must have nonzero word values only at
w0,w1, all nonzero values must be integer multiples of one primitive matrix V,
and the 2x2 matrix of scalar multiples must have determinant +-1.  Therefore,
over every field, the pair coefficients satisfy alpha_w0 beta_w1 =
alpha_w1 beta_w0 whenever alpha_w0 or alpha_w1 is nonzero (and support
inclusion handles both zero).

The script also checks that the relative permutations generate S_5 and that the
resulting symmetric Cayley graph on S_5 is connected.  Uses integer arithmetic
only; no floating point or randomness.
"""
import csv
import itertools
from math import gcd
from pathlib import Path

HERE = Path(__file__).resolve().parent
PERMS = list(itertools.permutations(range(5)))
PID = {p: i for i, p in enumerate(PERMS)}


def mat(s):
    v = [int(x) for x in s.split(",")]
    assert len(v) == 9, s
    return [v[0:3], v[3:6], v[6:9]]


def mmul(A, B):
    return [[sum(A[i][k] * B[k][j] for k in range(3)) for j in range(3)] for i in range(3)]


def mzero(A):
    return all(A[i][j] == 0 for i in range(3) for j in range(3))


def word_eval(T, perm):
    M = [[1, 0, 0], [0, 1, 0], [0, 0, 1]]
    for q in perm:
        M = mmul(M, T[q])
    return M


def primitive_and_multiplier(A, V):
    """Return scalar s with A=s*V if it exists; None otherwise. V primitive nonzero."""
    vr = vc = None
    for i in range(3):
        for j in range(3):
            if V[i][j] != 0:
                vr, vc = i, j
                break
        if vr is not None:
            break
    if A[vr][vc] % V[vr][vc] != 0:
        return None
    s = A[vr][vc] // V[vr][vc]
    if any(A[i][j] != s * V[i][j] for i in range(3) for j in range(3)):
        return None
    return s


def invperm(p):
    out = [0] * len(p)
    for i, x in enumerate(p):
        out[x] = i
    return tuple(out)


def relative(p, q):
    ip = invperm(p)
    return tuple(ip[q[k]] for k in range(5))


def pstr(p):
    return "".join(map(str, p))


A_base = set()
rows = 0
with (HERE / "templates_m3_d5.tsv").open(newline="") as f:
    rd = csv.DictReader(f, delimiter="\t")
    for row in rd:
        rows += 1
        C = [mat(row[f"C{k}"]) for k in range(4)]
        X, Y = mat(row["X"]), mat(row["Y"])
        w0, w1 = int(row["w0"]), int(row["w1"])
        assert 0 <= w0 < 120 and 0 <= w1 < 120 and w0 != w1
        TX = C + [X]
        TY = C + [Y]
        ex = {}
        ey = {}
        for pi, perm in enumerate(PERMS):
            MX = word_eval(TX, perm)
            MY = word_eval(TY, perm)
            if not mzero(MX):
                ex[pi] = MX
            if not mzero(MY):
                ey[pi] = MY
        assert set(ex).issubset({w0, w1}), (row["delta"], "X support", sorted(ex))
        assert set(ey).issubset({w0, w1}), (row["delta"], "Y support", sorted(ey))
        Z = [[0, 0, 0], [0, 0, 0], [0, 0, 0]]
        arr = [ex.get(w0, Z), ex.get(w1, Z), ey.get(w0, Z), ey.get(w1, Z)]
        base = next(M for M in arr if not mzero(M))
        g = 0
        for i in range(3):
            for j in range(3):
                g = gcd(g, abs(base[i][j]))
        assert g > 0
        V = [[base[i][j] // g for j in range(3)] for i in range(3)]
        scales = []
        for M in arr:
            if mzero(M):
                scales.append(0)
            else:
                s = primitive_and_multiplier(M, V)
                assert s is not None, (row["delta"], "not in one matrix line")
                scales.append(s)
        s00, s01, s10, s11 = scales
        det = s00 * s11 - s01 * s10
        assert det != 0, (row["delta"], "singular 2x2 coefficient matrix")
        assert abs(det) == abs(int(row["det"])), (row["delta"], det, row["det"])
        assert abs(det) == 1, (row["delta"], "not a unit in every characteristic", det)
        d = pstr(relative(PERMS[w0], PERMS[w1]))
        assert d == row["delta"], (row["delta"], d)
        assert d != "01234"
        A_base.add(d)


assert rows == 38, rows
assert len(A_base) == 38
# Pair relations are symmetric: if delta is a template, delta^{-1} also holds.
A_sym = set(A_base)
for d in list(A_base):
    A_sym.add(pstr(invperm(tuple(map(int, d)))))
assert len(A_sym) == 42, len(A_sym)

# Graph adjacency: id is adjacent to delta directly? For vertices p,q,
# p^{-1} q in A_sym; Cayley-connected iff A_sym generates S5.
idp = (0, 1, 2, 3, 4)
seen = {idp}
stack = [idp]
while stack:
    p = stack.pop()
    for dstr in A_sym:
        d = tuple(map(int, dstr))
        # right/left multiplication both generated; use composition p o d.
        q = tuple(p[d[k]] for k in range(5))
        if q not in seen:
            seen.add(q)
            stack.append(q)
assert len(seen) == 120, len(seen)
assert {"10234", "02134", "01324", "01243"}.issubset(A_base)

print("M3 degree 5 pair templates: 38 rows checked exactly over Z")
print("every template: support subset {w0,w1}; outputs in one primitive matrix line; 2x2 det = +-1")
print("base deltas: 38 distinct; inverse closure: 42; symmetric Cayley degree: 42")
print("adjacent transpositions 10234,02134,01324,01243 present; generated component size: 120")
print("ALL M3 DEGREE-5 PAIR-TEMPLATE CHECKS PASSED")
