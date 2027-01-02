#!/usr/bin/env python3
"""Exact finite-field and symbolic checks for the block-upper classification.

Only exact integer/finite-field arithmetic and SymPy polynomial expansion are
used; there is no floating point and no randomness.

Run: python3 verify.py
"""
from __future__ import annotations
from itertools import product
import sympy as sp

# ---------------------------------------------------------------------------
# Exact linear algebra over F_p
# ---------------------------------------------------------------------------

def inv(a, p):
    a %= p
    if a == 0:
        raise ZeroDivisionError
    return pow(a, p - 2, p)


def rref(rows, p, ncols):
    rows = [[x % p for x in row] for row in rows if any(x % p for x in row)]
    pivots = []
    r = 0
    for c in range(ncols):
        piv = None
        for i in range(r, len(rows)):
            if rows[i][c] % p:
                piv = i
                break
        if piv is None:
            continue
        rows[r], rows[piv] = rows[piv], rows[r]
        s = inv(rows[r][c], p)
        rows[r] = [(x * s) % p for x in rows[r]]
        for i in range(len(rows)):
            if i != r and rows[i][c]:
                f = rows[i][c]
                rows[i] = [(rows[i][j] - f * rows[r][j]) % p
                           for j in range(ncols)]
        pivots.append(c)
        r += 1
        if r == len(rows):
            break
    return rows[:r], pivots


def nullspace(rows, p, ncols):
    R, pivots = rref(rows, p, ncols)
    pset = set(pivots)
    free = [j for j in range(ncols) if j not in pset]
    basis = []
    for f in free:
        x = [0] * ncols
        x[f] = 1
        for row, pc in zip(R, pivots):
            x[pc] = (-row[f]) % p
        basis.append(x)
    return basis


def C_matrix(c, p):
    c1, c2, c3, c4, c5, c6 = [x % p for x in c]
    assert (c1 + c2 + c3 + c4 + c5 + c6) % p == 0
    raw = [
        [-2*(c1+c3), -c2-c4, 0, 0],
        [-2*(c2+c5), c2+c3+c4+c5, 0, 0],
        [-c1, -c3-c4, -c2-c5, -c1],
        [-c2, c1+c2+c3+c4, -c1-c3, -c2],
        [2*(c1+c2+c3+c5), -c3-c5, 0, 0],
        [-c3, -c1-c2, c1+c2+c3+c5, -c3],
        [-c5, -c1-c2, c1+c2+c3+c5, -c5],
        [0, 0, -c3-c5, -2*(c1+c2)],
        [-c4, c1+c2+c3+c4, -c1-c3, -c4],
        [c1+c2+c3+c4+c5, -c3-c4, -c2-c5, c1+c2+c3+c4+c5],
        [0, 0, c2+c3+c4+c5, -2*(c3+c4)],
        [0, 0, -c2-c4, 2*(c1+c2+c3+c4)],
    ]
    return [[x % p for x in row] for row in raw]


# ---------------------------------------------------------------------------
# Symbolic identities
# ---------------------------------------------------------------------------

r, s, t, u, v = sp.symbols('r s t u v')
w = -(r + s + t + u + v)
Q = (r*s + r*t + r*u + r*v + s**2 + s*t + s*u + s*v
     + t**2 + t*u + t*v + u*v)

# Q vanishes on X=Y=Z, parameterized by r=R, s=S, t=T.
R, S, T = sp.symbols('R S T')
subs_eq = {
    r: R, s: S, t: T,
    u: -2*R - S - 2*T,
    v: -2*R - 2*S - T,
}
assert sp.expand(Q.subs(subs_eq)) == 0
# Q vanishes at the alternating point.
assert sp.expand(Q.subs({r: 1, s: -1, t: -1, u: 1, v: 1})) == 0

# In characteristic 2, q0=(1,0,0,1) is in ker C: every row dot q0 is 2*(linear form).
c1, c2, c3, c4, c5 = r, s, t, u, v
c6 = w
C_sym_rows = [
    [-2*(c1+c3), -c2-c4, 0, 0],
    [-2*(c2+c5), c2+c3+c4+c5, 0, 0],
    [-c1, -c3-c4, -c2-c5, -c1],
    [-c2, c1+c2+c3+c4, -c1-c3, -c2],
    [2*(c1+c2+c3+c5), -c3-c5, 0, 0],
    [-c3, -c1-c2, c1+c2+c3+c5, -c3],
    [-c5, -c1-c2, c1+c2+c3+c5, -c5],
    [0, 0, -c3-c5, -2*(c1+c2)],
    [-c4, c1+c2+c3+c4, -c1-c3, -c4],
    [c1+c2+c3+c4+c5, -c3-c4, -c2-c5, c1+c2+c3+c4+c5],
    [0, 0, c2+c3+c4+c5, -2*(c3+c4)],
    [0, 0, -c2-c4, 2*(c1+c2+c3+c4)],
]
for row in C_sym_rows:
    val = sp.expand(row[0] + row[3])  # dot with (1,0,0,1)
    coeffs = sp.Poly(val, r, s, t, u, v).coeffs() if val != 0 else [0]
    assert all(int(x) % 2 == 0 for x in coeffs), val

print("symbolic identities: OK (Q|X=Y=Z, Q|alternating, char2 q0 in ker C)")

# ---------------------------------------------------------------------------
# Exhaustive finite-field verification over F_2,F_3,F_5,F_7
# ---------------------------------------------------------------------------

for p in (2, 3, 5, 7):
    total = good_actual = mismatches = 0
    for free in product(range(p), repeat=5):
        c = list(free)
        c.append((-sum(free)) % p)
        if all(x == 0 for x in c):
            continue
        total += 1
        C = C_matrix(c, p)
        ker = nullspace(C, p, 4)
        good = all((x[1] - x[0]) % p == 0 and (x[3] - x[2]) % p == 0
                   for x in ker)
        if good:
            good_actual += 1

        c1, c2, c3, c4, c5, c6 = c
        Qv = (c1*c2 + c1*c3 + c1*c4 + c1*c5 + c2*c2 + c2*c3 + c2*c4 + c2*c5
              + c3*c3 + c3*c4 + c3*c5 + c4*c5) % p
        X = (c1 + c3 + c4) % p
        Y = (c4 + c5 + c6) % p
        Z = (c1 + c2 + c5) % p
        alt = ((c2 + c1) % p == 0 and (c3 + c1) % p == 0
               and (c4 - c1) % p == 0 and (c5 - c1) % p == 0
               and (c6 + c1) % p == 0)
        if p == 2:
            pred = False
        else:
            pred = (Qv != 0) or ((X == Y == Z) and not alt)
        if good != pred:
            mismatches += 1
            if mismatches <= 3:
                print("MISMATCH", p, c, good, pred, Qv, X, Y, Z, alt)
    print(f"F_{p}: nonzero_vectors={total}, kerC_subset_W={good_actual}, "
          f"mismatches={mismatches}")
    assert mismatches == 0

# ---------------------------------------------------------------------------
# One direct off-T_2 witness check: V=K^2 over F_3, f=z[x,y]
# (Q=0, X,Y,Z not all equal), constructed from a kernel vector.
# ---------------------------------------------------------------------------
p = 3
c = [0, 0, 0, 0, 1, (-1) % p]
ker = nullspace(C_matrix(c, p), p, 4)
bad = [vv for vv in ker if (vv[1] - vv[0]) % p or (vv[3] - vv[2]) % p]
assert bad
aa, cc, bb, dd = bad[0]

def mul4(x, y):
    a, v1, v2, c0 = x
    b, w1, w2, d0 = y
    return ((a*b) % p, (a*w1 + v1*d0) % p,
            (a*w2 + v2*d0) % p, (c0*d0) % p)

def add4(x, y):
    return tuple((x[i] + y[i]) % p for i in range(4))

def scal4(q, x):
    return tuple((q*z) % p for z in x)

def D4(x):
    a, _, _, c0 = x
    return ((a*aa + c0*bb) % p, 0, 0, (a*cc + c0*dd) % p)

coeff4 = {
    (0, 1, 2): c[0], (0, 2, 1): c[1], (1, 0, 2): c[2],
    (1, 2, 0): c[3], (2, 0, 1): c[4], (2, 1, 0): c[5],
}

def f4(xs):
    out = (0, 0, 0, 0)
    for sig, q in coeff4.items():
        cur = xs[sig[0]]
        for j in range(1, 3):
            cur = mul4(cur, xs[sig[j]])
        out = add4(out, scal4(q, cur))
    return out

basis4 = [(1, 0, 0, 0), (0, 1, 0, 0), (0, 0, 1, 0), (0, 0, 0, 1)]
for xs in product(basis4, repeat=3):
    lhs = D4(f4(xs))
    rhs = (0, 0, 0, 0)
    for pos in range(3):
        ys = list(xs)
        ys[pos] = D4(xs[pos])
        rhs = add4(rhs, f4(tuple(ys)))
    assert lhs == rhs
assert (aa - cc) % p != 0 or (bb - dd) % p != 0
print("V=K^2 over F_3, f=z[x,y]: explicit nonstandard f-derivation verified")

print("ALL EXACT CHECKS PASSED")
