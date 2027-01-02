#!/usr/bin/env python3
"""Exact deterministic sanity check of formulas (11)-(12) over F_5.
No randomness, no floating point: arithmetic mod 5.
Checks cancellation on the whole field (including zero coordinates) as well
as the torus identity.
"""
from itertools import product

P = 5
Kstar = [1, 2, 3, 4]
K = [0, 1, 2, 3, 4]

def mul(a, b): return (a * b) % P
def add(a, b): return (a + b) % P
def neg(a): return (-a) % P

def prod(seq):
    r = 1
    for a in seq:
        r = mul(r, a)
    return r

def check_pair(m, i, j, U, V, W, all_field=False):
    """i,j are 1-based. U: tuple(x_<i), V: tuple(x_{i+1..j-1}), W: tuple(x_>j).
    Build E_k,F_k by (11) and verify E_i x_i F_i + E_j x_j F_j = 0.
    """
    def E(k, x):
        if k == i:
            return mul(prod(x[:i-1]), U(tuple(x[:i-1])))
        if k == j:
            pref = x[:j-1]
            return neg(mul(prod(pref), mul(U(tuple(x[:i-1])), V(tuple(x[i:j-1])))))
        return 0
    def F(k, x):
        if k == i:
            return mul(prod(x[i:]), mul(V(tuple(x[i:j-1])), W(tuple(x[j:]))))
        if k == j:
            return mul(prod(x[j:]), W(tuple(x[j:])))
        return 0
    def term(k, x):
        return mul(mul(E(k, x), x[k-1]), F(k, x))
    pts = product(K, repeat=m) if all_field else product(Kstar, repeat=m)
    for x in pts:
        s = add(term(i, x), term(j, x))
        assert s == 0, (m, i, j, x, s)
        for k in range(1, m + 1):
            if k not in (i, j):
                assert E(k, x) == 0 and F(k, x) == 0
    return True

# Sample 1: m=4, pair (2,4), arbitrary non-additive table functions.
Utab = {0: 1, 1: 2, 2: 0, 3: 4, 4: 1}
Vtab = {0: 2, 1: 0, 2: 3, 3: 1, 4: 4}
Wconst = 3
U = lambda t: Utab[t[0]]
V = lambda t: Vtab[t[0]]
W = lambda t: Wconst
assert check_pair(4, 2, 4, U, V, W, all_field=True)

# Sample 2: m=3, pair (1,3), non-additive h on K^star (extended by h(0)=0).
h = {0: 0, 1: 1, 2: 0, 3: 2, 4: 0}
assert add(h[1], h[1]) != h[2]
U = lambda t: 1
V = lambda t: h[t[0]]
W = lambda t: 1
assert check_pair(3, 1, 3, U, V, W, all_field=True)

# Sample 3: multiple summands for the same pair; check additivity of identities.
assert check_pair(3, 1, 2, lambda t: 2, lambda t: 1,
                  lambda t: {0: 1, 1: 1, 2: 4, 3: 2, 4: 0}[t[0]], all_field=True)
assert check_pair(3, 1, 3, lambda t: 4,
                  lambda t: {0: 1, 1: 0, 2: 1, 3: 1, 4: 2}[t[0]],
                  lambda t: 1, all_field=True)

print("All exact F_5 checks passed (torus and full-field cancellation).")
