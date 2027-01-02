#!/usr/bin/env python3
"""Exact exhaustive checks over M_2(F_2) for the two m=3 identities.

No randomness and no floating point.  Matrices are pairs of 4-bit integers:
(a,b,c,d) represents [[a,b],[c,d]] over F_2.  There are exactly 16 matrices.
"""

from itertools import product

# Matrix multiplication over F_2, tuples (a,b,c,d)
def add(x, y):
    return tuple((x[i] ^ y[i]) for i in range(4))

def mul(x, y):
    a, b, c, d = x
    e, f, g, h = y
    return (
        (a * e + b * g) % 2,
        (a * f + b * h) % 2,
        (c * e + d * g) % 2,
        (c * f + d * h) % 2,
    )

ZERO = (0, 0, 0, 0)
ONE = (1, 0, 0, 1)
E11 = (1, 0, 0, 0)
E12 = (0, 1, 0, 0)
E21 = (0, 0, 1, 0)
E22 = (0, 0, 0, 1)

ALL = list(product((0, 1), repeat=4))

def neg(x):
    return tuple((-v) % 2 for v in x)

# A deliberately non-additive map G: M_2(F_2) -> M_2(F_2), supported at ONE and E12.
# G(0)=0, G(E11)=G(E22)=0, G(ONE)=E12, and G(z)=0 for all other z.
G_table = {z: ZERO for z in ALL}
G_table[ONE] = E12

def G(z):
    return G_table[z]

def E_adj(x):
    # a=E11, q=E11: E(x) = a*x*q = E11*x*E11
    return mul(mul(E11, x), E11)

def F_adj(y, z):
    # F(y,z) = -q*y*G(z) = E11*y*G(z) in characteristic 2
    return neg(mul(mul(E11, y), G(z)))

# Adjacent identity: a*x*F(y,z) + E(x)*y*G(z) = 0
adj_checks = 0
for x, y, z in product(ALL, repeat=3):
    lhs = add(mul(mul(E11, x), F_adj(y, z)), mul(mul(E_adj(x), y), G(z)))
    assert lhs == ZERO, (x, y, z, lhs)
    adj_checks += 1

# Non-additivity certificates.
assert add(E11, E22) == ONE
assert G(ONE) != add(G(E11), G(E22))
assert F_adj(ONE, ONE) != add(F_adj(ONE, E11), F_adj(ONE, E22))
assert E_adj(E11) != ZERO
assert F_adj(ONE, ONE) != ZERO

# Non-adjacent identity: a*x*F(y,z) + E(x,y)*z*b = 0
# Here a=E11, b=E22 and P: M_2(F_2)->M_2(F_2) is non-additive, P(ONE)=E12.
P_table = {z: ZERO for z in ALL}
P_table[ONE] = E12

def P(y):
    return P_table[y]

def E_na(x, y):
    # E(x,y) = a*x*P(y) = E11*x*P(y)
    return mul(mul(E11, x), P(y))

def F_na(y, z):
    # F(y,z) = -P(y)*z*b = P(y)*z*E22 in characteristic 2
    return neg(mul(mul(P(y), z), E22))

na_checks = 0
for x, y, z in product(ALL, repeat=3):
    lhs = add(mul(mul(E11, x), F_na(y, z)), mul(mul(E_na(x, y), z), E22))
    assert lhs == ZERO, (x, y, z, lhs)
    na_checks += 1

# Non-additivity certificates in the shared variable y.
assert add(E11, E22) == ONE
assert P(ONE) != add(P(E11), P(E22))
assert E_na(E11, ONE) != add(E_na(E11, E11), E_na(E11, E22))
assert E_na(E11, ONE) != ZERO
assert F_na(ONE, E22) != ZERO

print("M_2(F_2) exhaustive checks passed")
print(f"adjacent triples checked: {adj_checks}")
print(f"non-adjacent triples checked: {na_checks}")
print("nonadditivity witnesses: E11+E22=ONE; G(ONE)=E12; P(ONE)=E12")
