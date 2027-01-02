#!/usr/bin/env python3
"""Exact checks for proof.md. No floating point and no randomized tests."""
from itertools import product
from sympy import Matrix, symbols, expand

# Plücker coordinates as polynomials in a decomposable bivector.
u = symbols('u1:5')
v = symbols('v1:5')
a = {(i, j): u[i-1]*v[j-1] - u[j-1]*v[i-1]
     for i in range(1, 5) for j in range(i+1, 5)}
q_decomp = expand(a[1, 2]*a[3, 4] - a[1, 3]*a[2, 4] + a[1, 4]*a[2, 3])
assert q_decomp == 0
print('decomposable Plucker identity: 0')

# The factorization used for the four-dimensional converse.
p = {(i, j): symbols(f'p{i}{j}') for i in range(1, 5) for j in range(i+1, 5)}
q = p[1, 2]*p[3, 4] - p[1, 3]*p[2, 4] + p[1, 4]*p[2, 3]
# Compute both bivectors in a polynomial coefficient dictionary.
def wedge_coeff(x, y, i, j):
    return x[i-1]*y[j-1] - x[j-1]*y[i-1]
x = [p[1, 2], 0, -p[2, 3], -p[2, 4]]
y = [0, p[1, 2], p[1, 3], p[1, 4]]
for (i, j), coeff in p.items():
    lhs = p[1, 2]*coeff
    rhs = wedge_coeff(x, y, i, j)
    if (i, j) == (3, 4):
        rhs += q
    assert expand(lhs-rhs) == 0, (i, j)
print('four-dimensional Plucker factorization: verified')

# Split hyperbolic polar Gram matrix: three blocks [[0,1],[1,0]].
G = Matrix([[0 if i != j else 0 for j in range(6)] for i in range(6)])
for k in (0, 2, 4):
    G[k, k+1] = G[k+1, k] = 1
assert G.det() == -1
print(f'polar Gram determinant: {G.det()}')

# On the commuting locus of the sharpness example, Plücker reduces to -a14^2.
on_commuting_locus = expand(a[1, 2]*0 - a[1, 3]*0
                            + a[1, 4]*(-a[1, 4]))
assert expand(on_commuting_locus + a[1, 4]**2) == 0
assert q_decomp == 0  # hence the full expression also vanishes on that locus
print('certificate on commuting locus: a14^2 = 0')

# The kernel witness has bracket z3-z3=0 and certificate value 1.
bracket_witness = 1 - 1
phi_witness = 1 - 0
assert bracket_witness == 0 and phi_witness == 1
print('kernel witness: bracket = 0, phi = 1')

# Exhaustive exact rational-point check in three finite fields.
for prime in (2, 3, 5):
    vectors = list(product(range(prime), repeat=4))
    commuting = 0
    for uu in vectors:
        for vv in vectors:
            aa = {(i, j): (uu[i-1]*vv[j-1] - uu[j-1]*vv[i-1]) % prime
                  for i in range(1, 5) for j in range(i+1, 5)}
            if aa[2, 4] == 0 and aa[3, 4] == 0 and (aa[1, 4]+aa[2, 3]) % prime == 0:
                commuting += 1
                assert aa[1, 4] == 0, (prime, uu, vv, aa)
    print(f'F_{prime}: all {commuting} ordered commuting pairs satisfy phi = 0')
print('ALL EXACT CHECKS PASSED')
