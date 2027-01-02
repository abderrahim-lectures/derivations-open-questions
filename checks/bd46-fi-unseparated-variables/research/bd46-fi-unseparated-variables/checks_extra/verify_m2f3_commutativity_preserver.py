#!/usr/bin/env python3
"""Exact M_2(F_3) commutativity-preserving counterexample certificate.

Matrices are row-major integer tuples modulo 3.  The map phi zeroes the
diagonal and preserves the two off-diagonal entries.  All checks are exhaustive.
"""
from itertools import product

F = (0, 1, 2)
E = list(product(F, repeat=4))
ZERO = (0, 0, 0, 0)
I = (1, 0, 0, 1)
E11 = (1, 0, 0, 0)
E12 = (0, 1, 0, 0)
E21 = (0, 0, 1, 0)


def add(A, B):
    return tuple((x+y) % 3 for x, y in zip(A, B))


def smul(alpha, A):
    return tuple((alpha*x) % 3 for x in A)


def mul(A, B):
    a, b, c, d = A
    e, f, g, h = B
    return ((a*e+b*g) % 3, (a*f+b*h) % 3,
            (c*e+d*g) % 3, (c*f+d*h) % 3)


def comm(A, B):
    return add(mul(A, B), smul(2, mul(B, A)))


def phi(A):
    _, b, c, _ = A
    return (0, b, c, 0)


def span_I_A(A):
    return {add(smul(u, I), smul(v, A)) for u in F for v in F}


additive_checks = 0
for A in E:
    for B in E:
        assert phi(add(A, B)) == add(phi(A), phi(B))
        additive_checks += 1

# For every non-scalar 2x2 matrix A over F_3, C(A)=span{I,A}.
nonscalar_commutant_checks = 0
for A in E:
    if A in {smul(alpha, I) for alpha in F}:
        continue
    centralizer = {B for B in E if comm(A, B) == ZERO}
    assert centralizer == span_I_A(A), A
    nonscalar_commutant_checks += 1

commuting_pairs = 0
cp_checks = 0
for A in E:
    for B in E:
        if comm(A, B) == ZERO:
            commuting_pairs += 1
            assert comm(phi(A), phi(B)) == ZERO, (A, B)
            cp_checks += 1

assert phi(I) == ZERO
assert phi(E11) == ZERO and E11 not in {smul(alpha, I) for alpha in F}
range_phi = {phi(A) for A in E}
assert comm(E12, E21) != ZERO
assert E12 in range_phi and E21 in range_phi

# If phi=alpha*psi+mu*I with alpha nonzero and psi an automorphism or
# anti-automorphism, then phi(I)=0 implies ker(phi) consists only of scalars:
# phi(A)=0 => psi(A) is scalar => A is scalar.  But E11 is non-scalar and in
# ker(phi), so this standard form is impossible.  The range is noncommutative.
print("ring=M_2(F_3), elements=81; phi([[a,b],[c,d]])=[[0,b],[c,0]]")
print(f"additive_checks={additive_checks}; all passed")
print(f"nonscalar_commutant_checks={nonscalar_commutant_checks}; C(A)=span{{I,A}} for every non-scalar A")
print(f"commuting_pairs={commuting_pairs}; CP_checks={cp_checks}; all passed")
print(f"range_size={len(range_phi)}; range noncommutative: [E12,E21]={comm(E12, E21)}")
print("phi(I)=0 and non-scalar E11 lies in ker(phi), ruling out alpha*psi+mu*I with alpha nonzero")
print("ALL EXACT CHECKS PASSED")
