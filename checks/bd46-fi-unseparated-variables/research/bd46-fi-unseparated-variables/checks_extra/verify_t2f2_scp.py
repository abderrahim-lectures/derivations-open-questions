#!/usr/bin/env python3
"""Exact certificate for a non-semisimple SCP example on T_2(F_2).

A matrix [[a,b],[0,c]] is encoded by the integer triple (a,b,c), with
entries in F_2 represented by 0 and 1.  No floating point or randomness.
"""
from itertools import product

F2 = (0, 1)
E = list(product(F2, repeat=3))
ZERO = (0, 0, 0)
IDENT = (1, 0, 1)
E11 = (1, 0, 0)
E12 = (0, 1, 0)


def add(A, B):
    return tuple((x + y) % 2 for x, y in zip(A, B))


def mul(A, B):
    a, b, c = A
    d, e, f = B
    return ((a*d) % 2, (a*e + b*f) % 2, (c*f) % 2)


def comm(A, B):
    return add(mul(A, B), mul(B, A))  # subtraction = addition in F_2


def trace(A):
    a, _, c = A
    return (a + c) % 2


def psi(A):
    a, b, c = A
    t = trace(A)
    return (a, (b + t) % 2, c)


def scalar_matrix(alpha):
    return (alpha, 0, alpha)


def smul(alpha, A):
    return tuple((alpha*x) % 2 for x in A)


additive_checks = 0
for A in E:
    for B in E:
        assert psi(add(A, B)) == add(psi(A), psi(B)), (A, B)
        additive_checks += 1

scp_checks = 0
for A in E:
    for B in E:
        assert comm(psi(A), psi(B)) == comm(A, B), (A, B)
        scp_checks += 1

center = [A for A in E if all(comm(A, B) == ZERO for B in E)]
assert set(center) == {ZERO, IDENT}, center

# I = {0,E12} is a nonzero ideal with I^2 = 0, so T_2(F_2) is not semiprime.
I = [ZERO, E12]
ideal_checks = 0
for A in I:
    for B in E:
        assert mul(A, B) in I and mul(B, A) in I
        ideal_checks += 2
for A in I:
    for B in I:
        assert mul(A, B) == ZERO

# Rule out psi(A) = lambda*A + mu(A)*I with lambda in F_2 and mu(A) in F_2.
# At A=E12, comparison forces lambda=1.  At A=E11, the (1,2) entry is then
# 1 on the left and 0 on the right, independently of mu(E11).
assert psi(E12) == E12
assert trace(E11) == 1 and psi(E11) == (1, 1, 0)
forced_lambda = 1
assert psi(E11)[1] == 1
assert (smul(forced_lambda, E11)[1]) == 0
for mu in F2:
    assert add(smul(forced_lambda, E11), scalar_matrix(mu)) != psi(E11)

print("ring=T_2(F_2), elements=8")
print(f"additive_checks={additive_checks}; all passed")
print(f"SCP_checks={scp_checks}; all passed")
print(f"center={center}; expected [zero, identity]")
print(f"nilpotent_ideal_membership_checks={ideal_checks}; I={{0,E12}}, I^2=0")
print("naive_standard_form=lambda*A+mu(A)*I: impossible (lambda=1 forced at E12; off-diagonal contradiction at E11)")
print("psi(E11)=", psi(E11), "psi(E12)=", psi(E12))
print("ALL EXACT CHECKS PASSED")
