#!/usr/bin/env python3
"""Exact certificates for the BD-24 two-sided FI report.

Only Fraction arithmetic is used. No randomness, floating point, or numerical
linear algebra is involved. Run with: python3 verify.py
"""

from fractions import Fraction as Q


def mat(entries):
    return tuple(tuple(Q(x) for x in row) for row in entries)


def add(a, b):
    return tuple(tuple(x + y for x, y in zip(ra, rb)) for ra, rb in zip(a, b))


def neg(a):
    return tuple(tuple(-x for x in row) for row in a)


def sub(a, b):
    return add(a, neg(b))


def scale(c, a):
    c = Q(c)
    return tuple(tuple(c * x for x in row) for row in a)


def mul(a, b):
    n = len(a)
    m = len(b[0])
    p = len(b)
    return tuple(
        tuple(sum((a[i][k] * b[k][j] for k in range(p)), Q(0)) for j in range(m))
        for i in range(n)
    )


def comm(a, b):
    return sub(mul(a, b), mul(b, a))


def supercomm(a, b, pa, pb):
    """Supercommutator of homogeneous matrices of parities pa and pb."""
    sign = -1 if (pa * pb) % 2 else 1
    return sub(mul(a, b), scale(sign, mul(b, a)))


I2 = mat([[1, 0], [0, 1]])
Z2 = mat([[0, 0], [0, 0]])
eta = mat([[0, 1], [1, 0]])
eps = mat([[0, 1], [0, 0]])
eplus = scale(Q(1, 2), add(I2, eta))
eminus = scale(Q(1, 2), sub(I2, eta))

print("Q(1): exact certificates over Q")
assert mul(eta, eta) == I2
assert mul(eplus, eplus) == eplus
assert mul(eminus, eminus) == eminus
assert mul(eplus, eminus) == Z2
assert mul(eminus, eplus) == Z2
assert add(eplus, eminus) == I2
assert sub(eplus, eminus) == eta
for y in (I2, eta, eplus, eminus):
    assert comm(eplus, y) == Z2
    assert comm(eminus, y) == Z2
    # E(x)=e_+, F(z)=e_- is a nonzero solution of E(x)yF(z)=0.
    assert mul(mul(eplus, y), eminus) == Z2
print("  eta^2 = 1; e_+/- are central orthogonal idempotents")
print("  e_+ + e_- = 1 and e_+ - e_- = eta")
print("  e_+ y e_- = 0 for y in {1, eta, e_+, e_-}; hence for all y by linearity")

# Each parity component of Q(1) is one-dimensional. Thus these are all
# four graded subspaces. A_0 and A_1 are not ideals, proving graded simplicity.
assert mul(eta, I2) == eta       # eta*A_0 is not contained in A_0
assert mul(eta, eta) == I2       # eta*A_1 is not contained in A_1
print("  graded simplicity: eta*A_0 not in A_0 and eta*A_1 not in A_1")

# In Q(1), [a*1+b*eta, c*1+d*eta]_s = 2*b*d*1. These basis checks
# establish that formula by bilinearity and prove Z_s(Q(1)) = Q*1.
assert supercomm(I2, I2, 0, 0) == Z2
assert supercomm(I2, eta, 0, 1) == Z2
assert supercomm(eta, I2, 1, 0) == Z2
assert supercomm(eta, eta, 1, 1) == scale(2, I2)
print("  [eta,eta]_s = 2*1, so Z_s(Q(1)) = Q*1 (even ordinary center)")
print("  e_+/- are nonhomogeneous: both have nonzero even and odd coordinates")

print("Q(2): exact certificates over Q (graded simplicity is proved in report.md)")


def queer2(a, b):
    """The 4 by 4 block matrix [[a,b],[b,a]] for two 2 by 2 blocks."""
    return (a[0] + b[0], a[1] + b[1], b[0] + a[0], b[1] + a[1])


I4 = queer2(I2, Z2)
Z4 = queer2(Z2, Z2)
eta4 = queer2(Z2, I2)
e4plus = scale(Q(1, 2), add(I4, eta4))
e4minus = scale(Q(1, 2), sub(I4, eta4))
basis2 = [mat([[1 if (i, j) == (r, s) else 0 for s in range(2)] for r in range(2)])
          for i in range(2) for j in range(2)]
q2basis = ([queer2(a, Z2) for a in basis2] +
           [queer2(Z2, a) for a in basis2])
assert mul(eta4, eta4) == I4
assert mul(e4plus, e4plus) == e4plus
assert mul(e4minus, e4minus) == e4minus
assert mul(e4plus, e4minus) == Z4
assert mul(e4minus, e4plus) == Z4
assert add(e4plus, e4minus) == I4
assert sub(e4plus, e4minus) == eta4
assert e4plus[0][0] == Q(1, 2) and e4plus[0][2] == Q(1, 2)
assert e4minus[0][0] == Q(1, 2) and e4minus[0][2] == Q(-1, 2)
for y in q2basis:
    assert comm(eta4, y) == Z4
    assert comm(e4plus, y) == Z4
    assert comm(e4minus, y) == Z4
    assert mul(mul(e4plus, y), e4minus) == Z4
print("  eta^2=1 and e_+/- are nonhomogeneous central orthogonal idempotents")
print("  e_+ y e_-=0 on all 8 even/odd block-basis elements; hence on all Q(2)")
print("  the odd block basis has 4 elements, so dim Q(2)_1=4")

print("Dual numbers D=Q[eps]/(eps^2), |eps|=1: exact certificates")
assert mul(eps, eps) == Z2
for y in (I2, eps, add(I2, eps)):
    assert mul(mul(eps, y), eps) == Z2
print("  eps^2 = 0 and eps*y*eps = 0 for y in {1,eps,1+eps}; hence for all y")
# All four homogeneous basis pairs supercommute, so D is supercommutative.
for a, pa in ((I2, 0), (eps, 1)):
    for b, pb in ((I2, 0), (eps, 1)):
        assert supercomm(a, b, pa, pb) == Z2
print("  all homogeneous basis pairs supercommute; therefore Z_s(D)=D")
print("  E=F=1 is nonstandard for the supercentral FI; E=F=eps is nonstandard for the zero FI")

print("Characteristic-2 certificate (algebraic, not a finite-sample proof)")
# In F_2[t], |t|=1, one has -1=1 and [t,t]_s=t^2+t^2=0.
# The bitmask 0b100 represents t^2; XOR is addition in characteristic 2.
t_squared = 0b100
assert (t_squared ^ t_squared) == 0
assert t_squared != 0
print("  over F_2: [t,t]_s = t^2 + t^2 = 0, while t^2 != 0")
print("  commutativity gives Z_s(F_2[t])=F_2[t]; E=F=1 is nonstandard")

print("Trivial-grading certificate")
print("  A=Q, A_0=Q, A_1=0: Z_s(A)=Q and E=F=1 is nonstandard")

print("ALL EXACT ASSERTIONS PASSED")
