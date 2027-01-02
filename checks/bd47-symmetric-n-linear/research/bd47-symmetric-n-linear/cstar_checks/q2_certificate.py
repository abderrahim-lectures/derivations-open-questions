#!/usr/bin/env python3
"""Exact certificate for the dim-2 counterexample on A = Q^2 (integer structure constants).

A = Q^2 with coordinatewise (!) multiplication, e1=(1,0), e2=(0,1), 1=(1,1).
omega((a,b),(c,d)) = a*d + b*c  (symmetric, integer Gram matrix [[0,1],[1,0]]).
phi(x1,x2,x3,x4) = omega(x1 x2, x3 x4) + omega(x1 x3, x2 x4) + omega(x1 x4, x2 x3).

We verify, with exact integers/symbolic polynomials (sympy, no floats):
  (a) phi is symmetric on all 4-tuples of basis vectors;
  (b) phi satisfies (9.6) on all basis tuples (which by multilinearity implies it
      holds on A^4: for A = Q^2 the condition x_i x_4 = 0 for i=1,2,3 forces the
      x_i to have zero 4-coordinate, and multilinearity reduces to basis tuples);
  (c) the diagonal is P(u,v) = 3*omega((u,v)^2,(u,v)^2) = 6*u^2*v^2;
  (d) there is no linear tau on Q^2 with tau(x^4) = P(x) for all x in Q^2:
      evaluating at (1,0), (0,1), (1,1) gives tau(e1)=0, tau(e2)=0, 6=0.
"""
import itertools
import sympy as sp


def mul(a, b):
    return (a[0] * b[0], a[1] * b[1])


def omega(a, b):
    return a[0] * b[1] + a[1] * b[0]


def phi(x1, x2, x3, x4):
    return (omega(mul(x1, x2), mul(x3, x4))
            + omega(mul(x1, x3), mul(x2, x4))
            + omega(mul(x1, x4), mul(x2, x3)))


e = [(1, 0), (0, 1)]
basis_vals = {}
for tup in itertools.product(range(2), repeat=4):
    basis_vals[tup] = phi(e[tup[0]], e[tup[1]], e[tup[2]], e[tup[3]])
print("phi on basis tuples (indices in {0,1}^4):")
for tup in sorted(basis_vals):
    print(tup, basis_vals[tup])

# (a) symmetry
for tup in itertools.product(range(2), repeat=4):
    for perm in itertools.permutations(range(4)):
        tup2 = tuple(tup[perm[i]] for i in range(4))
        assert basis_vals[tup] == basis_vals[tup2]
print("(a) symmetry on basis tuples: OK")

# (b) (9.6): i1 x e_{i4} = i2 x e_{i4} = i3 x e_{i4} = 0  iff i1=i2=i3 != i4
count_96 = 0
for tup in itertools.product(range(2), repeat=4):
    i1, i2, i3, i4 = tup
    if i1 != i4 and i2 != i4 and i3 != i4:
        count_96 += 1
        assert basis_vals[tup] == 0, tup
print(f"(b) (9.6) on basis tuples: {count_96} constraints checked, all values 0: OK")

# (c) symbolic diagonal
u, v = sp.symbols('u v')
x = (u, v)
P = phi(x, x, x, x)
P = sp.expand(P)
P_expected = sp.expand(3 * omega(mul(x, x), mul(x, x)))
assert P == P_expected == 6 * u**2 * v**2, (P, P_expected)
print("(c) diagonal P(u,v) =", P, " = 3*omega(x^2,x^2): OK")

# also print the basis coefficients c_m = phi on the corresponding multiset
print("basis multiset coefficients c_m:")
for m, tup in [((4, 0), (0, 0, 0, 0)), ((3, 1), (0, 0, 0, 1)),
               ((2, 2), (0, 0, 1, 1)), ((1, 3), (0, 1, 1, 1)), ((0, 4), (1, 1, 1, 1))]:
    print(f"  c_{m} = {basis_vals[tup]}")

# (d) no tau: tau(x^4) = alpha*u^4 + beta*v^4
# values P(1,0)=0, P(0,1)=0, P(1,1)=6
P10 = P.subs({u: 1, v: 0})
P01 = P.subs({u: 0, v: 1})
P11 = P.subs({u: 1, v: 1})
print(f"(d) P(1,0)={P10}, P(0,1)={P01}, P(1,1)={P11}")
assert P10 == 0 and P01 == 0 and P11 == 6
print("If P = tau(x^4) with tau(e1)=alpha, tau(e2)=beta, then alpha=P(1,0)=0, beta=P(0,1)=0,")
print("but P(1,1)=6 != alpha+beta=0: contradiction. Counterexample certified.")
