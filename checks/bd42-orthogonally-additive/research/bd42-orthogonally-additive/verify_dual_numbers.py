#!/usr/bin/env python3
"""Exact symbolic checks for the dual-numbers necessity example.

No floating point or randomized testing is used.  Symbols range over a field
of characteristic zero; all polynomial reductions are exact.
"""
import sympy as sp

a, b, c, d, lam, mu = sp.symbols("a b c d lambda mu")
eps = sp.symbols("varepsilon")

# A = F[eps]/(eps^2), x = a + b eps, y = c + d eps.
def mul(u, v):
    return sp.rem(sp.expand(u * v), eps**2, eps)

x = a + b * eps
y = c + d * eps
xy = mul(x, y)
print("xy =", xy)
assert sp.Poly(xy, eps).coeff_monomial(eps**0) == a*c
assert sp.Poly(xy, eps).coeff_monomial(eps) == a*d + b*c

# The zero-product equations ac=0, ad+bc=0 have the exact component cover
#   C1: a=b=0 (x=0), C2: c=d=0 (y=0), C3: a=c=0 (x,y in F eps).
# Indeed ac=0 gives a=0 or c=0.  If a=0, then bc=0; hence b=0
# (C1) or c=0 (C3).  If c=0, then ad=0; hence d=0 (C2) or a=0 (C3).
components = [
    ("C1 x=0", {a: 0, b: 0}),
    ("C2 y=0", {c: 0, d: 0}),
    ("C3 both in F*eps", {a: 0, c: 0}),
]
for name, sub in components:
    product_coords = (sp.expand(a*c).subs(sub),
                      sp.expand(a*d+b*c).subs(sub))
    print(name, ": product coordinates =", product_coords)
    assert product_coords == (0, 0)

# The asymmetric bilinear form beta(x,y)=a*d vanishes on every zero-product
# pair: on C1 and C3 because a=0, and on C2 because d=0.
beta = a*d
for name, sub in components:
    value = sp.expand(beta.subs(sub))
    print(name, ": beta =", value)
    assert value == 0

one = sp.Integer(1)
eps_el = eps
print("beta(1,eps) =", beta.subs({a: 1, b: 0, c: 0, d: 1}))
print("beta(eps,1) =", beta.subs({a: 0, b: 1, c: 1, d: 0}))
assert beta.subs({a: 1, b: 0, c: 0, d: 1}) == 1
assert beta.subs({a: 0, b: 1, c: 1, d: 0}) == 0
print("Thus beta cannot be tau(xy): both values would have to equal tau(eps).")

# An exact nonstandard OA cubic on the same (non-zpd) algebra.
# It comes from the symmetric trilinear form whose only nonzero basis value
# is phi(1,eps,eps)=1.
def P(u, v):
    return 3*u*v**2

oa_defect = sp.expand(P(a+c, b+d) - P(a, b) - P(c, d))
print("Formal OA defect before imposing xy=0:", oa_defect)
for name, sub in components:
    value = sp.expand(oa_defect.subs(sub))
    print(name, ": OA defect =", value)
    assert value == 0

x3 = mul(mul(x, x), x)
print("x^3 =", x3)
# A general linear T has T(1)=lambda and T(eps)=mu.
standard = sp.expand(lam*a**3 + mu*3*a**2*b)
difference = sp.Poly(sp.expand(P(a, b) - standard), a, b, lam, mu)
print("P(x) =", P(a, b))
print("general T(x^3) =", standard)
print("P(x)-T(x^3) =", difference.as_expr())
# The monomial a*b^2 occurs only in P, so no lambda,mu can make this zero.
assert sp.expand(P(a, b)).coeff(a, 1).coeff(b, 2) == 3
assert standard.coeff(a, 1).coeff(b, 2) == 0
print("The a*b^2 coefficient is 3 in P and 0 in every T(x^3).")
print("ALL EXACT CHECKS PASSED")
