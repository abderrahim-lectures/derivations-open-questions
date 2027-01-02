#!/usr/bin/env python3
"""Exact rational check: on T_2(Q), every orthogonally additive n-homogeneous
polynomial is standard for n = 2,...,8.

T_2 has basis (p,r,q) = (E11, E12, E22) with products
p^2=p, q^2=q, p r = r, r q = r, and all other products zero.
An n-homogeneous polynomial P(a,b,c) is orthogonally additive iff
P(x+y)=P(x)+P(y) for all x,y with xy=yx=0.

The two-sided zero-product variety of T_2 is covered by the zero components
y=0, x=0 and the two parametrized components
  Z_B: x=(a,b,0),  y=(0,-lam*b,lam*a)   (corresponds to c_x=d_y=0, a e+b f=0),
  Z_C: x=(0,b,c),  y=(mu*c,-mu*b,0)     (a_x=f_y=0, d b+e c=0).
These two identities are polynomial identities in (a,b,c,lam) and (mu,b,c),
so exact coefficient comparison over Q decides orthogonal additivity.
"""
import sympy as sp

a, b, c, lam, mu = sp.symbols('a b c lam mu')

def monomials(n):
    return [(i, j, n - i - j) for i in range(n + 1) for j in range(n + 1 - i)]

for n in range(2, 9):
    monos = monomials(n)
    ps = sp.symbols('p0:' + str(len(monos)))
    def P(x, y, z):
        return sum(ps[k] * x**monos[k][0] * y**monos[k][1] * z**monos[k][2]
                   for k in range(len(monos)))
    # component Z_B: x=(a,b,0), y=(0,-lam*b,lam*a)
    expr1 = sp.expand(P(a, b - lam * b, lam * a) - P(a, b, 0) - P(0, -lam * b, lam * a))
    # component Z_C: x=(0,b,c), y=(mu*c,-mu*b,0)
    expr2 = sp.expand(P(mu * c, b - mu * b, c) - P(0, b, c) - P(mu * c, -mu * b, 0))
    eqs = []
    for expr in (expr1, expr2):
        poly = sp.Poly(expr, a, b, c, lam, mu)
        for mon, coef in poly.terms():
            cf = sp.expand(coef)
            if cf != 0:
                eqs.append(cf)
    A = sp.Matrix([[sp.expand(e).coeff(pk) for pk in ps] for e in eqs])
    ns = A.nullspace()
    # standard forms: T(x^n) for T in T_2^*, basis T(p),T(r),T(q).
    # x^n = a^n p + b * h_{n-1}(a,c) r + c^n q, h = sum_{j=0}^{n-1} a^{n-1-j} c^j.
    h = sum(a**(n - 1 - j) * c**j for j in range(n))
    std_exprs = [a**n, b * h, c**n]
    std_vecs = []
    for expr in std_exprs:
        pol = sp.Poly(sp.expand(expr), a, b, c)
        std_vecs.append([pol.coeff_monomial(a**m[0] * b**m[1] * c**m[2]) for m in monos])
    S = sp.Matrix.hstack(*[sp.Matrix(v) for v in std_vecs])
    rS = S.rank()
    assert rS == 3, (n, rS)
    Nmat = sp.Matrix.hstack(*[sp.Matrix(v) for v in ns]) if ns else sp.zeros(len(ps), 0)
    rN = Nmat.rank()
    rNS = sp.Matrix.hstack(Nmat, S).rank() if rN else rS
    inter = rN + rS - rNS
    print(f"T_2 over Q, n={n}: orthogonally additive dimension {rN}, "
          f"standard dimension {rS}, intersection {inter}, "
          f"all standard: {rN == inter}")
    assert rN == 3 and inter == 3, (n, rN, rS, inter)

print("ALL T2 POSITIVE CHECKS PASSED")
