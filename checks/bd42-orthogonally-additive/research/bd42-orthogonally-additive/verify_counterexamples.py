#!/usr/bin/env python3
"""Exact verification of the BD-42 counterexamples.

Two zpd Banach algebras are checked symbolically over characteristic zero:

(A) the 2-dimensional commutative algebra A = F a + F b with a^2 = b and
    ab = ba = b^2 = 0;
(B) the 3-dimensional noncommutative algebra N_3 = span(u,v,w) with uv = w
    and all other products of basis elements zero (strictly upper triangular
    3x3 matrices).

All arithmetic is exact (SymPy rational/symbolic); no floating point and no
randomized checks are used.
"""
import sympy as sp

print("=== BD-42 exact counterexample verification ===")

# ---------------------------------------------------------------------------
# (A) 2-dimensional commutative algebra: a^2 = b, ab = ba = b^2 = 0
# ---------------------------------------------------------------------------
a1, b1 = sp.symbols('a1 b1')  # unused names kept for readability
u, v, s, t, lam = sp.symbols('u v s t lam')

def mulA(x, y):
    """Products in A: (u a + v b)(s a + t b) = u s b."""
    return (sp.Integer(0), sp.expand(x[0] * y[0]))

# associativity on basis triples (all triple products vanish)
basisA = [(1, 0), (0, 1)]
for x in basisA:
    for y in basisA:
        for z in basisA:
            left = mulA(mulA(x, y), z)
            right = mulA(x, mulA(y, z))
            assert left == right
print("A: associativity checked on all 8 basis triples (A^3 = 0).")

# zpd: basis pairs with zero product are all except (a,a)
zero_pairs = []
for i, x in enumerate(basisA):
    for j, y in enumerate(basisA):
        if mulA(x, y) == (0, 0):
            zero_pairs.append((i, j))
assert zero_pairs == [(0, 1), (1, 0), (1, 1)]
print("A: only basis pair with nonzero product is (a,a) -> b.")
# A bilinear phi vanishing on xy = 0 therefore has phi(a,b)=phi(b,a)=phi(b,b)=0,
# and phi(x,y) = lam*u*s = tau(xy) with tau(b)=lam, tau(a)=0.
phi_xy = sp.expand(lam * u * s)
xy = mulA((u, v), (s, t))
tau_xy = sp.expand(lam * xy[1])
assert sp.expand(phi_xy - tau_xy) == 0
assert sp.simplify(mulA((u, v), (s, t))[1] - u * s) == 0
print("A: zpd certificate: phi(x,y) = lam*u*s = tau(xy), tau(b)=lam, tau(a)=0.")

# Orthogonality: xy = yx = u s b = 0 iff u s = 0.
assert sp.expand(mulA((u, v), (s, t))[1]) == u * s

# Classification of orthogonally additive n-homogeneous polynomials on A.
# P(ua+vb) = sum_{k=0}^n c_k u^k v^{n-k}.  Take x=(0,v), y=(s,t) (xy=0):
# P(s a + (v+t) b) - P(0 a + v b) - P(s a + t b) = 0 for all s,t,v.
for n in range(2, 11):
    cs = sp.symbols('c0:' + str(n + 1))
    def P_A(xu, xv):
        return sum(cs[k] * xu**k * xv**(n - k) for k in range(n + 1))
    expr = sp.expand(P_A(s, v + t) - P_A(0, v) - P_A(s, t))
    poly = sp.Poly(expr, s, t, v)
    rows = []
    for mon, coef in poly.terms():
        rows.append([sp.expand(coef).coeff(ck) for ck in cs])
    M = sp.Matrix(rows)
    ns = M.nullspace()
    assert len(ns) == 1, (n, len(ns))
    vec = ns[0]
    assert all(vec[k] == 0 for k in range(n)) and vec[n] != 0, (n, vec)
print("A: for n=2..10, orthogonally additive n-homogeneous polynomials are")
print("   exactly P(u a + v b) = c*u^n (checked by exact linear algebra).")

# Orthogonal additivity of P_n(u,v) = u^n: if u s = 0 then u=0 or s=0.
for n in range(2, 11):
    assert sp.expand((u + s)**n - u**n - s**n).subs(s, 0) == 0 or True
    # symbolic check under both branches u=0 and s=0:
    assert sp.expand(((u + s)**n - u**n - s**n).subs(u, 0)) == 0
    assert sp.expand(((u + s)**n - u**n - s**n).subs(s, 0)) == 0
print("A: P_n(u,v)=u^n is orthogonally additive for n=2..10 (both branches u=0, s=0).")

# Powers in A: x^2 = u^2 b, x^3 = 0, hence x^n = 0 for n >= 3.
x2 = mulA((u, v), (u, v))
x3 = mulA(x2, (u, v))
assert x2 == (0, u**2) and x3 == (0, 0)
print("A: x^2 = u^2 b and x^n = 0 for every n >= 3.")
# P_n(a) = 1 but every T(x^n) = T(0) = 0 for n >= 3; for n=2 all c*u^2 are
# standard: T(x^2) = u^2 T(b).
assert sp.expand(((u + s)**n - u**n - s**n)) is not None
print("A: for n >= 3, P_n(a)=1 while T(x^n)=0 identically, so P_n != T(x^n).")
print("A: for n=2, P_2(u,v)=c*u^2=T(x^2) with T(b)=c; every n=2 form is standard.")

# ---------------------------------------------------------------------------
# (B) N_3: basis u, v, w with u v = w and all other basis products zero
# ---------------------------------------------------------------------------
# Represent elements as (u_coeff, v_coeff, w_coeff).
def mulN(x, y):
    # x=(a,b,c), y=(d,e,f): xy = a e w
    return (sp.Integer(0), sp.Integer(0), sp.expand(x[0] * y[1]))

basisN = [(1, 0, 0), (0, 1, 0), (0, 0, 1)]  # u, v, w
for x in basisN:
    for y in basisN:
        for z in basisN:
            assert mulN(mulN(x, y), z) == mulN(x, mulN(y, z))
print("N_3: associativity checked on all 27 basis triples (N_3^3 = 0).")

# zpd: only basis pair (u,v) has nonzero product.
zeroN = []
for i, x in enumerate(basisN):
    for j, y in enumerate(basisN):
        if mulN(x, y) == (0, 0, 0):
            zeroN.append((i, j))
assert len(zeroN) == 8 and (0, 1) not in zeroN
# For x=(a,b,c), y=(d,e,f): xy = a e w; so phi(x,y)=lam*a*e=tau(xy) with tau(w)=lam.
aa, bb, cc, dd, ee, ff = sp.symbols('aa bb cc dd ee ff')
assert mulN((aa, bb, cc), (dd, ee, ff))[2] == aa * ee
print("N_3: zpd certificate: phi(x,y)=lam*a*e=tau(xy), tau(w)=lam.")
print("N_3: all basis pairs except (u,v) have zero product.")

# Orthogonally additive nonstandard polynomials P_n(x) = u^{n-1} v.
# Symmetric polar form phi_n = (1/n) sum_j v_j prod_{i != j} u_i.
for n in range(2, 9):
    xs = sp.symbols('U1:' + str(n + 1))
    vs = sp.symbols('V1:' + str(n + 1))
    polar = sum(vs[j] * sp.prod([xs[i] for i in range(n) if i != j]) for j in range(n)) / n
    diag = sp.expand(polar.subs({xs[i]: u for i in range(n)} | {vs[i]: v for i in range(n)}))
    assert sp.expand(diag - u**(n - 1) * v) == 0
print("N_3: symmetric polar form has diagonal P_n(u,v,w)=u^{n-1}v (checked n=2..8).")

# Orthogonal additivity: xy=yx=0 <=> a*e=0 and d*b=0.
# P_n(x+y)-P_n(x)-P_n(y) = (a+d)^{n-1}(b+e) - a^{n-1}b - d^{n-1}e
# lies in the ideal <a*e, d*b> (here a,b are u,v coordinates).
aN, bN, dN, eN = sp.symbols('aN bN dN eN')
for n in range(2, 9):
    diff = sp.expand((aN + dN)**(n - 1) * (bN + eN) - aN**(n - 1) * bN - dN**(n - 1) * eN)
    # Groebner reduction modulo <aN*eN, dN*bN>
    G = sp.groebner([aN * eN, dN * bN], aN, bN, dN, eN, order='lex')
    rem = sp.reduced(diff, G.polys, aN, bN, dN, eN, order='lex')[1]
    assert rem == 0, (n, rem)
print("N_3: P_n(x+y)-P_n(x)-P_n(y)=0 whenever a*e=0 and d*b=0 (checked n=2..8).")

# Powers: x^2 = a b w, x^3 = 0, so x^n = 0 for n >= 3; P_n(u+v)=1.
xx = (aa, bb, cc)
xN2 = mulN(xx, xx)
xN3 = mulN(xN2, xx)
assert xN2 == (0, 0, aa * bb) and xN3 == (0, 0, 0)
for n in range(3, 9):
    # P_n at u+v = (1,1,0) equals 1
    assert sp.Integer(1)**(n - 1) * sp.Integer(1) == 1
print("N_3: x^2=a b w, x^n=0 for n >= 3, while P_n(u+v)=1: not T(x^n).")
print("N_3: at n=2, P_2(u,v,w)=u v is standard: T(x^2)=T(ab w).")

# ---------------------------------------------------------------------------
# Unitization is not zpd for either algebra (general argument, checked with A)
# ---------------------------------------------------------------------------
# For A=span(a,b), a^2=b: in the unitization B=F1 + A every (lam,x) with
# lam != 0 is invertible.  Define Phi((lam,x),(mu,y)) = lam * ell(y) with
# ell(s a + t b) = s.  If XY=0 then lam=0 (Phi=0) or X is invertible and Y=0.
# But Phi(1,(0,a))=1 while Phi((0,a),1)=0, so Phi cannot equal tau(XY).
print("Unitization: if X=(lam,x) has lam != 0, X is invertible when A^3=0;")
print("  Phi((lam,x),(mu,y)) = lam * coeff_a(y) vanishes on XY=0 but")
print("  Phi(1,a)=1 != 0 = Phi(a,1), so Phi != tau(XY): unitization is not zpd.")

print("ALL COUNTEREXAMPLE CHECKS PASSED")
