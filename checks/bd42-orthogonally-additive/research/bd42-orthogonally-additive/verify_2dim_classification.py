#!/usr/bin/env python3
"""Exact verification for the 2-dimensional counterexample to BD-42.

All arithmetic is exact (integer/rational/symbolic SymPy). No floating point,
no random testing.
"""
import sympy as sp
from itertools import product

x = sp.symbols('x')  # unused placeholder to keep namespace clean

def zero_vec(d):
    return tuple([sp.Integer(0)] * d)

def make_table(d, entries):
    """entries: dict (i,j) -> tuple length d (default zero)."""
    tab = [[zero_vec(d) for _ in range(d)] for _ in range(d)]
    for (i, j), v in entries.items():
        assert len(v) == d
        tab[i][j] = tuple(sp.Integer(a) for a in v)
    return tab

def addv(u, v):
    return tuple(a + b for a, b in zip(u, v))

def scal(c, v):
    return tuple(sp.expand(c * a) for a in v)

def mul(tab, u, v):
    d = len(tab)
    out = zero_vec(d)
    for i in range(d):
        for j in range(d):
            out = addv(out, scal(sp.expand(u[i] * v[j]), tab[i][j]))
    return tuple(sp.expand(a) for a in out)

def assoc_ok(tab):
    d = len(tab)
    for i, j, k in product(range(d), repeat=3):
        # (e_i e_j) e_k
        left = zero_vec(d)
        for l in range(d):
            left = addv(left, scal(tab[i][j][l], tab[l][k]))
        # e_i (e_j e_k)
        right = zero_vec(d)
        for l in range(d):
            right = addv(right, scal(tab[j][k][l], tab[i][l]))
        if any(sp.simplify(a - b) != 0 for a, b in zip(left, right)):
            return False
    return True

def zpd_dimensions(tab):
    """Return (rank mu, dim ker mu, dim span of zero-product BASIS tensors).

    If last equals middle, the algebra is zpd (finite-dimensional criterion
    Z = ker mu, using the obvious inclusion span(basis zero tensors) <= Z <= ker mu).
    """
    d = len(tab)
    ncol = d * d
    M = sp.zeros(d, ncol)
    for i in range(d):
        for j in range(d):
            col = i * d + j
            for k in range(d):
                M[k, col] = tab[i][j][k]
    rank_mu = M.rank()
    ker_dim = ncol - rank_mu
    zb = []
    for i in range(d):
        for j in range(d):
            if all(a == 0 for a in tab[i][j]):
                vec = [sp.Integer(0)] * ncol
                vec[i * d + j] = sp.Integer(1)
                zb.append(vec)
    if zb:
        Zb = sp.Matrix.hstack(*[sp.Matrix(v) for v in zb])
        rank_zb = Zb.rank()
    else:
        rank_zb = 0
    return rank_mu, ker_dim, rank_zb

# ---------------------------------------------------------------------------
# 1. Algebras
# ---------------------------------------------------------------------------
# Basis 0=a, 1=b for the counterexample A
A_tab = make_table(2, {
    (0, 0): (0, 1),   # a^2 = b
})
# B: basis 0=e (idempotent), 1=z annihilator
B_tab = make_table(2, {
    (0, 0): (1, 0),
})
# L2: basis 0=e, 1=f; e^2=e, ef=f, fe=f^2=0
L2_tab = make_table(2, {
    (0, 0): (1, 0),
    (0, 1): (0, 1),
})
# R2: basis 0=e, 1=f; e^2=e, fe=f, ef=f^2=0
R2_tab = make_table(2, {
    (0, 0): (1, 0),
    (1, 0): (0, 1),
})
# F x F: orthogonal idempotents
F2_tab = make_table(2, {
    (0, 0): (1, 0),
    (1, 1): (0, 1),
})
# zero algebra
ZERO_tab = make_table(2, {})
# dual numbers: basis 0=1, 1=eps; eps^2=0
DUAL_tab = make_table(2, {
    (0, 0): (1, 0),
    (0, 1): (0, 1),
    (1, 0): (0, 1),
})
# C over R: basis 0=1, 1=i; i^2=-1
CR_tab = make_table(2, {
    (0, 0): (1, 0),
    (0, 1): (0, 1),
    (1, 0): (0, 1),
    (1, 1): (-1, 0),
})

algebras = [
    ("A (a^2=b, other products 0)", A_tab, True),
    ("B (e^2=e, z annihilator)", B_tab, True),
    ("L2 (e^2=e, ef=f)", L2_tab, True),
    ("R2 (e^2=e, fe=f)", R2_tab, True),
    ("F x F", F2_tab, True),
    ("zero 2-dim algebra", ZERO_tab, True),
    ("dual numbers", DUAL_tab, False),
    ("C over R", CR_tab, False),
]

print("=== Associativity and finite-dimensional zpd dimension tests ===")
for name, tab, expect_zpd in algebras:
    assert assoc_ok(tab), name
    rm, ker, rz = zpd_dimensions(tab)
    certified = (rz == ker)
    print(f"{name}: associative=True rank(mu)={rm} dim(ker mu)={ker} "
          f"dim(span basis zero tensors)={rz} certified_zpd_by_dimension={certified}")
    if expect_zpd:
        assert certified, name
    else:
        assert not certified, name

# ---------------------------------------------------------------------------
# 2. Symbolic verification of the counterexample A
# ---------------------------------------------------------------------------
u, v, s, t, r, q, lam = sp.symbols('u v s t r q lam')
a_vec = (sp.Integer(1), sp.Integer(0))
b_vec = (sp.Integer(0), sp.Integer(1))
x_vec = (u, v)
y_vec = (s, t)
z_vec = (r, q)
xy = mul(A_tab, x_vec, y_vec)
yx = mul(A_tab, y_vec, x_vec)
assert xy == (sp.Integer(0), sp.expand(u * s))
assert yx == (sp.Integer(0), sp.expand(u * s))
print("\n=== Counterexample A: products ===")
print("xy =", xy, " yx =", yx)

# Basis-zero constraints on a general bilinear form
cs = sp.symbols('c00 c01 c10 c11')
C = sp.Matrix([[cs[0], cs[1]], [cs[2], cs[3]]])
# columns (e_i,e_j) for zero products on basis
eqs = []
for i in range(2):
    for j in range(2):
        prodv = A_tab[i][j]
        if all(a == 0 for a in prodv):
            eqs.append(C[i, j])
sol = sp.solve(eqs, cs, dict=True)
assert len(sol) == 1
free_params = [c for c in cs if c not in sol[0]]
assert len(free_params) == 1
lamsym = free_params[0]
# substitute all determined variables as zero
Cz = C.subs(sol[0])
phi_expr = sp.expand((sp.Matrix([[u, v]]) * Cz * sp.Matrix([[s], [t]]))[0])
print("Basis-zero constraints give bilinear form phi(x,y) =", phi_expr)
# Normalize to phi(u,v)=u*s
assert sp.expand(phi_expr - lamsym * u * s) == 0
# tau(b)=lambda, tau(a)=0: tau(xy)=lambda*u*s
tau_xy = lamsym * xy[1]
assert sp.expand(phi_expr - tau_xy) == 0
print("zpd identity phi(x,y) = tau(xy) verified symbolically (tau(b)=lambda, tau(a)=0).")

# Verify that the only forms vanishing on basis zero pairs also vanish on ALL zero products
# (automatic: phi=lambda*u*s, xy=us*b, so xy=0 => us=0 => phi=0).
assert sp.Poly(sp.expand(phi_expr), u, s).rem(sp.Poly(u * s, u, s)).as_expr() == 0
# Property B: phi(xy,z)=tau((xy)z), phi(x,yz)=tau(x(yz)); A^3=0
xyz = mul(A_tab, xy, z_vec)
xyz2 = mul(A_tab, x_vec, mul(A_tab, y_vec, z_vec))
assert all(sp.expand(c) == 0 for c in xyz)
assert all(sp.expand(c) == 0 for c in xyz2)
print("A^3=0 verified symbolically: phi(xy,z)=phi(x,yz)=0 (property B).")

# No approximate identity: e a is always in F*b, while a is not.
e1, e2 = sp.symbols('e1 e2')
e_vec = (e1, e2)
ea = mul(A_tab, e_vec, a_vec)
ae = mul(A_tab, a_vec, e_vec)
assert ea == (sp.Integer(0), sp.expand(e1))
assert ae == (sp.Integer(0), sp.expand(e1))
# no solution to ea = a
assert sp.solve([ea[0] - 1, ea[1] - 0], [e1, e2], dict=True) == []
print("No left/right approximate identity: e*a=a*e=(0,e1) never equals a=(1,0).")

# ---------------------------------------------------------------------------
# 3. Orthogonally additive n-homogeneous polynomials on A
# ---------------------------------------------------------------------------
print("\n=== Orthogonal additivity and standard forms on A ===")
for n in range(2, 11):
    diff = sp.expand((u + s)**n - u**n - s**n)
    rem = sp.Poly(diff, u, s).rem(sp.Poly(u * s, u, s))
    assert rem.as_expr() == 0
    print(f"n={n}: (u+s)^n - u^n - s^n is divisible by u*s (remainder 0) => OA on A.")

# Full characterization: P(ua+vb)=sum c_k u^k v^(n-k) is OA iff c_0=...=c_{n-1}=0
for n in range(2, 7):
    c = sp.symbols('c0:' + str(n + 1))
    def P(uu, vv):
        return sum(c[k] * uu**k * vv**(n - k) for k in range(n + 1))
    expr = sp.expand(P(s, t + v) - P(0, v) - P(s, t))
    poly = sp.Poly(expr, s, t, v)
    rows = []
    for monom, coeff in poly.terms():
        row = [sp.expand(coeff).coeff(ck) for ck in c]
        if any(val != 0 for val in row):
            rows.append(row)
    M = sp.Matrix(rows)
    ns = M.nullspace()
    assert len(ns) == 1, (n, ns)
    vec = ns[0]
    # normalize last entry to 1 if nonzero
    assert vec[-1] != 0
    vec = [sp.simplify(z / vec[-1]) for z in vec]
    assert vec == [sp.Integer(0)] * n + [sp.Integer(1)], (n, vec)
    print(f"n={n}: OA coefficients nullspace is exactly span of u^n.")

# Powers and nonstandardness
print("\n=== Powers x^n and standard forms ===")
for n in range(2, 9):
    xpow = x_vec
    for _ in range(n - 1):
        xpow = mul(A_tab, xpow, x_vec)
    if n == 2:
        assert xpow == (sp.Integer(0), sp.expand(u**2))
        print("n=2: x^2 =", xpow, "=> P_2=u^2 = T(x^2) with T(b)=1 (standard).")
    else:
        assert all(sp.expand(c) == 0 for c in xpow)
        print(f"n={n}: x^n = 0 for all x.")
assert sp.expand(mul(A_tab, a_vec, a_vec)[1] - 1) == 0
print("P_n(a)=1 for every n; for n>=3 x^n=0, so no T satisfies P_n(x)=T(x^n).")

# Polar form diagonal
u1, u2, u3 = sp.symbols('u1 u2 u3')
assert sp.expand(u1 * u2 * u3).subs({u1: u, u2: u, u3: u}) == sp.expand(u**3)
print("Polar form prod u_j is symmetric trilinear and has diagonal u^3.")

# ---------------------------------------------------------------------------
# 4. Non-zpd witnesses for dual numbers and C over R (radical membership)
# ---------------------------------------------------------------------------
print("\n=== Non-zpd witnesses ===")
# Dual numbers: phi(x,y)=a*d where x=a+b*eps, y=c+d*eps.
aa, bb, cc, dd = sp.symbols('aa bb cc dd')
G_dual = sp.groebner([aa * cc, aa * dd + bb * cc], aa, bb, cc, dd, order='lex')
# Show aa*dd vanishes on the zero-product variety (some power in ideal).
pw = sp.Integer(1)
found = False
for k in range(1, 8):
    pw = sp.expand((aa * dd)**k)
    if G_dual.reduce(pw)[1] == 0:
        print(f"Dual numbers: (a*d)^{k} reduces to 0 modulo <ac, ad+bc>; phi(1,eps)=1 vanishes on all zero products.")
        found = True
        break
assert found
# Not tau(xy): show impossible by direct linear equations for tau(1)=p, tau(eps)=q.
p, qq = sp.symbols('p qq')
tau_vals = {
    'tau(1)=phi(1,1)=0': p == 0,
    'tau(eps)=phi(1,eps)=1': qq == 1,
    'tau(eps)=phi(eps,1)=0': qq == 0,
}
assert not sp.solve(list(tau_vals.values()), [p, qq], dict=True)
print("Dual numbers: phi(1,eps)=1, phi(eps,1)=0 contradicts tau(xy).")

# C over R: zero products are only trivial over R (C is a division algebra).
# phi(a+bi,c+di)=a*d is R-bilinear and vanishes whenever the product is zero.
# Exact real-norm certificate:
norm_id = sp.expand((aa * cc - bb * dd)**2 + (aa * dd + bb * cc)**2
                    - (aa**2 + bb**2) * (cc**2 + dd**2))
assert norm_id == 0
print("C over R: norm identity (ac-bd)^2+(ad+bc)^2=(a^2+b^2)(c^2+d^2);")
print("  over R zero product forces x=0 or y=0, hence phi(x,y)=a*d=0.")
assert not sp.solve([p == 0, qq == 1, qq == 0], [p, qq], dict=True)
print("C over R: phi(1,i)=1, phi(i,1)=0 contradicts tau(xy).")

print("\nALL EXACT CHECKS PASSED")
