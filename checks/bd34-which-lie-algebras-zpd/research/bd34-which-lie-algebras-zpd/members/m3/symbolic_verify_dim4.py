#!/usr/bin/env python3
"""Exact symbolic verification for the 4-dimensional zpd classification.

Everything is done over Q(parameters) with sympy (exact rational arithmetic).
No floating point, no randomness.

The script verifies:
  * Jacobi for every normal form in the Burde-Steinhoff list;
  * the almost-abelian hypothesis F x + V, V abelian ideal, for the listed
    almost-abelian families;
  * explicit kernels M'_L and commuting-wedge spanning sets for g7 and g8(0);
  * explicit non-zpd forms phi for g6 (char != 2) and g8(alpha) (alpha != 0),
    including membership phi^2 in the bracket ideal (Nullstellensatz witness);
  * the explicit isomorphism age(1) = g8(-2) (char != 3).
"""

import sympy as sp

# --------------------------------------------------------------------------
# Basic symbolic Lie algebra utilities
# --------------------------------------------------------------------------

N4 = 4
PAIRS = [(i, j) for i in range(N4) for j in range(i + 1, N4)]
PIDX = {p: k for k, p in enumerate(PAIRS)}


def blank(n=4):
    return [[[sp.Integer(0)] * n for _ in range(n)] for _ in range(n)]


def setb(mult, i, j, vec):
    mult[i][j] = [sp.sympify(v) for v in vec]
    mult[j][i] = [-sp.sympify(v) for v in vec]


def br(mult, x, y):
    n = len(x)
    out = [sp.Integer(0)] * n
    for i in range(n):
        for j in range(n):
            if x[i] != 0 and y[j] != 0:
                v = mult[i][j]
                for k in range(n):
                    if v[k] != 0:
                        out[k] += x[i] * y[j] * v[k]
    return [sp.expand(z) for z in out]


def wedge_coords(x, y):
    return [sp.expand(x[i] * y[j] - x[j] * y[i]) for i, j in PAIRS]


def bracket_map_rows(mult):
    """Rows of the matrix of Lambda^2 L -> L in the wedge basis."""
    n = len(mult)
    cols = []
    for i, j in PAIRS:
        cols.append(mult[i][j])
    # n x N matrix
    return sp.Matrix([[cols[c][r] for c in range(len(PAIRS))] for r in range(n)])


def jacobi_check(mult):
    n = len(mult)
    e = [[sp.Integer(1) if i == k else sp.Integer(0) for i in range(n)] for k in range(n)]
    for i in range(n):
        for j in range(n):
            for k in range(n):
                s = [sp.expand(a + b + c) for a, b, c in zip(
                    br(mult, br(mult, e[i], e[j]), e[k]),
                    br(mult, br(mult, e[j], e[k]), e[i]),
                    br(mult, br(mult, e[k], e[i]), e[j]))]
                if any(sp.simplify(z) != 0 for z in s):
                    return False, (i, j, k, s)
    return True, None


def evec(i, n=4):
    return [sp.Integer(1) if k == i else sp.Integer(0) for k in range(n)]


# --------------------------------------------------------------------------
# Normal forms (Burde-Steinhoff Lemma 3)
# --------------------------------------------------------------------------

def C4():
    return blank()


def n3C():
    m = blank()
    setb(m, 0, 1, [0, 0, 1, 0])
    return m


def r2C2():
    m = blank()
    setb(m, 0, 1, [1, 0, 0, 0])
    return m


def r3C():
    m = blank()
    setb(m, 0, 1, [0, 1, 0, 0])
    setb(m, 0, 2, [0, 1, 1, 0])
    return m


def r3lamC(lam):
    m = blank()
    setb(m, 0, 1, [0, 1, 0, 0])
    setb(m, 0, 2, [0, 0, lam, 0])
    return m


def r2r2():
    m = blank()
    setb(m, 0, 1, [1, 0, 0, 0])
    setb(m, 2, 3, [0, 0, 1, 0])
    return m


def sl2C():
    m = blank()
    setb(m, 0, 1, [0, 0, 1, 0])
    setb(m, 0, 2, [-2, 0, 0, 0])
    setb(m, 1, 2, [0, 2, 0, 0])
    return m


def n4():
    m = blank()
    setb(m, 0, 1, [0, 0, 1, 0])
    setb(m, 0, 2, [0, 0, 0, 1])
    return m


def g1(a):
    m = blank()
    setb(m, 0, 1, [0, 1, 0, 0])
    setb(m, 0, 2, [0, 0, 1, 0])
    setb(m, 0, 3, [0, 0, 0, a])
    return m


def g2(a, b):
    m = blank()
    setb(m, 0, 1, [0, 0, 1, 0])
    setb(m, 0, 2, [0, 0, 0, 1])
    setb(m, 0, 3, [0, a, -b, 1])
    return m


def g3(a):
    m = blank()
    setb(m, 0, 1, [0, 0, 1, 0])
    setb(m, 0, 2, [0, 0, 0, 1])
    setb(m, 0, 3, [0, a, a, 0])
    return m


def g4():
    m = blank()
    setb(m, 0, 1, [0, 0, 1, 0])
    setb(m, 0, 2, [0, 0, 0, 1])
    setb(m, 0, 3, [0, 1, 0, 0])
    return m


def g5():
    th = sp.Rational(1, 3)
    m = blank()
    setb(m, 0, 1, [0, th, 1, 0])
    setb(m, 0, 2, [0, 0, th, 0])
    setb(m, 0, 3, [0, 0, 0, th])
    return m


def g6():
    m = blank()
    setb(m, 0, 1, [0, 1, 0, 0])
    setb(m, 0, 2, [0, 0, 1, 0])
    setb(m, 0, 3, [0, 0, 0, 2])
    setb(m, 1, 2, [0, 0, 0, 1])
    return m


def g7():
    m = blank()
    setb(m, 0, 1, [0, 0, 1, 0])
    setb(m, 0, 2, [0, 1, 0, 0])
    setb(m, 1, 2, [0, 0, 0, 1])
    return m


def g8(a):
    m = blank()
    setb(m, 0, 1, [0, 0, 1, 0])
    setb(m, 0, 2, [0, -a, 1, 0])
    setb(m, 0, 3, [0, 0, 0, 1])
    setb(m, 1, 2, [0, 0, 0, 1])
    return m


def age1():
    # basis [E,H,u,v]; [H,E]=2E, [H,u]=u, [H,v]=-v, [E,v]=u
    m = blank()
    setb(m, 1, 0, [2, 0, 0, 0])
    setb(m, 1, 2, [0, 0, 1, 0])
    setb(m, 1, 3, [0, 0, 0, -1])
    setb(m, 0, 3, [0, 0, 1, 0])
    return m


# --------------------------------------------------------------------------
# Tests
# --------------------------------------------------------------------------

a, b, lam = sp.symbols('a b lam')
failures = []


def check_jacobi(name, m):
    ok, info = jacobi_check(m)
    print(f"Jacobi {name}: {ok}")
    if not ok:
        failures.append(("Jacobi " + name, info))


for name, m in [
    ("C4", C4()), ("n3+C", n3C()), ("r2+C2", r2C2()), ("r3+C", r3C()),
    ("r3,lam+C", r3lamC(lam)), ("r2+r2", r2r2()), ("sl2+C", sl2C()),
    ("n4", n4()), ("g1(a)", g1(a)), ("g2(a,b)", g2(a, b)),
    ("g3(a)", g3(a)), ("g4", g4()), ("g5", g5()), ("g6", g6()),
    ("g7", g7()), ("g8(a)", g8(a)), ("age1", age1()),
]:
    check_jacobi(name, m)


def check_almost_abelian(name, m, x_index, V_indices):
    """Verify L = F e_x + V, V abelian ideal, symbolically."""
    ok = True
    # V abelian
    for i in V_indices:
        for j in V_indices:
            if any(sp.simplify(z) != 0 for z in br(m, evec(i), evec(j))):
                ok = False
                print("  not abelian:", name, i, j)
    # V ideal: [all basis, V] subset V
    for k in range(4):
        for i in V_indices:
            v = br(m, evec(k), evec(i))
            for r in range(4):
                if r not in V_indices and sp.simplify(v[r]) != 0:
                    ok = False
                    print("  not ideal:", name, k, i, v)
    # V direct complement to e_x
    print(f"almost-abelian {name}: {ok}")
    if not ok:
        failures.append(("almost-abelian " + name, None))


# C4 is trivially almost abelian with x=e4?
check_almost_abelian("C4", C4(), 3, [0, 1, 2])
# n3+C: [e0,e1]=e2; x=e1, V=span e0,e2,e3
check_almost_abelian("n3+C", n3C(), 1, [0, 2, 3])
# r2+C2: [e0,e1]=e0; x=e1, V=span e0,e2,e3
check_almost_abelian("r2+C2", r2C2(), 1, [0, 2, 3])
# r3+C: [e0,e1]=e1, [e0,e2]=e1+e2; x=e0, V=span e1,e2,e3
check_almost_abelian("r3+C", r3C(), 0, [1, 2, 3])
check_almost_abelian("r3,lam+C", r3lamC(lam), 0, [1, 2, 3])
# n4, g1..g5: x=e0, V=span e1,e2,e3
for nm, mm in [("n4", n4()), ("g1", g1(a)), ("g2", g2(a, b)),
               ("g3", g3(a)), ("g4", g4()), ("g5", g5())]:
    check_almost_abelian(nm, mm, 0, [1, 2, 3])


def check_kernel_and_commuting(name, m, kernel_basis, commuting_pairs):
    """Verify kernel basis spans ker(bracket map), and commuting wedges span same."""
    B = bracket_map_rows(m)
    N = len(PAIRS)
    Kmat = sp.Matrix(kernel_basis)
    # bracket of each kernel vector is zero
    ok = True
    if (B * Kmat.T) != sp.zeros(4, Kmat.rows):
        ok = False
    if B.rank() + Kmat.rank() != N:
        ok = False
    wedges = []
    for x, y in commuting_pairs:
        bx = br(m, x, y)
        if any(sp.simplify(z) != 0 for z in bx):
            ok = False
            print("  pair does not commute", name, x, y, bx)
        wedges.append(wedge_coords(x, y))
    Wmat = sp.Matrix(wedges)
    if Wmat.rank() != Kmat.rank():
        ok = False
    # each wedge lies in kernel: equivalently B*Wmat.T=0
    if B * Wmat.T != sp.zeros(4, Wmat.rows):
        ok = False
    print(f"kernel/commuting {name}: {ok} dimM={Kmat.rank()} dimK={Wmat.rank()}")
    if not ok:
        failures.append(("kernel " + name, None))


# g7: kernel basis e1^e4, e2^e4, e3^e4 = wedges of commuting basis pairs
# coordinates in PAIRS order (01,02,03,12,13,23)
# e1=index0, e2=index1, e3=index2, e4=index3
w14 = [0, 0, 1, 0, 0, 0]
w24 = [0, 0, 0, 0, 1, 0]
w34 = [0, 0, 0, 0, 0, 1]
check_kernel_and_commuting(
    "g7", g7(), [w14, w24, w34],
    [(evec(0), evec(3)), (evec(1), evec(3)), (evec(2), evec(3))])

# g8(0): kernel basis K1=e1^e2-e1^e3, K2=e1^e4-e2^e3, e2^e4, e3^e4
K1 = [1, -1, 0, 0, 0, 0]
K2 = [0, 0, 1, -1, 0, 0]
# commuting pairs:
# P1: e1, e2-e3  -> K1
# P2: e2, e4     -> e2^e4
# P3: e3, e4     -> e3^e4
# P4: e2-e3+e4, e1+e3 -> -K1-K2-e3^e4
P1x = evec(0)
P1y = [evec(1)[i] - evec(2)[i] for i in range(4)]
P2x, P2y = evec(1), evec(3)
P3x, P3y = evec(2), evec(3)
P4x = [0, 1, -1, 1]
P4y = [1, 0, 1, 0]
check_kernel_and_commuting(
    "g8(0)", g8(sp.Integer(0)), [K1, K2, w24, w34],
    [(P1x, P1y), (P2x, P2y), (P3x, P3y), (P4x, P4y)])

# Verify explicit relation P4 = -K1 - K2 - w34
lhs = sp.Matrix(wedge_coords(P4x, P4y))
rhs = -(sp.Matrix(K1) + sp.Matrix(K2) + sp.Matrix(w34))
print("g8(0) P4 relation exact:", lhs == rhs)
if lhs != rhs:
    failures.append(("P4 relation", lhs - rhs))

# Non-zpd forms: check phi is not a coboundary and phi^2 lies in bracket ideal.
x1, x2, x3, x4, y1, y2, y3, y4 = sp.symbols('x1:5 y1:5')
xs = [x1, x2, x3, x4]
ys = [y1, y2, y3, y4]


def bracket_polys(mult):
    # bracket coordinates in terms of x,y
    out = []
    for k in range(4):
        s = sp.Integer(0)
        for i, j in PAIRS:
            s += mult[i][j][k] * (xs[i] * ys[j] - xs[j] * ys[i])
        out.append(sp.expand(s))
    return out


def phi_poly(coeffs):
    return sp.expand(sum(coeffs[k] * (xs[i] * ys[j] - xs[j] * ys[i])
                         for k, (i, j) in enumerate(PAIRS)))


# g6: phi = e1^* ^ e4^* -> x1*y4 - x4*y1
phi_g6 = phi_poly([0, 0, 1, 0, 0, 0])
polys_g6 = bracket_polys(g6())
G6 = sp.groebner(polys_g6, xs + ys, order='grevlex')
# non-coboundary check: linear functional tau on [L,L]
# coboundaries evaluated on basis pairs are columns of bracket map
B_g6 = sp.Matrix([[g6()[i][j][k] for k in range(4)] for i, j in PAIRS]).T  # 4 x N? careful
# Better: rows of bracket map = coefficients of tau determined by images.
# Test whether phi coefficients lie in row space of bracket_map_rows(g6()).
Bm6 = bracket_map_rows(g6())
cphi6 = sp.Matrix([[0, 0, 1, 0, 0, 0]])
in_row6 = (Bm6.T * sp.Matrix(sp.symbols('t0:4'))).T.row_join(cphi6).rank() == Bm6.rank()
# simpler: rank([Bm6; cphi6]) vs rank(Bm6)
rank6 = sp.Matrix.vstack(Bm6, cphi6).rank()

print("g6 phi in bracket ideal square:", G6.reduce(phi_g6**2)[1] == 0)
print("g6 phi not coboundary:", rank6 == Bm6.rank() + 1)
if not (G6.reduce(phi_g6**2)[1] == 0 and rank6 == Bm6.rank() + 1):
    failures.append(("g6 nonzpd certificate", None))

# g8(alpha): for symbolic alpha != 0, phi = e1^* ^ e4^*.
# The bracket ideal over Q(alpha) generated by (-alpha*A, B+A, C) equals
# (A,B,C) when alpha != 0; verify phi^2 in (A,B,C) over Q.
al = sp.symbols('a')
m8 = g8(al)
polys8 = bracket_polys(m8)
# Use alpha=1 to check the alpha-independent ideal (A,B,C):
m8one = g8(sp.Integer(1))
# For general alpha the ideal is generated by A=x1y3-x3y1, B=x1y2-x2y1,
# C=x1y4-x4y1+x2y3-x3y2. Check phi^2 belongs to (A,B,C).
Ap = sp.expand(x1 * y3 - x3 * y1)
Bp = sp.expand(x1 * y2 - x2 * y1)
Cp = sp.expand(x1 * y4 - x4 * y1 + x2 * y3 - x3 * y2)
phi8 = sp.expand(x1 * y4 - x4 * y1)
G8 = sp.groebner([Ap, Bp, Cp], xs + ys, order='grevlex')
red8 = G8.reduce(phi8**2)[1]
print("g8 phi in (A,B,C) square:", red8 == 0)
rank8 = sp.Matrix.vstack(bracket_map_rows(m8one), cphi6).rank()
print("g8(a=1) phi not coboundary:", rank8 == bracket_map_rows(m8one).rank() + 1)
if red8 != 0 or rank8 != bracket_map_rows(m8one).rank() + 1:
    failures.append(("g8 nonzpd certificate", None))

# age(1) isomorphism to g8(-2): basis change columns
# f1=H, f2=(E-v)/3, f3=(2E+v)/3, f4=u/3 in age1 basis [E,H,u,v].
# Columns of P give f_j coordinates in age basis.
P = sp.Matrix([
    [0, sp.Rational(1, 3), sp.Rational(2, 3), 0],
    [1, 0, 0, 0],
    [0, 0, 0, sp.Rational(1, 3)],
    [0, sp.Rational(-1, 3), sp.Rational(1, 3), 0],
])
print("age1->g8(-2) P invertible:", P.det() != 0)

# Check bracket in f-basis equals g8(-2):
m_age = age1()
m_g8m2 = g8(sp.Integer(-2))
# bracket in f basis: P^{-1} [P e_i, P e_j]? Easier compute [f_i,f_j] from age1 and express in f basis.
# Matrix columns f_i; coefficients a satisfy f_vec = P * coeff? Age coords = P * f-coords.
# So f-coords of a vector v = P^{-1} v.
Pinv = P.inv()
iso_ok = True
for i in range(4):
    fi = list(P[:, i])
    for j in range(4):
        fj = list(P[:, j])
        v_age = br(m_age, fi, fj)
        v_f = list(Pinv * sp.Matrix(v_age))
        target = m_g8m2[i][j]
        if any(sp.simplify(v_f[k] - target[k]) != 0 for k in range(4)):
            iso_ok = False
            print(" iso mismatch", i, j, v_f, target)
print("age1 is g8(-2) explicitly:", iso_ok)
if not iso_ok:
    failures.append(("age1 iso", None))

print("FAILURES:", failures if failures else "none")
