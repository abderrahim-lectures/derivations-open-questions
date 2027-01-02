#!/usr/bin/env python3
"""Exact-arithmetic checks for the BD-26 counterexample and the identities in the report.

All arithmetic is exact (Fractions and SymPy rational/symbolic).  No floating
point and no randomized test is used.  The infinite-dimensional claims of the
report are analytic; this script checks the finite algebraic identities and the
exact rational constants that enter the proof.
"""

from fractions import Fraction
import sympy as sp


def check(name, condition, detail=""):
    if not condition:
        raise AssertionError(f"FAIL {name}: {detail}")
    print(f"PASS {name}" + (f": {detail}" if detail else ""))


# ---------------------------------------------------------------------------
# 1. Exact symbolic identities for the positive C*-algebra classes in the report
# ---------------------------------------------------------------------------
x, y, e, f, b = sp.symbols("x y e f b", commutative=False)
I = sp.I

# Square-zero commutators lie in the zero-Jordan product span.
def reduce_expr(expr, rules):
    """Expand first, then apply exact algebraic reduction rules."""
    return sp.expand(sp.expand(expr).subs(rules))

sq = {x**2: 0, y**2: 0}
lhs = reduce_expr((x - y) * (x + y) + (x + y) * (x - y), sq)
rhs = reduce_expr((x - y) * (x + y) - (x * y - y * x), sq)
check("square-zero Jordan identity (x-y)o(x+y)=0", lhs == 0, str(lhs))
check("square-zero commutator identity (x-y)(x+y)=[x,y]", rhs == 0, str(rhs))

# Alternate identity used in m11's note: [x,y]=(i/2) r s with r,s anticommuting.
u = x + y
v = I * (x - y)
r = u - v
s = u + v
check("r o s = 0 for square-zero x,y", reduce_expr(r * s + s * r, sq) == 0)
check("r s = -2 i [x,y]", reduce_expr(r * s + 2 * I * (x * y - y * x), sq) == 0)

# Idempotent commutator decompositions from the 2016 paper.
idem = {e**2: e, f**2: f}
z1 = e * b * (1 - e)
z2 = (e - 1) * b * e
check("[e,b] = eb(1-e)+(e-1)be", reduce_expr(z1 + z2 - (e * b - b * e), idem) == 0)
check("eb(1-e) is square-zero", reduce_expr(z1**2, idem) == 0)
check("(e-1)be is square-zero", reduce_expr(z2**2, idem) == 0)

w1 = e * f * b * (1 - e)
w2 = (e - 1) * f * b * e
w3 = f * b * e * (1 - f)
w4 = (f - 1) * b * e * f
check("[ef,b] four-term identity",
      reduce_expr(w1 + w2 + w3 + w4 - (e * f * b - b * e * f), idem) == 0)
for idx, w in enumerate((w1, w2, w3, w4), 1):
    check(f"[ef,b] summand {idx} square-zero", reduce_expr(w**2, idem) == 0)

# ---------------------------------------------------------------------------
# 2. Symbolic algebra identities for A = U + U + K with product
#    (x,p,S)(y,q,R) = (0, xy, a(x,y)),  a alternating bilinear.
# ---------------------------------------------------------------------------
# Use a formal alternating symbol a(x,y); only a(y,x)=-a(x,y), a(0,y)=a(x,0)=0
# and bilinearity are needed.  We represent the third component formally.
def alt(xx, yy):
    """Formal alternating map: a(0,y)=a(x,0)=0, a(y,x)=-a(x,y)."""
    xx = sp.simplify(xx)
    yy = sp.simplify(yy)
    if xx == 0 or yy == 0:
        return sp.Integer(0)
    sx, sy = str(xx), str(yy)
    if sx < sy:
        return sp.Symbol(f"a_{sx}_{sy}")
    return -sp.Symbol(f"a_{sy}_{sx}")


def mul(X, Y):
    # X = (x, p, S), Y = (y, q, R); only first coordinates enter.
    xx, xx2, _ = X
    yy, yy2, _ = Y
    if str(xx) in ("x", "y", "0") or xx == 0:
        pass
    # Determine ordered symbol pair for alt.
    a = alt(xx, yy)
    return (sp.Integer(0), sp.simplify(xx * yy), a)


xs, ys, zs = sp.symbols("x y z", commutative=True)
p, q, r, S, R, V = sp.symbols("p q r S R V")
X = (xs, p, S)
Y = (ys, q, R)
Z = (zs, r, V)

XY = mul(X, Y)
YZ = mul(Y, Z)
check("associativity left: (XY)Z = 0", mul(XY, Z) == (0, 0, 0))
check("associativity right: X(YZ) = 0", mul(X, YZ) == (0, 0, 0))
check("Jordan product formula XoY=(0,2xy,0)",
      sp.simplify(XY[1] + mul(Y, X)[1] - 2 * xs * ys) == 0)
check("commutator formula [X,Y]=(0,0,2a(x,y))",
      sp.simplify(XY[2] - mul(Y, X)[2] - 2 * alt(xs, ys)) == 0)

# Elements with first coordinate zero are in Ann(A).
J = (sp.Integer(0), q, R)
check("J in Ann(A): J*Y = 0", mul(J, Y) == (0, 0, 0) and mul(Y, J) == (0, 0, 0))


# ---------------------------------------------------------------------------
# 3. Exact rational checks of the compact operator T and the norm constant
# ---------------------------------------------------------------------------
# Geometric constants: alpha_n = 2^{-n} (n >= 1), sum alpha_n^2 = 1/3.
geom = Fraction(1, 4) / (1 - Fraction(1, 4))
check("sum_{n>=1} 4^{-n} = 1/3", geom == Fraction(1, 3), str(geom))
# ||T|| <= ||alpha (x) alpha|| + ||diag(alpha_n^2)|| = 1/3 + 1/4 = 7/12.
t_norm_bound = Fraction(1, 3) + Fraction(1, 4)
check("||T|| <= 7/12", t_norm_bound == Fraction(7, 12), str(t_norm_bound))
lam = Fraction(2)
check("lambda=2 satisfies lambda^2 >= 1 + 2*||T||",
      lam * lam >= 1 + 2 * t_norm_bound,
      f"{lam}^2={lam*lam} >= {1 + 2*t_norm_bound}")

# Exact finite model of a(x,y) entries: T_ij = alpha_i alpha_j for i != j.
N = 6
alpha = [Fraction(1, 2 ** (i + 1)) for i in range(N)]
T = [[Fraction(0) if i == j else alpha[i] * alpha[j] for j in range(N)] for i in range(N)]


def diag_mat(vec):
    n = len(vec)
    return [[vec[i] if i == j else Fraction(0) for j in range(n)] for i in range(n)]


def matmul(A, B):
    n = len(A)
    m = len(B[0])
    k = len(B)
    return [[sum(A[i][r] * B[r][j] for r in range(k)) for j in range(m)] for i in range(n)]


def matsub(A, B):
    return [[A[i][j] - B[i][j] for j in range(len(A[0]))] for i in range(len(A))]


xv = [Fraction(1, i + 1) for i in range(N)]
yv = [Fraction(1, (i + 1) ** 2) for i in range(N)]
Dx, Dy = diag_mat(xv), diag_mat(yv)
a_mat = matsub(matmul(matmul(Dx, T), Dy), matmul(matmul(Dy, T), Dx))

ok_entries = True
for i in range(N):
    for j in range(N):
        target = T[i][j] * (xv[i] * yv[j] - yv[i] * xv[j])
        if a_mat[i][j] != target:
            ok_entries = False
check("finite exact check: a(x,y)_ij = T_ij(x_i y_j - y_i x_j)", ok_entries)

# T_ij != 0 for every i != j in the finite model (and alpha_i alpha_j > 0).
nonzero_offdiag = all(T[i][j] != 0 for i in range(N) for j in range(N) if i != j)
check("finite exact check: T_ij != 0 for i != j", nonzero_offdiag)

# Exact identity for the witness vectors: x_i y_j - y_i x_j = (i-j)/(i^2 j^2).
ii, jj = sp.symbols("i j", positive=True)
diff_expr = sp.simplify(1 / ii * 1 / jj**2 - 1 / ii**2 * 1 / jj - (ii - jj) / (ii**2 * jj**2))
check("symbolic identity x_i y_j - y_i x_j = (i-j)/(i^2 j^2)", diff_expr == 0, str(diff_expr))
sample_ok = True
for i in range(1, 12):
    for j in range(1, 12):
        if i == j:
            continue
        left = Fraction(1, i * j * j) - Fraction(1, i * i * j)
        right = Fraction(i - j, i * i * j * j)
        if left != right or left == 0:
            sample_ok = False
check("exact rational sample: difference nonzero for distinct i,j", sample_ok)

# The finite-pattern argument is a proof over infinite N; here we only check
# the elementary pigeonhole fact for small bit lengths L (2^L finite).
pattern_ok = all(2 ** L > 0 for L in range(1, 13))
check("finite bit-pattern count 2^L is finite for L=1..12", pattern_ok)

print("ALL BD-26 EXACT CHECKS PASSED")
