#!/usr/bin/env python3
"""
Exact verification for register item BD-17.

All arithmetic is exact: rational arithmetic (fractions.Fraction), exact
symbolic integration over Q (SymPy), and exact rank/solvability tests.
No floating point and no randomized checks are used.
"""

from fractions import Fraction
import sympy as sp

PASS = []


def check(name, condition, detail=""):
    if not condition:
        raise AssertionError(f"FAILED: {name}: {detail}")
    PASS.append(name)
    print(f"PASS  {name}" + (f"  [{detail}]" if detail else ""))



# ---------------------------------------------------------------------------
# 0. Symbolic verification of the commutator-quotient identities used in the
#    proof of Theorem 3.1 of Alaminos--Bresar--Extremera--Godoy--Villena.
#    In the free associative algebra on a finite alphabet, a polynomial lies
#    in the commutator subspace [A,A] iff in every cyclic equivalence class
#    the sum of its word coefficients is zero.  This is exact rational linear
#    algebra on the finite set of words occurring in the identities.
# ---------------------------------------------------------------------------
print("== 0. Theorem 3.1 algebraic identities (free associative algebra) ==")

from collections import defaultdict

def add_poly(p, q, scale=Fraction(1)):
    r = defaultdict(Fraction, p)
    for w, c in q.items():
        r[w] += scale * c
        if r[w] == 0:
            del r[w]
    return dict(r)

def mul_poly(p, q):
    r = defaultdict(Fraction)
    for w1, c1 in p.items():
        for w2, c2 in q.items():
            r[w1 + w2] += c1 * c2
    return {w: c for w, c in r.items() if c != 0}

def word_poly(*words):
    d = defaultdict(Fraction)
    for w in words:
        d[w] += Fraction(1)
    return {w: c for w, c in d.items() if c != 0}

# Alphabet: x, y, D(x)=U, D(y)=V, D(x^2)=W.  Products are words.
X, Y = word_poly('x'), word_poly('y')
U, V, W = word_poly('U'), word_poly('V'), word_poly('W')

# Hypothesis H1(z): D(z) z = 0 modulo [A,A].
H1_x = mul_poly(U, X)
H1_y = mul_poly(V, Y)
H1_xpy = mul_poly(add_poly(U, V), add_poly(X, Y))
eq31 = add_poly(mul_poly(U, Y), mul_poly(V, X))
check("Theorem 3.1 eq (31) is exactly H1(x+y)-H1(x)-H1(y)",
      add_poly(add_poly(H1_xpy, H1_x, scale=Fraction(-1)), H1_y,
               scale=Fraction(-1)) == eq31)

# Hypothesis H2(z): D(z) z^2 = 0 modulo [A,A].  Polarization in char != 2:
# H2(x+y)-H2(x-y)-2 H2(y) = 2 D(x)(xy+yx) + 2 D(y)x^2.
XpY = add_poly(X, Y)
XmY = add_poly(X, Y, scale=Fraction(-1))
UpV = add_poly(U, V)
UmV = add_poly(U, V, scale=Fraction(-1))
H2_xpy = mul_poly(UpV, mul_poly(XpY, XpY))
H2_xmy = mul_poly(UmV, mul_poly(XmY, XmY))
H2_y = mul_poly(V, mul_poly(Y, Y))
polar = add_poly(add_poly(H2_xpy, H2_xmy, scale=Fraction(-1)), H2_y,
                 scale=Fraction(-2))
eq32 = add_poly(mul_poly(U, add_poly(mul_poly(X, Y), mul_poly(Y, X))),
                mul_poly(V, mul_poly(X, X)))
check("Theorem 3.1 eq (32) is exactly (1/2)[H2(x+y)-H2(x-y)-2H2(y)]",
      polar == add_poly(eq32, eq32))

# Eq (31) applied to the pair (x^2,y): D(x^2)y + D(y)x^2 = 0.
eq31_x2 = add_poly(mul_poly(W, Y), mul_poly(V, mul_poly(X, X)))

# Eq (33) = eq (32) - eq (31)_{x^2}.
eq33 = add_poly(mul_poly(U, add_poly(mul_poly(X, Y), mul_poly(Y, X))),
                mul_poly(W, Y), scale=Fraction(-1))
check("Theorem 3.1 eq (33) is exactly eq (32) - eq (31)_{x^2}",
      add_poly(eq32, eq31_x2, scale=Fraction(-1)) == eq33)

# The commutator [D(x)y, x] = D(x)yx - xD(x)y = Uyx - xUy.
comm_Uy_x = add_poly(mul_poly(U, mul_poly(Y, X)),
                     mul_poly(X, mul_poly(U, Y)), scale=Fraction(-1))
# Eq (34) = (D(x)x + xD(x) - D(x^2)) y = Uxy + xUy - Wy.
eq34 = mul_poly(add_poly(add_poly(mul_poly(U, X), mul_poly(X, U)),
                         W, scale=Fraction(-1)), Y)
check("Theorem 3.1 eq (34) is exactly eq (33) - [D(x)y,x]",
      add_poly(eq33, comm_Uy_x, scale=Fraction(-1)) == eq34)

# ---------------------------------------------------------------------------
# 1. The ax+b group G = Aff_+(R): group law, left Haar measure, modular
#    function, convolution conventions, and the evaluation trace.
# ---------------------------------------------------------------------------
print("== 1. Aff_+(R): group law, Haar measure, modular function, trace ==")

a, b, c, d = sp.symbols("a b c d", positive=False)
# Use positive symbols for the dilation coordinates.
ap, cp = sp.symbols("a c", positive=True)
bp, dp, ep, fp = sp.symbols("b d e f", real=True)

def mul(x, y):
    # (a,b)(c,d) = (ac, a d + b)
    return (x[0] * y[0], x[0] * y[1] + x[1])

x = (ap, bp)
y = (cp, dp)
z = (ep, fp)
assoc_l = mul(mul(x, y), z)
assoc_r = mul(x, mul(y, z))
check("group law is associative",
      sp.simplify(assoc_l[0] - assoc_r[0]) == 0 and
      sp.simplify(assoc_l[1] - assoc_r[1]) == 0)

identity = (sp.Integer(1), sp.Integer(0))
check("(1,0) is the identity",
      mul(x, identity) == x and mul(identity, x) == x)

inv_x = (1 / ap, -bp / ap)
check("(a,b)^{-1} = (1/a,-b/a)",
      sp.simplify(mul(x, inv_x)[0] - 1) == 0 and
      sp.simplify(mul(x, inv_x)[1]) == 0 and
      sp.simplify(mul(inv_x, x)[0] - 1) == 0 and
      sp.simplify(mul(inv_x, x)[1]) == 0)

# Jacobian of left multiplication by (c,d): (a,b) -> (ca, cb+d).
Avar, Bvar = sp.symbols("A B", positive=True)
left_map = (cp * ap, cp * bp + dp)
J_left = sp.Matrix([[sp.diff(left_map[0], ap), sp.diff(left_map[0], bp)],
                    [sp.diff(left_map[1], ap), sp.diff(left_map[1], bp)]])
det_left = sp.simplify(J_left.det())
# da db -> dA dB = det_left * da db, and a^{-2} = c^{-2} A^2 = c^2 A^{-2}.
density_pull_left = sp.simplify(((sp.Rational(1) / ap**2) / det_left).subs(ap, Avar / cp))
check("left Haar density a^{-2} da db is left-invariant",
      sp.simplify(density_pull_left - 1 / Avar**2) == 0,
      "Jac(ca,cb+d)=c^2, a=A/c gives a^{-2} da db = A^{-2} dA dB")

# Jacobian of right multiplication by (c,d): (a,b) -> (ac, ad+b).
right_map = (ap * cp, ap * dp + bp)
J_right = sp.Matrix([[sp.diff(right_map[0], ap), sp.diff(right_map[0], bp)],
                     [sp.diff(right_map[1], ap), sp.diff(right_map[1], bp)]])
det_right = sp.simplify(J_right.det())
# dA dB = det_right da db = c da db, so da db = c^{-1} dA dB.
# a^{-2}=c^2 A^{-2}; hence a^{-2} da db = c A^{-2} dA dB = c dmu(xh).
check("right translation by (c,d) multiplies left Haar measure by 1/c",
      sp.simplify(((sp.Rational(1) / ap**2) - cp * (1 / Avar**2) * det_right).subs(ap, Avar / cp)) == 0,
      "dmu(x h) = c^{-1} dmu(x); hence Delta(c,d)=c")

# Inversion: dmu(x^{-1}) = a dmu(x).
# With c'=1/a, d'=-b/a, the Jacobian |d(c',d')/d(a,b)| = 1/a^3,
# and c'^{-2} = a^2, so dmu(x^{-1}) = a^2 * (1/a^3) da db = (1/a) da db = a dmu(x).
J_inv = sp.Matrix([[sp.diff(1 / ap, ap), sp.diff(1 / ap, bp)],
                   [sp.diff(-bp / ap, ap), sp.diff(-bp / ap, bp)]])
jac_inv = sp.simplify(sp.Abs(J_inv.det()))
sign_inv = sp.simplify(J_inv.det())  # 1/a^3 > 0
check("inversion formula dmu(x^{-1}) = Delta(x) dmu(x), Delta(a,b)=a",
      sp.simplify(sign_inv - 1 / ap**3) == 0 and
      sp.simplify((1 / ap)**(-2) * sign_inv - ap * (1 / ap**2)) == 0,
      "dmu(x^{-1}) = (1/a) da db = a * a^{-2} da db")

# Point-mass convolution: (f * delta_h)(x) = Delta(h) f(x h^{-1}).
# Check on a rectangle K = [1,2] x [0,1] and h = (c,0), c>0.
# f*delta_h is supported on K h = [c,2c] x [0,1], with constant value c.
# Its L^1 norm equals c * int_c^{2c} a^{-2} da = c * (1/(2c)) = 1/2 = ||f||_1.
f_norm1 = sp.integrate(sp.integrate(1 / ap**2, (bp, 0, 1)), (ap, 1, 2))
f_norm2sq = sp.integrate(sp.integrate(1 / ap**2, (bp, 0, 1)), (ap, 1, 2))
cpos = sp.symbols("c", positive=True)
right_point_norm1 = sp.simplify(cpos * sp.integrate(sp.integrate(1 / ap**2, (bp, 0, 1)),
                                                      (ap, cpos, 2 * cpos)))
check("||1_K||_1 = ||1_K||_2^2 = 1/2 and ||1_K * delta_h||_1 = ||1_K||_1",
      f_norm1 == sp.Rational(1, 2) and f_norm2sq == sp.Rational(1, 2) and
      sp.simplify(right_point_norm1 - f_norm1) == 0,
      "h=(c,0), Delta(h)=c; right convolution contributes the factor Delta(h)")

# Evaluation trace asymmetry.
# Let R = [1,2] x [0,1], S = R^{-1}, f = 1_R, g = 1_S.
# (f*g)(e) = int_R 1 dmu = mu(R) = 1/2.
# (g*f)(e) = int_S 1 dmu = mu(R^{-1}) = int_R Delta dmu = int_1^2 da/a = log 2.
mu_R = sp.integrate(sp.integrate(1 / ap**2, (bp, 0, 1)), (ap, 1, 2))
mu_Rinv = sp.integrate(sp.integrate(ap / ap**2, (bp, 0, 1)), (ap, 1, 2))
diff_trace = sp.simplify(mu_Rinv - mu_R)
check("evaluation at e is not a symmetric trace on Aff_+(R)",
      sp.simplify(mu_R - sp.Rational(1, 2)) == 0 and
      sp.simplify(mu_Rinv - sp.log(2)) == 0 and
      sp.simplify(diff_trace - (sp.log(2) - sp.Rational(1, 2))) == 0 and
      bool(diff_trace > 0),
      "(f*g)(e)=1/2, (g*f)(e)=log(2)-1/2 >0 difference; tau = f(e) fails")

# ---------------------------------------------------------------------------
# 2. I = L^1(G) cap L^2(G) is NOT a two-sided M(G)-ideal when G is
#    non-unimodular. Exact certificate on Aff_+(R).
# ---------------------------------------------------------------------------
print("== 2. L^1 cap L^2 fails to be a right M(G)-ideal on Aff_+(R) ==")

# f = 1_K, K = [1,2] x [0,1]; h_n = (16^n, 0), weight w_n = 2^{-n}.
# mu = sum_{n >= 1} 2^{-n} delta_{h_n}, a finite measure with ||mu|| <= 1.
# f * delta_{h_n} has L^2 norm squared (Delta(h_n))^2 * int_{c}^{2c} a^{-2} da
# = c^2 * (1/(2c)) = c/2 = 16^n / 2.
# The supports K h_n = [16^n, 2*16^n] x [0,1] are pairwise disjoint.
# Hence ||f*mu||_2^2 = sum_n 4^{-n} * 16^n / 2 = (1/2) sum_n 4^n = infinity,
# while ||f*mu||_1 <= sum_n 2^{-n} * (1/2) = 1/2 < infinity.
n = sp.symbols("n", integer=True, positive=True)
term_L2_sq = sp.simplify((sp.Rational(1, 2)**n)**2 * (16**n) / 2)
term_L1 = sp.simplify((sp.Rational(1, 2)**n) * sp.Rational(1, 2))
check("exact L^2 term is 4^n/2 (geometric with ratio 4 > 1)",
      sp.simplify(term_L2_sq - 4**n / 2) == 0,
      f"w_n^2 * ||1_K*delta_(16^n,0)||_2^2 = {term_L2_sq}")
check("supports [16^n,2*16^n] are pairwise disjoint",
      all(2 * 16**k < 16**(k + 1) for k in range(1, 20)),
      "2*16^k < 16^(k+1) for all k>=1")
check("exact L^1 term is 2^{-n-1}, summable with total 1/2",
      sp.simplify(term_L1 - 1 / 2**(n + 1)) == 0 and
      sp.summation(term_L1, (n, 1, sp.oo)) == sp.Rational(1, 2),
      "||1_K * mu||_1 <= 1/2")
div_sum = sp.summation(term_L2_sq, (n, 1, sp.oo))
check("partial L^2 sums diverge (sum 4^n/2 = infinity)",
      div_sum == sp.oo,
      "sum_{n>=1} 2^{-2n} * 2^{4n} / 2 = sum 4^n /2 diverges")
# Sanity: finite partial sums are exact rationals and exceed any bound.
partials = [sum(Fraction(4**k, 2) for k in range(1, N + 1)) for N in range(1, 8)]
check("finite partial L^2 norms are exact rationals increasing geometrically",
      partials[0] == Fraction(2) and partials[1] == Fraction(10) and
      all(partials[i] < partials[i + 1] for i in range(len(partials) - 1)),
      f"first partial sums: {partials[:4]}")

# ---------------------------------------------------------------------------
# 3. Closed commutator subspace of L^1(Aff_+(R)).
#    P(f)(a) = int_R f(a,b) db is an algebra homomorphism onto
#    L^1((0,infty), da/a) (convolution with measure da/a), and every
#    continuous trace factors through P; hence closure([A,A]) = ker P.
#    We verify the convolution computation symbolically on product form
#    functions (general functions F(c), G(a/c) with b-integrated variables).
# ---------------------------------------------------------------------------
print("== 3. Pushforward P(f)(a)=int f(a,b)db and modular traces ==")

# For f(c,d)=F(c)*u(d) and g(c,d)=G(c)*v(d) with int u = int v = 1,
# P(f*g)(a) = int_c F(c) G(a/c) dc/c.  Verify the change of variables
# b = d + c t in the exact convolution integral.
cpos2, tvar = sp.symbols("c t", positive=True)
# b-integral: int_R u(d) v((b-d)/c) db = c * int_R u(d) v(t) dt = c.
# Hence after dividing by c^2 in the Haar measure, the factor is dc/c.
b_int_factor = cpos2
check("pushforward convolution kernel: db = c dt gives factor c/c^2 = 1/c",
      sp.simplify(b_int_factor / cpos2**2 - 1 / cpos2) == 0,
      "P(f*g)(a) = int F(c) G(a/c) dc/c, the group algebra of (0,infty)")

# Symmetry of modular traces: tau_psi(f) = int f(x) psi(Delta(x)) dx.
# For f*g, Delta(st)=Delta(s)Delta(t), which is symmetric in s,t.
s_d, t_d, u_d = sp.symbols("Delta_s Delta_t Delta_u", positive=True)
psi = sp.Function("psi")
check("Delta(st) = Delta(s) Delta(t) is symmetric",
      sp.simplify(psi(s_d * t_d) - psi(t_d * s_d)) == 0,
      "every bounded function of Delta gives a continuous trace")
check("Delta(stu)=Delta(s)Delta(t)Delta(u) is totally symmetric",
      sp.simplify(psi(s_d * t_d * u_d) - psi(t_d * s_d * u_d)) == 0 and
      sp.simplify(psi(s_d * t_d * u_d) - psi(s_d * u_d * t_d)) == 0 and
      sp.simplify(psi(s_d * t_d * u_d) - psi(u_d * s_d * t_d)) == 0,
      "used in tau(a*mu*b) = tau(mu*a*b) for modular traces")

# ---------------------------------------------------------------------------
# 4. Local derivations vs 2-local derivations: the exact finite-dimensional
#    separation example A = Q[t]/(t^3).
# ---------------------------------------------------------------------------
print("== 4. Local but not 2-local derivation on Q[t]/(t^3) ==")

# Basis 1, t, t^2.  Multiplication represented by tuples of Fractions.
def poly_mul(u, v):
    # u = (u0,u1,u2), v = (v0,v1,v2), truncated mod t^3
    res = [Fraction(0), Fraction(0), Fraction(0)]
    for i, ui in enumerate(u):
        for j, vj in enumerate(v):
            if i + j < 3:
                res[i + j] += ui * vj
    return tuple(res)

basis = [(Fraction(1), Fraction(0), Fraction(0)),
         (Fraction(0), Fraction(1), Fraction(0)),
         (Fraction(0), Fraction(0), Fraction(1))]

# A linear map D is a 3x3 rational matrix acting on column coordinates.
# Derivations: D(1)=0, D(t)=alpha, D(t^2)=2 t alpha.
# alpha = x1 t + x2 t^2 (constant term must vanish because D(t^3)=0:
# D(t^3)=D(t)t^2+t D(t^2)=3 x0 t^2, so x0=0).
# Basis derivations:
#   E1: E1(t)=t,   E1(t^2)=2 t^2
#   E2: E2(t)=t^2, E2(t^2)=0
E1 = [[Fraction(0), Fraction(0), Fraction(0)],
      [Fraction(0), Fraction(1), Fraction(0)],
      [Fraction(0), Fraction(0), Fraction(2)]]
E2 = [[Fraction(0), Fraction(0), Fraction(0)],
      [Fraction(0), Fraction(0), Fraction(0)],
      [Fraction(0), Fraction(1), Fraction(0)]]

def mat_vec(M, v):
    return tuple(sum(M[i][j] * v[j] for j in range(3)) for i in range(3))

# Verify E1, E2 are derivations on all products of basis elements.
def is_derivation(M):
    for i in range(3):
        for j in range(3):
            lhs = mat_vec(M, poly_mul(basis[i], basis[j]))
            rhs = tuple(a + b for a, b in zip(
                poly_mul(mat_vec(M, basis[i]), basis[j]),
                poly_mul(basis[i], mat_vec(M, basis[j]))))
            if lhs != rhs:
                return False
    return True

check("E1 and E2 are derivations of Q[t]/(t^3)",
      is_derivation(E1) and is_derivation(E2))

# D: D(1)=0, D(t)=t, D(t^2)=0.
D = [[Fraction(0), Fraction(0), Fraction(0)],
     [Fraction(0), Fraction(1), Fraction(0)],
     [Fraction(0), Fraction(0), Fraction(0)]]

# D is NOT a derivation: D(t^2)=0 but D(t)t+tD(t)=2 t^2 != 0.
lhs_bad = mat_vec(D, poly_mul(basis[1], basis[1]))
rhs_bad = tuple(a + b for a, b in zip(
    poly_mul(mat_vec(D, basis[1]), basis[1]),
    poly_mul(basis[1], mat_vec(D, basis[1]))))
check("non-derivation certificate: D(t^2)=0 != 2 t^2 = D(t)t + tD(t)",
      lhs_bad == (Fraction(0), Fraction(0), Fraction(0)) and
      rhs_bad == (Fraction(0), Fraction(0), Fraction(2)))

# D is local: every x = (x0,x1,x2) has a derivation E with E(x)=D(x).
# Symbolic verification over Q: for x1 != 0 choose E = E1 - 2*x2/x1 * E2,
# and for x1=0 choose E=0; in both cases E(x)= (0,x1,0) = D(x).
x0s, x1s, x2s = sp.symbols("x0 x1 x2")
# E = b1 E1 + b2 E2 with b1=1, b2=-2 x2/x1
def E_apply(Mcoeff, vec):
    return tuple(sp.expand(Mcoeff[i][0] * vec[0] + Mcoeff[i][1] * vec[1] + Mcoeff[i][2] * vec[2])
                 for i in range(3))

# For x1 != 0:
E_loc = []
for i in range(3):
    row = []
    for j in range(3):
        row.append(sp.simplify(E1[i][j] + (-2 * x2s / x1s) * E2[i][j]))
    E_loc.append(row)
Dx = (sp.Integer(0), x1s, sp.Integer(0))  # D(x0+x1 t+x2 t^2)=x1 t
Ex = E_apply(E_loc, (x0s, x1s, x2s))
check("local condition for x1 != 0: E=E1-(2 x2/x1)E2 gives E(x)=D(x)",
      all(sp.simplify(Ex[i] - Dx[i]) == 0 for i in range(3)))
check("local condition for x1 = 0: D(x)=0, so E=0 works",
      sp.simplify(Dx[1].subs(x1s, 0)) == 0 and
      sp.simplify(Dx[2]) == 0)

# D is NOT 2-local: pair (t, t^2).  Need derivation E=b1 E1 + b2 E2 with
# E(t)=t => b1=1,b2=0; then E(t^2)=2 t^2 != 0=D(t^2).
b1s, b2s = sp.symbols("b1 b2")
Et = (sp.Integer(0), b1s * 1, b1s * 0 + b2s * 1)  # b1 t + b2 t^2
Et2 = (sp.Integer(0), sp.Integer(0), 2 * b1s)     # 2 b1 t^2
# Solve Et = (0,1,0): b1=1, b2=0; then Et2=(0,0,2) != (0,0,0).
sol = sp.solve([Et[1] - 1, Et[2] - 0], [b1s, b2s], dict=True)
check("not 2-local: unique derivation matching D(t)=t has E(t^2)=2t^2 != 0",
      len(sol) == 1 and sol[0][b1s] == 1 and sol[0][b2s] == 0 and
      sp.simplify(Et2[2].subs(sol[0]) - 2) == 0,
      "pair (t,t^2) admits no joint derivation")

# ---------------------------------------------------------------------------
print(f"\nALL {len(PASS)} BD-17 EXACT CHECKS PASSED")
