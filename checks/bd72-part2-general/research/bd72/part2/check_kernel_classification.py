#!/usr/bin/env python3
"""Exact symbolic verification of the kernel classification identities used
for the scalar block-upper / T2 classification (m6 Lemma 3 and m12 section 3).

SymPy exact integer polynomial arithmetic only.
"""
import sympy as sp

r, s, t, u, v = sp.symbols('r s t u v')
w = -(r + s + t + u + v)
C = sp.Matrix([
    [-2*(r+t), -(s+u), 0, 0],
    [-2*(s+v), s+t+u+v, 0, 0],
    [-r, -(t+u), -(s+v), -r],
    [-s, r+s+t+u, -(r+t), -s],
    [2*(r+s+t+v), -(t+v), 0, 0],
    [-t, -(r+s), r+s+t+v, -t],
    [-v, -(r+s), r+s+t+v, -v],
    [0, 0, -(t+v), -2*(r+s)],
    [-u, r+s+t+u, -(r+t), -u],
    [-w, -(t+u), -(s+v), -w],
    [0, 0, s+t+u+v, -2*(t+u)],
    [0, 0, -(s+u), 2*(r+s+t+u)],
])
Q = r*s + r*t + r*u + r*v + s**2 + s*t + s*u + s*v + t**2 + t*u + t*v + u*v
X = r + t + u
Y = u + v + w
Z = r + s + v
T0 = r + s + t  # = -Y

# U, V formulas in Kim-Lee sums (m12)
P = r + t + u
QL = r + s + v
TL = u + v + w
Xs, Ys, Zs = TL - P, P - QL, QL - TL
w1 = sp.Matrix([1, 0, 0, 0])
w2 = sp.Matrix([0, 1, 0, 0])
U = C * sp.Matrix([1, 1, 0, 0])
V = C * sp.Matrix([0, 0, 1, 1])
Uexp = sp.Matrix([Xs, Ys, -P, P, Zs, TL, -QL, 0, -TL, QL, 0, 0])
Vexp = sp.Matrix([0, 0, -QL, TL, 0, QL, -TL, -Zs, -P, P, -Ys, -Xs])
assert all(sp.expand(x) == 0 for x in (U - Uexp))
assert all(sp.expand(x) == 0 for x in (V - Vexp))

# Lemma 3(2): kernel vector in W is (A,A,H,H)
A, H = sp.symbols('A H')
CW = sp.simplify(C * sp.Matrix([A, A, H, H]))
# rows (1-based 3,4,6,7,9,10) = 0-based 2,3,5,6,8,9 of C(A,A,H,H)^T
rows_31 = [2, 3, 5, 6, 8, 9]
expected_31 = [
    lambda A, H: -A*X - H*Z,
    lambda A, H: A*X - H*T0,
    lambda A, H: -A*T0 + H*Z,
    lambda A, H: -A*Z + H*T0,
    lambda A, H: A*T0 - H*X,
    lambda A, H: A*Z + H*X,
]
for idx, form in zip(rows_31, expected_31):
    e = sp.expand(CW[idx])
    target = sp.expand(form(A, H).subs({X: r+t+u, Z: r+s+v, T0: r+s+t}))
    assert sp.expand(e - target) == 0, (idx, e, target)
print("PASS U,V formulas; rows (3,4,6,7,9,10) of C(A,A,H,H)^T are exactly the six equations (3.1)")

# Lemma 3(3): locus X=Y=Z parametrization (3.2)
R, S, Tt = sp.symbols('R S T')
subs_locus = {r: R, s: S, t: Tt,
              u: -2*R - S - 2*Tt,
              v: -2*R - 2*S - Tt}
# w automatically from sum; verify X=Y=Z on the nose
locus = [(X - Y).subs(subs_locus), (Y - Z).subs(subs_locus), w.subs(subs_locus) - (3*R+2*S+2*Tt)]
assert all(sp.expand(x) == 0 for x in locus)
# kernel vector (A, A+P, H, H+R1)
P1, R1 = sp.symbols('P1 R1')
CW2 = sp.simplify(C * sp.Matrix([A, A + P1, H, H + R1])).subs(subs_locus)
# rows (1,2,5) = 0-based 0,1,4 are P1 times (3.3); rows (8,11,12) = 7,10,11 are R1 times (3.4)
forms_p = [2*(R+Tt), -2*(2*R+S+Tt), 2*(R+S)]
forms_r = [-2*(R+S), 2*(2*R+S+Tt), -2*(R+Tt)]
for idx, form in zip([0, 1, 4], forms_p):
    assert sp.expand(sp.expand(CW2[idx]) - P1*form) == 0
for idx, form in zip([7, 10, 11], forms_r):
    assert sp.expand(sp.expand(CW2[idx]) - R1*form) == 0
# The three linear forms in (R,S,T) in (3.3)/(3.4)
forms = [2*(R+Tt), -2*(2*R+S+Tt), 2*(R+S)]
# their common zero locus in P^2 is only (1,-1,-1); verify minors of the 3x3 matrix
# (rows are coefficients of R,S,T; first row 2(R+T), etc.)
M = sp.Matrix([[sp.expand(f).coeff(R), sp.expand(f).coeff(S), sp.expand(f).coeff(Tt)] for f in forms])
minors = [sp.factor(M[[i,j],[k,l]].det()) for i in range(3) for j in range(i+1,3)
          for k in range(3) for l in range(k+1,3)]
assert any(m != 0 for m in minors)
# points annihilating all three: solve 3x3 determinant nonzero means unique projective solution; check (1,-1,-1)
sol = sp.Matrix([1, -1, -1])
assert all(sp.expand(f.subs({R: 1, S: -1, Tt: -1})) == 0 for f in forms)
assert M.rank() == 2 and M * sol == sp.zeros(3, 1)
print("PASS X=Y=Z parametrization; rows (3.3),(3.4) factor through P1,R1; common zero is alternating point")

# alternating vector
alt = {r: 1, s: -1, t: -1, u: 1, v: 1}
assert all(sp.expand(x.subs(alt)) == 0 for x in C * sp.Matrix([0, 1, 0, 0]))
rows_alt = [[sp.expand(x) for x in row] for row in C.subs(alt).tolist()]
assert all(row == [0,0,0,0] or row == rows_alt[2] or row == [-x for x in rows_alt[2]] for row in rows_alt)
print("PASS alternating vector: C*(0,1,0,0)^T=0 and rank C=1")
print("ALL KERNEL CLASSIFICATION IDENTITIES PASSED")
