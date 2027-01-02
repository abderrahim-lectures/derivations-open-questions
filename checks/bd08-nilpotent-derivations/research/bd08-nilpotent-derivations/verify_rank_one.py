#!/usr/bin/env python3
"""Exact SymPy checks for both rank-one proofs (no floats, no randomness)."""
import sympy as sp


def comm(X, Y):
    return X * Y - Y * X


def E(T, A, B):
    return comm(comm(T, B), A)


def rank_one(u, f):
    return u * f


def show(name, value):
    print(f"{name}: {value}")


# Obstruction 1: u and Au independent.  Here u=e1, Au=e2, f=e3^*,
# S maps e2 to e3 and e1 to 0.  The proof gives E(S)|span(e1,e2)=diag(-1,1).
A1 = sp.Matrix([[0, 0, 0], [1, 0, 0], [0, 0, 0]])  # E21
B1 = sp.Matrix([[0, 0, 1], [0, 0, 0], [0, 0, 0]])  # E13 = e1 tensor e3^*
S1 = sp.Matrix([[0, 0, 0], [0, 0, 0], [0, 1, 0]])  # E32
E1 = E(S1, A1, B1)
show("obstruction 1 E(S)", E1)
show("obstruction 1 charpoly", sp.factor(E1.charpoly().as_expr()))
assert E1 == sp.diag(-1, 1, 0)
assert E1.charpoly().as_expr() == sp.Symbol("lambda")**3 - sp.Symbol("lambda")

# Obstruction 2: fA and f independent.  Here f=e1^*, v=e2, Av=e1,
# u=e1, S=e2 tensor e1^*.  Again E(S) has eigenvalues -1 and 1.
A2 = sp.Matrix([[0, 1, 0], [0, 0, 0], [0, 0, 0]])  # E12
B2 = sp.Matrix([[1, 0, 0], [0, 0, 0], [0, 0, 0]])  # E11 = e1 tensor e1^*
S2 = sp.Matrix([[0, 0, 0], [1, 0, 0], [0, 0, 0]])  # E21 = e2 tensor e1^*
E2 = E(S2, A2, B2)
show("obstruction 2 E(S)", E2)
show("obstruction 2 charpoly", sp.factor(E2.charpoly().as_expr()))
assert E2 == sp.diag(-1, 1, 0)

# General rank-one base family in dimension three.  B=E12, u=e1, f=e2^*,
# C has Cu=alpha*u and fC=0, while its other entries remain symbolic.
alpha, lam, c12, c13, c32, c33 = sp.symbols("alpha lambda c12 c13 c32 c33")
C = sp.Matrix([
    [alpha, c12, c13],
    [0, 0, 0],
    [0, c32, c33],
])
B = sp.Matrix([[0, 1, 0], [0, 0, 0], [0, 0, 0]])
A = C + lam * sp.eye(3)
u = sp.Matrix([1, 0, 0])
f = sp.Matrix([[0, 1, 0]])
assert A * u == (alpha + lam) * u
assert f * A == lam * f
assert (f * u)[0] == 0
assert B * B == sp.zeros(3)
assert B * C == sp.zeros(3)
assert C * B == alpha * B

t = sp.symbols(" ".join(f"t{i}{j}" for i in range(3) for j in range(3)))
T = sp.Matrix(3, 3, t)
ET = E(T, A, B)
E2T = sp.simplify(ET * ET)
E3T = sp.simplify(ET * ET * ET)
show("base family E(T)^3", E3T)
assert E3T == sp.zeros(3)
assert sp.simplify(B * ET) == sp.zeros(3)

# Check the reported square formula E^2=-q(p)B, with p=CTu and
# q=alpha*f*T-f*T*C.
p = C * T * u
q = alpha * f * T - f * T * C
qp = (q * p)[0]
assert sp.simplify(E2T + qp * B) == sp.zeros(3)
show("base family E(T)^2 + q(p)B", sp.simplify(E2T + qp * B))

# A dense-algebra noncommutation witness for the same formulas: choose T with
# Tu=w and f(w)=1.  Taking w=e2 and T=E21 gives [T,B]u=-u.
Tw = sp.Matrix([[0, 0, 0], [1, 0, 0], [0, 0, 0]])
w = sp.Matrix([0, 1, 0])
assert Tw * u == w
assert (f * w)[0] == 1
assert comm(Tw, B) * u == -u
show("noncommutation witness [T,B]u", comm(Tw, B) * u)

# Outer square-zero rank-one obstructions from rank_one_outer.md.
Ao = sp.Matrix([[0, 1], [0, 0]])  # A=E12=v tensor h, h(v)=0
vo = sp.Matrix([1, 0])
Bo = sp.Matrix([[0, 0], [1, 0]])  # Bv=e2 is independent of v=e1
To = sp.Matrix([[0, 0], [0, 1]])  # Tv=0, T(Bv)=e2, h(e2)=1
assert E(To, Ao, Bo) * vo == -vo
show("outer square-zero, independent Bv: E(T)v", E(To, Ao, Bo) * vo)
Bo = sp.Matrix([[0, 0], [0, 1]])  # Bv=0, hB=h, beta=0
To = sp.Matrix([[0, 0], [1, 0]])  # Tv=e2 and (hB-beta*h)(e2)=1
assert E(To, Ao, Bo) * vo == vo
show("outer square-zero, hB != beta h: E(T)v", E(To, Ao, Bo) * vo)

# Outer idempotent obstruction when D^2 != 0.
Ai = sp.Matrix([[1, 0], [0, 0]])
Bi = sp.Matrix([[0, 0], [0, 1]])
Ti = sp.Matrix([[0, 1], [1, 0]])
Ei = E(Ti, Ai, Bi)
assert Ei == sp.Matrix([[0, -1], [-1, 0]])
show("outer idempotent, D^2 obstruction charpoly", sp.factor(Ei.charpoly().as_expr()))

# Verify the block formulas P=-rW+yD, Q=Wc-Dz and the expansion of PQ
# in dimension three, with a two-dimensional lower-right block.
r1, r2, c1, c2 = sp.symbols("r1 r2 c1 c2")
d11, d12, d21, d22 = sp.symbols("d11 d12 d21 d22")
A3 = sp.diag(1, 0, 0)
B3 = sp.Matrix([[0, r1, r2], [c1, d11, d12], [c2, d21, d22]])
T3 = sp.Matrix(3, 3, t)
U3 = comm(T3, B3)
P3 = U3[0, 1:]
Q3 = U3[1:, 0]
r3 = B3[0, 1:]
c3 = B3[1:, 0]
D3 = B3[1:, 1:]
y3 = T3[0, 1:]
z3 = T3[1:, 0]
W3 = T3[1:, 1:] - T3[0, 0] * sp.eye(2)
assert sp.simplify(P3 - (-r3 * W3 + y3 * D3)) == sp.zeros(1, 2)
assert sp.simplify(Q3 - (W3 * c3 - D3 * z3)) == sp.zeros(2, 1)
expected3 = sp.zeros(3)
expected3[0, 1:] = -P3
expected3[1:, 0] = Q3
assert sp.simplify(E(T3, A3, B3) - expected3) == sp.zeros(3)
pq_formula = (-r3 * W3**2 * c3 + r3 * W3 * D3 * z3
              + y3 * D3 * W3 * c3 - y3 * D3**2 * z3)
assert sp.simplify(P3 * Q3 - pq_formula) == sp.zeros(1, 1)
show("outer block PQ formula", sp.simplify(P3 * Q3 - pq_formula))

# The two surviving outer-idempotent forms are base-type and have cube-zero
# double commutator for a fully symbolic 2 by 2 T.
t2 = sp.symbols("a b c d")
T2 = sp.Matrix(2, 2, t2)
A2base = sp.Matrix([[1, 0], [0, 0]])
for Bbase in (sp.Matrix([[0, 1], [0, 0]]), sp.Matrix([[0, 0], [1, 0]])):
    assert sp.simplify(E(T2, A2base, Bbase)**3) == sp.zeros(2)
    assert Bbase * Bbase == sp.zeros(2)
    if Bbase[0, 1] == 1:
        assert Bbase * A2base == sp.zeros(2)
        assert A2base * Bbase == Bbase
    else:
        Cbase = A2base - sp.eye(2)
        assert Bbase * Cbase == sp.zeros(2)
        assert Cbase * Bbase == -Bbase
    witness = next(unit for unit in (sp.Matrix([[1, 0], [0, 0]]),
                                    sp.Matrix([[0, 1], [0, 0]]),
                                    sp.Matrix([[0, 0], [1, 0]]),
                                    sp.Matrix([[0, 0], [0, 1]]))
                   if E(unit, A2base, Bbase) != E(unit, Bbase, A2base))
    show("outer base noncommutation witness", witness)

print("All exact rank-one checks passed.")
