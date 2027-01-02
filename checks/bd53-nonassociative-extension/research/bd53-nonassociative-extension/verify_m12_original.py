#!/usr/bin/env python3
"""Exact certificates for the BD-53 general-algebra counterexamples.

Run from this directory:
    python3 check_bd53.py

All arithmetic is SymPy exact rational/symbolic arithmetic. No randomness or
floating point is used. The infinite-dimensional Weyl-algebra example is
proved in the accompanying Markdown file and is not a finite computation.
"""
from itertools import product
import sympy as sp


def add(x, y):
    return tuple(a + b for a, b in zip(x, y))


def sub(x, y):
    return tuple(a - b for a, b in zip(x, y))


def scale(c, x):
    return tuple(c * a for a in x)


def is_zero(x):
    return all(sp.simplify(a) == 0 for a in x)


def require_zero(x, label):
    if not is_zero(x):
        raise AssertionError(f"{label}: {x}")


def require_equal(x, y, label):
    require_zero(sub(x, y), label)


# Alternating 4 by 4 matrices and the quaternionic constant-rank certificate.
def alt(i, j):
    m = sp.zeros(4)
    m[i, j] = 1
    m[j, i] = -1
    return m


pairs = [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)]
J1 = sp.Matrix([[0, -1, 0, 0], [1, 0, 0, 0],
                [0, 0, 0, -1], [0, 0, 1, 0]])
J2 = sp.Matrix([[0, 0, -1, 0], [0, 0, 0, 1],
                [1, 0, 0, 0], [0, -1, 0, 0]])
J3 = sp.Matrix([[0, 0, 0, -1], [0, 0, -1, 0],
                [0, 1, 0, 0], [1, 0, 0, 0]])
Js = [J1, J2, J3]

assert J1 == -alt(0, 1) - alt(2, 3)
assert J2 == -alt(0, 2) + alt(1, 3)
assert J3 == -alt(0, 3) - alt(1, 2)
for i in range(3):
    require_zero(Js[i] * Js[i] + sp.eye(4), f"J{i+1}^2=-I")
    for j in range(i + 1, 3):
        require_zero(Js[i] * Js[j] + Js[j] * Js[i],
                     f"J{i+1},J{j+1} anticommute")
a, b, c = sp.symbols("a b c")
Mabc = a * J1 + b * J2 + c * J3
require_zero(Mabc * Mabc + (a * a + b * b + c * c) * sp.eye(4),
             "quaternionic square identity")
print("PASS quaternion matrices: J_i^2=-I, anticommutators vanish, and")
print("     (aJ1+bJ2+cJ3)^2=-(a^2+b^2+c^2)I exactly.")


def qmat(m):
    return sp.Matrix([m[0, 1] - m[2, 3],
                      m[0, 2] + m[1, 3],
                      m[0, 3] - m[1, 2]])


q_columns = [qmat(alt(i, j)) for i, j in pairs]
q_matrix = sp.Matrix.hstack(*q_columns)
j_columns = [sp.Matrix([j[i, k] for i, k in pairs]) for j in Js]
j_matrix = sp.Matrix.hstack(*j_columns)
assert q_matrix.rank() == 3
assert j_matrix.rank() == 3
for j in Js:
    require_zero(qmat(j), "J_i in ker q")
assert qmat(alt(0, 1)) == sp.Matrix([1, 0, 0])
assert qmat(alt(0, 2)) == sp.Matrix([0, 1, 0])
assert qmat(alt(0, 3)) == sp.Matrix([0, 0, 1])
print("PASS q: Alt_4(Q)->Q^3 has rank 3; its 3-dimensional kernel is")
print("     exactly span(J1,J2,J3), and q is surjective.")

# Column j of uv^T-vu^T is v_j*u-u_j*v, so its rank is at most 2.
us = sp.symbols("u0:4")
vs = sp.symbols("v0:4")
u = sp.Matrix(us)
v = sp.Matrix(vs)
Muv = u * v.T - v * u.T
for j in range(4):
    require_zero(Muv[:, j] - (vs[j] * u - us[j] * v),
                 f"decomposable column {j}")
print("PASS generic decomposable M=uv^T-vu^T has every column in span(u,v),")
print("     hence rank(M)<=2; nonzero elements of ker q have rank 4 over Q.")


# The 8-dimensional algebra A=Q 1 + V + W, dim V=4, dim W=3.
# Element format: (scalar, four V coordinates, three W coordinates).
def split(x):
    return x[0], x[1:5], x[5:8]


def q(u, v):
    um = sp.Matrix(u)
    vm = sp.Matrix(v)
    return tuple(qmat(um * vm.T - vm * um.T))


def phi(u, v):
    return u[0] * v[1] - u[1] * v[0]


def assoc_mul(x, y):
    a, u, w = split(x)
    b, v, z = split(y)
    qv = q(u, v)
    return ((a * b,)
            + tuple(a * v[i] + b * u[i] for i in range(4))
            + tuple(a * z[i] + b * w[i] + qv[i] for i in range(3)))


def comm(x, y):
    return sub(assoc_mul(x, y), assoc_mul(y, x))


def B(x, y):
    _, u, _ = split(x)
    _, v, _ = split(y)
    qv = q(u, v)
    return (phi(u, v), 0, 0, 0, 0, qv[0], qv[1], qv[2])


def star(x, y):
    return scale(sp.Rational(1, 2), B(x, y))


def basis_vector(i):
    return tuple(sp.Integer(int(j == i)) for j in range(8))


basis = [basis_vector(i) for i in range(8)]
unit = basis[0]
for x in basis:
    require_equal(assoc_mul(unit, x), x, "left unit")
    require_equal(assoc_mul(x, unit), x, "right unit")

assoc_count = 0
for x, y, z in product(basis, repeat=3):
    require_equal(assoc_mul(assoc_mul(x, y), z),
                  assoc_mul(x, assoc_mul(y, z)), "associativity")
    assoc_count += 1
print(f"PASS 8-dimensional algebra: unit and all {assoc_count} basis triples"
      " satisfy associativity exactly.")

pair_count = 0
for x, y in product(basis, repeat=2):
    _, u, _ = split(x)
    _, v, _ = split(y)
    qv = q(u, v)
    expected = (0, 0, 0, 0, 0, 2 * qv[0], 2 * qv[1], 2 * qv[2])
    require_equal(comm(x, y), expected, "commutator formula")
    require_equal(sub(star(x, y), star(y, x)), B(x, y), "star bracket")
    pair_count += 1
print(f"PASS all {pair_count} basis pairs: [x,y]=(0,0,2q(u,v)) and")
print("     x*y-y*x=B(x,y), where x*y=B(x,y)/2.")

third_count = 0
jacobi_count = 0
# Generic exact symbols prove x*x=0 for every x, not just for basis vectors.
xs = sp.symbols("x0:8")
require_zero(star(xs, xs), "generic x*x=0")
require_equal(star(star(xs, xs), xs), star(xs, star(xs, xs)),
              "generic third power associativity")
for x in basis:
    require_equal(star(star(x, x), x), star(x, star(x, x)),
                  "third power associativity")
    require_zero(star(x, x), "x*x=0")
    third_count += 1
for x, y, z in product(basis, repeat=3):
    jac = add(add(B(B(x, y), z), B(B(z, x), y)), B(B(y, z), x))
    require_zero(jac, "Lie-admissible Jacobi identity")
    require_zero(B(B(x, y), z), "B central-valued and kill central input")
    require_zero(comm(B(x, y), z), "B values are central")
    jacobi_count += 1
print(f"PASS generic x*x=0 (hence third power associativity), all {third_count}")
print(f"     basis square checks, and all {jacobi_count} basis Jacobi triples;")
print("     B is central-valued and B(B(x,y),z)=0.")

# Decisive relation: associative commutators sum to zero, but B does not.
v0, v1, v2, v3 = basis[1], basis[2], basis[3], basis[4]
require_zero(add(comm(v0, v1), comm(v2, v3)),
             "non-factorization commutator relation")
require_equal(add(B(v0, v1), B(v2, v3)), unit,
              "non-factorization B relation")
_, u0, _ = split(v0)
_, u1, _ = split(v1)
_, u2, _ = split(v2)
_, u3, _ = split(v3)
assert sp.simplify(phi(u0, u1) + phi(u2, u3)) == 1
print("PASS non-factorization certificate:")
print("     [v0,v1]+[v2,v3]=0, but B(v0,v1)+B(v2,v3)=1 and")
print("     phi(v0,v1)+phi(v2,v3)=1. No linear T can satisfy B=T[,].")

# Every element of C=[A,A]=W is itself one commutator.
w1, w2, w3 = sp.symbols("w1 w2 w3")
x = (0, 1, 0, 0, 0, 0, 0, 0)        # v0
y = (0, 0, w1, w2, w3, 0, 0, 0)  # V vector (0,w1,w2,w3)
expected = (0, 0, 0, 0, 0, 2 * w1, 2 * w2, 2 * w3)
require_equal(comm(x, y), expected, "every W element is one commutator")
print("PASS commutator-surjectivity: [v0,(0,(0,w1,w2,w3),0)]=(0,0,2w),")
print("     so C=W and every element of C is a single commutator.")


# Separate commutative counterexample on Q^2; original product coordinatewise.
e = (sp.Integer(1), sp.Integer(0))
f = (sp.Integer(0), sp.Integer(1))
one2 = (sp.Integer(1), sp.Integer(1))


def cp(x, y):
    return (x[0] * y[0], x[1] * y[1])


def star2(x, y):
    return (x[0] * y[0], sp.Integer(0))


for x, y, z in product([e, f], repeat=3):
    require_equal(star2(star2(x, y), z), star2(x, star2(y, z)),
                  "commutative example associativity (stronger than third power)")
    require_zero(sub(star2(x, y), star2(y, x)), "star2 commutative")
print("PASS Q^2 product (x1,x2)*(y1,y2)=(x1*y1,0) is commutative, hence")
print("     third power-associative and Lie-admissible; its bracket is zero.")

# Both normal forms reduce on a commutative algebra to
# a*xy + tau(x)y + tau(y)x + sigma(x,y)1, with a=2*alpha (Thm 9.16)
# or a=alpha1+alpha2 (Cor 9.20).
aa, te, tf, see, sef, sff = sp.symbols("a te tf see sef sff")
params = [aa, te, tf, see, sef, sff]


def tau(x):
    return te * x[0] + tf * x[1]


def sigma(x, y):
    return (see * x[0] * y[0] + sef * (x[0] * y[1] + x[1] * y[0])
            + sff * x[1] * y[1])


def normal2(x, y):
    base = cp(x, y)
    tx_y = scale(tau(x), y)
    ty_x = scale(tau(y), x)
    sig_1 = scale(sigma(x, y), one2)
    return tuple(aa * base[i] + tx_y[i] + ty_x[i] + sig_1[i]
                 for i in range(2))


equations = []
for x, y in [(e, e), (f, f), (e, f)]:
    equations.extend(sub(normal2(x, y), star2(x, y)))
coeff, rhs = sp.linear_eq_to_matrix(equations, params)
rank_coeff = coeff.rank()
rank_augmented = coeff.row_join(rhs).rank()
assert rank_coeff < rank_augmented
print("PASS commutative normal-form obstruction: exact linear system ranks")
print(f"     coefficient={rank_coeff}, augmented={rank_augmented}; hence no")
print("     Theorem 9.16 or Corollary 9.20 parameters represent star2.")

print("ALL EXACT CHECKS PASSED")
