#!/usr/bin/env python3
"""BD-53 main exact certificates.

All arithmetic is exact: Fractions/integers over Q, integers mod p over F_p.
No floating point, no randomness.
"""
from fractions import Fraction as Q
from itertools import product
import sys
import os

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import bd53_finite as fin

print("=== BD-53 exact certificate: 8-dimensional unital Q-algebra ===")
# Element (a,u0,u1,u2,u3,w0,w1,w2) = (a, V, W), dim 8.
# q0(M) = (M01-M23, M02+M13, M03-M12) for alternating 4x4 M.

def q_vec(u, v):
    m01 = u[0] * v[1] - u[1] * v[0]
    m23 = u[2] * v[3] - u[3] * v[2]
    m02 = u[0] * v[2] - u[2] * v[0]
    m13 = u[1] * v[3] - u[3] * v[1]
    m03 = u[0] * v[3] - u[3] * v[0]
    m12 = u[1] * v[2] - u[2] * v[1]
    return (m01 - m23, m02 + m13, m03 - m12)


def alg_mul(x, y):
    a = Q(x[0]); u = [Q(t) for t in x[1:5]]; w = [Q(t) for t in x[5:8]]
    b = Q(y[0]); v = [Q(t) for t in y[1:5]]; z = [Q(t) for t in y[5:8]]
    q = q_vec(u, v)
    return tuple([a * b] +
                 [a * v[i] + b * u[i] for i in range(4)] +
                 [a * z[i] + b * w[i] + q[i] for i in range(3)])


def comm(x, y):
    xy = alg_mul(x, y); yx = alg_mul(y, x)
    return tuple(a - b for a, b in zip(xy, yx))


def phi_vec(u, v):
    return u[0] * v[1] - u[1] * v[0]


def B_map(x, y):
    u = [Q(t) for t in x[1:5]]; v = [Q(t) for t in y[1:5]]
    q = q_vec(u, v)
    return tuple([phi_vec(u, v)] + [Q(0)] * 4 + list(q))


def star(x, y):
    B = B_map(x, y)
    return tuple(t / 2 for t in B)


basis = [tuple(Q(int(i == j)) for j in range(8)) for i in range(8)]
zero = tuple(Q(0) for _ in range(8))
one = basis[0]

# Unit and associativity on all 512 basis triples.
for x in basis:
    assert alg_mul(one, x) == x and alg_mul(x, one) == x
for x, y, z in product(basis, repeat=3):
    assert alg_mul(alg_mul(x, y), z) == alg_mul(x, alg_mul(y, z))
print("PASS: unital associative Q-algebra; all 512 basis associativity triples exact")

# Explicit sparse integer multiplication table on (1,V,W).
vnames = ["v0", "v1", "v2", "v3"]
wnames = ["w0", "w1", "w2"]
print("Nonzero products among radical basis V (e_i e_j = q(e_i,e_j)):")
for i in range(4):
    ui = [Q(1 if k == i else 0) for k in range(4)]
    for j in range(4):
        vj = [Q(1 if k == j else 0) for k in range(4)]
        q = q_vec(ui, vj)
        if any(q):
            print(f"  {vnames[i]}*{vnames[j]} = ({q[0]},{q[1]},{q[2]})")
print("  all other V*V products are 0; V*W=W*V=W*W=0; W is central annihilating V.")
for x in basis:
    for y in basis:
        B = B_map(x, y); C = comm(x, y)
        assert B == tuple(-t for t in B_map(y, x))
        assert tuple(a - b for a, b in zip(star(x, y), star(y, x))) == B
        assert C == (Q(0), Q(0), Q(0), Q(0), Q(0), 2 * B[5], 2 * B[6], 2 * B[7])
print("PASS: all 64 basis pairs: B skew, x*y-y*x=B(x,y), [x,y]=(0,0,2 q(u,v))")

# q0 rank / kernel certificate.
# Alt_4 basis order a01,a02,a03,a12,a13,a23; q0 matrix rows.
q0_mat = [
    [Q(1), Q(0), Q(0), Q(0), Q(0), Q(-1)],
    [Q(0), Q(1), Q(0), Q(0), Q(1), Q(0)],
    [Q(0), Q(0), Q(1), Q(-1), Q(0), Q(0)],
]
def rank_q(rows):
    rows = [list(r) for r in rows]
    m = len(rows); n = len(rows[0]); r = 0
    for c in range(n):
        piv = next((i for i in range(r, m) if rows[i][c] != 0), None)
        if piv is None:
            continue
        rows[r], rows[piv] = rows[piv], rows[r]
        inv = rows[r][c]
        rows[r] = [v / inv for v in rows[r]]
        for i in range(m):
            if i != r and rows[i][c] != 0:
                f = rows[i][c]
                rows[i] = [a - f * b for a, b in zip(rows[i], rows[r])]
        r += 1
    return r

assert rank_q(q0_mat) == 3
J1 = [Q(-1), Q(0), Q(0), Q(0), Q(0), Q(-1)]
J2 = [Q(0), Q(-1), Q(0), Q(0), Q(1), Q(0)]
J3 = [Q(0), Q(0), Q(-1), Q(-1), Q(0), Q(0)]
for v in (J1, J2, J3):
    assert all(sum(q0_mat[i][j] * v[j] for j in range(6)) == 0 for i in range(3))
assert rank_q([J1, J2, J3]) == 3
print("PASS: q0 has rank 3 and kernel exactly span{J1,J2,J3}")

# Matrix identities for J_i and positive definite quadratic form.
def mm(A, B):
    return [[sum(A[i][k] * B[k][j] for k in range(4)) for j in range(4)] for i in range(4)]
I4 = [[Q(1 if i == j else 0) for j in range(4)] for i in range(4)]
Jmat = [
    [[Q(0), Q(-1), Q(0), Q(0)], [Q(1), Q(0), Q(0), Q(0)], [Q(0), Q(0), Q(0), Q(-1)], [Q(0), Q(0), Q(1), Q(0)]],
    [[Q(0), Q(0), Q(-1), Q(0)], [Q(0), Q(0), Q(0), Q(1)], [Q(1), Q(0), Q(0), Q(0)], [Q(0), Q(-1), Q(0), Q(0)]],
    [[Q(0), Q(0), Q(0), Q(-1)], [Q(0), Q(0), Q(-1), Q(0)], [Q(0), Q(1), Q(0), Q(0)], [Q(1), Q(0), Q(0), Q(0)]],
]
for i in range(3):
    S = mm(Jmat[i], Jmat[i])
    assert all(S[a][b] + I4[a][b] == 0 for a in range(4) for b in range(4))
    for j in range(i + 1, 3):
        S = mm(Jmat[i], Jmat[j])
        T = mm(Jmat[j], Jmat[i])
        assert all(S[a][b] + T[a][b] == 0 for a in range(4) for b in range(4))
print("PASS: J_i^2=-I, J_i J_j + J_j J_i=0, hence (aJ1+bJ2+cJ3)^2=-(a^2+b^2+c^2)I")
print("PASS: a^2+b^2+c^2 is positive definite over Q (leading minors 1,1,1):")
print("      every nonzero element of ker q0 is invertible of rank 4")

# Exact integer-grid confirmation of q(u,v)=0 iff uv^T-vu^T=0 (fixed nonzero vectors).
grid = [Q(t) for t in (-1, 0, 1)]
checked_pairs = 0
for u in product(grid, repeat=4):
    for v in product(grid, repeat=4):
        q = q_vec(u, v)
        m = [u[i] * v[j] - u[j] * v[i] for i in range(4) for j in range(i + 1, 4)]
        assert (q == (0, 0, 0)) == all(t == 0 for t in m)
        checked_pairs += 1
print(f"PASS: q(u,v)=0 iff uv^T-vu^T=0 on all {checked_pairs} pairs in {{-1,0,1}}^4")

# Q-condition on basis pairs and structure: B=0 iff commutator=0.
for x, y in product(basis, repeat=2):
    assert (comm(x, y) == zero) == (B_map(x, y) == zero)
# Generic positivity proof covers all Q pairs; record nonfactorization.
v0, v1, v2, v3 = basis[1], basis[2], basis[3], basis[4]
sum_comm = tuple(a + b for a, b in zip(comm(v0, v1), comm(v2, v3)))
sum_B = tuple(a + b for a, b in zip(B_map(v0, v1), B_map(v2, v3)))
assert sum_comm == zero
assert sum_B == one
print("PASS: nonfactorization [v0,v1]+[v2,v3]=0 while B(v0,v1)+B(v2,v3)=1")

# Third power associativity and Lie admissibility on all basis triples.
for x in basis:
    assert star(x, x) == zero
for x, y, z in product(basis, repeat=3):
    assert alg_mul(one, one) == one
    jac = tuple(a + b + c for a, b, c in zip(
        B_map(B_map(x, y), z),
        B_map(B_map(z, x), y),
        B_map(B_map(y, z), x)))
    assert jac == zero
    assert B_map(B_map(x, y), z) == zero
    assert comm(B_map(x, y), z) == zero
print("PASS: x*x=0 all basis x, B alternating; B values central and B(B(x,y),z)=0;")
print("      all 512 basis Jacobi triples zero (hence * is Lie-admissible and third power-associative)")

# Every element of [A,A]=W is one commutator.
v0head = (Q(0), Q(1), Q(0), Q(0), Q(0), Q(0), Q(0), Q(0))
for w in basis[5:8]:
    y = (Q(0), Q(0), Q(0), Q(0), Q(0)) + tuple(w[5:8])
    # comm(v0, (0,(0,w1,w2,w3),0)) = 2*(0,0,w)
    c = comm(v0head, (Q(0), Q(0), w[5], w[6], w[7], Q(0), Q(0), Q(0)))
    assert c == (Q(0), Q(0), Q(0), Q(0), Q(0), 2 * w[5], 2 * w[6], 2 * w[7])
print("PASS: every element of [A,A]=W is a single commutator [v0,(0,(0,w1,w2,w3),0)]=2w")
print("CONCLUSION: [A,A] central and B does not factor through [,], so Lemmas 9.13/9.15")
print("and Theorems 9.16/9.17/Corollary 9.20 all fail for this 8-dimensional unital Q-algebra.")

print()
print("=== BD-53 finite positive sanity tables over F_3 / F_2 ===")
# zLpd finite exact tensor tests.
fin.zlpd_test("T2", fin.Tn(2, 3), 3)
fin.zlpd_test("T3", fin.Tn(3, 3), 3)
fin.zlpd_test("M2", fin.Mn(2, 3), 3)
fin.zlpd_test("M2xF", fin.prod_alg(fin.Mn(2, 3), fin.field_alg(3), 3), 3)
fin.zlpd_test("IncV4", fin.incidence_from_poset([0, 1, 2, 3], lambda x, y: x == y or x == 0, 2), 2)
import itertools
perms = list(itertools.permutations(range(3)))
def pmul(g, h):
    return tuple(g[h[i]] for i in range(3))
fin.zlpd_test("F2[S3]", fin.group_alg(perms, pmul, 2), 2)
print("PASS: all listed small algebras are zLpd (exact tensor-span equality)")

# FI(a) finite dimension checks in characteristic 3 (degree 2 polynomials on F_3^d unique).
def identity_vec(alg, p):
    d = len(alg)
    for x in product(range(p), repeat=d):
        ok = True
        for i in range(d):
            e = [1 if k == i else 0 for k in range(d)]
            if fin.matmul(alg, e, list(x), p) != e or fin.matmul(alg, list(x), e, p) != e:
                ok = False
                break
        if ok:
            return list(x)
    raise AssertionError("no identity")

for name, alg in [
    ("T2", fin.Tn(2, 3)),
    ("T3", fin.Tn(3, 3)),
    ("M2", fin.Mn(2, 3)),
    ("M2xF", fin.prod_alg(fin.Mn(2, 3), fin.field_alg(3), 3)),
]:
    idv = identity_vec(alg, 3)
    fin.fi_a_dimensions(alg, 3, idv)
print("PASS: commuting quadratic traces equal the centroid-valued standard family in all four cases")
print("ALL BD-53 MAIN CHECKS PASSED")
