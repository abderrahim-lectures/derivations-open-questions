#!/usr/bin/env python3
"""Exact critical functional-identity check on the 3-free ring M_3(F_3).

We test the two linearized pieces of the residual identity
    lambda E(x,x) theta(x)^2 + (E(x,x) mu(x) - E(x,x^2)) theta(x) in C'
for Q' = M_3(F_3), whose center C' = F_3 I.

Using x -> -x and 2 invertible in F_3, a central value for all x is equivalent to
    A(x) x^2 in F_3 I  and  H(x) x in F_3 I  separately,
for a homogeneous quadratic form A and a homogeneous cubic form H on M_3(F_3).
Since F_3 I consists of scalar matrices:
  - A(x) x^2 scalar forces A(x)=0 whenever x^2 is not scalar;
  - H(x) x scalar forces H(x)=0 whenever x is not scalar.
We compute the exact F_3 ranks of the evaluation matrices on those two sets.
All arithmetic is exact over F_3; no floating point and no randomization.
"""
import sys
try:
    import numpy as np
except Exception as exc:
    print("numpy is required for this checker:", exc)
    sys.exit(1)

p = 3
N = 3 ** 9
codes = np.arange(N, dtype=np.int64)
ent = np.zeros((N, 9), dtype=np.int64)
x = codes.copy()
for k in range(9):
    ent[:, k] = x % 3
    x //= 3

M = ent.reshape(N, 3, 3)
Y2 = np.einsum('nij,njk->nik', M, M) % 3
# x^2 is a scalar matrix
off2 = [(1,0),(2,0),(2,1),(0,1),(0,2),(1,2)]
sc2 = np.ones(N, dtype=bool)
for i,j in off2:
    sc2 &= (Y2[:, i, j] == 0)
sc2 &= (Y2[:,0,0] == Y2[:,1,1]) & (Y2[:,0,0] == Y2[:,2,2])
# x is a scalar matrix
scy = np.ones(N, dtype=bool)
for idx in [3,6,7,1,2,5]:
    scy &= (ent[:, idx] == 0)
scy &= (ent[:,0] == ent[:,4]) & (ent[:,0] == ent[:,8])

def rank_mod3(rows):
    rows = (rows % 3).copy()
    nr, nc = rows.shape
    r = 0
    for c in range(nc):
        nz = np.nonzero(rows[r:, c])[0]
        if len(nz) == 0:
            continue
        i = r + int(nz[0])
        if i != r:
            rows[[r, i]] = rows[[i, r]]
        if rows[r, c] == 2:
            rows[r] = (2 * rows[r]) % 3
        sub = rows[r+1:]
        col = sub[:, c]
        m1 = (col == 1)
        if np.any(m1):
            sub[m1] = (sub[m1] - rows[r]) % 3
        m2 = (col == 2)
        if np.any(m2):
            sub[m2] = (sub[m2] - 2 * rows[r]) % 3
        r += 1
        if r == nr:
            break
    return r

qidx = [(i,j) for i in range(9) for j in range(i,9)]
Q = np.zeros((N, len(qidx)), dtype=np.int64)
for col, (i,j) in enumerate(qidx):
    Q[:, col] = (ent[:, i] * ent[:, j]) % 3
rankA = rank_mod3(Q[~sc2])

cidx = [(i,j,k) for i in range(9) for j in range(i,9) for k in range(j,9)]
C = np.zeros((N, len(cidx)), dtype=np.int64)
for col, (i,j,k) in enumerate(cidx):
    C[:, col] = (ent[:, i] * ent[:, j] % 3 * ent[:, k]) % 3
rankH = rank_mod3(C[~scy])

print("M_3(F_3): total elements =", N)
print("scalar-square elements =", int(sc2.sum()), " non-scalar-square elements =", int((~sc2).sum()))
print("scalar elements =", int(scy.sum()), " non-scalar elements =", int((~scy).sum()))
print("quadratic forms vanishing on non-scalar-square elements: rank =", rankA, "/", len(qidx), " nullity =", len(qidx)-rankA)
print("cubic forms vanishing on non-scalar elements: rank =", rankH, "/", len(cidx), " nullity =", len(cidx)-rankH)
assert rankA == len(qidx) == 45
assert rankH == len(cidx) == 165
print("M3_CRITICAL_FI_CHECK_PASSED")
