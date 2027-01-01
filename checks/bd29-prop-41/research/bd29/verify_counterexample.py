#!/usr/bin/env python3
"""Independent exact verifier for the BD-29 counterexample:
F = F_4 = F_2[w]/(w^2+w+1), A = M_2(F), m = 4,
f = [x1,x2][x3,x4], g = [x3,x4][x1,x2].

Written from scratch (GF(4) as pairs of bits, matrices as 2x2 blocks) and
independent of the member certificate script's representation.
Run from the project root: python3 research/bd29/verify_counterexample.py
"""
import itertools, sys
from pathlib import Path

# ---------------- GF(4) as pairs (a0,a1) = a0 + a1*w, w^2 = w + 1 ----------------
ZERO = (0, 0); ONE = (1, 0)
def gadd(x, y): return ((x[0] ^ y[0]), (x[1] ^ y[1]))
def gmul(x, y):
    # (x0+x1 w)(y0+y1 w) = (x0 y0 + x1 y1) + (x0 y1 + x1 y0 + x1 y1) w  [w^2=w+1, char 2]
    a0 = (x[0] & y[0]) ^ (x[1] & y[1])
    a1 = (x[0] & y[1]) ^ (x[1] & y[0]) ^ (x[1] & y[1])
    return (a0, a1)
def gneg(x): return x  # char 2
def gsub(x, y): return gadd(x, y)
GF4 = [(a, b) for a in (0, 1) for b in (0, 1)]
NZ = [x for x in GF4 if x != ZERO]
def ginv(x):
    for y in NZ:
        if gmul(x, y) == ONE: return y
    raise ValueError("not invertible")
# field sanity
for x in GF4:
    assert gadd(x, ZERO) == x
    assert gmul(x, ONE) == x
for x, y in itertools.product(GF4, repeat=2):
    assert gadd(x, y) == gadd(y, x)
    assert gmul(x, y) == gmul(y, x)
for x, y, z in itertools.product(GF4, repeat=3):
    assert gmul(x, gadd(y, z)) == gadd(gmul(x, y), gmul(x, z))
    assert gmul(gmul(x, y), z) == gmul(x, gmul(y, z))
for x in NZ:
    assert gmul(x, ginv(x)) == ONE

# ---------------- M_2(F_4) ----------------
# matrix as tuple (a,b,c,d) entries (11,12,21,22), each a GF4 pair
def madd(A, B): return tuple(gadd(A[i], B[i]) for i in range(4))
def mneg(A): return tuple(gneg(x) for x in A)
def msub(A, B): return madd(A, mneg(B))
def mmul(A, B):
    a,b,c,d = A; e,f,g,h = B
    return (gadd(gmul(a,e), gmul(b,g)), gadd(gmul(a,f), gmul(b,h)),
            gadd(gmul(c,e), gmul(d,g)), gadd(gmul(c,f), gmul(d,h)))
def mscale(s, A): return tuple(gmul(s, x) for x in A)
def comm(A, B): return msub(mmul(A, B), mmul(B, A))
def mtrace(A): return gadd(A[0], A[3])
def meq(A, B): return A == B

Z0 = (ZERO, ZERO, ZERO, ZERO)
def E(i, j):  # 1-indexed i,j in {1,2}
    lst = [ZERO]*4
    lst[(i-1)*2 + (j-1)] = ONE
    return tuple(lst)
E11, E12, E21, E22 = E(1,1), E(1,2), E(2,1), E(2,2)
I2 = tuple([ONE, ZERO, ZERO, ONE])

# decode the certificate encoding: matrix ((a,b),(c,d)) -> a | 2b? file uses base-4 digits:
# integer = a + 4*b + 16*c + 64*d where each a,b,c,d in [0,3] encodes GF4 element a0 + 2*a1.
def decode_entry(k):
    # 0<=k<=3 -> bit pair (k&1, (k>>1)&1) = (a0,a1)
    return (k & 1, (k >> 1) & 1)
def decode_mat(n):
    a = n & 3; b = (n >> 2) & 3; c = (n >> 4) & 3; d = (n >> 6) & 3
    return tuple(decode_entry(x) for x in (a, b, c, d))
def encode_mat(A):
    vals = [A[0][0] + 2*A[0][1], A[1][0] + 2*A[1][1], A[2][0] + 2*A[2][1], A[3][0] + 2*A[3][1]]
    return vals[0] | (vals[1] << 2) | (vals[2] << 4) | (vals[3] << 6)

def fval(M1, M2, M3, M4):
    return mmul(comm(M1, M2), comm(M3, M4))
def gval(M1, M2, M3, M4):
    return mmul(comm(M3, M4), comm(M1, M2))

# 1. f(1,1,1,1)=0 and g(1,1,1,1)=0
assert fval(I2, I2, I2, I2) == Z0
assert gval(I2, I2, I2, I2) == Z0
print("f(1,1,1,1) = g(1,1,1,1) = 0: OK")

# 2. commutator calculus and zero-set equality
# Every commutator is traceless; check all pairs of traceless matrices satisfy
# UV + VU = tr(UV) I, hence UV=0 <=> VU=0.
traceless = [M for M in itertools.product(GF4, repeat=4) if mtrace(M) == ZERO]
assert len(traceless) == 64
comm_vals = set()
for a, b in itertools.product(itertools.product(GF4, repeat=4), repeat=2):
    c = comm(a, b)
    assert mtrace(c) == ZERO
    comm_vals.add(c)
assert len(comm_vals) == 64 and comm_vals == set(traceless), (len(comm_vals))
for U, V in itertools.product(traceless, repeat=2):
    assert madd(mmul(U, V), mmul(V, U)) == mscale(mtrace(mmul(U, V)), I2)
# therefore f=0 iff g=0 for all matrices (since f(a,b,c,d)=UV, g=VU with U,V commutators)
# and independently test all 64*64 commutator pairs for UV=0 <=> VU=0.
for U, V in itertools.product(traceless, repeat=2):
    assert (mmul(U, V) == Z0) == (mmul(V, U) == Z0)
print("all 64 commutator values are exactly the 64 traceless matrices;")
print("UV+VU=tr(UV)I on all 64^2 traceless pairs, hence UV=0 <=> VU=0 on all commutator pairs: OK")
print("=> Z_A(f) = Z_A(g).")

# 3. tensor-space rank certificate for f-zpd
def pure_tensor(M1, M2, M3, M4):
    # coordinates in A^{tensor 4} in basis E11,E12,E21,E22 indexed (r1,r2,r3,r4)
    out = []
    for r1 in range(4):
        for r2 in range(4):
            for r3 in range(4):
                for r4 in range(4):
                    out.append(gmul(gmul(M1[r1], M2[r2]), gmul(M3[r3], M4[r4])))
    return out

def rank_gf4(rows, width):
    # rows: list of lists of GF4 pairs; exact row reduction
    basis = {}
    for row in rows:
        v = list(row)
        assert len(v) == width
        while True:
            p = None
            for i in range(width):
                if v[i] != ZERO:
                    p = i; break
            if p is None:
                break
            if p not in basis:
                z = ginv(v[p])
                basis[p] = [gmul(z, x) for x in v]
                break
            z = v[p]
            b = basis[p]
            v = [gsub(x, gmul(z, y)) for x, y in zip(v, b)]
    return len(basis)

CERT_PATH = Path(__file__).resolve().parent / 'zero_tuples_F4_M2.txt'
lines = CERT_PATH.read_text().splitlines()
assert len(lines) == 252, len(lines)
tuples = []
for line in lines:
    fs = line.split()
    assert len(fs) == 5 and fs[0] == 'CERT'
    ns = [int(x) for x in fs[1:]]
    assert all(0 <= n < 256 for n in ns)
    mats = tuple(decode_mat(n) for n in ns)
    assert all(encode_mat(m) == n for m, n in zip(mats, ns))
    assert fval(*mats) == Z0, ("f nonzero on certificate tuple", ns)
    assert gval(*mats) == Z0
    tuples.append(mats)
print(f"all {len(tuples)} certificate tuples are valid encodings with f=0 (and g=0): OK")

r = rank_gf4([pure_tensor(*t) for t in tuples], 256)
print("rank of the 252 zero pure tensors over F_4 =", r)
assert r == 252

# dim V_f from values of F_f on the 256 basis tensors E_{i1} tensor ... tensor E_{i4}
UNITS = [E11, E12, E21, E22]
images = []
for tup in itertools.product(UNITS, repeat=4):
    v = fval(*tup)
    if v != Z0:
        images.append([v[0], v[1], v[2], v[3]])
dimV = rank_gf4(images, 4)
print("dim V_f = dim image(F_f) =", dimV)
assert dimV == 4
dimK = 256 - dimV
print("dim ker(F_f) = 4^4 - dim V_f =", dimK)
assert dimK == 252
print("S = span of zero pure tensors has dim 252 = dim ker(F_f) and S subset ker(F_f);")
print("hence S = ker(F_f), i.e. every 4-linear functional vanishing on Z(f) is tau o f: A is f-zpd: OK")

# 4. conclusion fails at one witness
w = (E11, E12, E22, E21)
fw = fval(*w); gw = gval(*w)
assert fw == E11 and gw == E22
print("witness w=(E11,E12,E22,E21): f(w)=E11, g(w)=E22")
# no lambda with E22 = lambda E11
for lam in GF4:
    assert gmul(lam, E11[0]) != E22[0] or any(gmul(lam, E11[i]) != E22[i] for i in range(4))
print("no lambda in F_4 satisfies g(w)=lambda*f(w); since any polynomial identity h vanishes at w,")
print("g=lambda f+h is impossible. BD-29 COUNTEREXAMPLE VERIFIED.")
