#!/usr/bin/env python3
"""Standalone exact checker for the R-26 counterexample over F_3.

B = exterior (Grassmann) algebra on x,y over F_3:
    basis (1, x, y, xy), x^2=y^2=0, xy=-yx.
A = M_2(B), dim_F3 A = 16, basis E_{ij}*{1,x,y,xy}.
The table D below (16 x 16 over F_3) defines the linear map delta on A.

The script checks, by exact modular linear algebra:
  * A is an associative unital F_3-algebra of dimension 16;
  * delta is a Lie triple derivation: delta([[x,y],z]) =
    [[delta x,y],z]+[[x,delta y],z]+[[x,y],delta z]
    for all 16^3 basis triples (hence for all triples by trilinearity);
  * dim L (all Lie triple derivations) = 25;
  * dim Der(A) = 18, dim Z(A) = 2, dim [[A,A],A] = 13,
    dim Cent(A) = 6, dim S = Der + Cent = 24;
  * delta is NOT in S (not of the form d + gamma);
  * every derivation and every gamma in Cent is a Lie triple derivation;
  * the Lie-derivation space has dimension 18? (computed below) and delta is
    not a Lie derivation.
Exit status 0 iff every assertion passes.
"""
import numpy as np
from itertools import product

P = 3
N = 16

# ---------- B = exterior algebra: basis 0=1,1=x,2=y,3=xy ----------
Bmul = np.zeros((4,4,4), dtype=np.int64)
Bmul[0,0,0] = 1
for a in range(1,4):
    Bmul[0,a,a] = 1
    Bmul[a,0,a] = 1
Bmul[1,2,3] = 1
Bmul[2,1,3] = P-1  # -1

# associativity of B
for i,j,k in product(range(4), repeat=3):
    for c in range(4):
        l = sum(int(Bmul[i,j,t])*int(Bmul[t,k,c]) for t in range(4)) % P
        r = sum(int(Bmul[j,k,t])*int(Bmul[i,t,c]) for t in range(4)) % P
        assert l == r
assert all(Bmul[0,a,a] == 1 and Bmul[a,0,a] == 1 for a in range(4))

# ---------- A = M_2(B): index (i*2+j)*4 + b ----------
def idx(i,j,b): return (i*2+j)*4 + b
Amul = np.zeros((N,N,N), dtype=np.int64)
for i in range(2):
    for j in range(2):
        for k in range(2):
            for l in range(2):
                if j != k: continue
                for b1 in range(4):
                    for b2 in range(4):
                        a = idx(i,j,b1); b = idx(k,l,b2)
                        for c in range(4):
                            Amul[a,b,idx(i,l,c)] = (Amul[a,b,idx(i,l,c)] + Bmul[b1,b2,c]) % P

# unit of A is E11*1 + E22*1 = e_0 + e_12
unit = np.zeros(N, dtype=np.int64); unit[0] = 1; unit[12] = 1
for a in range(N):
    for b in range(N):
        l = sum(int(unit[t])*int(Amul[t,a,b]) for t in range(N)) % P
        r = sum(int(unit[t])*int(Amul[a,t,b]) for t in range(N)) % P
        assert l == (1 if a==b else 0) and r == (1 if a==b else 0)
# associativity of A
for a,b,c,d in product(range(N), repeat=4):
    l = sum(int(Amul[a,b,t])*int(Amul[t,c,d]) for t in range(N)) % P
    r = sum(int(Amul[b,c,t])*int(Amul[a,t,d]) for t in range(N)) % P
    assert l == r

E = np.eye(N, dtype=np.int64)
def bracket(x,y):
    xy = np.zeros(N, dtype=np.int64); yx = np.zeros(N, dtype=np.int64)
    for a in range(N):
        if x[a]:
            for b in range(N):
                if y[b]:
                    xy = (xy + int(x[a])*int(y[b])*Amul[a,b]) % P
    for a in range(N):
        if y[a]:
            for b in range(N):
                if x[b]:
                    yx = (yx + int(y[a])*int(x[b])*Amul[a,b]) % P
    return (xy - yx) % P

# precompute comm and nested brackets [[e_i,e_j],e_k]
comm = np.zeros((N,N,N), dtype=np.int64)
for i in range(N):
    for j in range(N):
        comm[i,j] = bracket(E[i], E[j])
nested = np.zeros((N,N,N,N), dtype=np.int64)
for i in range(N):
    for j in range(N):
        for k in range(N):
            v = np.zeros(N, dtype=np.int64)
            for d in range(N):
                if comm[i,j,d]:
                    v = (v + int(comm[i,j,d])*comm[d,k]) % P
            nested[i,j,k] = v
# cross-check nested against direct brackets
for i,j,k in product(range(N), repeat=3):
    assert np.array_equal(nested[i,j,k], bracket(bracket(E[i],E[j]),E[k]))

# ---------- witness delta: 16x16 matrix over F_3 ----------
# Row a = delta(e_a), column b = coefficient of e_b.
# Human-readable basis labels:
# e0..3  = E11*(1,x,y,xy); e4..7 = E12*(1,x,y,xy);
# e8..11 = E21*(1,x,y,xy); e12..15 = E22*(1,x,y,xy).
D = np.zeros((N,N), dtype=np.int64)
# delta(E11 x) = -E11 x - E22 x ; index 1 -> (1, 13)
D[1,1] = P-1; D[1,13] = P-1
# delta(E11 y) = -E22 y ; index 2 -> col 14
D[2,14] = P-1
# delta(E11 xy) = E22 xy ; index 3 -> col 15
D[3,15] = 1
# delta(E12 1) = -E12 ; index 4 -> col 4
D[4,4] = P-1
# delta(E12 x) = -E12 x ; index 5 -> col 5
D[5,5] = P-1
# delta(E12 y) = 0
# delta(E12 xy) = -2 E12 xy = E12 xy in F_3 ; index 7 -> col 7
D[7,7] = (-2) % P
# delta(E21 1) = E21 ; index 8 -> col 8
D[8,8] = 1
# delta(E21 x) = E21 x ; index 9 -> col 9
D[9,9] = 1
# delta(E21 y) = 2 E21 y = -E21 y ; index 10 -> col 10
D[10,10] = 2 % P
# delta(E21 xy) = 0
# delta(E22 1) = 0
# delta(E22 x) = -E11 x - E22 x ; index 13 -> cols 1,13
D[13,1] = P-1; D[13,13] = P-1
# delta(E22 y) = -E11 y ; index 14 -> col 2
D[14,2] = P-1
# delta(E22 xy) = E11 xy ; index 15 -> col 3
D[15,3] = 1
D %= P

def applyD(v):
    out = np.zeros(N, dtype=np.int64)
    for a in range(N):
        if v[a]:
            for b in range(N):
                if D[a,b]:
                    out[b] = (out[b] + int(v[a])*int(D[a,b])) % P
    return out

# Check delta is a Lie triple derivation on all basis triples.
for i,j,k in product(range(N), repeat=3):
    xi, xj, xk = E[i], E[j], E[k]
    cij = bracket(xi,xj)
    lhs = applyD(bracket(cij,xk))
    rhs = (bracket(bracket(applyD(xi),xj),xk)
           + bracket(bracket(xi,applyD(xj)),xk)
           + bracket(cij,applyD(xk))) % P
    assert np.array_equal(lhs,rhs), ("LTD failure",i,j,k)
print("CHECK delta on all 16^3 basis triples: PASS (trilinear => all triples)")

# ---------- exact modular linear algebra ----------
def rref_nullspace(rows_iter, nvars):
    """Insert rows (lists/arrays mod P) one by one; return (rank, pivots dict, nullspace basis)."""
    piv = {}
    rank = 0
    for row in rows_iter:
        r = np.array(row, dtype=np.int64) % P
        for c in sorted(piv.keys()):
            if r[c]:
                r = (r - int(r[c])*piv[c]) % P
        nz = np.nonzero(r)[0]
        if len(nz) == 0:
            continue
        c = int(nz[0])
        inv = pow(int(r[c]), P-2, P)
        r = (r*inv) % P
        piv[c] = r
        rank += 1
    free = [c for c in range(nvars) if c not in piv]
    basis = []
    for fc in free:
        x = np.zeros(nvars, dtype=np.int64); x[fc] = 1
        for c in sorted(piv.keys(), reverse=True):
            s = 0; pr = piv[c]
            for t in range(c+1, nvars):
                if pr[t] and x[t]:
                    s += int(pr[t])*int(x[t])
            x[c] = (-s) % P
        basis.append(x)
    return rank, piv, basis

def iter_der():
    for i in range(N):
        for j in range(N):
            for out in range(N):
                row = [0]*(N*N)
                for c in range(N):
                    v = int(Amul[i,j,c]) % P
                    if v: row[c*N+out] = (row[c*N+out]+v) % P
                for b in range(N):
                    v1 = int(Amul[b,j,out]) % P
                    if v1: row[i*N+b] = (row[i*N+b]-v1) % P
                    v2 = int(Amul[i,b,out]) % P
                    if v2: row[j*N+b] = (row[j*N+b]-v2) % P
                yield row

def iter_ltd():
    for i in range(N):
        for j in range(N):
            for k in range(N):
                for out in range(N):
                    row = [0]*(N*N)
                    for a in range(N):
                        v = int(nested[i,j,k,a]) % P
                        if v: row[a*N+out] = (row[a*N+out]+v) % P
                    for b in range(N):
                        v1 = int(nested[b,j,k,out]) % P
                        if v1: row[i*N+b] = (row[i*N+b]-v1) % P
                        v2 = int(nested[i,b,k,out]) % P
                        if v2: row[j*N+b] = (row[j*N+b]-v2) % P
                        v3 = int(nested[i,j,b,out]) % P
                        if v3: row[k*N+b] = (row[k*N+b]-v3) % P
                    yield row

def iter_lieder():
    # delta([x,y]) = [delta x,y]+[x,delta y]
    for i in range(N):
        for j in range(N):
            for out in range(N):
                row = [0]*(N*N)
                # delta([e_i,e_j]) = sum_c comm[i,j,c] delta(e_c)
                for c in range(N):
                    v = int(comm[i,j,c]) % P
                    if v: row[c*N+out] = (row[c*N+out]+v) % P
                # [delta(e_i),e_j]: sum_b delta_{i,b} comm[b,j,out]
                for b in range(N):
                    v1 = int(comm[b,j,out]) % P
                    if v1: row[i*N+b] = (row[i*N+b]-v1) % P
                    v2 = int(comm[i,b,out]) % P
                    if v2: row[j*N+b] = (row[j*N+b]-v2) % P
                yield row

rankDer, pivDer, Derbasis = rref_nullspace(iter_der(), N*N)
print("dim Der(A) =", len(Derbasis))

center_rows = []
for i in range(N):
    for out in range(N):
        row = [0]*N
        for b in range(N):
            row[b] = (int(Amul[b,i,out]) - int(Amul[i,b,out])) % P
        center_rows.append(row)
rankZ, pivZ, Zbasis = rref_nullspace(center_rows, N)
print("dim Z(A) =", len(Zbasis))

W_rows = [[int(nested[i,j,k,c]) for c in range(N)]
          for i,j,k in product(range(N), repeat=3)]
rankW, pivW, _ = rref_nullspace(W_rows, N)
Wbasis = [pivW[c].tolist() for c in sorted(pivW.keys())]
print("dim [[A,A],A] =", rankW)

rankQ, pivQ, Qbasis = rref_nullspace(Wbasis, N)  # functionals lambda with lambda(W)=0
# Cent(A): gamma(x) = lambda(x) * z, lambda in Qbasis, z in Zbasis
Centbasis = []
for lam in Qbasis:
    for z in Zbasis:
        g = np.zeros((N,N), dtype=np.int64)
        for a in range(N):
            if lam[a]:
                for b in range(N):
                    if z[b]:
                        g[a,b] = (int(lam[a])*int(z[b])) % P
        Centbasis.append(g.flatten())
print("dim Cent(A) =", len(Centbasis), " (= (dim A - dim W)*dim Z(A) =", (N-rankW)*len(Zbasis), ")")

S_rows = [v.tolist() for v in Derbasis] + [v.tolist() for v in Centbasis]
rankS, pivS, _ = rref_nullspace(S_rows, N*N)
print("dim S = Der + Cent =", rankS)
print("dim(Der ∩ Cent) =", len(Derbasis)+len(Centbasis)-rankS)

rankL, pivL, Lbasis = rref_nullspace(iter_ltd(), N*N)
print("dim L = Lie triple derivations =", len(Lbasis))

rankSplusD, _, _ = rref_nullspace(S_rows + [D.flatten().tolist()], N*N)
assert rankSplusD == rankS + 1
print("rank(S + delta) =", rankSplusD, "=> delta NOT in S: PASS")

rankLie, pivLie, Liebasis = rref_nullspace(iter_lieder(), N*N)
print("dim LieDer(A) =", len(Liebasis))
rankLieplusD, _, _ = rref_nullspace([v.tolist() for v in Liebasis] + [D.flatten().tolist()], N*N)
print("delta in LieDer(A)?", rankLieplusD == len(Liebasis))

# Sanity: every derivation is a Lie triple derivation, and every Cent element is an LTD.
# Build an echelon basis of the solution space L from Lbasis and check membership.
def build_row_echelon(vecs):
    piv = {}
    for v in vecs:
        r = np.array(v, dtype=np.int64) % P
        for c in sorted(piv.keys()):
            if r[c]:
                r = (r - int(r[c])*piv[c]) % P
        nz = np.nonzero(r)[0]
        if len(nz):
            c = int(nz[0]); inv = pow(int(r[c]), P-2, P)
            piv[c] = (r*inv) % P
    return piv

def in_row_span(piv, v):
    r = np.array(v, dtype=np.int64) % P
    for c in sorted(piv.keys()):
        if r[c]:
            r = (r - int(r[c])*piv[c]) % P
    return not np.any(r)

Lb_piv = build_row_echelon(Lbasis)
assert all(in_row_span(Lb_piv, v) for v in Derbasis)
assert all(in_row_span(Lb_piv, v) for v in Centbasis)
print("Der subset L and Cent subset L (every derivation / central map is an LTD): PASS")
# Check each Cent element maps into Z(A) and kills W explicitly.
# (It is built from lambda(W)=0 and Zbasis; verify lambda condition already guaranteed by nullspace.)

# Final assertions on dimensions
assert len(Derbasis) == 18 and len(Zbasis) == 2 and rankW == 13
assert len(Centbasis) == 6 and rankS == 24 and len(Lbasis) == 25
assert len(Liebasis) == 24 and rankLieplusD == len(Liebasis) + 1

# Print the complete witness table in readable form.
labels = []
for i in range(2):
    for j in range(2):
        for b in ['1','x','y','xy']:
            labels.append(f"E{i+1}{j+1}*{b}")
print("\nCOMPLETE WITNESS TABLE (mod 3; 2 means -1):")
for a in range(N):
    nz = [(b, int(D[a,b])) for b in range(N) if D[a,b] % P]
    if not nz:
        print(f"delta({labels[a]}) = 0")
    else:
        print(f"delta({labels[a]}) = " + " + ".join(f"{c}*{labels[b]}" for b,c in nz))

# Print matrix form over B
Bnames = ['1','x','y','xy']
def vec_str(coeffs):
    terms = []
    for c,name in zip(coeffs,Bnames):
        c = int(c) % P
        if c:
            terms.append(f"{c}*{name}" if c != 1 else name)
    return " + ".join(terms) if terms else "0"
print("\nWITNESS AS 2x2 MATRICES OVER B (basis of B: 1,x,y,xy; 2 means -1):")
for a in range(N):
    vec = [int(x) % P for x in D[a]]
    top = "[" + vec_str(vec[0:4]) + ", " + vec_str(vec[4:8]) + "]"
    bot = "[" + vec_str(vec[8:12]) + ", " + vec_str(vec[12:16]) + "]"
    print(f"delta({labels[a]}) = [{top}, {bot}]")
print("\nALL CHECKS PASSED")
