#!/usr/bin/env python3
from exact_lin import *

def alg_from_basis(p,basis,mulmat):
    # basis: list of n objects; e0 must be unit; func mulmat(a,b) returns object
    n=len(basis)
    assert n==4
    def coords(x):
        # solve linear combination of basis; use matrix inversion mod p
        # build columns of basis coords (objects are vectors over Fp)
        d=len(x)
        rows=[[basis[c][r]%p for c in range(n)] for r in range(d)]
        # augment x
        aug=[rows[r]+[x[r]%p] for r in range(d)]
        R,piv=rref(aug,n+1,p)
        # require full column rank n
        assert len(piv)==n and piv==list(range(n)), (piv,)
        return [R[i][n] for i in range(n)]
    T={}
    for i in range(1,4):
        for j in range(1,4):
            T[(i,j)]=coords(mulmat(basis[i],basis[j]))
    return T

def mat_mul(A,B,p):
    n=len(A)
    return [[sum(A[i][k]*B[k][j] for k in range(n))%p for j in range(n)] for i in range(n)]

def flat(M): return [x for row in M for x in row]
def unflat(v,n): return [v[i*n:(i+1)*n] for i in range(n)]

def M2_table(p):
    # basis: I, E11, E12, E21
    I=[[1,0],[0,1]]; E11=[[1,0],[0,0]]; E12=[[0,1],[0,0]]; E21=[[0,0],[1,0]]
    basis=[[x%p for x in flat(M)] for M in [I,E11,E12,E21]]
    def mul(a,b):
        return flat(mat_mul(unflat(a,2),unflat(b,2),p))
    return alg_from_basis(p,basis,mul)

def group_algebra_S3_table(p):
    # elements permutations of range(3) in itertools.permutations order
    import itertools
    perms=list(itertools.permutations(range(3)))
    # multiplication table of S3: choose (p*q)(i)=p(q(i))? any consistent group; coordinator order
    def comp(a,b): return tuple(a[b[i]] for i in range(3))
    # basis vectors e_g; e0 should be identity permutation (0,1,2) = perms[0]
    idx={g:i for i,g in enumerate(perms)}
    assert perms[0]==(0,1,2)
    T={}
    for i in range(1,6):
        for j in range(1,6):
            g=comp(perms[i],perms[j]); k=idx[g]
            T[(i,j)] = None
    return T

def S3_table_6(p):
    # need n=6 not supported by Algebra (n fixed 4). skip
    pass

if __name__=='__main__':
    for p in [2,3]:
        T=M2_table(p)
        A=Algebra(p,T)
        print("M2(F",p,") inv",A.invariants())
