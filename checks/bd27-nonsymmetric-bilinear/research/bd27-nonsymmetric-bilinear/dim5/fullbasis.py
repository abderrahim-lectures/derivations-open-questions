"""Full unital basis-change action on 4-dim structure tables (fixes 1=e0)."""
import itertools
from exact_lin import *

def mat_inv(A,p):
    n=len(A); aug=[list(A[i])+[1 if i==j else 0 for j in range(n)] for i in range(n)]
    R,piv=rref(aug,2*n,p)
    assert piv==list(range(n)), (piv,A)
    return [row[n:] for row in R]

def mat_mul(A,B,p):
    n=len(A); m=len(B[0]); k=len(B)
    return [[sum(A[i][t]*B[t][j] for t in range(k))%p for j in range(m)] for i in range(n)]

def transform_H(T,H,p):
    """H: 4x4 rows are coords of new basis vectors f_0..f_3 in old basis.
    f_0 must equal e_0. T keys (i,j), i,j in 1..3 -> old coords coeffs of e_0..e_3."""
    assert H[0]==[1,0,0,0]
    Hinv=mat_inv(H,p)
    # old product on full basis a,b in 0..3
    def prod_old(a,b):
        if a==0 and b==0: return [1,0,0,0]
        if a==0: return [1 if k==b else 0 for k in range(4)]
        if b==0: return [1 if k==a else 0 for k in range(4)]
        return list(T[(a,b)])
    Tnew={}
    for i in range(1,4):
        for j in range(1,4):
            old=[0,0,0,0]
            for a in range(4):
                if H[i][a]==0: continue
                for b in range(4):
                    if H[j][b]==0: continue
                    c=(H[i][a]*H[j][b])%p
                    pr=prod_old(a,b)
                    for k in range(4): old[k]=(old[k]+c*pr[k])%p
            # convert old coords to new coords: new[k]=sum_a old[a]*Hinv[a][k]
            new=[sum(old[a]*Hinv[a][k] for a in range(4))%p for k in range(4)]
            Tnew[(i,j)]=new
    return Tnew

def unital_matrices(p):
    """All 4x4 H with first row (1,0,0,0), lower-right 3x3 G in GL(3,p), first col arbitrary."""
    out=[]
    for vals in itertools.product(range(p),repeat=9):
        G=[list(vals[3*i:3*i+3]) for i in range(3)]
        R,piv=rref(G,3,p)
        if len(piv)<3: continue
        for c in itertools.product(range(p),repeat=3):
            H=[[1,0,0,0]]+[[c[i]]+G[i] for i in range(3)]
            out.append(H)
    return out

def key(T):
    return tuple(tuple(T[(i,j)]) for i in range(1,4) for j in range(1,4))
