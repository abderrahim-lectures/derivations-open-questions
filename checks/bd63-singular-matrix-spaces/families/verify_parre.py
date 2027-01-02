# Exact mod-p check supporting the general proof for the cyclic Pare space B_cyc(n).
# For n=3..7, evaluate tangent hyperplanes at all x in {0,1,-1}^n where M(x)
# has rank n-1. Their intersection has dimension n (rank n(n-1)), i.e. equals B_cyc.
P=1000003
def inv(a): return pow(a%P,P-2,P)
def calc_rank_and_kernel(A):
    n=len(A); M=[[x%P for x in row] for row in A]
    piv=[]; r=0
    for c in range(n):
        pr=next((i for i in range(r,n) if M[i][c]),None)
        if pr is None: continue
        M[r],M[pr]=M[pr],M[r]
        iv=inv(M[r][c])
        M[r]=[(v*iv)%P for v in M[r]]
        for i in range(n):
            if i!=r and M[i][c]:
                f=M[i][c]; Mi=M[i]; Mr=M[r]
                M[i]=[(Mi[j]-f*Mr[j])%P for j in range(n)]
        piv.append(c); r+=1
        if r==n: break
    if r!=n-1: return r,None
    isp=[False]*n
    for c in piv: isp[c]=True
    free=next(c for c in range(n) if not isp[c])
    v=[0]*n; v[free]=1
    for i,c in enumerate(piv): v[c]=(-M[i][free])%P
    return r,v
def M_cyc(x):
    n=len(x); A=[[0]*n for _ in range(n)]
    for j in range(n):
        A[j][j]=(A[j][j]+x[(j+1)%n])%P
        A[(j+1)%n][j]=(A[(j+1)%n][j]-x[j])%P
    return A
def tangent_vec(x):
    n=len(x); A=M_cyc(x)
    r,u=calc_rank_and_kernel(A)
    if r!=n-1: return None
    AT=[[A[j][i] for j in range(n)] for i in range(n)]
    r2,phi=calc_rank_and_kernel(AT)
    assert r2==n-1
    return [(phi[i]*u[j])%P for i in range(n) for j in range(n)]
def add_to_echelon(v,basis,rows):
    v=v[:]
    for c in range(rows):
        if v[c]==0: continue
        if c in basis:
            f=v[c]; b=basis[c]
            for j in range(c,rows): v[j]=(v[j]-f*b[j])%P
        else:
            iv=inv(v[c])
            for j in range(c,rows): v[j]=v[j]*iv%P
            basis[c]=v; return True
    return False
import itertools
for n in range(3,8):
    rows=n*n; basis={}; count=0
    # include {0,1,-1} coordinates
    for tup in itertools.product((0,1,P-1),repeat=n):
        if all(v==0 for v in tup): continue
        tv=tangent_vec(list(tup))
        if tv is None: continue
        count+=1
        add_to_echelon(tv,basis,rows)
    print(f"n={n}: regular points tested in {{0,1,-1}}^n: {count}, tangent rank={len(basis)}, expected n(n-1)={n*(n-1)}, intersection dim={rows-len(basis)} (expected n)")
