#!/usr/bin/env python3
"""Exhaustive exact verification of the n=2 classification over small finite fields and dimensions."""
import itertools, json, sys

def rank_mod(rows,p):
    R=[[x%p for x in r] for r in rows]
    if not R: return 0
    m=len(R); n=len(R[0]); rr=0
    for c in range(n):
        piv=None
        for i in range(rr,m):
            if R[i][c]%p: piv=i; break
        if piv is None: continue
        R[rr],R[piv]=R[piv],R[rr]
        inv=pow(R[rr][c]%p,p-2,p)
        R[rr]=[(x*inv)%p for x in R[rr]]
        for i in range(m):
            if i!=rr and R[i][c]%p:
                f=R[i][c]
                R[i]=[(R[i][j]-f*R[rr][j])%p for j in range(n)]
        rr+=1
        if rr==m: break
    return rr

def matvec(M,v,p):
    return [sum(M[i][j]*v[j] for j in range(len(v)))%p for i in range(len(M))]

def rank(M,p):
    return rank_mod(M,p)

def is_LLD(R,S,p,n):
    # for every u in F_p^n, Ru and Su dependent: rank of m x 2 matrix [Ru|Su] <=1
    for u in itertools.product(range(p),repeat=n):
        Ru=matvec(R,u,p); Su=matvec(S,u,p)
        if rank_mod([[Ru[i],Su[i]] for i in range(len(Ru))],p)>1:
            return False
    return True

def alt_condition(R,S,p,m,n):
    # either R,S linearly dependent (as m x n matrices), or common image line
    rk=rank_mod([ [R[i][j] for i in range(m) for j in range(n)],
                  [S[i][j] for i in range(m) for j in range(n)] ],p)
    if rk<=1: return True
    # common image span dim <=1: stack columns? union of column spaces dim <=1
    cols=[]
    for M in (R,S):
        for j in range(n): cols.append([M[i][j] for i in range(m)])
    return rank_mod(cols,p)<=1

def main():
    tests=[(2,2,2),(2,3,2),(2,2,3),(2,3,3),(3,2,2),(3,3,2),(3,2,3),(5,2,2)]
    out=[]
    ok=True
    for p,m,n in tests:
        # skip too-large cases
        total=p**(2*m*n)
        if total>2_000_000: continue
        cnt=0; bad=0
        # iterate all R,S via integer codes
        for code in range(total):
            x=code
            entries=[0]*(2*m*n)
            for i in range(2*m*n):
                entries[i]=x%p; x//=p
            R=[[entries[i*n+j] for j in range(n)] for i in range(m)]
            S=[[entries[m*n+i*n+j] for j in range(n)] for i in range(m)]
            if is_LLD(R,S,p,n):
                cnt+=1
                if not alt_condition(R,S,p,m,n): bad+=1
        out.append({'p':p,'m':m,'n':n,'total_pairs':total,'LLD_pairs':cnt,'counterexamples':bad})
        print(out[-1])
        if bad: ok=False
    print(json.dumps(out,indent=2))
    print('N2_FINITE_OK' if ok else 'N2_FINITE_FAIL')
    return 0 if ok else 1
if __name__=='__main__': sys.exit(main())
