#!/usr/bin/env python3
"""Exact checks for the non-minimal reduced LLD family of Proposition 2.2 (BD-33)."""
import itertools, json, sys
from collections import Counter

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

def build_ops(n,d,p):
    # U = F^2 x W (dim N=d+2), V = F e0 x W^{n-2} (dim M=1+(n-2)d)
    N=d+2; M=1+(n-2)*d
    ops=[]
    # r1(k,w)=k1 e0, r2=k2 e0
    for j in range(2):
        T=[[0]*N for _ in range(M)]
        T[0][j]=1
        ops.append(T)
    # g_l(k,w) = w in l-th W block (rows 1+(l-1)d .. 1+l*d)
    for l in range(n-2):
        T=[[0]*N for _ in range(M)]
        for i in range(d):
            T[1+l*d+i][2+i]=1
        ops.append(T)
    return ops,N,M

def vec_apply(T,u,p):
    return [sum(T[i][j]*u[j] for j in range(len(u)))%p for i in range(len(T))]

def projective_points(N,p):
    for first in range(N):
        # leading coordinate first nonzero = 1
        for tail in itertools.product(range(p),repeat=N-first-1):
            u=[0]*first+[1]+list(tail)
            yield u

def main():
    out=[]; ok=True
    for p in [2,3,5]:
        for n in [3,4,5]:
            for d in [1,2,3]:
                ops,N,M=build_ops(n,d,p)
                # operators independent: rank of flattened n x (M*N)
                flat=[[ops[t][i][j] for i in range(M) for j in range(N)] for t in range(n)]
                dimS=rank_mod(flat,p)
                # reduced: common kernel 0 (stack all ops), essential range M (columns)
                stacked=[]
                for T in ops: stacked.extend(T)
                ker=rank_mod(stacked,p)  # rank of map U->V^n is N iff kernel 0
                cols=[]
                for T in ops:
                    for j in range(N): cols.append([T[i][j] for i in range(M)])
                rng=rank_mod(cols,p)
                reduced = (ker==N and rng==M)
                # LLD: for every projective u, rank of evaluation vectors T_i(u) < n
                lld=True; ranks=Counter()
                for u in projective_points(N,p):
                    evalmat=[]
                    for t in range(n):
                        v=vec_apply(ops[t],u,p)
                        evalmat.append(v)
                    # matrix n x M columns T_i u; rank of evals in V
                    rk=rank_mod(evalmat,p)
                    ranks[rk]+=1
                    if rk>=n: lld=False; break
                # nonminimal: span r1,r2 is 2-dimensional and LLD
                pair_flat=[[ops[t][i][j] for i in range(M) for j in range(N)] for t in range(2)]
                pair_dim=rank_mod(pair_flat,p)
                pair_lld=True
                for u in projective_points(N,p):
                    ev=[vec_apply(ops[0],u,p),vec_apply(ops[1],u,p)]
                    if rank_mod(ev,p)>1: pair_lld=False; break
                nonmin=(pair_dim==2 and pair_lld)
                good=(dimS==n and reduced and lld and nonmin)
                if not good: ok=False
                out.append({'p':p,'n':n,'d':d,'dimS':dimS,'dimU':N,'dimV':M,
                            'reduced':reduced,'LLD':lld,'nonminimal':nonmin,
                            'eval_rank_counts_on_projective_points':dict(sorted(ranks.items()))})
    print(json.dumps(out,indent=2))
    print('NONMINIMAL_FAMILY_OK' if ok else 'NONMINIMAL_FAMILY_FAIL')
    return 0 if ok else 1

if __name__=='__main__': sys.exit(main())
