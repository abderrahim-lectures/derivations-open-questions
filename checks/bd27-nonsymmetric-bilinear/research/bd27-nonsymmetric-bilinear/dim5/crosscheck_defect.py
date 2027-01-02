#!/usr/bin/env python3
"""Independent dual-space check of defect=0 for zpd candidate tables.

Primary method (exact_lin_general.AlgN): counts dim K=dim(ker mu cap ker mu^op) and
dim J=span{u⊗v: uv=vu=0}; defect=dimK-dimJ.

Secondary method here:
  V = space of bilinear forms f with f(u,v)=0 whenever uv=vu=0
      = orthogonal complement of J in (A⊗A)^*;
      its dimension is computed as n^2 - rank(evaluation rows of a generating set of J).
  S = space of standard forms f(x,y)=Phi(xy)+Psi(yx);
      dimension computed as rank of the 2n coefficient vectors of Phi(xy), Psi(yx).
  defect_dual = dim V - dim S.
Both are exact over F_p."""
from itertools import product
from exact_lin import rref, nullspace
from exact_lin_general import AlgN

def rank_rows(rows, ncols, p):
    if not rows: return 0
    R,piv=rref(rows,ncols,p)
    return len(piv)

def dual_invariants(A):
    p=A.p; n=A.n
    e=[[1 if k==j else 0 for k in range(n)] for j in range(n)]
    prod=[[A.mul(e[i],e[j]) for j in range(n)] for i in range(n)]
    # J generators u⊗v: for each u, v in ker(L_u) ∩ ker(R_u)
    rows=[]
    for u in product(range(p),repeat=n):
        if not any(u): continue
        ML=A.left_matrix(u); MR=A.right_matrix(u)
        ker=nullspace(ML+MR,n,p)
        for v in ker:
            rows.append([(u[i]*v[j])%p for i in range(n) for j in range(n)])
    dimJ_span=rank_rows(rows,n*n,p)
    dimV=n*n-dimJ_span
    # standard forms columns: Phi_r and Psi_r
    cols=[]
    for r in range(n):
        # Phi_r(xy): coeff on (i,j) is prod[i][j][r]
        cols.append([prod[i][j][r]%p for i in range(n) for j in range(n)])
    for r in range(n):
        # Psi_r(yx): coeff on (i,j) is prod[j][i][r]
        cols.append([prod[j][i][r]%p for i in range(n) for j in range(n)])
    dimS=rank_rows(cols,n*n,p)
    return dimV,dimS,dimV-dimS,dimJ_span

def test_tables(p,n,table_list,label):
    bad=0; cnt=0
    for name,T in table_list:
        A=AlgN(p,n,T)
        dZ,dJ,dK=A.invariants()
        if dZ!=n*n-n: continue
        cnt+=1
        dimV,dimS,defdual,dimJrank=dual_invariants(A)
        if not (dimJrank==dJ and (n*n-dimS)==dK and defdual==dK-dJ and defdual==0):
            bad+=1
            print("MISMATCH",label,p,n,name,(dZ,dJ,dK),(dimV,dimS,defdual,dimJrank))
    print(f"CROSSCHECK {label} F_{p} n={n}: zpd tables checked={cnt}, mismatches={bad}")
    return cnt,bad

if __name__=='__main__':
    from exact_lin import parse_table, Algebra
    # F2 dim4 orbit representatives
    tables=[parse_table(l,2) for l in open('tables4_F2.txt') if l.strip()]
    reps=[128,129,135,412,2286]
    test_tables(2,4,[(f'rep{r}',tables[r]) for r in reps],'dim4 census reps')
    # F3 dim4 structural zpd tables
    from structural_f3 import semisimple_candidates, basic_candidates
    lst=[]
    for T,name in semisimple_candidates(3)+basic_candidates(2,2,3)+basic_candidates(3,1,3):
        A=AlgN(3,4,T)
        if A.invariants()[0]==12: lst.append((str(name),T))
    test_tables(3,4,lst,'dim4 structural')
    # dim5 structural zpd tables p2,p3
    from structural_dim5 import build_candidates
    for p in [2,3]:
        cands=build_candidates(p); lst=[]; seen=set()
        for cat,arr in cands.items():
            for T,name in arr:
                key=tuple(tuple(T[(i,j)]) for i in range(1,5) for j in range(1,5))
                if key in seen: continue
                seen.add(key)
                A=AlgN(p,5,T)
                if A.invariants()[0]==20: lst.append((str(name),T))
        test_tables(p,5,lst,'dim5 structural')
