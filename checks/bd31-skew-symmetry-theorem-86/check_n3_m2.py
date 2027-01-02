#!/usr/bin/env python3
"""Exact n=3 census for Q=L=M_2(F_p), p=2,3,5: solution space of (8.25)
vs. the explicit quasi-polynomial subspace (multiadditive coefficients)."""
import itertools, numpy as np
import probe_n2 as q
import fastrank

def solve_n3_m2(m, p):
    Q=q.op_mats(m,p); dQ=m*m
    L,Lvec,cL=q.lie_basis(m,p,'full'); B=L; d=len(L)
    assert m==2
    ad=[[[0]*d for _ in range(d)] for __ in range(d)]
    for c in range(d):
        for s in range(d):
            for r in range(d):
                ad[c][r][s]=cL[c][s][r]%p
    N=d*d*d*d
    def idx(a,b,c,r): return ((a*d+b)*d+c)*d+r
    rows=[]
    for a in range(d):
        for b in range(d):
            for c in range(d):
                for dd in range(d):
                    for r in range(d):
                        row=[0]*N
                        for s in range(d):
                            val=ad[dd][r][s]
                            if val: row[idx(a,b,c,s)]=(row[idx(a,b,c,s)]-val)%p
                        for i in range(d):
                            coef=cL[a][dd][i]
                            if coef: row[idx(i,b,c,r)]=(row[idx(i,b,c,r)]-coef)%p
                        for j in range(d):
                            coef=cL[b][dd][j]
                            if coef: row[idx(a,j,c,r)]=(row[idx(a,j,c,r)]-coef)%p
                        for k in range(d):
                            coef=cL[c][dd][k]
                            if coef: row[idx(a,b,k,r)]=(row[idx(a,b,k,r)]-coef)%p
                        if any(row): rows.append(row)
    sol=fastrank.nullspace_mod_p(rows,N,p)
    # QP parameter basis (multiadditive coefficients, F_p-linear)
    qp=[]; positions=[0,1,2]
    for plen in range(0,4):
        for P in itertools.permutations(positions,plen):
            rem=[x for x in positions if x not in P]
            qlen=len(rem)
            for cvals in range(d**qlen):
                tup=[]; tmp=cvals
                for _ in range(qlen): tup.append(tmp%d); tmp//=d
                tup=tup[::-1]
                v=[0]*N
                for a in range(d):
                    for b in range(d):
                        for c in range(d):
                            inp=[a,b,c]
                            if any(inp[rem[k]]!=tup[k] for k in range(qlen)): continue
                            M=np.eye(m,dtype=np.int64)
                            for pos in P: M=q.mat_mul(M,B[inp[pos]],m,p)
                            Mv=q.vec(M,m)
                            for r in range(d): v[idx(a,b,c,r)]=(v[idx(a,b,c,r)]+Mv[r])%p
                qp.append(v)
    sol_dim=len(sol)
    qp_rank=fastrank.rref_mod_p_rows([list(map(int,v)) for v in qp],N,p)[0]
    comb_rank=fastrank.rref_mod_p_rows([list(map(int,v)) for v in sol]+[list(map(int,v)) for v in qp],N,p)[0]
    inter=sol_dim+qp_rank-comb_rank
    return sol_dim, qp_rank, inter

def main():
    print("n=3 census on Q=L=M_2(F_p) (M_2 is only 2-free, not 5-free):")
    for p in [2,3,5]:
        sol_dim,qp_rank,inter=solve_n3_m2(2,p)
        print(f"  M_2(F_{p}): sol_dim={sol_dim}, QP_param_rank={qp_rank}, intersection={inter}, non_QP={sol_dim-inter}", flush=True)

if __name__=='__main__':
    main()
