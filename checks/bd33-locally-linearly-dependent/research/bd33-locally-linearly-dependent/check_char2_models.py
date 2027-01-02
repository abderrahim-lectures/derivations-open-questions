#!/usr/bin/env python3
"""Exact invariants over GF(2^m) (m=1,2) for the characteristic-2 models of de Seguins Pazzis."""
import itertools, json, sys
import sympy as sp
from gf2m import GF2m

def eval_gf(expr,F,env):
    expr=sp.sympify(expr)
    if expr.is_Integer:
        v=int(expr)
        if v<0: raise ValueError('negative int in char2 eval')
        return v % F.q  # integer coefficients reduced mod characteristic 2 (coeffs are 0/1 or -? signs)
    if expr.is_Symbol:
        return env[str(expr)]
    if expr.is_Add:
        r=F.zero()
        for a in expr.args: r=F.add(r,eval_gf(a,F,env))
        return r
    if expr.is_Mul:
        r=F.one()
        for a in expr.args: r=F.mul(r,eval_gf(a,F,env))
        return r
    if expr.is_Pow:
        base,exp=expr.args; e=int(exp)
        r=F.one()
        for _ in range(e): r=F.mul(r,eval_gf(base,F,env))
        return r
    raise ValueError('cannot eval %s'%expr)

def coeff_mats_gf(M,params,F,delta_val,t_val):
    A=[[[0]*M.cols for _ in range(M.rows)] for _ in range(len(params))]
    for j,p in enumerate(params):
        env={'delta':delta_val,'t':t_val}
        for k,q in enumerate(params):
            env[str(q)]=F.one() if k==j else F.zero()
        for i in range(M.rows):
            for k in range(M.cols):
                A[j][i][k]=eval_gf(M[i,k],F,env)
    return A

def rank_gf(rows,F):
    R=[[x for x in r] for r in rows]
    if not R: return 0
    m=len(R); n=len(R[0]); rr=0
    for c in range(n):
        piv=None
        for i in range(rr,m):
            if R[i][c]!=0: piv=i; break
        if piv is None: continue
        R[rr],R[piv]=R[piv],R[rr]
        inv=F.inv(R[rr][c])
        R[rr]=[F.mul(inv,x) for x in R[rr]]
        for i in range(m):
            if i!=rr and R[i][c]!=0:
                f=R[i][c]
                R[i]=[F.add(R[i][j],F.mul(f,R[rr][j])) for j in range(n)]
        rr+=1
        if rr==m: break
    return rr

def rank_dist_gf(A,m,n,r,F):
    cnt={}
    for x in itertools.product(range(F.q),repeat=r):
        if all(c==0 for c in x): continue
        M=[[0]*n for _ in range(m)]
        for i in range(m):
            for k in range(n):
                s=0
                for j in range(r):
                    s=F.add(s,F.mul(x[j],A[j][i][k]))
                M[i][k]=s
        rr=rank_gf(M,F); cnt[rr]=cnt.get(rr,0)+1
    return tuple(sorted(cnt.items()))

def main():
    import check_matrix_models as cm
    out={}
    for mfield in [1,2]:
        F=GF2m(mfield)
        # in GF(2^m), choose delta=alpha (element 2 if m=2 else 1) and t=alpha for D2(t)
        alpha=2 if mfield==2 else 1
        mods={}
        for name,mod,M in cm.models():
            if mod!=2: continue
            if name=='case3_D2_t_char2':
                mods[name]=(M,0,alpha)      # t=alpha nonsquare in F4; in F2 t=1
            elif name in ('case3_R_delta_char2','alt_kind_m4_R_delta_char2'):
                mods[name]=(M,alpha,0)      # delta=alpha
            else:
                mods[name]=(M,0,0)
        res={}
        for name,(M,dv,tv) in mods.items():
            A=coeff_mats_gf(M,cm.PARAMS,F,dv,tv)
            # dimension: rank in span of coefficient matrices
            vec=[[A[j][i][k] for i in range(M.rows) for k in range(M.cols)] for j in range(4)]
            # compute dim by rank of transpose
            dim=rank_gf(vec,F) # vectors length m*n; rank of 4 rows
            rd=rank_dist_gf(A,M.rows,M.cols,4,F)
            res[name]={'field':('GF(%d)'%F.q),'dim':dim,'rank_dist':rd}
        out['GF(%d)'%F.q]=res
    print(json.dumps(out,indent=2))
    return 0

if __name__=='__main__': sys.exit(main())
