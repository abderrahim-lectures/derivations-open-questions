#!/usr/bin/env python3
"""Exact finite-field equivalence invariants for the 4x4 and rectangular matrix models.

Uses exact arithmetic over F_p. For a 4-dimensional matrix space S subset Mat_{4,4}(F_p)
consisting of alternating matrices, the orthogonal complement P = S^perp in the
6-dimensional space Mata_4(F_p) with respect to <A,B>=sum_{i,j} A_{ij}B_{ij} is a plane;
the similarity class of the Pfaffian quadratic form restricted to P is an invariant of
the equivalence class of S (de Seguins Pazzis, LLD II, Cor. Wittsimilarity).
"""
import itertools, json, sys
import sympy as sp
import check_matrix_models as cm

# number-theoretic helpers
def legendre(x,p):
    x%=p
    if x==0: return 0
    return 1 if pow(x,(p-1)//2,p)==1 else -1

def rank_mod(rows,p):
    R=[[x%p for x in r] for r in rows]
    if not R: return 0
    m=len(R); n=len(R[0]); rr=0
    for c in range(n):
        piv=None
        for i in range(rr,m):
            if R[i][c]: piv=i; break
        if piv is None: continue
        R[rr],R[piv]=R[piv],R[rr]
        inv=pow(R[rr][c],p-2,p)
        R[rr]=[(x*inv)%p for x in R[rr]]
        for i in range(m):
            if i!=rr and R[i][c]:
                f=R[i][c]
                R[i]=[(R[i][j]-f*R[rr][j])%p for j in range(n)]
        rr+=1
        if rr==m: break
    return rr

def nullspace_mod(rows,p):
    R=[[x%p for x in r] for r in rows]
    m=len(R); n=len(R[0]); piv=[]; rr=0
    for c in range(n):
        q=None
        for i in range(rr,m):
            if R[i][c]: q=i; break
        if q is None: continue
        R[rr],R[q]=R[q],R[rr]
        inv=pow(R[rr][c],p-2,p)
        R[rr]=[(x*inv)%p for x in R[rr]]
        for i in range(m):
            if i!=rr and R[i][c]:
                f=R[i][c]
                R[i]=[(R[i][j]-f*R[rr][j])%p for j in range(n)]
        piv.append(c); rr+=1
        if rr==m: break
    free=[c for c in range(n) if c not in piv]
    basis=[]
    for fc in free:
        v=[0]*n; v[fc]=1
        for i,c in enumerate(piv):
            v[c]=(-R[i][fc])%p
        basis.append(v)
    return basis

def poly_to_coeffs(expr,params):
    P=sp.Poly(sp.expand(expr),*params)
    # assume linear homogeneous
    coeffs=[0]*len(params)
    for mono,co in P.terms():
        if sum(mono)==0:
            if co%1!=0: raise ValueError('non-integer coeff')
            if int(co)!=0: raise ValueError('constant term')
        else:
            j=mono.index(1)
            coeffs[j]=int(co)
    return coeffs

def numeric_coeff_mats(M,params,p,subs):
    A=[[[0]*M.cols for _ in range(M.rows)] for _ in range(len(params))]
    for i in range(M.rows):
        for k in range(M.cols):
            e=sp.expand(M[i,k].subs(subs))
            if e==0: continue
            P=sp.Poly(e,*params)
            for mono,co in P.terms():
                if sum(mono)==1:
                    j=mono.index(1)
                    A[j][i][k]=int(co)%p
                else:
                    raise ValueError('nonlinear or constant: %s'%e)
    return A

def rank_dist(A,p,m,n,r):
    cnt={}
    for x in itertools.product(range(p),repeat=r):
        if all(c==0 for c in x): continue
        M=[[sum(x[j]*A[j][i][k] for j in range(r))%p for k in range(n)] for i in range(m)]
        rr=rank_mod(M,p); cnt[rr]=cnt.get(rr,0)+1
    return tuple(sorted(cnt.items()))

def pfaffian4(M):
    # M 4x4 alternating matrix over field (as sympy or ints) -> M12 M34 - M13 M24 + M14 M23
    return M[0][1]*M[2][3]-M[0][2]*M[1][3]+M[0][3]*M[1][2]

def pfaffian_plane_discriminant(A,p):
    """A: list of 4 numeric 4x4 alternating matrices spanning S.
       Return (dim S, square-class of det of Pfaffian matrix on S^perp)."""
    # basis of Mata_4: standard E_{ij}, i<j (6-dim), coordinates of A_k
    basis=[]
    for i in range(4):
        for j in range(i+1,4):
            E=[[0]*4 for _ in range(4)]; E[i][j]=1; E[j][i]=(-1)%p
            basis.append(E)
    # equation <E_{ij}, X>=0 means X_{ij}-X_{ji}=2X_{ij}=0? Wait trace(E? ) Let's use <A,B>=sum A_ij B_ij.
    # For alternating X, sum_{i,j} A_ij X_ij = 2 sum_{i<j} A_ij X_ij. If p!=2, equation sum_{i<j} basiscoord? use coords x_{ij}=X_{ij}.
    # rows: for each A in S: coefficients 2*A[i][j] for variables x_{ij} (i<j)
    rows=[]
    for Ak in A:
        row=[(2*Ak[i][j])%p for i in range(4) for j in range(i+1,4)]
        rows.append(row)
    P=nullspace_mod(rows,p)
    assert len(P)==2, (len(P),rows)
    def mat_from_coords(c):
        M=[[0]*4 for _ in range(4)]
        idx=0
        for i in range(4):
            for j in range(i+1,4):
                M[i][j]=c[idx]%p; M[j][i]=(-c[idx])%p; idx+=1
        return M
    P1,P2=mat_from_coords(P[0]),mat_from_coords(P[1])
    q11=pfaffian4(P1)%p; q22=pfaffian4(P2)%p
    # polar: Pf(P1+P2)-Pf(P1)-Pf(P2) = bilinear B(P1,P2)
    Msum=[[ (P1[i][j]+P2[i][j])%p for j in range(4)] for i in range(4)]
    q12=(pfaffian4(Msum)-q11-q22)%p
    det=(q11*q22*4 - q12*q12)%p  # determinant of 2x2 matrix [[2q11,q12],[q12,2q22]]? use discriminant
    # Actually matrix of bilinear form 2q on basis: [[2q11,q12],[q12,2q22]], det=4q11q22-q12^2.
    return det%p

def main():
    p_fields=[5,7,11]
    out={}
    for p in p_fields:
        sq={x*x%p for x in range(1,p)}
        nonsq=next(x for x in range(1,p) if x not in sq)
        models=[]
        for name,mod,M in cm.models():
            if name.startswith('case3_'):
                models.append((name,mod,M))
        # also alt kind 4x4 models (m=4) and rectangular m5,m6 for rank distributions
        for name,mod,M in cm.models():
            if name.startswith('alt_kind_'):
                models.append((name,mod,M))
        res={}
        for name,mod,M in models:
            if mod==2: continue
            if 'delta' in name:
                deltas=[(1,'sq'),(nonsq,'nonsq')]
            else:
                deltas=[(1,'')]
            for dlt,tag in deltas:
                subs={cm.delta:dlt,cm.t:1}
                A=numeric_coeff_mats(M,cm.PARAMS,p,subs)
                nm=name+('_'+tag if tag else '')
                rd=rank_dist(A,p,M.rows,M.cols,4)
                info={'rank_dist':rd,'rows':M.rows,'cols':M.cols}
                if M.rows==4 and M.cols==4 and name.startswith('case3_'):
                    info['pf_plane_det_squareclass']=legendre(pfaffian_plane_discriminant(A,p),p)
                res[nm]=info
        out[str(p)]=res
    print(json.dumps(out,indent=2))
    return 0

if __name__=='__main__':
    sys.exit(main())
