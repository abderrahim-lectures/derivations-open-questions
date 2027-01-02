#!/usr/bin/env python3
"""Exact certificate checker for BD-55 (rational arithmetic only)."""
from fractions import Fraction

def rref(rows, ncols):
    M = [[Fraction(x) for x in row] for row in rows]
    pivots = []; r = 0
    for c in range(ncols):
        piv = None
        for i in range(r, len(M)):
            if M[i][c] != 0:
                piv = i; break
        if piv is None: continue
        M[r], M[piv] = M[piv], M[r]
        pv = M[r][c]
        M[r] = [x / pv for x in M[r]]
        for i in range(len(M)):
            if i != r and M[i][c] != 0:
                fac = M[i][c]
                M[i] = [M[i][j] - fac * M[r][j] for j in range(ncols)]
        pivots.append(c); r += 1
        if r == len(M): break
    return M, pivots

def nullspace(rows, ncols):
    if not rows:
        return [[Fraction(1) if j == i else Fraction(0) for j in range(ncols)] for i in range(ncols)]
    M, pivots = rref(rows, ncols)
    free = [c for c in range(ncols) if c not in pivots]
    basis = []
    for fc in free:
        v = [Fraction(0)] * ncols; v[fc] = Fraction(1)
        for ri, pc in enumerate(pivots):
            v[pc] = -M[ri][fc]
        basis.append(v)
    return basis

def rank(vectors):
    if not vectors: return 0
    return len(rref(vectors, len(vectors[0]))[1])

def in_span(vec, basis):
    if not basis: return all(x == 0 for x in vec)
    return rank(basis + [vec]) == rank(basis)

class Algebra:
    def __init__(self, name, table):
        self.name=name; self.n=len(table); self.table=table; self.one=None
    def mult(self,a,b):
        n=self.n; res=[Fraction(0)]*n
        for i in range(n):
            if a[i]==0: continue
            for j in range(n):
                if b[j]==0: continue
                c=a[i]*b[j]; row=self.table[i][j]
                for k in range(n):
                    if row[k]: res[k]+=c*row[k]
        return res
    def basis(self,i):
        v=[Fraction(0)]*self.n; v[i]=Fraction(1); return v

class Bimodule:
    def __init__(self,A,dim,Lmats,Rmats,name=""):
        self.A=A; self.dim=dim; self.Lmats=Lmats; self.Rmats=Rmats; self.name=name
    def L(self,a,m):
        out=[Fraction(0)]*self.dim
        for i,ai in enumerate(a):
            if ai==0: continue
            mat=self.Lmats[i]
            for r in range(self.dim):
                if m[r]==0: continue
                c=ai*m[r]
                for s in range(self.dim):
                    if mat[r][s]: out[s]+=c*mat[r][s]
        return out
    def R(self,a,m):
        out=[Fraction(0)]*self.dim
        for i,ai in enumerate(a):
            if ai==0: continue
            mat=self.Rmats[i]
            for r in range(self.dim):
                if m[r]==0: continue
                c=ai*m[r]
                for s in range(self.dim):
                    if mat[r][s]: out[s]+=c*mat[r][s]
        return out

def add(x,y): return [a+b for a,b in zip(x,y)]
def neg(x): return [-a for a in x]
def scale(c,x): return [c*a for a in x]

def check_bimodule_axioms(A,M):
    n=A.n; d=M.dim
    for i in range(n):
        ai=A.basis(i)
        for j in range(n):
            aj=A.basis(j); aij=A.mult(ai,aj)
            for r in range(d):
                e=[Fraction(1) if k==r else Fraction(0) for k in range(d)]
                assert M.L(aij,e)==M.L(ai,M.L(aj,e))
                assert M.R(aij,e)==M.R(aj,M.R(ai,e))
                assert M.L(ai,M.R(aj,e))==M.R(aj,M.L(ai,e))

def lie_derivation_space(A,M):
    n,d=A.n,M.dim; nv=n*d; rows=[]
    for i in range(n):
        ai=A.basis(i)
        for j in range(n):
            aj=A.basis(j); ab=A.mult(ai,aj); ba=A.mult(aj,ai)
            comm=[ab[k]-ba[k] for k in range(n)]
            for s in range(d):
                row=[Fraction(0)]*nv
                for k in range(n):
                    if comm[k]: row[k*d+s]+=comm[k]
                for t in range(d):
                    c=M.Rmats[j][t][s]-M.Lmats[j][t][s]
                    if c: row[i*d+t]-=c
                    c2=M.Lmats[i][t][s]-M.Rmats[i][t][s]
                    if c2: row[j*d+t]-=c2
                rows.append(row)
    return nullspace(rows,nv)

def derivation_space(A,M):
    n,d=A.n,M.dim; nv=n*d; rows=[]
    for i in range(n):
        ai=A.basis(i)
        for j in range(n):
            aj=A.basis(j); ab=A.mult(ai,aj)
            for s in range(d):
                row=[Fraction(0)]*nv
                for k in range(n):
                    if ab[k]: row[k*d+s]+=ab[k]
                for t in range(d):
                    c=M.Rmats[j][t][s]
                    if c: row[i*d+t]-=c
                    c2=M.Lmats[i][t][s]
                    if c2: row[j*d+t]-=c2
                rows.append(row)
    return nullspace(rows,nv)

def center_space(A,M):
    n,d=A.n,M.dim; rows=[]
    for i in range(n):
        for s in range(d):
            row=[Fraction(0)]*d
            for t in range(d): row[t]=M.Rmats[i][t][s]-M.Lmats[i][t][s]
            rows.append(row)
    return nullspace(rows,d)

def tau_space(A,M,Zbasis):
    n=A.n; zdim=len(Zbasis); nv=n*zdim; rows=[]
    for i in range(n):
        ai=A.basis(i)
        for j in range(n):
            aj=A.basis(j); ab=A.mult(ai,aj); ba=A.mult(aj,ai)
            comm=[ab[k]-ba[k] for k in range(n)]
            for s in range(M.dim):
                row=[Fraction(0)]*nv
                for k in range(n):
                    if comm[k]==0: continue
                    for t in range(zdim): row[k*zdim+t]+=comm[k]*Zbasis[t][s]
                rows.append(row)
    coeffs=nullspace(rows,nv); maps=[]
    for c in coeffs:
        full=[Fraction(0)]*(n*M.dim)
        for i in range(n):
            for t in range(zdim):
                ct=c[i*zdim+t]
                if ct:
                    for s in range(M.dim): full[i*M.dim+s]+=ct*Zbasis[t][s]
        maps.append(full)
    return maps

def standard_space(A,M):
    D=derivation_space(A,M); Zb=center_space(A,M); T=tau_space(A,M,Zb)
    return D,Zb,T,D+T

def make_dual3():
    n=3; table=[[[0]*n for _ in range(n)] for _ in range(n)]
    for i in range(n):
        for j in range(n):
            if i+j<n: table[i][j][i+j]=1
    return Algebra("Q[t]/(t^3)",table)

def make_poly():
    n=4; table=[[[0]*n for _ in range(n)] for _ in range(n)]
    for i in range(n):
        for j in range(n):
            ix,iy=i%2,i//2; jx,jy=j%2,j//2
            if ix+jx<=1 and iy+jy<=1: table[i][j][(ix+jx)+2*(iy+jy)]=1
    return Algebra("Q[x,y]/(x^2,y^2)",table)

def make_C2():
    n=2; table=[[[0]*n for _ in range(n)] for _ in range(n)]
    table[0][0][0]=1; table[1][1][1]=1
    return Algebra("Q^2",table)

def make_M2():
    n=4; table=[[[0]*n for _ in range(n)] for _ in range(n)]
    for i in range(2):
        for j in range(2):
            a=i*2+j
            for k in range(2):
                for l in range(2):
                    b=k*2+l
                    if j==k: table[a][b][i*2+l]=1
    return Algebra("M_2(Q)",table)

def regular_bimodule(A,name="regular"):
    n=A.n; Lmats=[]; Rmats=[]
    for i in range(n):
        Lm=[[Fraction(0)]*n for _ in range(n)]; Rm=[[Fraction(0)]*n for _ in range(n)]
        for r in range(n):
            a=A.mult(A.basis(i),A.basis(r)); b=A.mult(A.basis(r),A.basis(i))
            for s in range(n): Lm[r][s]=a[s]; Rm[r][s]=b[s]
        Lmats.append(Lm); Rmats.append(Rm)
    return Bimodule(A,n,Lmats,Rmats,name)

def twisted_dual3():
    A=make_dual3(); n=3
    phi=[[1,0,0],[0,1,1],[0,0,1]]
    Lmats=[]; Rmats=[]
    for i in range(n):
        Lm=[[Fraction(0)]*n for _ in range(n)]; Rm=[[Fraction(0)]*n for _ in range(n)]
        phii=[Fraction(x) for x in phi[i]]
        for r in range(n):
            a=A.mult(A.basis(i),A.basis(r)); b=A.mult(A.basis(r),phii)
            for s in range(n): Lm[r][s]=a[s]; Rm[r][s]=b[s]
        Lmats.append(Lm); Rmats.append(Rm)
    return A,Bimodule(A,n,Lmats,Rmats,"twisted phi(t)=t+t^2")

def left_unital_right_zero(A):
    n=A.n; Lmats=[]; Rmats=[]
    for i in range(n):
        Lm=[[Fraction(0)]*n for _ in range(n)]; Rm=[[Fraction(0)]*n for _ in range(n)]
        for r in range(n):
            a=A.mult(A.basis(i),A.basis(r))
            for s in range(n): Lm[r][s]=a[s]
        Lmats.append(Lm); Rmats.append(Rm)
    return Bimodule(A,n,Lmats,Rmats,"left-unital right-zero")

def doubled_regular(A):
    base=regular_bimodule(A); d=base.dim; dm=2*d; Lmats=[]; Rmats=[]
    for i in range(A.n):
        L=[[Fraction(0)]*dm for _ in range(dm)]; R=[[Fraction(0)]*dm for _ in range(dm)]
        for r in range(d):
            for s in range(d):
                L[r][s]=base.Lmats[i][r][s]; L[d+r][d+s]=base.Lmats[i][r][s]
                R[r][s]=base.Rmats[i][r][s]; R[d+r][d+s]=base.Rmats[i][r][s]
        Lmats.append(L); Rmats.append(R)
    return Bimodule(A,dm,Lmats,Rmats,"regular doubled")

def check_counterexample():
    print("=== 1. Non-C*-algebra: A=Q[t]/(t^3), M twisted by phi(t)=t+t^2 ===")
    A,M=twisted_dual3(); check_bimodule_axioms(A,M)
    print("bimodule axioms: PASS")
    Lie=lie_derivation_space(A,M); Der,Zb,Tau,Std=standard_space(A,M)
    print("dim LieDer(A,M) =",len(Lie))
    print("dim Der(A,M)    =",len(Der))
    print("dim Z_A(M)      =",len(Zb))
    print("dim Tau maps    =",len(Tau))
    print("dim Standard    =",rank(Std))
    assert len(Lie)==7 and len(Der)==2 and len(Zb)==2 and rank(Std)==6
    delta=[Fraction(0)]*9; delta[3]=Fraction(1)
    assert in_span(delta,Lie) and not in_span(delta,Std)
    for i in range(3):
        for j in range(3):
            di=[delta[i*3+s] for s in range(3)]; dj=[delta[j*3+s] for s in range(3)]
            ai=A.basis(i); aj=A.basis(j)
            t1=add(M.R(aj,di),neg(M.L(aj,di)))
            t2=add(M.L(ai,dj),neg(M.R(ai,dj)))
            assert add(t1,t2)==[Fraction(0)]*3
    print("explicit delta: delta(1)=0, delta(t)=1, delta(t^2)=0")
    print("  Lie derivation: YES (basis check)")
    print("  standard: NO (its value at t is 1; Z_A(M)=span{t,t^2} and dim Standard=6<7)")
    print("  dim Der(A,M)=2 (the explicit delta is not one of them)")
    print()

def check_finite_cstar_samples():
    print("=== 2. Finite-dimensional C*-algebra samples: A=M_2(Q), arbitrary modules ===")
    A=make_M2()
    for M in [regular_bimodule(A),left_unital_right_zero(A),doubled_regular(A)]:
        check_bimodule_axioms(A,M)
        Lie=lie_derivation_space(A,M); Der,Zb,Tau,Std=standard_space(A,M)
        rstd=rank(Std)
        print(f"M={M.name}: dimM={M.dim}, dimLieDer={len(Lie)}, dimDer={len(Der)}, dimZ={len(Zb)}, dimStd={rstd}")
        assert len(Lie)==rstd
        for v in Lie: assert in_span(v,Std)
    print("All Lie derivations standard in three exact M_2(Q) samples: PASS")
    print()

def check_cocycle_C2():
    print("=== 3. Symmetric 2-cocycles for A=Q^2, Z=Q^3 ===")
    A=make_C2(); n=2; zdim=3; nv=n*n*zdim
    def idx(i,j,s): return (i*n+j)*zdim+s
    def act(a,z): return [a[0]*z[0],a[0]*z[1],a[1]*z[2]]
    rows_sym=[]
    for i in range(n):
        for j in range(i+1,n):
            for s in range(zdim):
                row=[Fraction(0)]*nv; row[idx(i,j,s)]+=1; row[idx(j,i,s)]-=1; rows_sym.append(row)
    rows_coc=[]
    for ai in range(n):
        for bi in range(n):
            for ci in range(n):
                a=A.basis(ai); b=A.basis(bi); c=A.basis(ci)
                diag_a=[a[0],a[0],a[1]]; diag_c=[c[0],c[0],c[1]]
                ab=A.mult(a,b); bc=A.mult(b,c)
                for s in range(zdim):
                    row=[Fraction(0)]*nv
                    row[idx(bi,ci,s)]+=diag_a[s]
                    for k in range(n):
                        if ab[k]: row[idx(k,ci,s)]-=ab[k]
                    for k in range(n):
                        if bc[k]: row[idx(ai,k,s)]+=bc[k]
                    row[idx(ai,bi,s)]-=diag_c[s]
                    rows_coc.append(row)
    Coc=nullspace(rows_sym+rows_coc,nv)
    tauv=n*zdim; cob_cols=[]
    for ti in range(tauv):
        i0,s0=divmod(ti,zdim); tc=[Fraction(0)]*tauv; tc[ti]=Fraction(1)
        def tau(a):
            out=[Fraction(0)]*zdim
            for i in range(n):
                if a[i]:
                    for s in range(zdim): out[s]+=a[i]*tc[i*zdim+s]
            return out
        vecF=[]
        for i in range(n):
            for j in range(n):
                a=A.basis(i); b=A.basis(j); ab=A.mult(a,b)
                val=tau(ab); tb=tau(b); ta=tau(a)
                val=[val[s]-act(a,tb)[s] for s in range(zdim)]
                val=[val[s]-act(b,ta)[s] for s in range(zdim)]
                vecF+=val
        cob_cols.append(vecF)
    rC=rank(Coc); rB=rank(cob_cols)
    print("dim symmetric 2-cocycles =",rC)
    print("dim 2-coboundaries       =",rB)
    assert rC==rB
    for v in Coc: assert in_span(v,cob_cols)
    print("Every symmetric 2-cocycle is a coboundary: PASS")
    # contraction formula
    tc=[Fraction(0)]*tauv; tc[0]=Fraction(1); tc[zdim+1]=Fraction(1)
    def tau0(a):
        out=[Fraction(0)]*zdim
        for i in range(n):
            if a[i]:
                for s in range(zdim): out[s]+=a[i]*tc[i*zdim+s]
        return out
    F=[]
    for i in range(n):
        for j in range(n):
            a=A.basis(i); b=A.basis(j); ab=A.mult(a,b)
            val=tau0(ab); val=[val[s]-act(a,tau0(b))[s] for s in range(zdim)]
            val=[val[s]-act(b,tau0(a))[s] for s in range(zdim)]; F.append(val)
    def Fval(a,b):
        out=[Fraction(0)]*zdim
        for i in range(n):
            for j in range(n):
                c=a[i]*b[j]
                if c:
                    for s in range(zdim): out[s]+=c*F[i*n+j][s]
        return out
    def tau_new(a):
        out=[Fraction(0)]*zdim
        for k in range(n):
            z=Fval(a,A.basis(k)); term=act(A.basis(k),z)
            out=[out[s]-term[s] for s in range(zdim)]
        return out
    for i in range(n):
        for j in range(n):
            a=A.basis(i); b=A.basis(j); ab=A.mult(a,b)
            lhs=Fval(a,b); rhs=tau_new(ab)
            rhs=[rhs[s]-act(a,tau_new(b))[s] for s in range(zdim)]
            rhs=[rhs[s]-act(b,tau_new(a))[s] for s in range(zdim)]
            assert lhs==rhs
    print("Contraction formula with exact symmetric diagonal: PASS")
    print()

def check_identities():
    print("=== 4. Commutative reduction identities F(x,x) in Z_A(M) ===")
    A,M=twisted_dual3(); check_bimodule_axioms(A,M); Lie=lie_derivation_space(A,M)
    for dvec in Lie:
        def delta(a):
            out=[Fraction(0)]*3
            for i in range(3):
                if a[i]:
                    for s in range(3): out[s]+=a[i]*dvec[i*3+s]
            return out
        def F(a,b):
            ab=A.mult(a,b)
            return [delta(ab)[s]-M.R(b,delta(a))[s]-M.L(a,delta(b))[s] for s in range(3)]
        for i in range(3):
            Faa=F(A.basis(i),A.basis(i))
            for j in range(3):
                b=A.basis(j)
                assert add(M.R(b,Faa),neg(M.L(b,Faa)))==[Fraction(0)]*3
    print("F(x,x) in Z_A(M) for all 7 basis Lie derivations on twisted Q[t]/(t^3): PASS")
    A2=make_poly(); n=4; phi=[[1,0,0,0],[0,1,0,0],[0,0,1,1],[0,0,0,1]]
    Lmats=[]; Rmats=[]
    for i in range(n):
        Lm=[[Fraction(0)]*n for _ in range(n)]; Rm=[[Fraction(0)]*n for _ in range(n)]
        phii=[Fraction(x) for x in phi[i]]
        for r in range(n):
            a=A2.mult(A2.basis(i),A2.basis(r)); b=A2.mult(A2.basis(r),phii)
            for s in range(n): Lm[r][s]=a[s]; Rm[r][s]=b[s]
        Lmats.append(Lm); Rmats.append(Rm)
    M2=Bimodule(A2,n,Lmats,Rmats,"twisted")
    check_bimodule_axioms(A2,M2); Lie2=lie_derivation_space(A2,M2)
    for dvec in Lie2:
        def delta(a):
            out=[Fraction(0)]*n
            for i in range(n):
                if a[i]:
                    for s in range(n): out[s]+=a[i]*dvec[i*n+s]
            return out
        def F(a,b):
            ab=A2.mult(a,b)
            return [delta(ab)[s]-M2.R(b,delta(a))[s]-M2.L(a,delta(b))[s] for s in range(n)]
        for i in range(n):
            Faa=F(A2.basis(i),A2.basis(i))
            for j in range(n):
                b=A2.basis(j)
                assert add(M2.R(b,Faa),neg(M2.L(b,Faa)))==[Fraction(0)]*n
    print(f"F(x,x) in Z_A(M) for all {len(Lie2)} basis Lie derivations on twisted Q[x,y]/(x^2,y^2): PASS")
    print()

def main():
    print("BD-55 exact certificate verification (rational arithmetic only)")
    print("===============================================================")
    print()
    check_counterexample(); check_finite_cstar_samples(); check_cocycle_C2(); check_identities()
    print("ALL BD-55 EXACT CHECKS PASSED")

if __name__=="__main__":
    main()
