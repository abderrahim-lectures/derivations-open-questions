#!/usr/bin/env python3
import pickle, itertools, sys, time
from collections import Counter

def analyze(q):
    with open(f"data/m3_q{q}_chart_singular.pkl","rb") as f:
        data=pickle.load(f)
    res=data['res']
    # q=3 only currently; general q works with sizes
    nC=q**7
    def decode_c(cidx):
        digs=[0]*7; x=cidx
        for k in range(6,-1,-1):
            digs[k]=x%q; x//=q
        return tuple(digs)
    def encode_c(digs):
        idx=0
        for x in digs: idx=idx*q+x
        return idx
    Cdigs=[decode_c(i) for i in range(nC)]
    NW=q**8
    # W code = lam*nC + cidx
    Wmat=[]
    for lam in range(q):
        for cidx in range(nC):
            c=Cdigs[cidx]
            c11,c12,c13,c21,c23,c31,c32=c
            Wmat.append(((lam+c11)%q,c12,c13,c21,lam,c23,c31,c32,0))
    # determinant table
    def det_mod(e):
        a,b,c,d,e1,f,g,h,i=e
        return (a*(e1*i-f*h)-b*(d*i-f*g)+c*(d*h-e1*g))%q
    Wsing=bytearray(1 if det_mod(m)==0 else 0 for m in Wmat)
    # precompute adj matrix for each W element
    def adj3(m):
        a,b,c,d,e,f,g,h,i=m
        return ((e*i-f*h)%q, (c*h-b*i)%q, (b*f-c*e)%q,
                (f*g-d*i)%q, (a*i-c*g)%q, (c*d-a*f)%q,
                (d*h-e*g)%q, (b*g-a*h)%q, (a*e-b*d)%q)
    Wadj=[adj3(m) for m in Wmat]
    # coefficient functionals L_a on W basis. W basis order: A=(E11+E22), then C basis in order c11,c12,c13,c21,c23,c31,c32.
    # For a matrix a, L_a(B)=tr(adj(a) B). As functional on B coords (lam,c): evaluate on basis matrices.
    Wbasis_mats=[]
    # A
    Wbasis_mats.append((1,0,0,0,1,0,0,0,0))
    # C basis: c11=E11, c12=E12, c13=E13, c21=E21, c23=E23, c31=E31, c32=E32
    coords=[(0,0),(0,1),(0,2),(1,0),(1,2),(2,0),(2,1)]
    for (r,c) in coords:
        m=[0]*9; m[3*r+c]=1; Wbasis_mats.append(tuple(m))
    # L_a coefs for a=Wmat[i]: since L_a(B)=sum_{p,q} adj(a)[p,q] B[q,p]
    # for each basis matrix B, compute dot
    Lcoefs=[]
    for i in range(NW):
        adj=Wadj[i]
        coef=[]
        for B in Wbasis_mats:
            s=0
            for p in range(3):
                for qq in range(3):
                    s += adj[3*p+qq]*B[3*qq+p]
            coef.append(s%q)
        Lcoefs.append(tuple(coef))
    # convert subspace (pivots, rows) to list of W element codes and basis W coords
    # rows are C-coord vectors (len7)
    def span_codes(rows):
        # V = span(A)+span(rows): basis coords in W: [A code = (1,0..)] plus (0,row)
        elems=[]
        for lam in range(q):
            for coefs in itertools.product(range(q), repeat=len(rows)):
                c=[0]*7
                for coef,row in zip(coefs,rows):
                    if coef:
                        for j in range(7):
                            c[j]=(c[j]+coef*row[j])%q
                # NOTE this spans A coefficient lam independent? V basis includes A so yes lam arbitrary, rows coefficients arbitrary.
                elems.append(lam*nC + encode_c(c))
        return elems

    # linear algebra over F_q helpers on vectors length 8
    def rref_rows(mat):
        mat=[list(r) for r in mat]
        m=len(mat); n=len(mat[0]) if m else 8
        piv=[]; r=0
        for c in range(n):
            # find pivot
            p=None
            for i in range(r,m):
                if mat[i][c]%q:
                    p=i; break
            if p is None: continue
            mat[r],mat[p]=mat[p],mat[r]
            inv=pow(mat[r][c],q-2,q) if q>2 else 1
            mat[r]=[(x*inv)%q for x in mat[r]]
            for i in range(m):
                if i!=r and mat[i][c]%q:
                    fac=mat[i][c]%q
                    mat[i]=[(mat[i][j]-fac*mat[r][j])%q for j in range(n)]
            piv.append(c); r+=1
            if r==m: break
        return mat[:r], piv

    def nullspace_basis(rows, n=8):
        rref,piv=rref_rows(rows)
        free=[c for c in range(n) if c not in piv]
        basis=[]
        for f in free:
            v=[0]*n; v[f]=1
            for i,p in enumerate(piv):
                v[p]=(-rref[i][f])%q
            basis.append(v)
        return basis

    def vec_to_Wcode(v):
        # v coords (lam,c0..c6)
        cidx=0
        for x in v[1:]: cidx=cidx*q+x
        return (v[0]%q)*nC + cidx

    def eval_L(index_a, Bcode):
        # L_{a}(B) using adj(a) matrix and B matrix
        adj=Wadj[index_a]; B=Wmat[Bcode]
        s=0
        for p in range(3):
            for qq in range(3):
                s += adj[3*p+qq]*B[3*qq+p]
        return s%q

    t0=time.time()
    maxes=[]
    dims_counter=Counter()
    for idx,(pivots,rows,d) in enumerate(res):
        # basis of V in W coords: A=(1,0,..0), plus (0,row_i)
        Vbasis=[[1]+[0]*7]
        for row in rows:
            Vbasis.append([0]+list(row))
        elems=span_codes(rows)
        # collect distinct L_a functionals for a in V
        rowsL=sorted(set(Lcoefs[a] for a in elems))
        Hbas=nullspace_basis(rowsL,8)
        h=len(Hbas)
        # check if any B in H outside V passes
        # span V in W coords for membership test: build span set maybe
        Vcodes=set(elems)
        # L_B(v)=0 for basis V: evaluate via L_{B}(v)? Careful L_B(a)=tr(adj(B) a). eval_L takes adj of B and matrix a.
        # so for Bcode, check eval_L(Bcode, v_code) ==0 for basis vectors v in V; compute v matrix code of basis vector.
        # basis vector W code:
        Vbasis_codes=[vec_to_Wcode(v) for v in Vbasis]
        ismax=True; witness=None
        # enumerate H elements
        for coefs in itertools.product(range(q), repeat=h):
            if all(c==0 for c in coefs): continue
            v=[0]*8
            for c,bv in zip(coefs,Hbas):
                if c:
                    for j in range(8): v[j]=(v[j]+c*bv[j])%q
            Bcode=vec_to_Wcode(v)
            if Bcode in Vcodes:
                continue
            # check singular and L_B(a)=0 for basis of V
            if not Wsing[Bcode]:
                continue
            ok=True
            for acode in Vbasis_codes:
                # L_B(a) = tr(adj(B) a)
                if eval_L(Bcode, acode)!=0:
                    ok=False; break
            if ok:
                ismax=False; witness=v; break
        if ismax:
            maxes.append((pivots,rows,d))
            dims_counter[d]+=1
    print("maximal singular subspaces containing A:", len(maxes), "dims:", dims_counter, "time", time.time()-t0)
    for i,(piv,rows,d) in enumerate(maxes):
        print(f"--- max {i}: dim {d}, pivots {piv}")
        for row in rows:
            c11,c12,c13,c21,c23,c31,c32=row
            M=[[c11%q,c12%q,c13%q],[c21%q,0,c23%q],[c31%q,c32%q,0]]
            print("   ", M)
        print("   A=diag(1,1,0)")
    with open(f'data/m3_q{q}_chart_max.pkl','wb') as f: pickle.dump({'q':q,'maxes':maxes},f)
    return maxes

if __name__=='__main__':
    q=int(sys.argv[1]) if len(sys.argv)>1 else 3
    analyze(q)
