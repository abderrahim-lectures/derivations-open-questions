#!/usr/bin/env python3
"""Exact verification of the 10 classes of maximal singular spaces in M_4
over algebraically closed fields.

Classes:
  C01, C12, C23, C34 : the four maximal compression spaces C(a,a+1)
  P12, P13, P12T, P13T : primitive rank-3 spaces (12),(13) of Eisenbud-Harris 1988
  D, DT : the non-primitive rank-3 space on page 151 of Eisenbud-Harris 1988, and transpose
All arithmetic over Z/Q is exact (no floating point, no randomisation).
"""
import itertools, json, sys
from fractions import Fraction

N=4
def E(i,j):
    return [[1 if (r==i and c==j) else 0 for c in range(N)] for r in range(N)]

def add(*Ms):
    R=[[0]*N for _ in range(N)]
    for M in Ms:
        for i in range(N):
            for j in range(N): R[i][j]+=M[i][j]
    return R

def scale(s,M):
    return [[s*M[i][j] for j in range(N)] for i in range(N)]

def transpose(M):
    return [[M[j][i] for j in range(N)] for i in range(N)]

def basis_C(a,b):
    # C(a,b) = {T : T(F^b) subset F^a}; zero block rows a..N-1, cols 0..b-1
    Bs=[]
    for i in range(N):
        for j in range(N):
            if not (i>=a and j<b):
                Bs.append(E(i,j))
    return Bs

def basis_P12():
    return [
        add(scale(-1,E(2,0)),scale(-1,E(3,1))),  # a
        add(scale(-1,E(2,2)),scale(-1,E(3,3))),  # b
        add(E(0,0),E(1,2)),                      # c
        add(E(0,1),E(1,3)),                      # d
    ]

def basis_P13():
    return [
        add(E(1,0),E(3,1)),                       # a
        add(scale(-1,E(0,0)),E(2,2),E(3,3)),      # b
        add(scale(-1,E(1,2)),E(3,0)),             # c
        add(scale(-1,E(0,1)),scale(-1,E(1,3)),scale(-1,E(2,0))), # d
    ]

def basis_D():
    return [
        scale(-1,E(3,0)),                         # a
        add(scale(-1,E(2,1)),scale(-1,E(3,2))),   # b
        add(E(1,1),scale(-1,E(3,3))),             # c
        add(E(0,0),E(1,2),E(2,3)),                # d
    ]

def basis_T():
    # 7-dimensional maximal singular space containing D and D+span(E21,E31)
    return [
        scale(-1,E(3,0)),                          # a
        add(scale(-1,E(2,1)),scale(-1,E(3,2))),    # b
        add(E(1,1),scale(-1,E(3,3))),              # c
        add(E(0,0),E(1,2),E(2,3)),                 # d
        add(E(1,2),E(2,3)),                        # s
        E(1,0),                                    # t2
        E(2,0),                                    # t3
    ]

def make_classes():
    C01=basis_C(0,1); C12=basis_C(1,2); C23=basis_C(2,3); C34=basis_C(3,4)
    P12=basis_P12(); P13=basis_P13(); P12T=[transpose(M) for M in P12]; P13T=[transpose(M) for M in P13]
    D=basis_D(); DT=[transpose(M) for M in D]
    T=basis_T(); TT=[transpose(M) for M in T]
    return {
        'C01':C01,'C12':C12,'C23':C23,'C34':C34,
        'P12':P12,'P13':P13,'P12T':P12T,'P13T':P13T,
        'T':T,'TT':TT,
    }, {'D':D,'DT':DT}

# ---------- sparse polynomial arithmetic in d variables (integer coefficients) ----------
def p_add(A,B):
    C=dict(A)
    for k,v in B.items():
        nv=C.get(k,0)+v
        if nv: C[k]=nv
        elif k in C: del C[k]
    return C

def p_scale(A,s):
    if s==0: return {}
    return {k:s*v for k,v in A.items() if s*v}

def p_mul(A,B):
    if not A or not B: return {}
    C={}
    for (ea,ca) in A.items():
        for (eb,cb) in B.items():
            e=tuple(ea[i]+eb[i] for i in range(len(ea)))
            C[e]=C.get(e,0)+ca*cb
    return {k:v for k,v in C.items() if v}

def poly_det_matrix(M,d):
    """M is 4x4 matrix of sparse polynomials in d variables"""
    # determinant by permutations
    res={}
    for perm in itertools.permutations(range(4)):
        # sign
        inv=0
        for i in range(4):
            for j in range(i+1,4):
                if perm[i]>perm[j]: inv+=1
        sign=-1 if inv%2 else 1
        term={(0,)*d:sign}
        for i in range(4):
            term=p_mul(term, M[i][perm[i]])
            if not term: break
        res=p_add(res,term)
    return res

def det_class_polynomial(Bs):
    d=len(Bs)
    one={(0,)*d:1}
    def lin(i,j):
        coeff={}
        for k,B in enumerate(Bs):
            if B[i][j]:
                e=[0]*d; e[k]=1
                coeff[tuple(e)]=B[i][j]
        return coeff
    M=[[lin(i,j) for j in range(4)] for i in range(4)]
    return poly_det_matrix(M,d)

# ---------- exact rational linear algebra ----------
def rank_rational(rows):
    """rows: list of lists of int/Fraction -> rank over Q"""
    if not rows: return 0
    A=[[Fraction(x) for x in row] for row in rows]
    nr=len(A); nc=len(A[0]); r=0
    for c in range(nc):
        p=None
        for i in range(r,nr):
            if A[i][c]!=0: p=i; break
        if p is None: continue
        A[r],A[p]=A[p],A[r]
        piv=A[r][c]
        for i in range(r+1,nr):
            if A[i][c]!=0:
                fac=A[i][c]/piv
                # only update from c onward
                Ai=A[i]; Ar=A[r]
                for j in range(c,nc):
                    Ai[j]-=fac*Ar[j]
        r+=1
        if r==nr: break
    return r

def rank_mod_p(rows,p):
    if not rows: return 0
    A=[[x%p for x in row] for row in rows]
    nr=len(A); nc=len(A[0]); r=0
    for c in range(nc):
        piv=None
        for i in range(r,nr):
            if A[i][c]%p: piv=i; break
        if piv is None: continue
        A[r],A[piv]=A[piv],A[r]
        inv=pow(A[r][c]%p,p-2,p)
        A[r]=[(x*inv)%p for x in A[r]]
        for i in range(r+1,nr):
            if A[i][c]%p:
                f=A[i][c]%p
                A[i]=[(A[i][j]-f*A[r][j])%p for j in range(nc)]
        r+=1
        if r==nr: break
    return r

def nullspace_rational(rows,ncols=None):
    """returns basis of {x: rows x =0} as list of Fraction vectors"""
    if not rows:
        # full space
        return [[Fraction(1 if i==j else 0) for j in range(ncols)] for i in range(ncols)]
    nr=len(rows); nc=len(rows[0]) if ncols is None else ncols
    A=[[Fraction(x) for x in row] for row in rows]
    r=0; pivcols=[]
    for c in range(nc):
        p=None
        for i in range(r,nr):
            if A[i][c]!=0: p=i;break
        if p is None: continue
        A[r],A[p]=A[p],A[r]
        piv=A[r][c]
        A[r]=[x/piv for x in A[r]]
        for i in range(nr):
            if i!=r and A[i][c]!=0:
                f=A[i][c]
                A[i]=[A[i][j]-f*A[r][j] for j in range(nc)]
        pivcols.append(c); r+=1
        if r==nr: break
    free=[c for c in range(nc) if c not in pivcols]
    basis=[]
    for f in free:
        v=[Fraction(0)]*(nc)
        v[f]=Fraction(1)
        for i,c in enumerate(pivcols):
            v[c]=-A[i][f]
        basis.append(v)
    return basis

def vec_mat(M):
    return [M[i][j] for i in range(4) for j in range(4)]

def adjugate(A):
    adj=[[0]*4 for _ in range(4)]
    for i in range(4):
        for j in range(4):
            # cofactor (j,i)
            minor=[[A[r][c] for c in range(4) if c!=i] for r in range(4) if r!=j]
            # det 3x3
            det = (minor[0][0]*(minor[1][1]*minor[2][2]-minor[1][2]*minor[2][1])
                  -minor[0][1]*(minor[1][0]*minor[2][2]-minor[1][2]*minor[2][0])
                  +minor[0][2]*(minor[1][0]*minor[2][1]-minor[1][1]*minor[2][0]))
            adj[i][j]=det if (i+j)%2==0 else -det
    return adj

def mat_rank_rational(M):
    return rank_rational([[Fraction(x) for x in row] for row in M])

def linear_combo(Bs, coeffs):
    return [[sum(coeffs[k]*Bs[k][i][j] for k in range(len(Bs))) for j in range(4)] for i in range(4)]

# ---------- Hilbert function invariants ----------
def monomials_degree(nvars,deg):
    if nvars==1:
        return [(deg,)]
    out=[]
    for a in range(deg+1):
        for rest in monomials_degree(nvars-1,deg-a):
            out.append((a,)+rest)
    return out

def poly_to_multiindex_terms(varnames):
    pass

def build_matrix_degree(Bs, deg, row_monoms, col_monoms):
    """Map from vector of 4 polys degree deg (basis col_monoms) to vector degree deg+1 (row_monoms).
       M(x)=sum_k x_k B_k. Returns matrix rows=4*len(row_monoms), cols=4*len(col_monoms)."""
    d=len(Bs)
    # index maps
    rowidx={m:i for i,m in enumerate(row_monoms)}
    colidx={m:i for i,m in enumerate(col_monoms)}
    nr=4*len(row_monoms); nc=4*len(col_monoms)
    A=[[0]*nc for _ in range(nr)]
    for col_c in range(4):  # component of input vector
        for j,m in enumerate(col_monoms):
            col=col_c*len(col_monoms)+j
            for row_r in range(4):
                for k in range(d):
                    val=Bs[k][row_r][col_c]
                    if val:
                        # multiply monomial m by x_k
                        newm=list(m); newm[k]+=1; newm=tuple(newm)
                        i=rowidx[newm]
                        A[row_r*len(row_monoms)+i][col]+=val
    return A

def hilbert_data(Bs, maxdeg=4):
    d=len(Bs)
    out={'ranks':{}, 'kernel_dims':{}, 'coker_dims':{}}
    for n in range(0,maxdeg+1):
        col_monoms=monomials_degree(d,n)
        row_monoms=monomials_degree(d,n+1)
        A=build_matrix_degree(Bs,n,row_monoms,col_monoms)
        r=rank_rational(A)
        # cross-check with an independent prime rank (must equal exact rank since exact >= mod)
        rp=rank_mod_p(A,1000003)
        assert r==rp, (n,r,rp)
        out['ranks'][n]=r
        out['kernel_dims'][n]=4*len(col_monoms)-r
        out['coker_dims'][n]=4*len(row_monoms)-r
    return out

# ---------- maximality certificate ----------
def find_tangent_certificate(Bs):
    """Find deterministic list of rank-3 elements A=sum c_k B_k whose tangent
       hyperplanes intersect in span(Bs). Verify exactly over Q."""
    d=len(Bs)
    vecB=[[Fraction(x) for x in vec_mat(B)] for B in Bs]
    # candidate coefficient vectors: basis vectors and small combinations
    cands=[]
    # all 0/1 vectors and some 0/1/-1, ordered by small support first
    for weight in range(1,d+1):
        for inds in itertools.combinations(range(d),weight):
            c=[0]*d
            for i in inds: c[i]=1
            cands.append(tuple(c))
    for weight in range(1,min(d,4)+1):
        for inds in itertools.combinations(range(d),weight):
            for signs in itertools.product([1,-1],repeat=weight):
                c=[0]*d
                for i,s in zip(inds,signs): c[i]=s
                cands.append(tuple(c))
    # dedupe
    seen=set(); order=[]
    for c in cands:
        if c not in seen:
            seen.add(c); order.append(c)
    rows=[]; chosen=[]
    # start with zero rows and add candidate tangent rows until nullspace dim d
    for c in order:
        A=linear_combo(Bs,c)
        if mat_rank_rational(A)==3:
            adj=adjugate(A)
            # L_A(B)=tr(adj(A) B) = sum_{i,j} adj[i][j] B[j][i]; vector B row-major B[j][i] index j*4+i
            row=[0]*16
            for i in range(4):
                for j in range(4):
                    row[j*4+i]=adj[i][j]
            # check linearly increases rank of rows
            oldrank=rank_rational(rows) if rows else 0
            newrank=rank_rational(rows+[row])
            if newrank>oldrank:
                rows.append(row); chosen.append(c)
                if 16-newrank == d:
                    break
    # Verify nullspace exactly equals span(Bs)
    ns=nullspace_rational(rows,16)
    assert len(ns)==d, (len(ns),d)
    # express Bs as columns in ns? Check each Bs in nullspace and rank d
    # Bs are in nullspace:
    for B in Bs:
        assert all(sum(rows[i][j]*Fraction(vec_mat(B)[j]) for j in range(16))==0 for i in range(len(rows)))
    # and Bs independent (should be)
    assert rank_rational([vec_mat(B) for B in Bs])==d
    return chosen, len(rows)


def tangent_rows_for_space(U):
    """Return independent tangent rows L_A(B)=tr(adj(A)B) from rank-3 elements
       A in small combinations of basis U, plus coefficient vectors chosen.
       Also return the nullspace basis of the tangent intersection."""
    d=len(U)
    cands=[]
    for weight in range(1,min(d,4)+1):
        for inds in itertools.combinations(range(d),weight):
            for signs in itertools.product([1,-1],repeat=weight):
                c=[0]*d
                for i,s in zip(inds,signs): c[i]=s
                cands.append(tuple(c))
    seen=set(); rows=[]; chosen=[]
    for c in cands:
        if c in seen: continue
        seen.add(c)
        A=linear_combo(U,c)
        if mat_rank_rational(A)==3:
            adj=adjugate(A)
            row=[0]*16
            for i in range(4):
                for j in range(4):
                    row[j*4+i]=adj[i][j]
            old=len(rows)
            nr=rank_rational(rows+[row]) if rows else 1
            if nr>old:
                rows.append(row); chosen.append(c)
    ns=nullspace_rational(rows,16)
    return rows, chosen, ns

def prove_V1_maximal(V, D):
    """Exact proof that V (=D+span(A)) is maximal singular:
       1. T(D)=intersection of tangent hyperplanes at explicit rank-3 elements of D has dim 7.
       2. Show T(D) = V + span(C2,C3) for explicit standard matrices C2,C3.
       3. For generic element X in V plus t(y2 C2 + y3 C3), determinant polynomial P
          has no nonzero scalar solution (y2,y3) making P identically zero in X,t.
    """
    rows, chosen, ns = tangent_rows_for_space(D)
    assert len(ns)==7, len(ns)
    # verify V subset T(D)
    Vvec=[[Fraction(x) for x in vec_mat(B)] for B in V]
    assert rank_rational(Vvec)==len(V)
    for v in Vvec:
        assert all(sum(rows[i][j]*v[j] for j in range(16))==0 for i in range(len(rows)))
    # find standard basis matrices E(i,j) giving complement to V in T(D)
    comp=[]
    cur_span=Vvec[:]
    for i in range(4):
        for j in range(4):
            M=E(i,j); mv=[Fraction(x) for x in vec_mat(M)]
            # check in T(D) (rows*vec=0)
            if all(sum(rows[r][c]*mv[c] for c in range(16))==0 for r in range(len(rows))):
                # check independent of cur_span
                if rank_rational(cur_span+[mv])>len(cur_span):
                    cur_span.append(mv); comp.append(M)
                    if len(cur_span)==7: break
        if len(cur_span)==7: break
    assert len(comp)==2 and len(cur_span)==7
    # Formula: determinant of general A in V plus t*(y2 C2 + y3 C3)
    d=len(V)
    # variables: x_0..x_{d-1}, t, y2, y3 ; degree 4 poly
    nvar=d+3
    def lin(i,j):
        c={}
        for k,Bk in enumerate(V):
            if Bk[i][j]:
                e=[0]*nvar; e[k]=1
                c[tuple(e)]=Bk[i][j]
        if comp[0][i][j]:
            e=[0]*nvar; e[d+1]=1
            c[tuple(e)]=c.get(tuple(e),0)+comp[0][i][j]
        if comp[1][i][j]:
            e=[0]*nvar; e[d+2]=1
            c[tuple(e)]=c.get(tuple(e),0)+comp[1][i][j]
        return c
    M=[[lin(i,j) for j in range(4)] for i in range(4)]
    P=poly_det_matrix(M,nvar)
    # split P by monomial exponents in (y2,y3) = last two variables
    groups={}
    for exp,coef in P.items():
        yexp=(exp[d+1],exp[d+2])
        xexp=exp[:d+1]  # x_0..x_{d-1}, t
        groups.setdefault(yexp,{})[xexp]=coef
    # check no constant y-term
    assert (0,0) not in groups, "P has nonzero y-independent term"
    # collect rows monomials in x,t and columns y-monomials
    ykeys=sorted(groups.keys())
    xmonos=sorted(set().union(*[set(g.keys()) for g in groups.values()]))
    C=[[groups[y].get(x,0) for y in ykeys] for x in xmonos]
    rk=rank_rational(C)
    assert rk==len(ykeys), (rk,len(ykeys),groups)
    # then C z_y =0 => all y-monomials evaluated zero; since (1,0),(0,1) present -> y2=y3=0
    return {'D_tangent_rank_rows':len(rows),'D_rank3_elements':[list(c) for c in chosen],
            'T_dim':len(ns),'complement_mats':comp,
            'det_poly_y_terms':sorted(ykeys),'det_poly_coeff_rank':rk}


def min_kernel_signature(Bs, max_search_deg=2):
    """Return (min_degree, kernel_dim, rref_basis_of_component_span) for the
       kernel of the matrix pencil M(x) of the space V (basis Bs).
       The component span is taken in the space of homogeneous polynomials of
       degree min_degree in 4 variables, represented as a canonical RREF over Q.
       Under left-right equivalence M -> P M Q, the kernel vector transforms by
       the constant invertible matrix Q^{-1}, so the component span is an exact
       invariant (when the minimal-degree kernel space is 1-dimensional; if it is
       higher-dimensional we record its dimension)."""
    d=len(Bs)
    for deg in range(max_search_deg+1):
        cm=monomials_degree(d,deg)
        rm=monomials_degree(d,deg+1)
        A=build_matrix_degree(Bs,deg,rm,cm)
        ns=nullspace_rational(A,4*len(cm))
        if ns:
            # component vectors: each basis vector v gives 4 polys
            polys=[]
            for v in ns:
                for comp in range(4):
                    poly=[v[comp*len(cm)+j] for j in range(len(cm))]
                    polys.append(poly)
            # row space over Q of polys in coefficient space len(cm)
            # canonical RREF
            M=[[Fraction(x) for x in p] for p in polys]
            r=0; piv=[]
            for c in range(len(cm)):
                p=None
                for i in range(r,len(M)):
                    if M[i][c]!=0: p=i;break
                if p is None: continue
                M[r],M[p]=M[p],M[r]
                pivv=M[r][c]
                M[r]=[x/pivv for x in M[r]]
                for i in range(len(M)):
                    if i!=r and M[i][c]!=0:
                        f=M[i][c]
                        M[i]=[M[i][j]-f*M[r][j] for j in range(len(cm))]
                r+=1
                if r==len(M): break
            basis=[tuple(M[i]) for i in range(r)]
            return (deg, len(ns), basis, len(cm))
    return None

def main():
    classes, nonmax = make_classes()
    report={}
    for name,Bs in classes.items():
        d=len(Bs)
        print(f"=== {name}: dim {d}")
        # 1. determinant polynomial identically zero
        P=det_class_polynomial(Bs)
        assert P=={}, f"{name} determinant not identically zero: {P}"
        print("  det polynomial identically zero: YES")
        # 2. generic rank 3: find a rank-3 element among 0/1 combos
        witness=None
        for weight in range(1,d+1):
            for inds in itertools.combinations(range(d),weight):
                c=[0]*d
                for i in inds: c[i]=1
                A=linear_combo(Bs,c)
                if mat_rank_rational(A)==3:
                    witness=(c, A); break
            if witness: break
        assert witness is not None
        print("  rank-3 witness coeffs:", witness[0])
        # 3. maximality certificate
        cert, nrows=find_tangent_certificate(Bs)
        print(f"  tangent certificate: {len(cert)} rank-3 elements, row rank {nrows}, nullity {16-nrows} = dim V")
        report[name]={'dim':d,'rank3_witness':witness[0],
                      'tangent_cert_coeffs':[list(c) for c in cert],
                      'tangent_row_rank':nrows}
        # 4. basic invariants
        vecs=[vec_mat(B) for B in Bs]
        print("  dim",d,"vec rank",rank_rational(vecs))
        # print explicit basis matrices (nonzero entries)
        desc=[]
        for B in Bs:
            nz=[(i,j,B[i][j]) for i in range(4) for j in range(4) if B[i][j]]
            desc.append(nz)
        print("  basis nonzero entries:",desc)
        report[name]['basis_nonzero_entries']=[[(int(i),int(j),int(v)) for (i,j,v) in desc] for desc in desc]
    # 5. Hilbert function invariants
    print("\n=== Hilbert kernels/cokernels (exact rational ranks, degree n) ===")
    for name,Bs in classes.items():
        maxdeg = 4 if len(Bs)<=4 else (2 if len(Bs)<=7 else 1)
        hd=hilbert_data(Bs,maxdeg=maxdeg)
        report[name]['hilbert']=hd
        print(name, "kernel", [hd['kernel_dims'][n] for n in range(maxdeg+1)],
                     "coker", [hd['coker_dims'][n] for n in range(maxdeg+1)])
    # 6. kernel-generator invariants of V and V^T; check all signatures distinct
    print("\n=== kernel minimal-generator invariants (V and V^T) ===")
    signatures={}
    for name,Bs in classes.items():
        sigV=min_kernel_signature(Bs, max_search_deg=2)
        sigVT=min_kernel_signature([transpose(M) for M in Bs], max_search_deg=2)
        # canonicalize bases to strings for JSON
        def ser(sig):
            if sig is None: return None
            deg,nsdim,basis,nmon=sig
            return {'min_degree':deg,'kernel_dim':nsdim,'nmon':nmon,
                    'rref_basis':[[str(x) for x in row] for row in basis]}
        report[name]['kernel_gen']=ser(sigV)
        report[name]['kernel_gen_transpose']=ser(sigVT)
        # signature for pairwise distinctness: dim, kernel hilbert 0..maxdeg, coker hilbert, kernel gen V and VT
        hd=report[name]['hilbert']
        nd=max(hd['kernel_dims'].keys())
        key=(report[name]['dim'],
             tuple(hd['kernel_dims'][n] for n in range(nd+1)),
             tuple(hd['coker_dims'][n] for n in range(nd+1)),
             None if sigV is None else (sigV[0],sigV[1],tuple(sigV[2])),
             None if sigVT is None else (sigVT[0],sigVT[1],tuple(sigVT[2])))
        signatures.setdefault(key,[]).append(name)
        print(name,"kernel min deg/dim",None if sigV is None else (sigV[0],sigV[1]),
              "VT min deg/dim",None if sigVT is None else (sigVT[0],sigVT[1]),
              "basis dim",None if sigV is None else len(sigV[2]),
              "VT basis dim",None if sigVT is None else len(sigVT[2]))
    dup=[v for v in signatures.values() if len(v)>1]
    print("signature groups with collisions:",dup)
    assert not dup, dup
    # 7. D and DT are non-maximal: verify D subset T and DT subset TT exactly
    def span_rank(vs): return rank_rational([[Fraction(x) for x in v] for v in vs])
    def vecs_of(Bs): return [vec_mat(B) for B in Bs]
    for dname,tname in [('D','T'),('DT','TT')]:
        Dv=vecs_of(nonmax[dname]); Tv=vecs_of(classes[tname])
        assert span_rank(Tv)==len(classes[tname])
        for v in Dv:
            assert span_rank(Tv+[v])==len(Tv), (dname,'not subset',tname)
        print(f"{dname} is contained in {tname} (dim {len(classes[tname])}); hence {dname} is NOT maximal singular")
    with open('data/n4_classes_report.json','w') as f:
        json.dump(report,f,indent=1)

if __name__=='__main__':
    main()
