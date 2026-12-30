"""Exact finite-field finite-dimensional unital algebra toolkit (pure Python)."""
from itertools import product

class Space:
    """A subspace of F_p^d, stored in RREF basis."""
    __slots__ = ('p','d','rows','pivots')
    def __init__(self, p, d, rows=None):
        self.p=p; self.d=d
        self.rows=[]; self.pivots=[]
        if rows:
            self._set(rows)
    def _set(self, rows):
        p=self.p; d=self.d
        basis=[]; pivlist=[]
        def insert(v):
            v=[x%p for x in v]
            for b,piv in zip(basis,pivlist):
                if v[piv]:
                    c=v[piv]
                    v=[(a-c*bb)%p for a,bb in zip(v,b)]
            piv=None
            for i,x in enumerate(v):
                if x%p:
                    piv=i; break
            if piv is None: return
            inv=pow(v[piv],p-2,p)
            v=[(x*inv)%p for x in v]
            # eliminate pivot from existing
            for i,b in enumerate(basis):
                if b[piv]:
                    c=b[piv]
                    basis[i]=[(a-c*x)%p for a,x in zip(b,v)]
            # insert sorted by pivot
            basis.append(v); pivlist.append(piv)
            order=sorted(range(len(pivlist)), key=lambda k:pivlist[k])
            basis[:]=[basis[k] for k in order]
            pivlist[:]=[pivlist[k] for k in order]
        for r in rows:
            insert(r)
        self.rows=basis; self.pivots=pivlist
        return self
    def dim(self): return len(self.rows)
    def contains(self, v):
        p=self.p; d=self.d
        v=[x%p for x in v]
        for b,piv in zip(self.rows,self.pivots):
            if v[piv]:
                c=v[piv]
                v=[(a-c*bb)%p for a,bb in zip(v,b)]
        return all(x==0 for x in v)
    def add(self, v):
        if self.contains(v): return False
        self._set(self.rows+[v]); return True
    def coords(self, v):
        """Return coefficient vector expressing v in basis (assumes contains)."""
        p=self.p
        v=[x%p for x in v]
        coeff=[0]*len(self.rows)
        for idx,(b,piv) in enumerate(zip(self.rows,self.pivots)):
            c=v[piv]%p
            if c:
                coeff[idx]=c
                v=[(a-c*bb)%p for a,bb in zip(v,b)]
        assert all(x==0 for x in v), "not in space"
        return coeff
    def basis_vectors(self): return [tuple(b) for b in self.rows]
    def __repr__(self): return f"Space(dim={self.dim()}, piv={self.pivots})"

def nullspace(rows, n, p):
    """Kernel basis of matrix (list of rows length n) over F_p."""
    rows=[[x%p for x in r] for r in rows]
    m=len(rows)
    piv_cols=[]
    r=0
    for c in range(n):
        piv=None
        for i in range(r,m):
            if rows[i][c]%p:
                piv=i; break
        if piv is None: continue
        rows[r],rows[piv]=rows[piv],rows[r]
        inv=pow(rows[r][c],p-2,p)
        rows[r]=[(x*inv)%p for x in rows[r]]
        for i in range(m):
            if i!=r and rows[i][c]%p:
                f=rows[i][c]
                rows[i]=[(a-f*b)%p for a,b in zip(rows[i],rows[r])]
        piv_cols.append(c); r+=1
        if r==m: break
    free=[c for c in range(n) if c not in piv_cols]
    basis=[]
    for f in free:
        v=[0]*n; v[f]=1
        for i,c in enumerate(piv_cols):
            v[c]=(-rows[i][f])%p
        basis.append(v)
    return basis, piv_cols

class Algebra:
    def __init__(self, p, d, mult, names=None, unit=None):
        """mult[i][j][k]: coefficient of basis k in b_i*b_j. unit defaults to e_0."""
        self.p=p; self.d=d; self.mult=mult
        self.names=names or [f"b{i}" for i in range(d)]
        if unit is None:
            unit=tuple(1 if i==0 else 0 for i in range(d))
        self._unit=tuple(x%p for x in unit)
    def mul(self,x,y):
        p=self.p; d=self.d; res=[0]*d
        nz=[[(i,xi) for i,xi in enumerate(x) if xi%p] for _ in [0]]
        # generic loops
        for i,xi in enumerate(x):
            if xi%p==0: continue
            for j,yj in enumerate(y):
                if yj%p==0: continue
                c=(xi*yj)%p
                mij=self.mult[i][j]
                for k in range(d):
                    if mij[k]:
                        res[k]=(res[k]+c*mij[k])%p
        return tuple(res)
    def add(self,x,y): p=self.p; return tuple((a+b)%p for a,b in zip(x,y))
    def sub(self,x,y): p=self.p; return tuple((a-b)%p for a,b in zip(x,y))
    def scale(self,c,x): p=self.p; return tuple((c*a)%p for a in x)
    def comm(self,x,y): return self.sub(self.mul(x,y), self.mul(y,x))
    def unit(self): return self._unit
    def e(self,i):
        v=[0]*self.d; v[i]=1; return tuple(v)
    def rand_elem(self,coords): 
        v=[0]*self.d
        for i,c in enumerate(coords): v[i]=c%self.p
        return tuple(v)

def make_peirce(A,e):
    """Return bases/dims for eAe,eAf,fAe,fAf and helper: component of x."""
    p=A.p; d=A.d
    one=A.unit(); f=A.sub(one,e)
    def proj(x):
        exe=A.mul(A.mul(e,x),e)
        exf=A.mul(A.mul(e,x),f)
        fxe=A.mul(A.mul(f,x),e)
        fxf=A.mul(A.mul(f,x),f)
        return exe,exf,fxe,fxf
    comps=[Space(p,d) for _ in range(4)]
    for i in range(d):
        exe,exf,fxe,fxf=proj(A.e(i))
        for S,v in zip(comps,(exe,exf,fxe,fxf)): S.add(v)
    return comps, proj

def product_space(A, S, T, mul_space=None):
    """Span of s*t for s in basis(S), t in basis(T)."""
    p=A.p; d=A.d
    out=Space(p,d)
    for x in S.basis_vectors():
        for y in T.basis_vectors():
            out.add(A.mul(x,y))
    return out

def subalgebra_generated(A, gens, initial=None):
    """F_p-subalgebra generated by vectors gens (closure under products, includes F scalars?)."""
    p=A.p; d=A.d
    S=Space(p,d)
    S.add(A.unit())
    for g in gens: S.add(g)
    changed=True
    while changed:
        changed=False
        bas=S.basis_vectors()
        for x in bas:
            for y in bas:
                if S.add(A.mul(x,y)): changed=True
    return S

def idempotents_in_space(A,S):
    """Enumerate all idempotents lying in subspace S; small dim only."""
    p=A.p; d=A.d
    bas=S.basis_vectors()
    k=len(bas)
    out=[]
    for coeffs in product(range(p), repeat=k):
        if not any(coeffs): continue
        v=[0]*d
        for c,b in zip(coeffs,bas):
            if c:
                for i in range(d): v[i]=(v[i]+c*b[i])%p
        v=tuple(v)
        if A.mul(v,v)==v: out.append(v)
    return out

def R_subalgebra(A, C):
    """R(C): subalgebra generated by all idempotents and commutators of the algebra
    represented by subspace C of ambient A. Assumes C is a subalgebra with precomputed basis;
    we restrict multiplication. Enumerates idempotents if small."""
    p=A.p; d=A.d
    bas=C.basis_vectors()
    k=len(bas)
    # commutators
    gens=[]
    for i in range(k):
        for j in range(i+1,k):
            c=A.comm(bas[i],bas[j])
            if any(c): gens.append(c)
    # idempotents: enumerate
    # basis vectors are tuples in ambient coordinates
    if p**k <= 300000:
        for coeffs in product(range(p), repeat=k):
            if not any(coeffs): continue
            v=[0]*d
            for cc,b in zip(coeffs,bas):
                if cc:
                    for t in range(d): v[t]=(v[t]+cc*b[t])%p
            v=tuple(v)
            if A.mul(v,v)==v:
                gens.append(v)
    else:
        raise RuntimeError("enumeration too large for R(C)")
    # subalgebra closure (unit may or may not be in C; idempotents include 1_C if unital)
    S=Space(p,d)
    for g in gens: S.add(g)
    # also include product closure; R(C) as R-subalgebra generated by set: does it contain unit? C unital e_C is idempotent, yes in gens. But include unit of ambient? No, unit of C = e or f; in C basis. Fine.
    changed=True
    while changed:
        changed=False
        bv=S.basis_vectors()
        for x in bv:
            for y in bv:
                if S.add(A.mul(x,y)): changed=True
    return S

def center_of(A, S=None):
    """Centre of algebra A, or of subalgebra with ambient subspace S (elements in S commuting with all S)."""
    p=A.p; d=A.d
    if S is None:
        S=Space(p,d)
        for i in range(d): S.add(A.e(i))
    bas=S.basis_vectors()
    k=len(bas)
    # unknown x = sum c_i bas_i, require [x,bas_j]=0
    rows=[]
    for j in range(k):
        # [sum c_i bas_i, bas_j] = sum c_i comm(bas_i,bas_j)
        M=[A.comm(bas[i],bas[j]) for i in range(k)]
        for t in range(d):
            rows.append([M[i][t] for i in range(k)])
    ker,_=nullspace(rows,k,p)
    Z=Space(p,d)
    for c in ker:
        v=[0]*d
        for cc,b in zip(c,bas):
            if cc:
                for t in range(d): v[t]=(v[t]+cc*b[t])%p
        Z.add(v)
    return Z

def condition_2(A, comps):
    """comps=[Acomp,M,N,Bcomp] subspaces. Check (2):
    for a in Acomp: aM=0 and Na=0 => a=0;
    for b in Bcomp: Mb=0 and bN=0 => b=0."""
    p=A.p; d=A.d
    Acomp,M,N,Bcomp=comps
    def faithful(C, pairs):
        # pairs: list of (side, fixed) with side 'L' meaning x*fixed, 'R' meaning fixed*x
        basC=C.basis_vectors(); k=len(basC); rows=[]
        for side,fixed in pairs:
            for t in range(d):
                if side=='L':
                    rows.append([A.mul(basC[i],fixed)[t] for i in range(k)])
                else:
                    rows.append([A.mul(fixed,basC[i])[t] for i in range(k)])
        ker,_=nullspace(rows,k,p)
        return len(ker)==0
    pairsA=[('L',m) for m in M.basis_vectors()]+[('R',n) for n in N.basis_vectors()]
    pairsB=[('R',m) for m in M.basis_vectors()]+[('L',n) for n in N.basis_vectors()]
    return faithful(Acomp,pairsA) and faithful(Bcomp,pairsB)

def derivations(A, kind='der', comps=None):
    """Space of derivations / jordan / lie / lietriple as subspace of d^2 (matrices).
    kind in {'der','jordan','lie','lietrip'}"""
    p=A.p; d=A.d
    # variables c[i][j]: image of basis i has coefficient c[i][j] b_j -> flat index i*d+j
    n=d*d
    rows=[]
    def var(i,j): return i*d+j
    bas=[A.e(i) for i in range(d)]
    if kind=='der':
        for a in range(d):
            for b in range(d):
                ab=A.mul(bas[a],bas[b])
                lhs=[ab[t] for t in range(d)]  # coeffs of delta(a b)
                # delta(ab) = sum_t ab[t] delta(b_t) = sum_t ab[t] sum_j c[t][j] b_j
                for j in range(d):
                    row=[0]*n
                    # delta(ab)_j = sum_t ab[t] c[t][j]
                    for t in range(d):
                        if ab[t]: row[var(t,j)]=(row[var(t,j)]+ab[t])%p
                    # RHS: delta(a) b + a delta(b)
                    # (delta(a) b)_j = sum_t c[a][t] coeff_j(b_t b) = sum_t c[a][t] mult[t][b][j]
                    for t in range(d):
                        if A.mult[t][b][j]: row[var(a,t)]=(row[var(a,t)]-A.mult[t][b][j])%p
                    for t in range(d):
                        if A.mult[a][t][j]: row[var(b,t)]=(row[var(b,t)]-A.mult[a][t][j])%p
                    rows.append(row)
    elif kind=='jordan':
        # delta(a b + b a) = delta(a)b + a delta(b) + delta(b)a + b delta(a)
        for a in range(d):
            for b in range(a,d):
                ab=A.add(A.mul(bas[a],bas[b]),A.mul(bas[b],bas[a]))
                for j in range(d):
                    row=[0]*n
                    for t in range(d):
                        if ab[t]: row[var(t,j)]=(row[var(t,j)]+ab[t])%p
                    # delta(a)b + a delta(b) + delta(b)a + b delta(a)
                    terms=[(a,b,A.mul(bas[t],bas[b])[j]) for t in range(d)] # delta(a)_t * (b_t b)_j
                    # implement generically
                    # delta(a) b: sum_t c[a][t] * (bas_t*bas_b)_j
                    for t in range(d):
                        row[var(a,t)]=(row[var(a,t)]-A.mult[t][b][j])%p
                    # a delta(b): sum_t c[b][t] * (bas_a*bas_t)_j
                    for t in range(d):
                        row[var(b,t)]=(row[var(b,t)]-A.mult[a][t][j])%p
                    # delta(b) a
                    for t in range(d):
                        row[var(b,t)]=(row[var(b,t)]-A.mult[t][a][j])%p
                    # b delta(a)
                    for t in range(d):
                        row[var(a,t)]=(row[var(a,t)]-A.mult[b][t][j])%p
                    rows.append(row)
    elif kind=='lie':
        for a in range(d):
            for b in range(d):
                c=A.comm(bas[a],bas[b])
                for j in range(d):
                    row=[0]*n
                    for t in range(d):
                        if c[t]: row[var(t,j)]=(row[var(t,j)]+c[t])%p
                    # [delta(a),b] + [a,delta(b)]
                    # delta(a) b - b delta(a)
                    for t in range(d):
                        row[var(a,t)]=(row[var(a,t)]-A.mult[t][b][j]+A.mult[b][t][j])%p
                    for t in range(d):
                        row[var(b,t)]=(row[var(b,t)]-A.mult[a][t][j]+A.mult[t][a][j])%p
                    rows.append(row)
    elif kind=='lietrip':
        # delta([[x,y],z]) = [[d(x),y],z]+[[x,d(y)],z]+[[x,y],d(z)]
        # [[x,y],z] = [x,y]z - z[x,y]
        for a in range(d):
            for b in range(d):
                ab=A.comm(bas[a],bas[b])
                for cidx in range(d):
                    tri=A.comm(ab,bas[cidx])
                    for j in range(d):
                        row=[0]*n
                        for t in range(d):
                            if tri[t]: row[var(t,j)]=(row[var(t,j)]+tri[t])%p
                        # term [[d(a),b],c] = (d(a)b-bd(a))c - c(d(a)b-bd(a))
                        # linear in d(a): sum_t c[a][t] * coeff
                        # precompute for each t: [[bas_t,b],c]
                        for t in range(d):
                            coef=0
                            # [[e_t, b], c] = [comm(t,b), c]
                            cb=A.comm(A.e(t),bas[b])
                            cb=A.comm(cb,bas[cidx])
                            if cb[j]: row[var(a,t)]=(row[var(a,t)]-cb[j])%p
                        for t in range(d):
                            cb=A.comm(A.comm(bas[a],A.e(t)),bas[cidx])
                            if cb[j]: row[var(b,t)]=(row[var(b,t)]-cb[j])%p
                        for t in range(d):
                            cb=A.comm(A.comm(bas[a],bas[b]),A.e(t))
                            if cb[j]: row[var(cidx,t)]=(row[var(cidx,t)]-cb[j])%p
                        rows.append(row)
    else:
        raise ValueError(kind)
    ker,piv=nullspace(rows,n,p)
    # convert each kernel vector to matrix (list of tuples rows)
    mats=[]
    for v in ker:
        M=[tuple(v[i*d:(i+1)*d]) for i in range(d)]
        mats.append(M)
    return mats

def mat_apply(mat, x):
    """mat is list of d tuples (row i = image of basis i); apply to vector x."""
    d=len(mat); p=None
    # detect p outside: caller passes p; do componentwise
    # Actually implement with p parameter
    raise NotImplementedError

def apply_mat(mat,x,p):
    d=len(mat); res=[0]*d
    for i,ci in enumerate(x):
        if ci%p==0: continue
        row=mat[i]
        for j in range(d):
            if row[j]: res[j]=(res[j]+ci*row[j])%p
    return tuple(res)

def mat_to_vec(mat,d):
    return tuple(mat[i][j] for i in range(d) for j in range(d))

def mat_space(A, mats):
    """Return Space in d^2 coordinates of span of matrices (list of list rows)."""
    p=A.p; d=A.d
    S=Space(p,d*d)
    for M in mats:
        S.add([M[i][j] for i in range(d) for j in range(d)])
    return S

def central_maps(A, Kspace, Zspace):
    """Space of linear maps gamma: A -> Z(A) vanishing on Kspace, as matrices (d x d).
    Variables c[i][j]: gamma(b_i) coeff j; require gamma(b_i) in Z (rows for orthogonal? membership)
    and gamma(k)=0 for k in basis(Kspace)."""
    p=A.p; d=A.d
    n=d*d
    rows=[]
    Zbas=Zspace.basis_vectors()
    z=len(Zbas)
    # gamma(b_i) in Z: express via basis of Z? Use dual constraints: find linear functionals vanishing on Z.
    # Compute constraints from ambient coordinate expression: gamma(b_i)=sum_j c[i][j] b_j must lie in Z.
    # Get basis of annihilator of Z via nullspace of matrix with rows Zbas (vectors in F^d): dual = kernel of Zbas matrix? 
    # v in Z iff all w in Z^\perp satisfy w.v=0. Z^\perp = nullspace(Zbas, d)
    ann,_=nullspace(Zbas,d,p)
    for i in range(d):
        for w in ann:
            row=[0]*n
            for j in range(d):
                if w[j]: row[i*d+j]=w[j]%p
            rows.append(row)
    # vanish on K
    for kb in Kspace.basis_vectors():
        for j in range(d):
            row=[0]*n
            for i in range(d):
                if kb[i]: row[i*d+j]=kb[i]%p
            rows.append(row)
    ker,_=nullspace(rows,n,p)
    mats=[]
    for v in ker:
        mats.append([tuple(v[i*d:(i+1)*d]) for i in range(d)])
    return mats

def comm_subspace(A):
    p=A.p; d=A.d
    S=Space(p,d)
    bas=[A.e(i) for i in range(d)]
    for i in range(d):
        for j in range(i+1,d):
            S.add(A.comm(bas[i],bas[j]))
    return S

def second_comm_subspace(A,A1=None):
    p=A.p; d=A.d
    C1=comm_subspace(A)
    S=Space(p,d)
    for x in C1.basis_vectors():
        for i in range(d):
            S.add(A.comm(x,A.e(i)))
    return S
