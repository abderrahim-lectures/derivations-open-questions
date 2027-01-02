"""Independent exact linear algebra over F_p for BD-27 dim-4 census."""
from itertools import product

def inv_mod(a,p):
    a%=p
    if a==0: raise ZeroDivisionError
    for x in range(1,p):
        if (a*x)%p==1: return x
    raise ValueError

def rref(rows, ncols, p):
    rows=[list(r) for r in rows]
    pivots=[]
    r=0
    for c in range(ncols):
        # find pivot
        piv=None
        for i in range(r,len(rows)):
            if rows[i][c]%p:
                piv=i; break
        if piv is None: continue
        rows[r],rows[piv]=rows[piv],rows[r]
        iv=inv_mod(rows[r][c],p)
        rows[r]=[(v*iv)%p for v in rows[r]]
        for i in range(len(rows)):
            if i!=r and rows[i][c]%p:
                f=rows[i][c]%p
                rows[i]=[(rows[i][j]-f*rows[r][j])%p for j in range(ncols)]
        pivots.append(c)
        r+=1
        if r==len(rows): break
    return rows[:r], pivots

def nullspace(rows, ncols, p):
    """Basis of {x in F_p^ncols : rows*x=0}."""
    R,piv=rref(rows,ncols,p)
    pivset=set(piv)
    free=[c for c in range(ncols) if c not in pivset]
    basis=[]
    for f in free:
        x=[0]*ncols
        x[f]=1
        for i,c in enumerate(piv):
            # R[i] dot x = 0 => x[c] = -sum_{j>??} R[i][j] x[j]; since R normalized,
            # all pivot columns except c zero, and free columns entries used
            s=sum(R[i][j]*x[j] for j in range(ncols))%p
            x[c]=(-s)%p
        basis.append(x)
    # verify
    for x in basis:
        for row in rows:
            assert sum(a*b for a,b in zip(row,x))%p==0
    return basis

def span_basis(vectors, dim, p):
    """Return rref basis of span of vectors in F_p^dim."""
    if not vectors: return []
    R,piv=rref(vectors,dim,p)
    return R

class Algebra:
    def __init__(self,p,T):
        # T dict (i,j)->[4 coords], i,j in 1..3
        self.p=p
        self.n=4
        self.T=T
    def mul(self,a,b):
        p=self.p; T=self.T
        out=[0,0,0,0]
        out[0]=(a[0]*b[0])%p
        for r in range(1,4):
            out[r]=(a[0]*b[r]+a[r]*b[0])%p
        for i in range(1,4):
            if a[i]==0: continue
            for j in range(1,4):
                if b[j]==0: continue
                c=(a[i]*b[j])%p
                tij=T[(i,j)]
                for r in range(4):
                    out[r]=(out[r]+c*tij[r])%p
        return out
    def left_matrix(self,u):
        # columns j -> u*e_j
        n=self.n;p=self.p
        e=[[1 if k==j else 0 for k in range(n)] for j in range(n)]
        cols=[self.mul(u,e[j]) for j in range(n)]
        # rows r, cols j
        return [[cols[j][r] for j in range(n)] for r in range(n)]
    def right_matrix(self,u):
        # columns j -> e_j*u
        n=self.n;p=self.p
        e=[[1 if k==j else 0 for k in range(n)] for j in range(n)]
        cols=[self.mul(e[j],u) for j in range(n)]
        return [[cols[j][r] for j in range(n)] for r in range(n)]

    def dim_Z(self):
        p=self.p;n=self.n
        vecs=[]
        for u in product(range(p),repeat=n):
            if not any(u): continue
            M=self.left_matrix(u)
            ker=nullspace(M,n,p)
            for v in ker:
                vecs.append([ (u[i]*v[j])%p for i in range(n) for j in range(n)])
        return len(span_basis(vecs,n*n,p))

    def dim_J(self):
        p=self.p;n=self.n
        vecs=[]
        for u in product(range(p),repeat=n):
            if not any(u): continue
            ML=self.left_matrix(u)
            MR=self.right_matrix(u)
            ker=nullspace(ML+MR,n,p)
            for v in ker:
                vecs.append([ (u[i]*v[j])%p for i in range(n) for j in range(n)])
        return len(span_basis(vecs,n*n,p))

    def dim_K(self):
        p=self.p;n=self.n
        # unknowns w_{ij}; mu(w)=sum w_ij e_i e_j =0 and mu^op(w)=sum w_ij e_j e_i=0
        # Actually mu^op(x⊗y)= yx, so coeff w_ij contributes e_j e_i.
        rows=[]
        e=[[1 if k==j else 0 for k in range(n)] for j in range(n)]
        # precompute products e_i*e_j and e_j*e_i
        prodL=[[self.mul(e[i],e[j]) for j in range(n)] for i in range(n)]
        for r in range(n):
            rowL=[prodL[i][j][r]%p for i in range(n) for j in range(n)]
            rows.append(rowL)
        for r in range(n):
            rowR=[prodL[j][i][r]%p for i in range(n) for j in range(n)]
            rows.append(rowR)
        ker=nullspace(rows,n*n,p)
        return len(ker)

    def invariants(self):
        dZ=self.dim_Z(); dJ=self.dim_J(); dK=self.dim_K()
        return dZ,dJ,dK

def parse_table(line,p):
    toks=line.split()
    assert len(toks)==9
    T={}
    idx=0
    for i in range(1,4):
        for j in range(1,4):
            s=toks[idx]; idx+=1
            assert len(s)==4
            T[(i,j)]=[int(ch)%p for ch in s]
    return T
