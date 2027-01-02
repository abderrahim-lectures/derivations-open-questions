"""Generic exact F_p linear algebra and algebra invariants for arbitrary dimension n."""
from itertools import product
from exact_lin import rref, nullspace

def span_basis(vectors,dim,p):
    if not vectors: return []
    R,piv=rref(vectors,dim,p)
    return R

class AlgN:
    def __init__(self,p,n,T):
        self.p=p; self.n=n; self.T=T
    def mul(self,a,b):
        p=self.p; n=self.n; T=self.T
        out=[0]*n
        out[0]=(a[0]*b[0])%p
        for r in range(1,n):
            out[r]=(a[0]*b[r]+a[r]*b[0])%p
        for i in range(1,n):
            ai=a[i]
            if ai==0: continue
            for j in range(1,n):
                bj=b[j]
                if bj==0: continue
                c=(ai*bj)%p
                tij=T[(i,j)]
                for r in range(n):
                    out[r]=(out[r]+c*tij[r])%p
        return out
    def left_matrix(self,u):
        n=self.n
        e=[[1 if k==j else 0 for k in range(n)] for j in range(n)]
        cols=[self.mul(u,e[j]) for j in range(n)]
        return [[cols[j][r] for j in range(n)] for r in range(n)]
    def right_matrix(self,u):
        n=self.n
        e=[[1 if k==j else 0 for k in range(n)] for j in range(n)]
        cols=[self.mul(e[j],u) for j in range(n)]
        return [[cols[j][r] for j in range(n)] for r in range(n)]
    def dim_Z(self):
        p=self.p;n=self.n; vecs=[]
        # use nonzero u
        for u in product(range(p),repeat=n):
            if not any(u): continue
            M=self.left_matrix(u)
            for v in nullspace(M,n,p):
                vecs.append([(u[i]*v[j])%p for i in range(n) for j in range(n)])
        return len(span_basis(vecs,n*n,p))
    def dim_J(self):
        p=self.p;n=self.n; vecs=[]
        for u in product(range(p),repeat=n):
            if not any(u): continue
            ML=self.left_matrix(u); MR=self.right_matrix(u)
            for v in nullspace(ML+MR,n,p):
                vecs.append([(u[i]*v[j])%p for i in range(n) for j in range(n)])
        return len(span_basis(vecs,n*n,p))
    def dim_K(self):
        p=self.p;n=self.n
        rows=[]; e=[[1 if k==j else 0 for k in range(n)] for j in range(n)]
        prod=[[self.mul(e[i],e[j]) for j in range(n)] for i in range(n)]
        for r in range(n):
            rows.append([prod[i][j][r]%p for i in range(n) for j in range(n)])
        for r in range(n):
            rows.append([prod[j][i][r]%p for i in range(n) for j in range(n)])
        return len(nullspace(rows,n*n,p))
    def invariants(self):
        return self.dim_Z(),self.dim_J(),self.dim_K()
