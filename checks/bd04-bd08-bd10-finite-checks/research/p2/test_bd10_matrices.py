import sys, json
sys.path.insert(0,'research/p2')
from finite_lie_utils import *

def lie_derivation_space(B, p):
    """Return (sols, mult, bracket, to_coords) for basis B of square matrices over F_p."""
    n=len(B[0]); dim=len(B)
    entries_idx=[(a,b) for a in range(n) for b in range(n)]
    def to_coords(X):
        entries=[X[a][b] for a,b in entries_idx]
        cols=[[M[a][b] for a,b in entries_idx] for M in B]
        k=dim
        aug=[[cols[j][i]%p for j in range(k)]+[entries[i]%p] for i in range(len(entries))]
        rows=len(aug); rr=0
        for c in range(k):
            pr=None
            for i in range(rr,rows):
                if aug[i][c]%p: pr=i; break
            assert pr is not None, 'basis is not linearly independent'
            aug[rr],aug[pr]=aug[pr],aug[rr]
            inv=pow(aug[rr][c],p-2,p)
            aug[rr]=[(x*inv)%p for x in aug[rr]]
            for i in range(rows):
                if i!=rr and aug[i][c]%p:
                    f=aug[i][c]%p
                    aug[i]=[(aug[i][j]-f*aug[rr][j])%p for j in range(k+1)]
            rr+=1
        return [aug[i][k] for i in range(k)]
    mult=[[to_coords(mat_mul(B[i],B[j],p)) for j in range(dim)] for i in range(dim)]
    bracket=[[tuple((mult[i][j][t]-mult[j][i][t])%p for t in range(dim)) for j in range(dim)] for i in range(dim)]
    # Lie derivations: variables D[i*dim+j] = coeff of B_i in D(B_j)
    eqs=[]
    for a in range(dim):
        for b in range(dim):
            for t in range(dim):
                row=[0]*(dim*dim)
                for k in range(dim):
                    row[t*dim+k]=(row[t*dim+k]+bracket[a][b][k])%p
                for i in range(dim):
                    row[i*dim+a]=(row[i*dim+a]-bracket[i][b][t])%p
                for j in range(dim):
                    row[j*dim+b]=(row[j*dim+b]-bracket[a][j][t])%p
                eqs.append(row)
    sols=nullspace(eqs, dim*dim, p)
    # Derivations: D(xy)=D(x)y+xD(y)
    eqs2=[]
    for a in range(dim):
        for b in range(dim):
            prod=mult[a][b]
            for t in range(dim):
                row=[0]*(dim*dim)
                for k in range(dim):
                    row[t*dim+k]=(row[t*dim+k]+prod[k])%p
                for i in range(dim):
                    row[i*dim+a]=(row[i*dim+a]-mult[i][b][t])%p
                for j in range(dim):
                    row[j*dim+b]=(row[j*dim+b]-mult[a][j][t])%p
                eqs2.append(row)
    ders=nullspace(eqs2, dim*dim, p)
    # all matrices A in M_n give inner derivations ad_A; compute their coordinate maps
    # Build coordinate vector of ad_A on basis B_j
    def ad_coords(A):
        images=[]
        for j in range(dim):
            X=comm(A,B[j],p)
            images.append(to_coords(X)) # image of B_j = sum_i images[j][i] B_i
        # matrix D_{i,j} = images[j][i]
        return tuple(tuple(images[j][i] for j in range(dim)) for i in range(dim))
    inner=[]
    for A in B: # sum of ad_{basis} spans all inner
        inner.append(ad_coords(A))
    # central-linear maps tau(X)=l(X) I with l vanishing on commutators
    comm_rows=[]
    for i in range(dim):
        for j in range(dim):
            comm_rows.append(list(bracket[i][j]))
    ann=nullspace(comm_rows, dim, p)  # l in dual with l([x,y])=0
    Icoords=to_coords(eye(n))
    central=[]
    for l in ann:
        central.append(tuple(tuple(Icoords[i]*l[j]%p for j in range(dim)) for i in range(dim)))
    def flat(M):
        if isinstance(M[0], (list, tuple)):
            return [M[i][j] for i in range(dim) for j in range(dim)]
        return list(M)
    sv=[list(x) for x in sols]; dv=[list(x) for x in ders]
    r_lie=rank(sv,p)
    r_der=rank(dv,p)
    r_inner=rank([flat(x) for x in inner],p)
    r_cent=rank([flat(x) for x in central],p)
    r_sum=rank([flat(x) for x in inner+central],p)
    r_all=rank([flat(x) for x in inner+central]+sv,p)
    res=dict(n=n,p=p,dim=dim,dim_lie=r_lie,dim_der=r_der,dim_inner=r_inner,dim_central=r_cent,
             dim_inner_plus_central=r_sum,dim_all=r_all,
             all_lie_are_inner_plus_central=(r_sum==r_all),
             dir_equals_inner_plus_central=(r_sum==r_der),
             lie_equals_der_plus_central=(r_lie==r_der+r_cent))
    return res, sols, ders, inner, central, (mult,bracket,to_coords)

if __name__=='__main__':
    for n,p in [(2,2),(2,3),(3,2),(3,3)]:
        res, *_=lie_derivation_space(basis_mats(n,p),p)
        print(json.dumps(res,indent=None))
