import sys, itertools, json, math
sys.path.insert(0,'research/p2')
from finite_lie_utils import *
from enumerate_subrings import subring_test, all_span

def algebra_from_basis(B, n, p):
    """B: list of n x n matrix tuples representing an F_p-basis of a subalgebra of M_n(F_p).
    Returns multiplication table and coordinate helper."""
    dim=len(B)
    entries_idx=[(a,b) for a in range(n) for b in range(n)]
    def to_coords(X):
        entries=[X[a][b] for a,b in entries_idx]
        cols=[[M[a][b] for a,b in entries_idx] for M in B]
        k=dim
        if k==0: return []
        aug=[[cols[j][i]%p for j in range(k)]+[entries[i]%p] for i in range(len(entries))]
        rows=len(aug); rr=0
        pivcols=[]
        for c in range(k):
            pr=None
            for i in range(rr,rows):
                if aug[i][c]%p: pr=i; break
            if pr is None: raise ValueError('not independent')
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
    return mult,bracket,to_coords

def lie_derivations_of_basis(B,n,p):
    dim=len(B)
    mult,bracket,to_coords=algebra_from_basis(B,n,p)
    if dim==0:
        return dict(dim=0,dim_lie=0,dim_der=0,dim_center=0,dim_comm=0,dim_central_maps=0,dim_sum=0,all_lie_sum=True)
    # Lie derivations
    eqs=[]
    for a in range(dim):
        for b in range(dim):
            for t in range(dim):
                row=[0]*(dim*dim)
                for k in range(dim): row[t*dim+k]=(row[t*dim+k]+bracket[a][b][k])%p
                for i in range(dim): row[i*dim+a]=(row[i*dim+a]-bracket[i][b][t])%p
                for j in range(dim): row[j*dim+b]=(row[j*dim+b]-bracket[a][j][t])%p
                eqs.append(row)
    sols=nullspace(eqs, dim*dim,p)
    # derivations
    eqs2=[]
    for a in range(dim):
        for b in range(dim):
            prod=mult[a][b]
            for t in range(dim):
                row=[0]*(dim*dim)
                for k in range(dim): row[t*dim+k]=(row[t*dim+k]+prod[k])%p
                for i in range(dim): row[i*dim+a]=(row[i*dim+a]-mult[i][b][t])%p
                for j in range(dim): row[j*dim+b]=(row[j*dim+b]-mult[a][j][t])%p
                eqs2.append(row)
    ders=nullspace(eqs2, dim*dim,p)
    # center: z in R with bracket[z][b]=0 for all basis b
    # z coords vector length dim: equations sum_i z_i bracket[i][b][t]=0
    ceqs=[]
    for b in range(dim):
        for t in range(dim):
            row=[bracket[i][b][t] for i in range(dim)]
            ceqs.append(row)
    Z=nullspace(ceqs, dim, p)
    # commutator subspace basis: vectors bracket[a][b]
    comm_vecs=[]
    for a in range(dim):
        for b in range(dim):
            comm_vecs.append(list(bracket[a][b]))
    r_comm=rank(comm_vecs,p)
    # annihilator of commutators: l in R^* with l([a,b])=0
    ann=nullspace(comm_vecs, dim, p)
    # central maps basis: tau(x)= l(x) z, l in ann dual functionals? Wait: l in nullspace of commutator vectors means l·[x,y]=0 for all; yes functionals.
    # Need all maps tau: R->Z; basis parameterized by (l ∈ ann of [R,R], z ∈ Z): tau(x) = l(x) z.
    central_mats=[]
    for l in ann:
        for z in Z:
            # map matrix D_{i,j} = coeff of e_i in tau(e_j) = z_i * l_j
            central_mats.append(tuple(tuple(z[i]*l[j]%p for j in range(dim)) for i in range(dim)))
    def flat(M):
        if dim==0: return []
        if isinstance(M[0], (list,tuple)): return [M[i][j] for i in range(dim) for j in range(dim)]
        return list(M)
    sv=[list(x) for x in sols]
    r_lie=rank(sv,p); r_der=rank([list(x) for x in ders],p)
    r_cen=rank([flat(x) for x in central_mats],p)
    dv=[list(x) for x in ders]; cv=[flat(x) for x in central_mats]
    r_der_cen=rank(dv+cv,p)
    r_all=rank(dv+cv+sv,p)
    return dict(dim=dim,dim_lie=r_lie,dim_der=r_der,dim_center=len(Z),dim_comm=r_comm,
                dim_central_maps=r_cen,dim_sum=r_der_cen,dim_der_plus_central=r_der_cen,
                all_lie_der_plus_central=(r_der_cen==r_all),
                center=Z, ann=ann, sols=sv, ders=[list(x) for x in ders], central=[flat(x) for x in central_mats],
                mult=mult, bracket=bracket)

def test_subrings(n,p,verbose=False):
    S=subring_test(n,p)
    out=[]
    for B in S:
        dim=len(B)
        elts=all_span(B,p) if dim>0 else [tuple([0]*(n*n))]
        mats=[tuple(tuple(v[i*n+j] for j in range(n)) for i in range(n)) for v in elts]
        # identity
        v1=tuple(eye(n)[i][j] for i in range(n) for j in range(n))
        has_id = (v1 in elts)
        # commutative? bracket all zero
        Bmats=[tuple(tuple(v[i*n+j] for j in range(n)) for i in range(n)) for v in B]
        stats=lie_derivations_of_basis(Bmats,n,p) if dim>0 else dict(dim=0,dim_lie=0,dim_der=0,dim_center=0,dim_comm=0,dim_central_maps=0,dim_sum=0,dim_der_plus_central=0,all_lie_der_plus_central=True)
        # prime test: brute over nonzero elements maybe |R|<=81 for p=3; p=2 <=16
        # work in coordinate vectors of length dim? Easier use matrix elts; but coordinate vectors available all_span(B,p)
        # For finite ring additive group, aRb=0 for nonzero a,b iff basis? bilinear in a,b not (not bilinear over F_p? multiplication bilinear over F_p yes! aRb=0 is trilinear in a,r,b over F_p; a,b vary in vector space. Need check existence nonzero a,b with all basis r: a*B_l*b=0; quadratic in (a,b)? For fixed b linear in a, so can check each b nonzero whether linear map a↦(a B_l b)_l has nontrivial kernel.)
        prime=True; wit=None
        if dim>0:
            coords=all_span([tuple(1 if i==j else 0 for j in range(dim)) for i in range(dim)],p) # all coord tuples length dim
            # precompute product cube? use mult
            def mul_vec(u,v):
                # u,v coord len dim -> coord
                out=[0]*dim
                for i in range(dim):
                    if u[i]:
                        for j in range(dim):
                            if v[j]:
                                m=stats['mult'][i][j]
                                for t in range(dim): out[t]=(out[t]+u[i]*v[j]*m[t])%p
                return tuple(out)
            # More efficient prime test: for each nonzero b, build dim*dim x dim matrix for a: for each r basis, (a*r*b)=0 linear in a.
            for b in coords:
                if all(x==0 for x in b): continue
                eqs=[]
                # For each basis r and each output coordinate t, impose (a*r*b)_t=0, linear in a.
                for ri in range(dim):
                    e=[0]*dim; e[ri]=1
                    rb=mul_vec(e,b)
                    # compute e_i*rb for all i
                    cols=[]
                    for i in range(dim):
                        ei=[0]*dim; ei[i]=1
                        cols.append(mul_vec(ei,rb))
                    for t in range(dim):
                        row=[cols[i][t] for i in range(dim)]
                        eqs.append(row)
                ns=nullspace(eqs,dim,p)
                if ns:
                    a=ns[0]
                    if any(x!=0 for x in a):
                        prime=False; wit=(tuple(a),tuple(b)); break
        out.append(dict(basis=Bmats,dim=dim,has_id=has_id,prime=prime,center_dim=stats['dim_center'],
                        dim_lie=stats['dim_lie'],dim_der=stats['dim_der'],
                        dim_central_maps=stats['dim_central_maps'],
                        dim_sum=stats.get('dim_sum',0),
                        lie_in_der_plus_central=stats.get('all_lie_der_plus_central',True),
                        dim_der_plus_central=stats.get('dim_der_plus_central',0),
                        commutative=(stats.get('dim_comm',0)==0)))
    return out

if __name__=='__main__':
    for p in [2,3]:
        out=test_subrings(2,p)
        print('=== p',p,'total',len(out))
        print('prime count',sum(1 for r in out if r['prime']))
        print('commutative count',sum(1 for r in out if r['commutative']))
        print('unital count',sum(1 for r in out if r['has_id']))
        bad=[r for r in out if not r['lie_in_der_plus_central']]
        badprime=[r for r in bad if r['prime']]
        print('bad all',len(bad),'bad prime',len(badprime))
        for r in out:
            if r['prime']:
                print(' PRIME dim',r['dim'],'id',r['has_id'],'comm',r['commutative'],'center',r['center_dim'],'lie',r['dim_lie'],'der',r['dim_der'],'cent',r['dim_central_maps'],'sum',r['dim_sum'],'ok',r['lie_in_der_plus_central'])
