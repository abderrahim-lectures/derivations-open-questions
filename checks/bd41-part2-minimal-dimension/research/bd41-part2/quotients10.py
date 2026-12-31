"""Check quotients/subalgebras of the known 10-dimensional monomial example."""
from __future__ import annotations
import itertools, json
import numpy as np

W10 = ['1','x','y','xx','xy','yx','yy','xyx','yxy','xyxy']

def mom_mult(W):
    idx={w:i for i,w in enumerate(W)}
    d=len(W); M=np.zeros((d,d,d),dtype=np.int64)
    for i,u in enumerate(W):
        for j,v in enumerate(W):
            w=u+v
            if w in idx: M[i,j,idx[w]]=1
    return M

def rref(rows,p,d):
    rows=np.asarray(rows,dtype=np.int64)%p
    if rows.size==0: return np.zeros((0,d),dtype=np.int64)
    A=rows.copy(); m=A.shape[0]; piv=0
    for col in range(d):
        if piv>=m: break
        nz=np.nonzero(A[piv:,col])[0]
        if len(nz)==0: continue
        r=piv+int(nz[0])
        if r!=piv: A[[piv,r]]=A[[r,piv]]
        inv=pow(int(A[piv,col]),-1,p); A[piv]=(A[piv]*inv)%p
        for r2 in range(m):
            if r2!=piv and A[r2,col]!=0:
                A[r2]=(A[r2]-int(A[r2,col])*A[piv])%p
        piv+=1
    return A[:piv]

def nullspace_basis(A,p,d):
    A=np.asarray(A,dtype=np.int64)%p
    if A.shape[0]==0: return [np.eye(d,dtype=np.int64)[i] for i in range(d)]
    M=A.copy(); r=M.shape[0]; pivcols=[]; piv=0
    for col in range(d):
        if piv>=r: break
        nz=np.nonzero(M[piv:,col])[0]
        if len(nz)==0: continue
        rr=piv+int(nz[0])
        if rr!=piv: M[[piv,rr]]=M[[rr,piv]]
        inv=pow(int(M[piv,col]),-1,p); M[piv]=(M[piv]*inv)%p
        for r2 in range(r):
            if r2!=piv and M[r2,col]!=0:
                M[r2]=(M[r2]-int(M[r2,col])*M[piv])%p
        pivcols.append(col); piv+=1
    pivset=set(pivcols); basis=[]
    for free in [c for c in range(d) if c not in pivset]:
        phi=np.zeros(d,dtype=np.int64); phi[free]=1
        for row,pc in enumerate(pivcols): phi[pc]=(-int(M[row,free]))%p
        basis.append(phi)
    return basis

def ideal_closure(v, mult, p):
    """Smallest two-sided ideal containing vector v (basis rows)."""
    d=mult.shape[0]
    B=rref([v],p,d)
    while True:
        rows=list(B)
        for b in B:
            for i in range(d):
                # e_i*b and b*e_i
                left=np.zeros(d,dtype=np.int64); right=np.zeros(d,dtype=np.int64)
                for j in range(d):
                    if b[j]:
                        left=(left+int(b[j])*mult[i,j])%p
                        right=(right+int(b[j])*mult[j,i])%p
                rows.append(left); rows.append(right)
        NB=rref(np.array(rows),p,d)
        if NB.shape[0]==B.shape[0]: return NB
        B=NB
        if B.shape[0]==d: return B

def quotient_algebra(mult, I, p, complement):
    """Build multiplication table of A/I in basis 'complement' (ambient basis vectors)."""
    d=mult.shape[0]
    # reduce vector mod I using rref I
    # express I rref; build projection: for each ambient coordinate, reduce
    n=len(complement)
    # map complement vectors to quotient coordinates: represent arbitrary vec as sum c_t comp_t + I
    C=np.eye(d,dtype=np.int64)[np.array(complement,dtype=np.int64)] % p  # n x d
    # Solve: find n pivot columns of C such that C[:,P] invertible; reduce v by subtracting combos to kill those coords? Actually quotient coordinate of v can be found via linear functional.
    # Build augmented matrix with rows complement and I; find echelon basis starting with complement rows; then express product.
    B=rref(np.vstack([C, I]), p, d)
    # Since complement+I spans, B has d rows. First n independent rows of B are a basis adapted to complement? Let's instead do coordinate solve: choose columns P where C has rank n.
    # RREF C.T to get pivot rows? We can solve directly via least squares over F_p: try all subsets of n columns.
    P=None
    for cols in itertools.combinations(range(d), n):
        M=C[:,cols]
        # rank check
        if rref(M,p,n).shape[0]==n:
            P=list(cols); break
    assert P is not None
    Minv_basis = rref(np.hstack([C[:,P], np.eye(n,dtype=np.int64)]),p,n) # not directly inverse
    # compute inverse of C[:,P]
    Aug=np.hstack([C[:,P].copy(), np.eye(n,dtype=np.int64)])
    for col in range(n):
        nz=np.nonzero(Aug[col:,col])[0]; rr=col+int(nz[0])
        if rr!=col: Aug[[col,rr]]=Aug[[rr,col]]
        inv=pow(int(Aug[col,col]),-1,p); Aug[col]=(Aug[col]*inv)%p
        for r2 in range(n):
            if r2!=col and Aug[r2,col]!=0:
                Aug[r2]=(Aug[r2]-int(Aug[r2,col])*Aug[col])%p
    invP=Aug[:,n:]
    # quotient coord of ambient v: c = v[P] @ invP? If v = sum_t c_t C_t, then v[P] = c @ C[:,P]^T? Row vector c times matrix (C[:,P])^T = v[P]; so c = v[P] @ inv(C[:,P]^T) = v[P] @ invP^T.
    invPT=invP.T
    # verify on complement
    for t in range(n):
        c=(C[t,P] @ invPT)%p
        assert np.array_equal(c, np.eye(n,dtype=np.int64)[t])
    newmult=np.zeros((n,n,n),dtype=np.int64)
    for a in range(n):
        for b in range(n):
            prod=np.zeros(d,dtype=np.int64)
            for i in range(d):
                if C[a,i]:
                    for j in range(d):
                        if C[b,j]:
                            prod=(prod+int(C[a,i])*int(C[b,j])*mult[i,j])%p
            coords=(prod[P] @ invPT)%p
            for k in range(n): newmult[a,b,k]=coords[k]
    return newmult, C, P

def has_inf(newmult,p):
    d=newmult.shape[0]; N=p**d
    X=np.empty((N,d),dtype=np.int64); r=np.arange(N)
    for i in range(d): X[:,i]=(r//(p**i))%p
    sq=np.zeros((N,d),dtype=np.int64)
    for i in range(d):
        for j in range(d):
            c=newmult[i,j]
            if not c.any(): continue
            coeff=(X[:,i]*X[:,j])%p
            for k in np.nonzero(c)[0]:
                sq[:,k]=(sq[:,k]+coeff*int(c[k]))%p
    S=~sq.any(axis=1)
    rows=X[S]
    A=np.zeros((0,d),dtype=np.int64)
    for st in range(0,rows.shape[0],5000):
        A=rref(np.vstack([A,rows[st:st+5000]]),p,d)
        if A.shape[0]==d: break
    # all basis commutators
    comm=[]
    for i in range(d):
        for j in range(i+1,d):
            v=(newmult[i,j]-newmult[j,i])%p
            if v.any(): comm.append(v)
    if not comm: return False, A.shape[0]
    CB=rref(np.array(comm)%p,p,d)
    if A.shape[0]==d: return False, d
    for nb in nullspace_basis(A,p,d):
        for c in CB:
            if int(np.dot(nb,c)%p)!=0: return True, A.shape[0]
    return False, A.shape[0]

def main():
    M=mom_mult(W10)
    out={}
    for p in (2,3):
        d=10
        # all nonzero v in J coordinates: J = indices 1..9
        vecs=[]
        if p==2:
            for m in range(1,1<<9):
                v=np.zeros(10,dtype=np.int64)
                for i in range(9): v[i+1]=(m>>i)&1
                vecs.append(v)
        else:
            for tup in itertools.product(range(3),repeat=9):
                if any(tup):
                    v=np.zeros(10,dtype=np.int64); v[1:]=tup; vecs.append(v)
        ideals={}
        for v in vecs:
            I=ideal_closure(v,M,p)
            key=tuple(map(tuple,I.tolist()))
            if key not in ideals: ideals[key]=I
        print('p',p,'distinct principal ideals',len(ideals),'dims',sorted({I.shape[0] for I in ideals.values()}))
        # check quotients by all ideals generated by <=2 elements? First principal ideals.
        # rank complement of I: pick complement greedily
        results=[]
        for key,I in ideals.items():
            dimI=I.shape[0]
            if dimI==0: continue
            # complement: greedily add standard basis not in span I+chosen
            comp=[]; B=I.copy()
            for e in range(10):
                v=np.zeros(10,dtype=np.int64); v[e]=1
                NB=rref(np.vstack([B,v]),p,10)
                if NB.shape[0]>B.shape[0]:
                    B=NB; comp.append(e)
                if len(comp)==10-dimI: break
            nm,C,P=quotient_algebra(M,I,p,comp)
            inf,spand=has_inf(nm,p)
            results.append((dimI, inf, spand))
        from collections import Counter
        print(Counter((r[0],r[1],r[2]) for r in results))
        out[str(p)]={'principal_ideals':len(ideals),'summary':[[int(k[0]),int(k[1]),int(k[2]),int(v)] for k,v in Counter((r[0],r[1],r[2]) for r in results).items()]}
        # save any infinity quotient
        infs=[r for r in results if r[1]]
        print('infinite quotients among principal:',len(infs))
    with open('research/bd41-part2/quotients10_result.json','w') as f: json.dump(out,f,indent=1)

if __name__=='__main__': main()
