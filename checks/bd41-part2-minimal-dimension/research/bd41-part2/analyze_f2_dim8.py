"""Analyze the 8-dimensional F_2 algebra found by m6 SAT search."""
import itertools, json, numpy as np

def load_candidate():
    import ast,re
    txt=open('.ultramath/smyc2ae0k/m6/z3_out_2221.txt').read()
    rows=[]
    for ln in txt.splitlines():
        if re.match(r'^\d+ \[\[', ln):
            rows.append((int(ln.split()[0]), ast.literal_eval(ln.split(' ',1)[1])))
    tab=[None]*len(rows)
    for idx,arr in rows: tab[idx]=arr
    phi=ast.literal_eval([ln for ln in txt.splitlines() if ln.startswith('phi ')][0].split(' ',1)[1])
    return np.array(tab,dtype=np.int64), np.array(phi,dtype=np.int64)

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

def has_inf(M,p):
    d=M.shape[0]; N=p**d
    X=np.empty((N,d),dtype=np.int64); rr=np.arange(N)
    for i in range(d): X[:,i]=(rr//(p**i))%p
    sq=np.zeros((N,d),dtype=np.int64)
    for i in range(d):
        for j in range(d):
            c=M[i,j]
            if not c.any(): continue
            coeff=(X[:,i]*X[:,j])%p
            for k in np.nonzero(c)[0]: sq[:,k]=(sq[:,k]+coeff*int(c[k]))%p
    S=~sq.any(axis=1)
    rows=X[S]
    A=np.zeros((0,d),dtype=np.int64)
    for st in range(0,rows.shape[0],5000):
        A=rref(np.vstack([A,rows[st:st+5000]]),p,d)
        if A.shape[0]==d: break
    comm=[]
    for i in range(d):
        for j in range(i+1,d):
            v=(M[i,j]-M[j,i])%p
            if v.any(): comm.append(v)
    if not comm: return False, A.shape[0], int(S.sum()), 0, None
    CB=rref(np.array(comm)%p,p,d)
    inf=False; phi=None
    if A.shape[0]<d:
        for nb in nullspace(A,p,d):
            for c in CB:
                if int(np.dot(nb,c)%p)!=0: inf=True; phi=nb; break
            if inf: break
    return inf, A.shape[0], int(S.sum()), CB.shape[0], phi

def nullspace(A,p,d):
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

def mul_vec(M,a,b,p):
    d=M.shape[0]; out=np.zeros(d,dtype=np.int64)
    for i in range(d):
        if a[i]:
            for j in range(d):
                if b[j]: out=(out+int(a[i])*int(b[j])*M[i,j])%p
    return out

def ideal_closure(v,M,p):
    d=M.shape[0]; B=rref([v],p,d)
    while True:
        rows=list(B)
        for b in B:
            for i in range(d):
                rows.append(mul_vec(M,np.eye(d,dtype=np.int64)[i],b,p))
                rows.append(mul_vec(M,b,np.eye(d,dtype=np.int64)[i],p))
        NB=rref(np.array(rows),p,d)
        if NB.shape[0]==B.shape[0]: return NB
        B=NB

def quotient(M,I,p,comp,d):
    """Quotient algebra A/I.  I must be rref rows with pivot columns P;
    complement basis is standard basis at nonpivot columns (comp ignored/recomputed)."""
    # recompute rref I and nonpivot columns
    B=rref(I,p,d)
    piv=[]
    for row in B:
        nz=np.nonzero(row)[0]
        if len(nz): piv.append(int(nz[0]))
    pivset=set(piv)
    nonpiv=[c for c in range(d) if c not in pivset]
    n=len(nonpiv)
    nm=np.zeros((n,n,n),dtype=np.int64)
    def reduce_vec(v):
        w=v.copy()%p
        for row in B:
            pc=int(np.nonzero(row)[0][0])
            c=int(w[pc])
            if c: w=(w-c*row)%p
        return w
    for a in range(n):
        va=np.zeros(d,dtype=np.int64); va[nonpiv[a]]=1
        for b in range(n):
            vb=np.zeros(d,dtype=np.int64); vb[nonpiv[b]]=1
            prod=mul_vec(M,va,vb,p)
            red=reduce_vec(prod)
            # should be zero on pivots
            assert all(red[pc]==0 for pc in piv)
            nm[a,b]=red[nonpiv]%p
    return nm

def main():
    M,phi=load_candidate()
    print('candidate M=\n',M.tolist())
    print('phi',phi.tolist())
    for p in (2,3,5):
        Mp=M.copy()%p
        # check associativity
        ok=True; d=8
        for i in range(d):
            for j in range(d):
                for k in range(d):
                    lv=np.zeros(d,dtype=np.int64); rv=np.zeros(d,dtype=np.int64)
                    for l in range(d):
                        lv=(lv+int(Mp[i,j,l])*Mp[l,k])%p
                        rv=(rv+int(Mp[j,k,l])*Mp[i,l])%p
                    if not np.array_equal(lv,rv): ok=False; break
                if not ok: break
            if not ok: break
        print('p',p,'assoc',ok)
        if ok:
            inf,sp,Sc,cd,ph=has_inf(Mp,p)
            print('  has_inf',inf,'spanS',sp,'S_count',Sc,'commdim',cd,'phi',None if ph is None else ph.tolist())
    # F2 ideals and quotients
    p=2; d=8
    # enumerate nonzero vectors
    vecs=[]
    for m in range(1,1<<d):
        v=np.array([(m>>i)&1 for i in range(d)],dtype=np.int64); vecs.append(v)
    principal={}
    for v in vecs:
        I=ideal_closure(v,M,p); key=tuple(map(tuple,I.tolist()))
        if key not in principal: principal[key]=I
    print('principal ideals F2:',len(principal),'dims',sorted({I.shape[0] for I in principal.values()}))
    ideals=dict(principal); changed=True
    while changed:
        changed=False; keys=list(ideals.keys())
        for a in range(len(keys)):
            for b in range(a,len(keys)):
                I=rref(np.vstack([ideals[keys[a]],ideals[keys[b]]]),p,d)
                key=tuple(map(tuple,I.tolist()))
                if key not in ideals: ideals[key]=I; changed=True
    print('all ideals F2:',len(ideals),'dims',sorted({I.shape[0] for I in ideals.values()}))
    infq=[]
    for key,I in ideals.items():
        dimI=I.shape[0]
        if dimI==0: continue
        comp=[]; B=I.copy()
        for e in range(d):
            v=np.zeros(d,dtype=np.int64); v[e]=1
            NB=rref(np.vstack([B,v]),p,d)
            if NB.shape[0]>B.shape[0]: B=NB; comp.append(e)
            if len(comp)==d-dimI: break
        nm=quotient(M,I,p,comp,d)
        inf,sp,Sc,cd,ph=has_inf(nm,p)
        if inf: infq.append((dimI, I.tolist(),comp))
        print(' ideal dim',dimI,'quot dim',d-dimI,'inf',inf,'spanS',sp,'comm',cd)
    print('INF quotients',len(infq))
    # subalgebras generated by pairs and triples with 1
    # use closure
    def closure(gens):
        B=rref(np.array(gens),p,d) if len(gens) else np.zeros((0,d),dtype=np.int64)
        while True:
            rows=[B[i] for i in range(B.shape[0])]
            r=B.shape[0]
            for i in range(r):
                for j in range(r): rows.append(mul_vec(M,B[i],B[j],p))
            NB=rref(np.array(rows),p,d)
            if NB.shape[0]==B.shape[0]: return B
            B=NB
    seen={}
    e0=np.zeros(d,dtype=np.int64); e0[0]=1
    for x in range(1,1<<d):
        vx=np.array([(x>>i)&1 for i in range(d)],dtype=np.int64)
        for y in range(x+1,1<<d):
            vy=np.array([(y>>i)&1 for i in range(d)],dtype=np.int64)
            for gens,uni in [([vx,vy],False),([e0,vx,vy],True)]:
                B=closure(gens)
                key=tuple(map(tuple,B.tolist()))
                if key in seen: continue
                seen[key]=(B,uni)
    infs=[]
    for key,(B,uni) in seen.items():
        r=B.shape[0]
        if (uni and r>=d) or ((not uni) and r>=d): continue
        # restricted multiplicaiton: compute via quotient? Subalgebra is not quotient. Build table by expressing products in B basis
        # choose pivot cols
        P=None
        for cols in itertools.combinations(range(d),r):
            if rref(B[:,cols],p,r).shape[0]==r: P=list(cols); break
        Aug=np.hstack([B[:,P].copy(),np.eye(r,dtype=np.int64)])
        for col in range(r):
            nz=np.nonzero(Aug[col:,col])[0]; rr2=col+int(nz[0])
            if rr2!=col: Aug[[col,rr2]]=Aug[[rr2,col]]
            inv=pow(int(Aug[col,col]),-1,p); Aug[col]=(Aug[col]*inv)%p
            for r2 in range(r):
                if r2!=col and Aug[r2,col]!=0: Aug[r2]=(Aug[r2]-int(Aug[r2,col])*Aug[col])%p
        invPT=Aug[:,r:].T
        nm=np.zeros((r,r,r),dtype=np.int64)
        for a in range(r):
            for b in range(r):
                prod=mul_vec(M,B[a],B[b],p)
                nm[a,b]=(prod[P]@invPT)%p
        inf,sp,Sc,cd,ph=has_inf(nm,p)
        if inf: infs.append((r,uni,B.tolist()))
    print('subalgebras total',len(seen),'INF lower-dim',len(infs))
    for t in infs[:10]: print(' ',t)
if __name__=='__main__': main()
