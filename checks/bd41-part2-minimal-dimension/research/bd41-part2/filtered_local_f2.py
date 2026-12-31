"""Honest filtered split-local F2 algebras dimension 6 with layers 1 | J/J^2 dim2 |
J^2/J^3 dim1 | J^3/J^4 dim1 | J^4 dim1 (J^5=0), testing N=infinity.
Basis indices 0=1, 1,2 degree1; 3 degree2; 4 degree3; 5 degree4.
"""
import sys,time,json,itertools
from sat_all_f2 import Builder

def build_filtered(m=6):
    deg={0:0,1:1,2:1,3:2,4:3,5:4}
    # allowed structure constant vars c(i,j,k) for i,j>=1 with k>=? deg[k]>=deg[i]+deg[j]
    idx={}; nv=0
    for i in range(1,m):
        for j in range(1,m):
            s=deg[i]+deg[j]
            for k in range(1,m):
                if deg[k]>=s:
                    nv+=1; idx[(i,j,k)]=nv
    B=Builder(); B.nv=nv
    # phi vars on J = indices1..5
    phi=[None]+[B.newvar() for _ in range(1,m)]
    def pc(i,j,k):
        # returns (const, val) or (False, varid)
        if i==0: return (True,k==j)
        if j==0: return (True,k==i)
        if k==0: return (True,False)  # J*J has no unit component (J ideal)
        s=deg[i]+deg[j]
        if deg[k] < s: return (True,False)
        return (False, idx[(i,j,k)])
    def term(a,b):
        ca,va=a; cb,vb=b
        if ca and cb: return ('const',int(va and vb))
        if ca: return ('const',0) if not va else b
        if cb: return ('const',0) if not vb else a
        return ('var',B.AND(va,vb))
    def collect(ts):
        c=0; lits=[]
        for kind,val in ts:
            if kind=='const': c^=val
            else: lits.append(val)
        return lits,c
    # associativity i,j,k in1..5, out 0..5
    for i in range(1,m):
        for j in range(1,m):
            for k in range(1,m):
                for out in range(m):
                    L=[]; R=[]
                    for l in range(m):
                        L.append(term(pc(i,j,l),pc(l,k,out)))
                        R.append(term(pc(j,k,l),pc(i,l,out)))
                    lL,cL=collect(L); lR,cR=collect(R)
                    B.add_xor(lL+lR,cL^cR)
    if True: print('  assoc vars',B.nv,'clauses',len(B.clauses),flush=True)
    # condition: S subset ker phi; all a with phi.a=1 have a^2 !=0
    for a in itertools.product([0,1],repeat=m):
        # phi.a = XOR_{i=a_i=1} phi_i (phi0=0)
        phivars=[phi[i] for i in range(1,m) if a[i]]
        pv=B.xor_var(phivars)
        if pv is None: continue  # phi.a=0 always cannot violate
        clause=[-pv]
        sq_lits=[]; sq_auto=False
        for out in range(m):
            ts=[]
            for i in range(m):
                if not a[i]: continue
                for j in range(m):
                    if not a[j]: continue
                    ts.append(term(pc(i,j,out),('const',1)))
            lits,c0=collect(ts)
            # coordinate = XOR(lits) XOR c0; nonzero condition is literal +v if c0=0 else -v
            if not lits:
                if c0: sq_auto=True; break
            else:
                v=B.xor_var(lits)
                sq_lits.append(-v if c0 else v)
        if sq_auto: continue
        if not sq_lits:
            # square identically zero => phi.a must be 0, add clause -pv already enough (pv forced false)
            B.add([-pv])
        else:
            B.add(clause+sq_lits)
    if True: print('  condition vars',B.nv,'clauses',len(B.clauses),flush=True)
    # commutator condition: exists pair i<j in1..5 with phi([ei,ej]) !=0
    comm_vars=[]
    for i in range(1,m):
        for j in range(i+1,m):
            ts=[]
            for k in range(1,m):
                # c_ij^k XOR c_ji^k
                c1=idx.get((i,j,k)); c2=idx.get((j,i,k))
                if c1 is None and c2 is None: continue
                if c1 is not None and c2 is not None: diff=B.xor2(c1,c2)
                else: diff=c1 if c1 is not None else c2
                if diff is None: continue
                # AND phi_k and diff
                ts.append(B.AND(diff, phi[k]))
            # XOR ts gives phi([ei,ej])
            if not ts: continue
            # xor_var of terms
            pv=B.xor_var(ts)
            if pv is not None: comm_vars.append(pv)
    if comm_vars:
        B.add(comm_vars)
    else:
        B.add([])
    if True: print('  total vars',B.nv,'clauses',len(B.clauses),flush=True)
    return B,idx,phi

def solve(name='kissat404'):
    from pysat.solvers import Solver
    t0=time.time(); B,idx,phi=build_filtered()
    with Solver(name=name,bootstrap_with=B.clauses) as S:
        res=S.solve(); model=S.get_model() if res else None
    print('filtered local F2 m6 result',res,'time',time.time()-t0,flush=True)
    if res:
        truth={abs(x):(x>0) for x in model}
        d=6; deg={0:0,1:1,2:1,3:2,4:3,5:4}
        tab=[[[0]*d for _ in range(d)] for _ in range(d)]
        for i in range(d):
            for j in range(d):
                for k in range(d):
                    if i==0: tab[i][j][k]=1 if k==j else 0
                    elif j==0: tab[i][j][k]=1 if k==i else 0
                    elif k==0: tab[i][j][k]=0
                    elif (i,j,k) in idx:
                        tab[i][j][k]=1 if truth[idx[(i,j,k)]] else 0
        ph=[0]+[1 if truth[phi[i]] else 0 for i in range(1,d)]
        return True,tab,ph
    return False,None,None

if __name__=='__main__':
    res,tab,ph=solve(sys.argv[1] if len(sys.argv)>1 else 'kissat404')
    if res:
        json.dump({'table':tab,'phi':ph},open('.scratch/filtered_local_f2_model.json','w'))
