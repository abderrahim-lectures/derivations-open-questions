"""Filtered split-local F3 algebra dim6 with layers 1|2|1|1|1 over F3, N=infty test."""
import sys,time,json,itertools
from sat_unital_f3_cnf import F3, isconst

def build_filtered():
    m=6; deg={0:0,1:1,2:1,3:2,4:3,5:4}
    F=F3()
    C={}
    for i in range(1,m):
        for j in range(1,m):
            s=deg[i]+deg[j]
            for k in range(1,m):
                if deg[k]>=s:
                    C[(i,j,k)]=F.B.ternary_var()
    phi=[None]+[F.B.ternary_var() for _ in range(1,m)]
    def pc(i,j,k):
        if i==0: return F.const(1 if k==j else 0)
        if j==0: return F.const(1 if k==i else 0)
        if k==0: return F.const(0)
        s=deg[i]+deg[j]
        if deg[k]<s: return F.const(0)
        return C[(i,j,k)]
    def sum_list(lst):
        if not lst: return F.const(0)
        acc=lst[0]
        for t in lst[1:]: acc=F.add(acc,t)
        return acc
    # assoc
    for i in range(1,m):
        for j in range(1,m):
            for k in range(1,m):
                for out in range(m):
                    L=[]; R=[]
                    for l in range(m):
                        L.append(F.mul(pc(i,j,l),pc(l,k,out)))
                        R.append(F.mul(pc(j,k,l),pc(i,l,out)))
                    F.force_zero(F.add(sum_list(L),F.neg(sum_list(R))))
    print('  assoc vars',F.B.nv,'clauses',len(F.B.clauses),flush=True)
    # condition all a in F3^6: phi.a=1 -> a^2 !=0
    for a in itertools.product(range(3),repeat=m):
        # P = sum a_i phi_i
        terms=[F.scale(a[i],phi[i]) for i in range(1,m) if a[i]]
        P=sum_list(terms)
        p0,p1=P
        # implication P!=1 OR sqNonzero
        clause=[]; satisfied=False
        # literal for P!=1: (p0==0) or (p1==1)
        for bit,want in ((p0,0),(p1,1)):
            if isconst(bit):
                if bool(bit)==bool(want):
                    satisfied=True; break
            else:
                clause.append(bit if want else -bit)
        if satisfied: continue
        sq_bits=[]; sq_auto=False
        for out in range(m):
            ts=[]
            for i in range(m):
                if a[i]==0: continue
                for j in range(m):
                    if a[j]==0: continue
                    ts.append(F.scale(a[i]*a[j],pc(i,j,out)))
            val=sum_list(ts)
            aut,lits=F.nonzero_lits(val)
            if aut: sq_auto=True; break
            sq_bits.extend(lits)
        if sq_auto: continue
        if not sq_bits:
            # P must be 0; P!=1 clause already enough? If P can't be1, clause literal says P!=1; add clause
            if not clause: F.B.add([])
            else: F.B.add(clause)
        else:
            F.B.add(clause+sq_bits)
    print('  condition vars',F.B.nv,'clauses',len(F.B.clauses),flush=True)
    # comm exists pair i<j with phi([ei,ej]) !=0
    comm_bits=[]; comm_auto=False
    for i in range(1,m):
        for j in range(i+1,m):
            terms=[]
            for k in range(1,m):
                diff=F.add(pc(i,j,k),F.neg(pc(j,i,k)))
                if isconst(diff[0]) and isconst(diff[1]):
                    v=int(diff[0])+2*int(diff[1])
                    if v%3: terms.append(F.const(v))
                else:
                    terms.append(F.mul(diff,phi[k]))
            val=sum_list(terms)
            aut,lits=F.nonzero_lits(val)
            if aut: comm_auto=True; break
            comm_bits.extend(lits)
        if comm_auto: break
    if not comm_auto:
        if not comm_bits: F.B.add([])
        else: F.B.add(comm_bits)
    print('  total vars',F.B.nv,'clauses',len(F.B.clauses),flush=True)
    return F,C,phi

def solve(name='kissat404'):
    from pysat.solvers import Solver
    t0=time.time(); F,C,phi=build_filtered()
    with Solver(name=name,bootstrap_with=F.B.clauses) as S:
        res=S.solve(); model=S.get_model() if res else None
    print('filtered local F3 result',res,'time',time.time()-t0,flush=True)
    if res:
        truth={abs(x):(x>0) for x in model}
        def vb(x):
            if isinstance(x,bool): return int(x)
            return 1 if truth[x] else 0
        m=6; deg={0:0,1:1,2:1,3:2,4:3,5:4}
        tab=[[[0]*m for _ in range(m)] for _ in range(m)]
        for i in range(m):
            for j in range(m):
                for k in range(m):
                    if i==0: tab[i][j][k]=1 if k==j else 0
                    elif j==0: tab[i][j][k]=1 if k==i else 0
                    elif k==0 or deg[k]<deg[i]+deg[j]: tab[i][j][k]=0
                    else:
                        b0,b1=C[(i,j,k)]; tab[i][j][k]=vb(b0)+2*vb(b1)
        ph=[0]+[vb(phi[i][0])+2*vb(phi[i][1]) for i in range(1,m)]
        return True,tab,ph
    return False,None,None

if __name__=='__main__':
    res,tab,ph=solve(sys.argv[1] if len(sys.argv)>1 else 'kissat404')
    if res:
        json.dump({'table':tab,'phi':ph},open('.scratch/filtered_local_f3_model.json','w'))
