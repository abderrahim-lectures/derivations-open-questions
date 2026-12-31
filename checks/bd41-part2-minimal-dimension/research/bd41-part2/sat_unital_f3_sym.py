"""Symmetry-fixed unital F3 SAT search, mode0 (phi(1)=0) and mode1 (phi(1)=1),
with commutator pair normalized:
 mode0: either pair (1,2) (one phi=1, one in W) or (2,3) (both in W) has coord1 =1.
 mode1: phi=e0*, pair (1,2) has coord0 =1.
Also supports mode0/mode1 without sym for testing."""
import sys,time,json,itertools
from sat_unital_f3_cnf import F3, isconst, B, build as build_generic

def force_value(F,x,s):
    s%=3; bits=(bool(s&1),bool((s>>1)&1))
    for j in range(2):
        b=x[j]; want=bits[j]
        if isconst(b):
            if b!=want: F.B.add([])
        else:
            F.B.add([b] if want else [-b])

def build_sym(m, mode=0, pair='12', verbose=True):
    # copy structure from sat_unital_f3_cnf.build with mode and fixed pair
    F=F3()
    C={}
    for i in range(1,m):
        for j in range(1,m):
            for k in range(m):
                C[(i,j,k)]=F.B.ternary_var()
    def pc(i,j,k):
        if i==0: return F.const(1 if k==j else 0)
        if j==0: return F.const(1 if k==i else 0)
        return C[(i,j,k)]
    def sum_list(lst):
        if not lst: return F.const(0)
        acc=lst[0]
        for t in lst[1:]: acc=F.add(acc,t)
        return acc
    # associativity
    for i in range(1,m):
        for j in range(1,m):
            for k in range(1,m):
                for out in range(m):
                    L=[]; R=[]
                    for l in range(m):
                        L.append(F.mul(pc(i,j,l),pc(l,k,out)))
                        R.append(F.mul(pc(j,k,l),pc(i,l,out)))
                    F.force_zero(F.add(sum_list(L),F.neg(sum_list(R))))
    if verbose: print('  assoc done vars',F.B.nv,'clauses',len(F.B.clauses),flush=True)
    # condition
    fib=1 if mode==0 else 0
    other=[i for i in range(m) if i!=fib]
    for tail in itertools.product(range(3),repeat=m-1):
        a=[0]*m; a[fib]=1
        for idxpos,val in enumerate(tail): a[other[idxpos]]=val
        clause=[]; auto=False
        for out in range(m):
            terms=[]
            for i in range(m):
                if a[i]==0: continue
                for j in range(m):
                    if a[j]==0: continue
                    terms.append(F.scale(a[i]*a[j],pc(i,j,out)))
            val=sum_list(terms)
            aut,lits=F.nonzero_lits(val)
            if aut: auto=True; break
            clause.extend(lits)
        if not auto:
            if not clause: F.B.add([])
            else: F.B.add(clause)
    if verbose: print('  condition done vars',F.B.nv,'clauses',len(F.B.clauses),flush=True)
    # commutator pair fixed to 1
    if pair=='12': i,j=1,2
    elif pair=='23': i,j=2,3
    else: raise ValueError(pair)
    cout=1 if mode==0 else 0
    val=F.add(pc(i,j,cout), F.neg(pc(j,i,cout)))
    force_value(F,val,1)
    if verbose: print('  total vars',F.B.nv,'clauses',len(F.B.clauses),flush=True)
    return F,C

def solve_sym(m,mode,pair,name='kissat404'):
    from pysat.solvers import Solver
    t0=time.time(); F,C=build_sym(m,mode,pair)
    with Solver(name=name,bootstrap_with=F.B.clauses) as S:
        res=S.solve(); model=S.get_model() if res else None
    dt=time.time()-t0
    print(f'  mode={mode} pair={pair} m={m} result={"SAT" if res else "UNSAT"} time={dt:.2f}s',flush=True)
    if res:
        truth={abs(x):(x>0) for x in model}
        def valbit(x):
            if isinstance(x,bool): return int(x)
            return 1 if truth[x] else 0
        tab=[[[0]*m for _ in range(m)] for _ in range(m)]
        for i in range(m):
            for j in range(m):
                for k in range(m):
                    if i==0: tab[i][j][k]=1 if k==j else 0
                    elif j==0: tab[i][j][k]=1 if k==i else 0
                    else:
                        b0,b1=C[(i,j,k)]; tab[i][j][k]=valbit(b0)+2*valbit(b1)
        return True,dt,tab
    return False,dt,None

if __name__=='__main__':
    m=int(sys.argv[1]); mode=int(sys.argv[2]); pair=sys.argv[3]; name=sys.argv[4] if len(sys.argv)>4 else 'kissat404'
    res,dt,tab=solve_sym(m,mode,pair,name)
    if res:
        json.dump({'m':m,'mode':mode,'pair':pair,'table':tab},open(f'.scratch/unital_f3_m{m}_mode{mode}_pair{pair}.json','w'))
