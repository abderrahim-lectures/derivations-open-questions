"""Nonunital F2 algebra dim m with phi=e0*, obstruction, WLOG commutator either
[e0,e1] or [e1,e2] has phi-value 1 (proved by basis choice)."""
import sys,time,json,itertools
from sat_all_f2 import Builder, cvar

def build_pair(m, case='01', verbose=True):
    B=Builder(); B.nv=m*m*m
    def c(i,j,k): return cvar(m,i,j,k)
    # associativity
    for i in range(m):
        for j in range(m):
            for k in range(m):
                for a in range(m):
                    lhs=[B.AND(c(i,j,b), c(b,k,a)) for b in range(m)]
                    rhs=[B.AND(c(j,k,b), c(i,b,a)) for b in range(m)]
                    B.add_xor(lhs+rhs,0)
    # condition: all a with a0=1 have a^2 !=0
    for v in itertools.product([0,1], repeat=m-1):
        a=(1,)+v
        ds=[]
        for k in range(m):
            terms=[c(i,j,k) for i in range(m) for j in range(m) if a[i] and a[j]]
            d=B.xor_var(terms)
            ds.append(d)
        ds=[d for d in ds if d is not None]
        if not ds: B.add([])
        else: B.add(ds)
    # commutator fixed pair has phi value 1: coeff0 of [e_i,e_j] = c(i,j,0) xor c(j,i,0)=1
    if case=='01': i,j=0,1
    elif case=='12': i,j=1,2
    else: raise ValueError(case)
    B.add_xor([c(i,j,0),c(j,i,0)],1)
    if verbose: print('  case',case,'vars',B.nv,'clauses',len(B.clauses),flush=True)
    return B

def solve(m,case,name='kissat404'):
    from pysat.solvers import Solver
    t0=time.time(); B=build_pair(m,case)
    with Solver(name=name,bootstrap_with=B.clauses) as S:
        res=S.solve(); model=S.get_model() if res else None
    dt=time.time()-t0
    print('  case',case,'m',m,'result','SAT' if res else 'UNSAT','time',dt,flush=True)
    if res:
        truth={abs(x):(x>0) for x in model}
        tab=[[[1 if truth[cvar(m,i,j,k)] else 0 for k in range(m)] for j in range(m)] for i in range(m)]
        return True,dt,tab
    return False,dt,None

if __name__=='__main__':
    m=int(sys.argv[1]); case=sys.argv[2]; name=sys.argv[3] if len(sys.argv)>3 else 'kissat404'
    res,dt,tab=solve(m,case,name)
    if res:
        json.dump(tab,open(f'.scratch/nonunital_f2_m{m}_pair{case}.json','w'))
