"""Nonunital F2 dim m obstruction AND no two-sided identity element."""
import sys,time,json,itertools
from sat_all_f2 import build_f2, cvar

def build_strict(m):
    B=build_f2(m,require_unit=False,verbose=True)
    def c(i,j,k): return cvar(m,i,j,k)
    # no two-sided identity u in F2^m:
    for u in itertools.product([0,1],repeat=m):
        clause=[]
        # for each equation coordinate k:
        # u*e_i = e_i : XOR_j u_j c(j,i,k) = delta_{i,k}
        # e_i*u = e_i : XOR_j u_j c(i,j,k) = delta_{i,k}
        for i in range(m):
            for k in range(m):
                delta=1 if i==k else 0
                termsL=[c(j,i,k) for j in range(m) if u[j]]
                # failure of XOR(termsL) == delta: XOR(termsL) XOR delta =1
                v=B.xor_var(termsL)
                # B.xor_var returns var with value XOR(termsL); failure literal:
                if v is None:
                    # expr constant 0 != delta?
                    if delta==0: pass # equality holds, can't fail
                    else: clause.append(True) # always fails? literal true
                else:
                    # failure = (v != delta) = v if delta=0 else -v
                    clause.append(v if delta==0 else -v)
                termsR=[c(i,j,k) for j in range(m) if u[j]]
                v=B.xor_var(termsR)
                if v is None:
                    if delta!=0: clause.append(True)
                else:
                    clause.append(v if delta==0 else -v)
        # simplify clause
        if any(x is True for x in clause): continue
        # dedupe
        lits=list(set(clause))
        if not lits:
            # no possible failing equation for this u: if u is identity in all algebras? then impossible to require no identity
            B.add([])
        else:
            B.add(lits)
    if True: print('  strict total vars',B.nv,'clauses',len(B.clauses),flush=True)
    return B

def solve(m,name='kissat404'):
    from pysat.solvers import Solver
    t0=time.time(); B=build_strict(m)
    with Solver(name=name,bootstrap_with=B.clauses) as S:
        res=S.solve(); model=S.get_model() if res else None
    print('strict m',m,'result',res,'time',time.time()-t0,flush=True)
    if res:
        truth={abs(x):(x>0) for x in model}
        tab=[[[1 if truth[cvar(m,i,j,k)] else 0 for k in range(m)] for j in range(m)] for i in range(m)]
        return True,tab
    return False,None

if __name__=='__main__':
    m=int(sys.argv[1]) if len(sys.argv)>1 else 6
    res,tab=solve(m,sys.argv[2] if len(sys.argv)>2 else 'kissat404')
    if res: json.dump(tab,open(f'.scratch/nonunital_f2_strict_m{m}.json','w'))
