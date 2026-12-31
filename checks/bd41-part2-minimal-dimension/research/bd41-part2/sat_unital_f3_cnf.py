"""SAT (CNF via pysat) search over ALL unital associative F3-algebras of dim m
with functional phi vanishing on S and nonzero on a commutator.
Basis e_0=1, e_1..e_{m-1}; phi = coordinate of e_1.
F3 elements encoded as two bits (b0,b1) with value b0 + 2*b1, state 3 forbidden.
"""
from __future__ import annotations
import itertools, sys, time, json
from pysat.solvers import Solver

class B:
    def __init__(self, start=0):
        self.nv=start; self.clauses=[]
    def newvar(self):
        self.nv+=1; return self.nv
    def add(self, cl): self.clauses.append(list(cl))
    def ternary_var(self):
        a=self.newvar(); b=self.newvar()
        self.add([-a,-b])  # forbid state 3 = bits (1,1)
        return (a,b)

# bit representation: True/False constants or int variable id (positive literal)
def isconst(x): return isinstance(x,bool)
def bit_lit(x, val):
    """Return (possible, literal_or_None) enforcing bit x == val (0/1)."""
    if isconst(x):
        return (x==bool(val), None)
    return (True, x if val else -x)

class F3:
    def __init__(self, start=0):
        self.B=B(start)
    def const(self, s):
        s%=3
        return (bool(s&1), bool((s>>1)&1))
    def neg(self, x):
        # swaps bits; constants handled
        return (x[1], x[0])
    def scale(self, c, x):
        c%=3
        if c==0: return self.const(0)
        if c==1: return x
        return self.neg(x)
    def gate_from_table(self, x, y, table):
        # table: dict (s,t)->r for s,t in 0..2; returns pair of bit outputs
        z0=self.B.newvar(); z1=self.B.newvar()
        self.B.add([-z0,-z1])
        outbits=(z0,z1)
        for s in range(3):
            for t in range(3):
                r=table[(s,t)]%3
                conds=[]
                ok=True
                for bit,sval in ((x[0], s&1),(x[1],(s>>1)&1)):
                    possible,lit=bit_lit(bit,sval)
                    if not possible: ok=False; break
                    if lit is not None: conds.append(lit)
                if not ok: continue
                for bit,tval in ((y[0], t&1),(y[1],(t>>1)&1)):
                    possible,lit=bit_lit(bit,tval)
                    if not possible: ok=False; break
                    if lit is not None: conds.append(lit)
                if not ok: continue
                # implication conds -> z_j == r_j
                for j in range(2):
                    rj=(r>>j)&1
                    lit=outbits[j] if rj else -outbits[j]
                    self.B.add([-c for c in conds]+[lit])
        return outbits
    def add(self, x, y):
        cx=isconst(x[0]) and isconst(x[1])
        cy=isconst(y[0]) and isconst(y[1])
        if cx and cy:
            sx=int(x[0])+2*int(x[1]); sy=int(y[0])+2*int(y[1])
            return self.const(sx+sy)
        if cx:
            sx=int(x[0])+2*int(x[1])
            if sx==0: return y
            # otherwise fall through to gate
        if cy:
            sy=int(y[0])+2*int(y[1])
            if sy==0: return x
            # otherwise fall through to gate
        table={(s,t):(s+t)%3 for s in range(3) for t in range(3)}
        return self.gate_from_table(x,y,table)
    def mul(self, x, y):
        if isconst(x[0]) and isconst(x[1]):
            sx=int(x[0])+2*int(x[1])
            return self.scale(sx,y)
        if isconst(y[0]) and isconst(y[1]):
            sy=int(y[0])+2*int(y[1])
            return self.scale(sy,x)
        table={(s,t):(s*t)%3 for s in range(3) for t in range(3)}
        return self.gate_from_table(x,y,table)
    def force_zero(self, x):
        for bit in x:
            if isconst(bit):
                if bit: self.B.add([])
            else:
                self.B.add([-bit])
    def nonzero_lits(self, x):
        """Return (automatic_nonzero, list of literals) for x != 0."""
        lits=[]
        for bit in x:
            if isconst(bit):
                if bit: return True,[]
            else:
                lits.append(bit)
        return False,lits

def build(m, verbose=True):
    F=F3()
    # create structure constant variables c[i,j,k] for i,j>=1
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
        for t in lst[1:]:
            acc=F.add(acc,t)
        return acc
    # associativity
    assoc=0
    for i in range(1,m):
        for j in range(1,m):
            for k in range(1,m):
                for out in range(m):
                    L=[]; R=[]
                    for l in range(m):
                        L.append(F.mul(pc(i,j,l), pc(l,k,out)))
                        R.append(F.mul(pc(j,k,l), pc(i,l,out)))
                    diff=F.add(sum_list(L), F.neg(sum_list(R)))
                    F.force_zero(diff)
                    assoc+=1
    if verbose: print('  assoc eq',assoc,'vars',F.B.nv,'clauses',len(F.B.clauses),flush=True)
    # condition points
    pts=0
    for tail in itertools.product(range(3), repeat=m-1):
        a=[0]*m; a[1]=1
        for idxpos,val in enumerate(tail):
            pos=0 if idxpos==0 else idxpos+1
            a[pos]=val
        clause=[]; auto=False
        for out in range(m):
            terms=[]
            for i in range(m):
                if a[i]==0: continue
                for j in range(m):
                    if a[j]==0: continue
                    terms.append(F.scale(a[i]*a[j], pc(i,j,out)))
            val=sum_list(terms)
            aut,lits=F.nonzero_lits(val)
            if aut:
                auto=True; break
            clause.extend(lits)
        if not auto:
            if not clause: F.B.add([])
            else: F.B.add(clause)
        pts+=1
    if verbose: print('  condition pts',pts,'vars',F.B.nv,'clauses',len(F.B.clauses),flush=True)
    # commutator condition: exists pair i<j with coord1 of [e_i,e_j] !=0
    clause=[]; auto=False
    for i in range(1,m):
        for j in range(i+1,m):
            val=F.add(pc(i,j,1), F.neg(pc(j,i,1)))
            aut,lits=F.nonzero_lits(val)
            if aut: auto=True; break
            clause.extend(lits)
        if auto: break
    if not auto:
        if not clause: F.B.add([])
        else: F.B.add(clause)
    if verbose: print('  total vars',F.B.nv,'clauses',len(F.B.clauses),flush=True)
    return F, C

def solve(m, name='kissat404', timeout_ms=None):
    t0=time.time()
    F,C=build(m,verbose=True)
    # pysat has no easy timeout; use solve_limited? We'll run external timeout or interrupt? use solver.solve_limited(expect_interrupt=True)? 
    with Solver(name=name, bootstrap_with=F.B.clauses) as S:
        res=S.solve()
        model=S.get_model() if res else None
    dt=time.time()-t0
    print(f'  m={m} solver={name} result={"SAT" if res else "UNSAT"} time={dt:.2f}s',flush=True)
    if res:
        truth={abs(x):(x>0) for x in model}
        def bitval(lit):
            if isconst(lit): return 1 if lit else 0
            return 1 if truth[abs(lit)] == (lit>0) else 0
        # careful: lit positive var: value truth[var]; negative: not truth[var]
        def valbit(x):
            if isconst(x): return int(x)
            return 1 if truth.get(x,False) else 0
        tab=[[[0]*m for _ in range(m)] for _ in range(m)]
        for i in range(m):
            for j in range(m):
                for k in range(m):
                    if i==0: tab[i][j][k]=1 if k==j else 0
                    elif j==0: tab[i][j][k]=1 if k==i else 0
                    else:
                        b0,b1=C[(i,j,k)]
                        tab[i][j][k]=(1 if valbit(b0) else 0) + 2*(1 if valbit(b1) else 0)
        return True,dt,tab
    return False,dt,None

if __name__=='__main__':
    maxm=int(sys.argv[1]) if len(sys.argv)>1 else 5
    name=sys.argv[2] if len(sys.argv)>2 else 'kissat404'
    for m in range(2,maxm+1):
        print('=== m',m,flush=True)
        sat,dt,tab=solve(m,name)
        if sat:
            json.dump({'m':m,'table':tab}, open(f'research/bd41-part2/sat_model_f3_unital_m{m}.json','w'))
            print('  saved m',m)
