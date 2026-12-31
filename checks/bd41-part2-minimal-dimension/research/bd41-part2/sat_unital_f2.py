"""Exact SAT search over ALL unital associative F2-algebras of dimension m
with a functional phi vanishing on S(A) and nonzero on a commutator.

Normalization: basis e_0=1, e_1,...,e_{m-1}; phi = coefficient of e_1.
Condition: for every a in F2^m with a_1=1, a^2 != 0.
            some pair i<j has coefficient of e_1 in [e_i,e_j] equal 1.
No rounding/randomness; exact CNF + CaDiCaL.
"""
from __future__ import annotations
from collections import Counter
import itertools, sys, time, json

class Builder:
    def __init__(self, start=0):
        self.nv = start
        self.clauses = []
        self.and_cache = {}
    def newvar(self):
        self.nv += 1
        return self.nv
    def add(self, cl): self.clauses.append(cl)
    def AND(self, x, y, const_x=None, const_y=None):
        # not used with constants directly here; see add_term
        raise NotImplementedError
    def and2(self, x, y):
        if x == y: return x
        key=(x,y) if x<y else (y,x)
        if key in self.and_cache: return self.and_cache[key]
        z=self.newvar(); self.add([-z,x]); self.add([-z,y]); self.add([z,-x,-y])
        self.and_cache[key]=z; return z
    def xor2(self,x,y):
        if x==y: return None  # constant 0
        z=self.newvar()
        self.add([x,y,-z]); self.add([-x,-y,-z]); self.add([x,-y,z]); self.add([-x,y,z])
        return z
    def xor_expr(self, lits, const=0):
        """Return (var_or_None, const) representing XOR(lits) XOR const."""
        cnt=Counter(lits)
        L=sorted(v for v,c in cnt.items() if c%2==1)
        if const: const%=2
        if len(L)==0: return None,const
        acc=L[0]
        for i in range(1,len(L)):
            acc=self.xor2(acc,L[i])
            if acc is None:
                # xor2 returned None only if equal; not here since Counter distinct
                raise RuntimeError('xor2 None unexpected')
        return acc,const
    def xor_eq(self, lits, rhs, const=0):
        """Assert XOR(lits) XOR const = rhs (rhs 0/1)."""
        cnt=Counter(lits)
        L=sorted(v for v,c in cnt.items() if c%2==1)
        target=(rhs ^ (const%2))&1
        if len(L)==0:
            if target: self.add([])
            return
        if len(L)==1:
            self.add([L[0]] if target else [-L[0]])
            return
        acc=L[0]
        for i in range(1,len(L)-1):
            acc=self.xor2(acc,L[i])
        a,b=acc,L[-1]
        if target: self.add([a,b]); self.add([-a,-b])
        else: self.add([-a,b]); self.add([a,-b])

def build(m, verbose=True, mode=0):
    # mode 0: phi=e1* (phi(1)=0); mode 1: phi=e0* (phi(1)=1)
    # variables c(i,j,k) for i,j in 1..m-1, k in 0..m-1
    idx={}
    nv=0
    for i in range(1,m):
        for j in range(1,m):
            for k in range(m):
                nv+=1; idx[(i,j,k)]=nv
    B=Builder(start=nv)
    def pc(i,j,k):
        # returns (const_bool True/False) OR ('var',id)? use tuple (is_const,val)
        if i==0: return (True, k==j)
        if j==0: return (True, k==i)
        return (False, idx[(i,j,k)])
    def add_term(lst, a, b):
        # a,b are (is_const,val); append variable id for a AND b, or handle constant
        # We'll maintain lst as list of (const_parity, var_list) contributions? Simpler:
        # Represent boolean expression terms; if either const False skip; if both const True toggle parity via special token -1? 
        # We use a separate mechanism: collect constants separately.
        pass
    # Better: helper returns ('const',0/1) or ('var',id); we combine AND:
    def term(a,b):
        ca,va=a; cb,vb=b
        if ca and cb: return ('const', int(va and vb))
        if ca:
            return ('const',0) if not va else b
        if cb:
            return ('const',0) if not vb else a
        return ('var', B.and2(va,vb))
    def collect_terms(terms):
        const=0; lits=[]
        for t in terms:
            kind,val=t
            if kind=='const': const^=val
            else: lits.append(val)
        return lits,const
    # associativity
    assoc=0
    for i in range(1,m):
        for j in range(1,m):
            for k in range(1,m):
                for out in range(m):
                    left=[]; right=[]
                    for l in range(m):
                        left.append(term(pc(i,j,l), pc(l,k,out)))
                        right.append(term(pc(j,k,l), pc(i,l,out)))
                    litsL,cL=collect_terms(left); litsR,cR=collect_terms(right)
                    B.xor_eq(litsL+litsR, 0, const=cL^cR)
                    assoc+=1
    if verbose: print('  assoc eq',assoc,'vars now',B.nv,flush=True)
    # condition: all a with phi(a)=1: a^2 != 0
    fib = 1 if mode==0 else 0
    other_positions = [i for i in range(m) if i != fib]
    for tail in itertools.product([0,1], repeat=m-1):
        a=[0]*m; a[fib]=1
        for idxpos,val in enumerate(tail):
            a[other_positions[idxpos]]=val
        clause=[]; automatic=False
        for out in range(m):
            ts=[]
            for i in range(m):
                if not a[i]: continue
                for j in range(m):
                    if not a[j]: continue
                    ts.append(term(pc(i,j,out), ('const',1)))
            lits,c0=collect_terms(ts)
            # coordinate = XOR(lits) XOR c0; requirement: at least one coordinate = 1
            if not lits:
                if c0: automatic=True; break
                # else coordinate identically 0: contributes nothing
            else:
                v,_=B.xor_expr(lits,0)
                clause.append(-v if c0 else v)
        if automatic: continue
        if not clause:
            B.add([])
        else:
            B.add(clause)
    if verbose: print('  condition done vars',B.nv,'clauses',len(B.clauses),flush=True)
    # commutator condition: some pair i<j in 1..m-1 has phi([e_i,e_j]) nonzero
    cout = 1 if mode==0 else 0
    comm_clause=[]; comm_auto=False
    for i in range(1,m):
        for j in range(i+1,m):
            lits=[]; c0=0
            for x in (pc(i,j,cout), pc(j,i,cout)):
                kind,val=x
                if kind=='const': c0^=val
                else: lits.append(val)
            if not lits:
                if c0: comm_auto=True; break
            else:
                v,_=B.xor_expr(lits,0)
                comm_clause.append(-v if c0 else v)
        if comm_auto: break
    if not comm_auto:
        if not comm_clause: B.add([])
        else: B.add(comm_clause)
    if verbose: print('  total vars',B.nv,'clauses',len(B.clauses),flush=True)
    return B, idx

def solve(m, name='cadical153', verbose=True, mode=0):
    from pysat.solvers import Solver
    B,idx=build(m,verbose=verbose,mode=mode)
    t0=time.time()
    with Solver(name=name, bootstrap_with=B.clauses) as S:
        res=S.solve()
        model=S.get_model() if res else None
    dt=time.time()-t0
    if verbose: print(f'  m={m} result={"SAT" if res else "UNSAT"} time={dt:.1f}s',flush=True)
    if res:
        vals={}
        # model list literal index: model var i true if >0
        truth={abs(x): (x>0) for x in model}
        d=m
        tab=[[[0]*d for _ in range(d)] for _ in range(d)]
        for i in range(d):
            for j in range(d):
                for k in range(d):
                    if i==0: tab[i][j][k]=1 if k==j else 0
                    elif j==0: tab[i][j][k]=1 if k==i else 0
                    else: tab[i][j][k]=1 if truth[idx[(i,j,k)]] else 0
        return res,dt,tab
    return res,dt,None

if __name__=='__main__':
    m=int(sys.argv[1]) if len(sys.argv)>1 else 4
    mode=int(sys.argv[2]) if len(sys.argv)>2 else 0
    res,dt,tab=solve(m,mode=mode)
    if res:
        print(json.dumps({'m':m,'mode':mode,'table':tab}))
