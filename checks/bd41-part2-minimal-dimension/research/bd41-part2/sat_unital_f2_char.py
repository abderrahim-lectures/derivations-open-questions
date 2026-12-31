"""Search unital F2-algebras dim m with N=infty AND an algebra character A->F2.
Equivalent (m-1 dimension) nonunital example via kernel (if m-1 unital impossible).
Uses basis e0=1, phi=e1* (phi(1)=0 case). Structure-constant variables as in sat_unital_f2."""
import sys,time,json,itertools
from sat_unital_f2 import Builder

def build_char(m, verbose=True):
    # variables c[i,j,k] for i,j>=1, k in 0..m-1
    idx={}; nv=0
    for i in range(1,m):
        for j in range(1,m):
            for k in range(m):
                nv+=1; idx[(i,j,k)]=nv
    B=Builder(start=nv)
    def pc(i,j,k):
        if i==0: return (True,k==j)
        if j==0: return (True,k==i)
        return (False,idx[(i,j,k)])
    def term(a,b):
        ca,va=a; cb,vb=b
        if ca and cb: return ('const',int(va and vb))
        if ca: return ('const',0) if not va else b
        if cb: return ('const',0) if not vb else a
        return ('var',B.and2(va,vb))
    def collect(terms):
        c=0; lits=[]
        for kind,val in terms:
            if kind=='const': c^=val
            else: lits.append(val)
        return lits,c
    # associativity (same as mode 0)
    for i in range(1,m):
        for j in range(1,m):
            for k in range(1,m):
                for out in range(m):
                    left=[]; right=[]
                    for l in range(m):
                        left.append(term(pc(i,j,l),pc(l,k,out)))
                        right.append(term(pc(j,k,l),pc(i,l,out)))
                    lL,cL=collect(left); lR,cR=collect(right)
                    B.xor_eq(lL+lR,0,const=cL^cR)
    # condition phi=e1*: all a with a1=1 have a^2 !=0 (fixed as sat_unital_f2 mode0)
    for tail in itertools.product([0,1], repeat=m-1):
        a=[0]*m; a[1]=1
        for idxpos,val in enumerate(tail):
            pos=0 if idxpos==0 else idxpos+1
            a[pos]=val
        clause=[]; auto=False
        for out in range(m):
            ts=[]
            for i in range(m):
                if not a[i]: continue
                for j in range(m):
                    if not a[j]: continue
                    ts.append(term(pc(i,j,out),('const',1)))
            lits,c0=collect(ts)
            if not lits:
                if c0: auto=True; break
            else:
                v,_=B.xor_expr(lits,0)
                clause.append(-v if c0 else v)
        if auto: continue
        if not clause: B.add([])
        else: B.add(clause)
    # comm condition coord1 of some [ei,ej] nonzero
    clause=[]; auto=False
    for i in range(1,m):
        for j in range(i+1,m):
            lits=[]; c0=0
            for x in (pc(i,j,1),pc(j,i,1)):
                kind,val=x
                if kind=='const': c0^=val
                else: lits.append(val)
            if not lits:
                if c0: auto=True; break
            else:
                v,_=B.xor_expr(lits,0)
                clause.append(-v if c0 else v)
        if auto: break
    if not auto:
        if not clause: B.add([])
        else: B.add(clause)
    # character chi: chi0=1; variables h[i] for i=1..m-1
    h=[None]+[B.newvar() for _ in range(1,m)]
    def hcoord(k): return True if k==0 else h[k]
    def and_val(c,hk):
        if c[0]:
            if not c[1]: return ('const',0)
            if isinstance(hk,bool): return ('const',int(hk))
            return ('var',hk)
        else:
            if isinstance(hk,bool):
                if hk: return ('var',c[1])
                return ('const',0)
            else:
                return ('var',B.and2(c[1],hk))
    for i in range(1,m):
        for j in range(1,m):
            ts=[]
            for k in range(m):
                ts.append(and_val(pc(i,j,k),hcoord(k)))
            lits,c0=collect(ts)
            rhs=B.and2(h[i],h[j])
            B.xor_eq(lits,rhs,const=c0)
    if verbose: print('  char formula vars',B.nv,'clauses',len(B.clauses),flush=True)
    return B,idx,h

def solve_char(m,name='kissat404'):
    from pysat.solvers import Solver
    t0=time.time(); B,idx,h=build_char(m,verbose=True)
    with Solver(name=name,bootstrap_with=B.clauses) as S:
        res=S.solve(); model=S.get_model() if res else None
    dt=time.time()-t0
    print(f'  m={m} result={"SAT" if res else "UNSAT"} time={dt:.2f}s',flush=True)
    if res:
        truth={abs(x):(x>0) for x in model}
        # extract table
        d=m; tab=[[[0]*d for _ in range(d)] for _ in range(d)]
        for i in range(d):
            for j in range(d):
                for k in range(d):
                    if i==0: tab[i][j][k]=1 if k==j else 0
                    elif j==0: tab[i][j][k]=1 if k==i else 0
                    else: tab[i][j][k]=1 if truth[idx[(i,j,k)]] else 0
        char=[1]+[1 if truth[h[i]] else 0 for i in range(1,d)]
        return True,dt,tab,char
    return False,dt,None,None

if __name__=='__main__':
    m=int(sys.argv[1]) if len(sys.argv)>1 else 6
    name=sys.argv[2] if len(sys.argv)>2 else 'kissat404'
    res,dt,tab,char=solve_char(m,name)
    if res:
        json.dump({'m':m,'table':tab,'char':char},open(f'.scratch/unital_f2_char_m{m}.json','w'))
