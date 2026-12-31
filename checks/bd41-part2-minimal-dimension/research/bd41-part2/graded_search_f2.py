"""Z3 exact search for graded local associative F2-algebras of dimension <= D
generated in degree 1 with A_0=F, dim A_1=2, satisfying the obstruction:
exists phi with phi([e1,e2])=1 and phi(z)=0 for all z with z^2=0.
"""
import sys, time, json
from z3 import *

def search_deg(deg, timeout_ms=120000):
    d=len(deg); maxdeg=max(deg)
    C=[[[False]*d for _ in range(d)] for _ in range(d)]
    vars=[]
    for i in range(1,d):
        for j in range(1,d):
            sd=deg[i]+deg[j]
            for k in range(1,d):
                if deg[k]==sd and sd<=maxdeg:
                    b=Bool(f'c_{i}_{j}_{k}'); C[i][j][k]=b; vars.append(b)
    def pc(i,j,k):
        if i==0: return BoolVal(k==j)
        if j==0: return BoolVal(k==i)
        return C[i][j][k]
    def xorlist(L):
        if not L: return BoolVal(False)
        # simplify constants
        cnt=0; rest=[]
        for t in L:
            if is_true(t): cnt^=1
            elif is_false(t): pass
            else: rest.append(t)
        if not rest: return BoolVal(bool(cnt))
        acc=rest[0]
        for t in rest[1:]: acc=Xor(acc,t)
        return Not(acc) if cnt else acc
    s=Solver(); s.set(timeout=timeout_ms)
    # associativity: (e_i e_j) e_k = e_i (e_j e_k)
    assoc=0
    def add_bool_term(lst,a,b):
        if is_false(a) or is_false(b): return
        if is_true(a) and is_true(b): lst.append(BoolVal(True))
        elif is_true(a): lst.append(b)
        elif is_true(b): lst.append(a)
        else: lst.append(And(a,b))
    for i in range(d):
        for j in range(d):
            for k in range(d):
                for m in range(d):
                    left=[]; right=[]
                    for l in range(d):
                        add_bool_term(left, pc(i,j,l), pc(l,k,m))
                        add_bool_term(right, pc(j,k,l), pc(i,l,m))
                    s.add(xorlist(left)==xorlist(right)); assoc+=1
    phi=[Bool(f'phi_{i}') for i in range(d)]
    # phi([e1,e2]) = 1: sum (c12k+c21k) phi_k = 1
    terms=[]
    for k in range(d):
        for (i,j) in [(1,2),(2,1)]:
            c=pc(i,j,k)
            if is_false(c): continue
            if is_true(c): terms.append(phi[k])
            else: terms.append(And(c,phi[k]))
    s.add(xorlist(terms))
    # for all z in F2^d: z^2=0 => phi(z)=0
    for mask in range(1<<d):
        zbits=[(mask>>i)&1 for i in range(d)]
        prem=[]
        for k in range(d):
            ts=[]
            for i in range(d):
                if not zbits[i]: continue
                for j in range(d):
                    if not zbits[j]: continue
                    c=pc(i,j,k)
                    if is_false(c): continue
                    if is_true(c): ts.append(BoolVal(True))
                    else: ts.append(c)
            if ts: prem.append(xorlist(ts))
        sqzero=BoolVal(True) if not prem else And([Not(p) for p in prem])
        phit=[phi[i] for i in range(d) if zbits[i]]
        if not phit: continue  # phi(0)=0 automatic
        phiz=xorlist(phit)
        s.add(Implies(sqzero, Not(phiz)))
    t0=time.time(); r=s.check(); dt=time.time()-t0
    tab=None; phim=None
    if r==sat:
        m=s.model()
        tab=[[[0]*d for _ in range(d)] for _ in range(d)]
        for i in range(d):
            for j in range(d):
                for k in range(d):
                    if i==0: tab[i][j][k]=1 if k==j else 0
                    elif j==0: tab[i][j][k]=1 if k==i else 0
                    elif isinstance(C[i][j][k],bool): tab[i][j][k]=0
                    else: tab[i][j][k]=1 if is_true(m.eval(C[i][j][k],model_completion=True)) else 0
        phim=[1 if is_true(m.eval(phi[i],model_completion=True)) else 0 for i in range(d)]
    return str(r), dt, tab, phim

def degs_from_parts(parts):
    deg=[0,1,1]
    for k,sz in enumerate(parts,start=2): deg += [k]*sz
    return deg

def comps(n,k,prefix=[]):
    if k==1:
        if n>=1: yield prefix+[n]
        return
    for x in range(1,n-k+2): yield from comps(n-x,k-1,prefix+[x])

def main():
    maxd=int(sys.argv[1]) if len(sys.argv)>1 else 7
    timeout=int(sys.argv[2]) if len(sys.argv)>2 else 30000
    results=[]
    for d in range(3,maxd+1):
        S=d-3  # sum h2+h3+...
        if S<1: continue
        for k in range(1,S+1):
            for parts in comps(S,k):
                # constraints h2<=4, h_j <=2 h_{j-1}
                h=[2]+list(parts)
                ok=True
                if h[1]>4: ok=False
                for idx in range(2,len(h)):
                    if h[idx] > 2*h[idx-1]: ok=False
                if not ok: continue
                deg=degs_from_parts(parts)
                print('d',d,'parts',parts,'h',h,flush=True)
                st,dt,tab,phi=search_deg(deg,timeout)
                print('  ->',st,'%.2fs'%dt,flush=True)
                results.append({'d':d,'parts':parts,'status':st,'time':dt})
                if st=='sat':
                    with open('research/bd41-part2/sat_models_f2.jsonl','a') as f:
                        f.write(json.dumps({'d':d,'parts':parts,'table':tab,'phi':phi})+'\n')
    json.dump(results,open('research/bd41-part2/graded_search_f2_summary.json','w'),indent=1)
if __name__=='__main__': main()
