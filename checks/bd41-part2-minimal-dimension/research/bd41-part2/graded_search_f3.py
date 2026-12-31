"""Z3 search for graded local associative F3-algebras satisfying the obstruction.
Allowed degree profiles h1=2, h2<=4, h_j<=2 h_{j-1}, total dim <= maxd.
"""
import sys, time, json, itertools
from z3 import *

def search_deg(deg, timeout_ms=120000):
    d=len(deg); maxdeg=max(deg); p=3
    # integer variables c[i][j][k] for i,j>=1, deg sum <=maxdeg, deg[k]=sum
    C={}
    for i in range(1,d):
        for j in range(1,d):
            sd=deg[i]+deg[j]
            if sd>maxdeg: continue
            for k in range(1,d):
                if deg[k]==sd:
                    v=Int(f'c_{i}_{j}_{k}'); C[(i,j,k)]=v
    s=Solver(); s.set(timeout=timeout_ms)
    for v in C.values(): s.add(v>=0, v<=2)
    def pc(i,j,k):
        # linear expression for coordinate k of e_i*e_j (returns int constant or var)
        if i==0: return 1 if k==j else 0
        if j==0: return 1 if k==i else 0
        return C.get((i,j,k), 0)
    def lin_expr(coeffs):  # list of (coeff, expr) where expr int or z3
        return Sum([coeff*e for coeff,e in coeffs]) if coeffs else IntVal(0)
    # associativity equations mod3: (e_i e_j) e_k = e_i (e_j e_k)
    assoc=0
    def add_lin_term(lst,a,b):
        # a,b are python int (0/1) constants or z3 Int expressions
        if isinstance(a,int) and a%3==0: return
        if isinstance(b,int) and b%3==0: return
        if isinstance(a,int) and isinstance(b,int):
            lst.append((a*b % 3, IntVal(1)))
        elif isinstance(a,int):
            lst.append((a % 3, b))
        elif isinstance(b,int):
            lst.append((b % 3, a))
        else:
            lst.append((1, a*b))
    for i in range(d):
        for j in range(d):
            for k in range(d):
                for m in range(d):
                    left=[]; right=[]
                    for l in range(d):
                        add_lin_term(left, pc(i,j,l), pc(l,k,m))
                        add_lin_term(right, pc(j,k,l), pc(i,l,m))
                    terms=[]
                    for co,e in left: terms.append(co*e)
                    for co,e in right: terms.append(-co*e)
                    expr=Sum(terms) if terms else IntVal(0)
                    s.add(expr % 3 == 0)
                    assoc+=1
    phi=[Int(f'phi_{i}') for i in range(d)]
    for i in range(d): s.add(phi[i]>=0, phi[i]<=2)
    s.add(phi[0]==0)
    # phi([e1,e2]) != 0 mod3
    terms=[]
    for k in range(d):
        c=pc(1,2,k)
        if isinstance(c,int):
            if c: terms.append(c*phi[k])
        else: terms.append(c*phi[k])
        c=pc(2,1,k)
        if isinstance(c,int):
            if c: terms.append(-c*phi[k])
        else: terms.append(-c*phi[k])
    comm_expr=Sum(terms) if terms else IntVal(0)
    s.add((comm_expr % 3)!=0)
    # enumerate all z in F3^d with phi.z=1; z^2 !=0 vector
    pts=list(itertools.product(range(3), repeat=d))
    print('  vars',len(C),'assoc',assoc,'points',len(pts),flush=True)
    for z in pts:
        if not any(z): continue
        # phi dot z == 1 expression
        pz=Sum([z[i]*phi[i] for i in range(d) if z[i]]) if any(z) else IntVal(0)
        # square coords expressions mod3
        sqterms=[]
        for k in range(d):
            ts=[]
            for i in range(d):
                if z[i]==0: continue
                for j in range(d):
                    if z[j]==0: continue
                    c=pc(i,j,k)
                    if isinstance(c,int):
                        if c: ts.append((z[i]*z[j]*c %3)*IntVal(1))
                    else:
                        ts.append((z[i]*z[j]%3)*c)
            if ts:
                expr=Sum(ts)
                sqterms.append((expr % 3)!=0)
        # implication pz==1 -> Or(sqterms)
        if not sqterms:
            s.add(pz % 3 != 1)
        else:
            s.add(Implies(pz % 3 == 1, Or(sqterms)))
    t0=time.time(); r=s.check(); dt=time.time()-t0
    if r==sat:
        m=s.model()
        def val(e):
            if isinstance(e,int): return e%3
            return m.eval(e,model_completion=True).as_long()%3
        tab=[[[0]*d for _ in range(d)] for _ in range(d)]
        for i in range(d):
            for j in range(d):
                for k in range(d):
                    if i==0: tab[i][j][k]=1 if k==j else 0
                    elif j==0: tab[i][j][k]=1 if k==i else 0
                    else: tab[i][j][k]=val(C.get((i,j,k),0))
        phim=[val(phi[i]) for i in range(d)]
        return str(r),dt,tab,phim
    return str(r),dt,None,None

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
    timeout=int(sys.argv[2]) if len(sys.argv)>2 else 60000
    results=[]
    for d in range(3,maxd+1):
        S=d-3
        if S<1: continue
        for k in range(1,S+1):
            for parts in comps(S,k):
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
                    with open('research/bd41-part2/sat_models_f3.jsonl','a') as f:
                        f.write(json.dumps({'d':d,'parts':parts,'table':tab,'phi':phi})+'\n')
    with open('research/bd41-part2/graded_search_f3_summary.json','w') as f:
        json.dump(results,f,indent=1)
if __name__=='__main__': main()
