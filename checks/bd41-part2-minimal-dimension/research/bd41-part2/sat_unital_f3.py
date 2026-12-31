"""Exact Z3 search over ALL unital associative F3-algebras of dimension m with
a functional phi vanishing on S(A) and nonzero on a commutator.

Basis e_0=1, e_1,...,e_{m-1}; phi = coordinate of e_1.
Condition: every a with a_1=1 has a^2 != 0; some commutator [e_i,e_j]
has coefficient of e_1 nonzero.
"""
import sys,time,json,itertools
from z3 import *

def build(m, timeout_ms=60000):
    d=m
    C={}
    for i in range(1,d):
        for j in range(1,d):
            for k in range(d):
                C[(i,j,k)]=Int(f'c_{i}_{j}_{k}')
    s=Solver(); s.set(timeout=timeout_ms)
    for v in C.values(): s.add(v>=0, v<=2)
    def pc(i,j,k):
        if i==0: return 1 if k==j else 0
        if j==0: return 1 if k==i else 0
        return C[(i,j,k)]
    def add_product(lst,a,b):
        # append z3 expression a*b (a,b int constants or Int expressions) modulo later
        if isinstance(a,int):
            if a%3==0: return
            if isinstance(b,int): lst.append((a*b)%3)
            else: lst.append(a*b)
        elif isinstance(b,int):
            if b%3==0: return
            lst.append(b*a)
        else:
            lst.append(a*b)
    # associativity
    assoc=0
    for i in range(1,d):
        for j in range(1,d):
            for k in range(1,d):
                for out in range(d):
                    terms=[]
                    for l in range(d):
                        add_product(terms, pc(i,j,l), pc(l,k,out))
                        add_product(terms, pc(j,k,l), pc(i,l,out))  # will negate below separately
                    # Oops need signs; rebuild separately
                    termsL=[]; termsR=[]
                    for l in range(d):
                        add_product(termsL, pc(i,j,l), pc(l,k,out))
                        add_product(termsR, pc(j,k,l), pc(i,l,out))
                    exprL=Sum(termsL) if termsL else IntVal(0)
                    exprR=Sum(termsR) if termsR else IntVal(0)
                    s.add((exprL - exprR) % 3 == 0)
                    assoc+=1
    if True: print('  assoc',assoc,'vars',len(C),flush=True)
    # condition: all a in F3^d with a[1]=1 have a^2 !=0
    pts=0
    for tail in itertools.product(range(3), repeat=d-1):
        a=[0]*d; a[1]=1
        # tail fills indices 0,2,3,...,d-1
        for idxpos,val in enumerate(tail):
            pos=0 if idxpos==0 else idxpos+1
            a[pos]=val
        coords=[]
        for out in range(d):
            terms=[]
            for i in range(d):
                if a[i]==0: continue
                for j in range(d):
                    if a[j]==0: continue
                    coeff=(a[i]*a[j])%3
                    c=pc(i,j,out)
                    if isinstance(c,int):
                        if c: terms.append((coeff*c)%3)
                    else:
                        terms.append(coeff*c)
            expr=Sum(terms) if terms else IntVal(0)
            coords.append(expr % 3 != 0)
        s.add(Or(coords))
        pts+=1
    print('  condition points',pts,'clauses count',len(s.assertions()),flush=True)
    # commutator condition: exists pair i<j (i,j>=1) with coord1 of [ei,ej] !=0
    comms=[]
    for i in range(1,d):
        for j in range(i+1,d):
            termsL=[]; termsR=[]
            add_product(termsL, pc(i,j,1), 1)
            add_product(termsR, pc(j,i,1), 1)
            eL=Sum(termsL) if termsL else IntVal(0)
            eR=Sum(termsR) if termsR else IntVal(0)
            comms.append((eL-eR) % 3 != 0)
    if not comms:
        s.add(False)
    else:
        s.add(Or(comms))
    return s, C

def solve(m, timeout_ms=60000):
    t0=time.time()
    s,C=build(m,timeout_ms)
    r=s.check(); dt=time.time()-t0
    print(f'  m={m} result={r} time={dt:.2f}s',flush=True)
    if r==sat:
        md=s.model()
        def val(x):
            if isinstance(x,int): return x%3
            return md.eval(x,model_completion=True).as_long()%3
        d=m
        tab=[[[0]*d for _ in range(d)] for _ in range(d)]
        for i in range(d):
            for j in range(d):
                for k in range(d):
                    if i==0: tab[i][j][k]=1 if k==j else 0
                    elif j==0: tab[i][j][k]=1 if k==i else 0
                    else: tab[i][j][k]=val(C[(i,j,k)])
        return True,dt,tab
    return False,dt,None

if __name__=='__main__':
    maxm=int(sys.argv[1]) if len(sys.argv)>1 else 6
    to=int(sys.argv[2]) if len(sys.argv)>2 else 60000
    for m in range(2,maxm+1):
        print('=== m',m,flush=True)
        sat,dt,tab=solve(m,to)
        if sat:
            open(f'research/bd41-part2/sat_model_f3_unital_m{m}.json','w').write(json.dumps({'m':m,'table':tab}))
            print('  saved model')
