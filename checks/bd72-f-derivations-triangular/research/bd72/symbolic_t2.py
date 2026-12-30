#!/usr/bin/env python3
"""Exact symbolic f-derivation equations for T_2(K), degree 3 and alpha=0.

Uses SymPy over Q(c1,...,c5), with c6=-(c1+...+c5).  The output is the generic
nullspace (dim 2, the derivations) and the exact reduced 12x4 system controlling
the four diagonal/corner coordinates of a potential non-derivation.
"""
from itertools import product
import sympy as sp

c = sp.symbols('c1:6')
cs = list(c) + [-(sum(c))]
# order 123,132,213,231,312,321
ORDER=[(0,1,2),(0,2,1),(1,0,2),(1,2,0),(2,0,1),(2,1,0)]
coef={ORDER[i]:cs[i] for i in range(6)}

def mul_basis(i,j):
    out=[sp.Integer(0)]*3
    if i==0 and j==0: out[0]=1
    elif i==0 and j==1: out[1]=1
    elif i==1 and j==2: out[1]=1
    elif i==2 and j==2: out[2]=1
    return out

def mul_vec(a,b):
    out=[sp.Integer(0)]*3
    for i in range(3):
        if a[i]==0: continue
        for j in range(3):
            if b[j]==0: continue
            m=mul_basis(i,j)
            for k in range(3):
                if m[k]: out[k]+=a[i]*b[j]*m[k]
    return out

def basis(i): return [sp.Integer(1) if k==i else sp.Integer(0) for k in range(3)]

rows=[]
for tup in product(range(3),repeat=3):
    fval=[sp.Integer(0)]*3
    repl=[[[sp.Integer(0)]*3 for _ in range(3)] for _ in range(3)]
    for sig in ORDER:
        cc=coef[sig]
        if cc==0: continue
        cur=basis(tup[sig[0]])
        for pos in range(1,3): cur=mul_vec(cur,basis(tup[sig[pos]]))
        for out in range(3): fval[out]+=cc*cur[out]
        for k in range(3):
            r=sig.index(k)
            for q in range(3):
                cur2=basis(q if r==0 else tup[sig[0]])
                for pos in range(1,3):
                    idx=q if pos==r else tup[sig[pos]]
                    cur2=mul_vec(cur2,basis(idx))
                for out in range(3): repl[k][q][out]+=cc*cur2[out]
    for out in range(3):
        row=[sp.Integer(0)]*9
        for r in range(3): row[r*3+out]+=fval[r]
        for k in range(3):
            ik=tup[k]
            for q in range(3): row[ik*3+q]-=repl[k][q][out]
        if any(x!=0 for x in row): rows.append(row)

M=sp.Matrix(rows)
print("T_2(K), degree 3, four-variable f with sum(c_i)=0")
print("parameter vector (c1,...,c6) in order 123,132,213,231,312,321 with c6=-(c1+...+c5)")
print("number of scalar f-derivation equations:",M.shape[0])
print("symbolic rank over Q(c1,...,c5):",M.rank())
print("generic nullspace dimension:",9-M.rank())
print("generic nullspace basis (variables are coordinates of D(E11),D(E12),D(E22)):")
for v in M.nullspace():
    print("  ",[sp.factor(x) for x in v])

# Individual coefficients times D(M)_E and D(M)_F yield d=g=0 over a field.
# Keep variables a=D(E)_E=x0, c=D(E)_F=x2, h=D(F)_E=x6, j=D(F)_F=x8,
# and s=x1+x7=(D(E)_M+D(F)_M).  x4=D(M)_M is always free.
core=[]; sforms=set()
for row in rows:
    if all(row[j]==0 for j in [0,2,3,4,5,6,8]):
        val=sp.factor(row[1])
        if val!=0: sforms.add(val)
    else:
        r=[sp.factor(row[j]) for j in [0,2,6,8]]
        if any(x!=0 for x in r) and r not in core: core.append(r)
print("\nD(M)_E and D(M)_F vanish over any field because each c_i times each equals 0.")
print("s=x1+x7 is killed by the linear forms:", sorted(sforms,key=str))
print("It is free exactly when all six vanish; solving them gives the alternating coefficients [t,-t,-t,t,t,-t].")
print("\nReduced system C*(a,c,h,j)^T=0, with a=D(E)_E,c=D(E)_F,h=D(F)_E,j=D(F)_F:")
for i,r in enumerate(core):
    print(f"  C[{i:2d}] =",r)
C=sp.Matrix(core)
print("rank C over Q(c1,...,c5):",C.rank(),"(generic kernel is 0)")
print("\nDer(T2) is the 2-space {e=D(M)_M free; a=c=h=j=0; s=0}.")
print("Standard space Der + {gamma central, gamma(M)=0} is c=a, h=j, s=0, e free (dim 4).")
print("Thus V_f⊆Std iff every kernel vector of C has c=a and h=j, and s=0.")
