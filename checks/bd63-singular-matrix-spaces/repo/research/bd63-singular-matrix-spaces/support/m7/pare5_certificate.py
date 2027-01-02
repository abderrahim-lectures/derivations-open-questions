#!/usr/bin/env python3
"""Independent exact certificate that the n=5 cyclic Pare space is not maximal over F_2."""
from itertools import product
N=5

def phi(x):
    a=[[0]*N for _ in range(N)]
    for c in range(N):
        a[c][c]^=x[(c+1)%N]
        a[(c+1)%N][c]^=x[c]
    return a
B=[[0,0,1,0,0],[0,0,1,0,0],[0,0,0,0,0],[0,0,0,0,0],[0,0,0,0,0]]

def det(a):
    a=[r[:] for r in a]
    for c in range(N):
        p=next((i for i in range(c,N) if a[i][c]),None)
        if p is None:return 0
        a[c],a[p]=a[p],a[c]
        for i in range(c+1,N):
            if a[i][c]:
                for j in range(c,N):a[i][j]^=a[c][j]
    return 1

def add(a,b):return [[a[i][j]^b[i][j] for j in range(N)] for i in range(N)]
def vec(a):return tuple(v for r in a for v in r)
basis=[phi([int(i==k) for i in range(N)]) for k in range(N)]
# Exact dimension check: enumerate the 32 vectors; B is outside iff no representation.
space=[vec(phi(x)) for x in product((0,1),repeat=N)]
assert len(set(space))==32
assert vec(B) not in set(space)
bad=[]
for x in product((0,1),repeat=N):
    a=phi(x)
    d=det(add(B,a))
    if d:bad.append(x)
    print('x='+''.join(map(str,x))+' det(B+phi(x))='+str(d))
assert not bad
print('B=')
for r in B:print(' '.join(map(str,r)))
print('CERTIFIED: dim span(phi)=5, B not in span(phi), and all 32 matrices B+phi(x) are singular over F_2.')
print('The cyclic Pare space is therefore NOT inclusion-maximal for n=5 over F_2.')
