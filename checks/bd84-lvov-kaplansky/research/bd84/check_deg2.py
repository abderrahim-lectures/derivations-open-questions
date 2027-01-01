#!/usr/bin/env python3
"""Correct degree-2 scan on M_d(F_p): f = c0 x1x2 + c1 x2x1."""
from itertools import product

def mulmat(A,B,p,d):
    return tuple(tuple(sum(A[i][k]*B[k][j] for k in range(d))%p for j in range(d)) for i in range(d))
def enc(M,p,d):
    x=0
    for i in range(d):
        for j in range(d): x=x*p+M[i][j]
    return x
def dec(x,p,d):
    e=[0]*(d*d)
    for k in range(d*d-1,-1,-1): e[k]=x%p; x//=p
    return tuple(tuple(e[i*d+j] for j in range(d)) for i in range(d))
def addmat(A,B,p,d): return tuple(tuple((A[i][j]+B[i][j])%p for j in range(d)) for i in range(d))
def scal(A,c,p,d): return tuple(tuple((c*A[i][j])%p for j in range(d)) for i in range(d))

def scan(p,d):
    n=p**(d*d)
    els=[dec(x,p,d) for x in range(n)]
    encs={M:i for i,M in enumerate(els)}
    addt=[[encs[addmat(els[a],els[b],p,d)] for b in range(n)] for a in range(n)]
    mult=[[encs[mulmat(els[a],els[b],p,d)] for b in range(n)] for a in range(n)]
    scale=[[encs[scal(els[a],c,p,d)] for a in range(n)] for c in range(p)]
    tz=set(encs[M] for M in els if sum(M[i][i] for i in range(d))%p==0)
    print(f"M_{d}(F_{p}) degree 2: |A|={n}, trace-zero={len(tz)}")
    for c in product(range(p),repeat=2):
        im=set()
        for a in range(n):
            for b in range(n):
                v=0
                if c[0]: v=addt[v][scale[c[0]][mult[a][b]]]
                if c[1]: v=addt[v][scale[c[1]][mult[b][a]]]
                im.add(v)
        ok=all(addt[u][v] in im for u in im for v in im)
        tag="..."
        if len(im)==1: tag="{0}"
        elif len(im)==n: tag="all M_d"
        elif im==tz: tag="sl_d (trace-zero)"
        print(f"  coeffs {c}: |image|={len(im)} closed={ok} {tag}")

scan(2,2); scan(3,2); scan(2,3)
