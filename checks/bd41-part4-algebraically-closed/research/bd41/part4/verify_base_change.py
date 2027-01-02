#!/usr/bin/env python3
"""Exact base-change warning: N=infinity is not preserved by field extension.

D = K[t;sigma]/(t^3), K=F_4=F_2[w]/(w^2+w+1), sigma Frobenius (w->w^2=w+1).
Over F_2: dim 6, |S|=4, dim span S=2, dim[A,A]=3, N=infinity.
After scalar extension to F_4: dim 6, |S|=112, dim span S=4, dim[A,A]=3,
[A,A] subset span S, so N is finite. This refutes the naive base-change
shortcut for finite-field models.
"""
import itertools, json
from pathlib import Path

# F4 arithmetic: elements 0,1,a,b with a=2=w, b=3=w+1; w^2=w+1.
add4=[[i^j for j in range(4)] for i in range(4)]
# build mul table using polynomial representation 0,1,a,a+1 mod a^2+a+1
def pmul(x,y):
    # x,y bits length2 for 1,a
    x0,x1=x&1,(x>>1)&1; y0,y1=y&1,(y>>1)&1
    c0=x0*y0; c1=x0*y1+x1*y0; c2=x1*y1
    # a^2 = a+1
    c0=(c0+c2)%2; c1=(c1+c2)%2
    return (c0 | (c1<<1))
mul4=[[pmul(i,j) for j in range(4)] for i in range(4)]

# D basis over F2: [1, w, t, w t, t^2, w t^2] indices 0..5
# K coefficients: K elements c0+c1 w. sigma(w)=w+1 => sigma(c0+c1w)=c0+c1(w+1)=(c0+c1)+c1 w.
def sigmaK(v): # v=(c0,c1)
    return ((v[0]+v[1])%2, v[1]%2)
def mulK(v,w):
    # (v0+v1 w)(w0+w1 w), w^2=w+1
    a,b=v; c,d=w
    return ((a*c+b*d)%2, (a*d+b*c+b*d)%2)
def addK(v,w): return ((v[0]+w[0])%2,(v[1]+w[1])%2)

# 6x6 table over integers mod2 for D: e_{d,i}=K_i t^d, d=0,1,2, i=0,1
T=[[[0]*6 for _ in range(6)] for __ in range(6)]
def idx(d,i): return d*2+i
for d1 in range(3):
  for i in range(2):
    for d2 in range(3):
      for j in range(2):
        if d1+d2>=3: continue
        # K_i * sigma^{d1}(K_j)
        ki=[1 if r==i else 0 for r in range(2)]
        kj=[1 if r==j else 0 for r in range(2)]
        for _ in range(d1): kj=sigmaK(kj)
        pr=mulK(ki,kj)
        base=idx(d1+d2,0)
        for r in range(2):
            T[idx(d1,i)][idx(d2,j)][base+r]=pr[r]
# verify associativity over F2 and F4
for mod in (2,4):
    def mulx(x,y):
        out=[0]*6
        for i in range(6):
            if x[i]:
                for j in range(6):
                    if y[j]:
                        c=x[i]*y[j]
                        if mod==2: c%=2
                        else: c=mul4[c%4][1] if False else None
                        # do generic: multiply field elements
        return out
    # generic finite field multiplication
    if mod==2: addf=lambda a,b:(a+b)%2; mulf=lambda a,b:(a*b)%2
    else: addf=lambda a,b:add4[a][b]; mulf=lambda a,b:mul4[a][b]
    def mulv(x,y):
        out=[0]*6
        for i in range(6):
            if x[i]:
                for j in range(6):
                    if y[j]:
                        c=mulf(x[i],y[j])
                        for k in range(6):
                            if T[i][j][k]: out[k]=addf(out[k],c)
        return out
    E=[[1 if j==i else 0 for j in range(6)] for i in range(6)]
    for i,j,k in itertools.product(range(6),repeat=3):
        assert mulv(mulv(E[i],E[j]),E[k])==mulv(E[i],mulv(E[j],E[k]))
    q=mod if mod==2 else 4
    # enumerate q^6 elements (q=4 =>4096)
    def gen(n):
        if n==1:
            for v in range(q): yield [v]
        else:
            for v in gen(n-1):
                for c in range(q): yield v+[c]
    S=[]; comm=[]
    for x in gen(6):
        if any(x) and all(z==0 for z in mulv(x,x)): S.append(x)
    for i in range(6):
        for j in range(i+1,6):
            c=[ (T[i][j][k]-T[j][i][k])%q for k in range(6)]
            if any(c): comm.append(c)
    def rank_mod(rows,q):
        # use prime or field4; implement rref using field ops
        R=[row[:] for row in rows]; m=len(R); n=len(R[0]) if m else 0; rank=0; piv=[]
        if q==2:
            inv=lambda a:a
        else:
            inv=lambda a: 0 if a==0 else (1 if a==1 else (3 if a==2 else 2))
        for col in range(n):
            p=None
            for r in range(rank,m):
                if R[r][col]: p=r; break
            if p is None: continue
            R[rank],R[p]=R[p],R[rank]
            iv=inv(R[rank][col]); R[rank]=[mulf(iv,x) for x in R[rank]]
            for r in range(m):
                if r!=rank and R[r][col]:
                    f=R[r][col]; R[r]=[addf(R[r][j],mulf(f,R[rank][j])) for j in range(n)]
            rank+=1
            if rank==m: break
        return rank
    dimS=rank_mod(S,q); dimC=rank_mod(comm,q); dimSC=rank_mod(S+comm,q)
    print(f"field {'F2' if q==2 else 'F4'}: |S|={len(S)+1}, dim S={dimS}, dim C={dimC}, dim(S+C)={dimSC}, N_inf={dimSC>dimS}")
    if q==2:
        assert len(S)+1==4 and dimS==2 and dimC==3 and dimSC==4 and dimSC>dimS
    else:
        assert len(S)+1==112 and dimS==4 and dimC==3 and dimSC==4 and not (dimSC>dimS)
print("BASE-CHANGE COUNTEREXAMPLE CHECKS PASSED")
