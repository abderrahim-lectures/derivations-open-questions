#!/usr/bin/env python3
"""Exact degree-3 T2 coefficient scan over GF(2^m), using polynomial-basis arithmetic."""
from itertools import product
from collections import Counter

class GF2m:
    def __init__(self, m, modulus):
        self.m=m; self.q=1<<m; self.modulus=modulus; self.mask=self.q-1
        assert modulus & self.q
    def add(self,a,b): return a^b
    def mul(self,a,b):
        out=0
        while b:
            if b&1: out ^= a
            b >>= 1
            a <<= 1
            if a & self.q: a ^= self.modulus
        return out & self.mask
    def pow(self,a,n):
        out=1
        while n:
            if n&1: out=self.mul(out,a)
            a=self.mul(a,a); n>>=1
        return out
    def inv(self,a):
        assert a
        return self.pow(a,self.q-2)
    def scale(self,a,s): return self.mul(a,s)
    def sum(self,xs):
        out=0
        for x in xs: out ^= x
        return out

def rank(F,A,ncols):
    A=[[x&F.mask for x in row] for row in A if any(row)]
    r=0
    for c in range(ncols):
        piv=next((i for i in range(r,len(A)) if A[i][c]),None)
        if piv is None: continue
        A[r],A[piv]=A[piv],A[r]
        z=F.inv(A[r][c]); A[r]=[F.mul(x,z) for x in A[r]]
        for i in range(len(A)):
            if i!=r and A[i][c]:
                z=A[i][c]
                A[i]=[x^F.mul(z,y) for x,y in zip(A[i],A[r])]
        r+=1
        if r==len(A): break
    return r

def coeff_vectors(F):
    seen=set()
    for free in product(range(F.q),repeat=5):
        v=free+(F.sum(free),)  # c6=-sum=sum in char 2
        if not any(v): continue
        first=next(x for x in v if x)
        if first!=1:
            z=F.inv(first); v=tuple(F.mul(x,z) for x in v)
        seen.add(v)
    return sorted(seen)

def Cmatrix(F,v):
    c1,c2,c3,c4,c5,c6=v
    X=c2^c4; Y=c2^c3^c4^c5; Z=c3^c5
    S1=c1^c2^c3^c4; S2=c1^c2^c3^c5
    return [
      [0,X,0,0], [0,Y,0,0],
      [c1,c3^c4,c2^c5,c1], [c2,S1,c1^c3,c2],
      [0,Z,0,0], [c3,c1^c2,S2,c3], [c5,c1^c2,S2,c5],
      [0,0,Z,0], [c4,S1,c1^c3,c4],
      [c6,c3^c4,c2^c5,c6], [0,0,Y,0], [0,0,X,0],
    ]

def scan(m,modulus):
    F=GF2m(m,modulus); stats=Counter(); examples={}
    for v in coeff_vectors(F):
        c1,c2,c3,c4,c5,c6=v
        P=c1^c3^c4; Q=c1^c2^c5; B=c4^c5^c6
        case='case2' if P==Q==B==0 else ('case3' if P==Q==B else 'case1')
        alt=all(x==c1 for x in v)
        C=Cmatrix(F,v); r=rank(F,C,4)
        w1=[F.sum((row[0],row[1])) for row in C]
        w2=[F.sum((row[2],row[3])) for row in C]
        t=rank(F,list(zip(w1,w2)),2)
        expected_t={'case2':0,'case3':1,'case1':2}[case]
        assert t==expected_t,(v,case,t,P,Q,B)
        dimV=7-r if alt else 6-r
        contain=(r==t+2) and not alt
        key=(case,alt,r,t,dimV,contain)
        stats[key]+=1; examples.setdefault(key,v)
    print(f'GF(2^{m}): forms={sum(stats.values())}')
    for key,n in sorted(stats.items()): print(f'  count={n:5d} case,alt,rankC,rankW,dimV,contain={key} example={examples[key]}')
    return stats

if __name__=='__main__':
    scan(1,0b11)       # x+1 (GF2; reduction never used)
    scan(2,0b111)      # x^2+x+1
    scan(3,0b1011)     # x^3+x+1
