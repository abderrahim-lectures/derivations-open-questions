#!/usr/bin/env python3
"""Exact coefficient-orbit counts for the residual M_3(F_4) degree-3 wall."""
from itertools import permutations

Q=4
# Elements 0,1,w,w+1; w^2=w+1. Addition is XOR.
MUL=[[0,0,0,0],[0,1,2,3],[0,2,3,1],[0,3,1,2]]
WORDS=list(permutations(range(3)))
PIDX={p:i for i,p in enumerate(WORDS)}

def permute(c,tau):
    out=[0]*6
    for i,p in enumerate(WORDS):
        out[PIDX[tuple(tau[x] for x in p)]]=c[i]
    return tuple(out)
def reverse(c):
    out=[0]*6
    for i,p in enumerate(WORDS):
        out[PIDX[tuple(reversed(p))]]=c[i]
    return tuple(out)
def scale(c,a): return tuple(MUL[a][x] for x in c)
def canon(c):
    return min(v for tau in permutations(range(3))
               for u in (permute(c,tau),reverse(permute(c,tau)))
               for v in (u,scale(u,2),scale(u,3)))
def invariants(c):
    E=c[0]^c[3]^c[4]
    O=c[1]^c[2]^c[5]
    return E,O,E^O

def main():
    classes={}
    for code in range(1,Q**6):
        x=code; c=[]
        for _ in range(6): c.append(x%Q); x//=Q
        # Normalize the first nonzero coefficient to 1, one class per F_4^* orbit.
        if next(v for v in c if v)!=1: continue
        classes.setdefault(canon(tuple(c)),[]).append(tuple(c))
    assert sum(map(len,classes.values()))==1365
    assert len(classes)==145
    stats={}
    for rep,members in classes.items():
        E,O,S=invariants(rep)
        kind="W" if E==O==0 else "exceptional" if S==0 else "elementary"
        stats.setdefault(kind,[0,0])
        stats[kind][0]+=1
        stats[kind][1]+=3*len(members)  # three nonzero scalars per normalized form
    assert stats=={"elementary":[102,3072],"W":[12,255],"exceptional":[31,768]},stats
    assert sum(v[1] for v in stats.values())==4095
    print("F_4: elements 0,1,w,w+1, w^2=w+1; exact integer arithmetic")
    print("nonzero forms=4095; normalized scalar classes=1365; full symmetry orbits=145")
    print("elementary S!=0: orbits=102 forms=3072 (full by f(x,I,I)=Sx)")
    print("W nonzero: orbits=12 forms=255 (sl_3 by Mesyan, |F_4|=4>=3)")
    print("EXCEPTIONAL WALL: orbits=31 forms=768 (S=0, E=O!=0), not settled here")
    print("naive pairs per representative=(4^9)^2=2^36=68719476736")
    print("M3F4_WALL_COUNTS_PASS")

if __name__=="__main__": main()
