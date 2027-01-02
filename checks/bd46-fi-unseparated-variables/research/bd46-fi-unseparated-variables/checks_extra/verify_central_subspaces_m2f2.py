#!/usr/bin/env python3
"""
Exhaustive exact check of the central subspace decomposition theorem for
R=End(F_2^2)=M_2(F_2), n=1 (k=2), over all 67 x 67 pairs of subspaces
A,B <= R (since R^n=R has F_2-dimension 4, 67 subspaces).

Condition: u*v is scalar for all u in A, v in B (i.e. AB subset F_2 I).
Theorem predicts (n=1): either AB=0 (all products zero), or there exist
u0 in A, v0 in B with u0*v0=I and A=span(u0), B=span(v0) (1-dim lines).
We check this equivalence exhaustively by exact linear algebra.
"""
from itertools import combinations, product

def mul(x,y):
    a,b,c,d = (x>>0)&1,(x>>1)&1,(x>>2)&1,(x>>3)&1
    e,f,g,h = (y>>0)&1,(y>>1)&1,(y>>2)&1,(y>>3)&1
    return (((a*e+b*g)&1)<<0)|(((a*f+b*h)&1)<<1)|(((c*e+d*g)&1)<<2)|(((c*f+d*h)&1)<<3)

def is_scalar(x):
    a,b,c,d = (x>>0)&1,(x>>1)&1,(x>>2)&1,(x>>3)&1
    return b==0 and c==0 and a==d

I2 = 1 | (1<<3)  # encoding of identity matrix bits (1,0,0,1)=9

def all_subspaces_f2_4():
    spaces=set()
    for r in range(5):
        for pivots in combinations(range(4), r):
            free=[(i,j) for i in range(r) for j in range(4) if j>pivots[i] and j not in pivots]
            for bits in product([0,1], repeat=len(free)):
                rows=[]
                for i in range(r):
                    row=1<<pivots[i]
                    rows.append(row)
                for ((i,j),val) in zip(free,bits):
                    if val: rows[i]|=1<<j
                spaces.add(tuple(rows))
    return sorted(spaces)

def elems_of_basis(basis):
    # all F_2 linear combinations of basis int vectors
    out=[0]
    for b in basis:
        out += [x^b for x in out]
    return out

def zero_or_line_pair(A,B):
    """Check theorem's conclusion for n=1,k=2 on M_2(F_2)."""
    # condition AB scalar
    basisA=A; basisB=B
    scalar_cond = all(is_scalar(mul(x,y)) for x in basisA for y in basisB)
    # check conclusion
    ABzero = all(mul(x,y)==0 for x in basisA for y in basisB)
    if ABzero:
        concl = True
    else:
        # must be 1-dim lines A=span u0, B=span v0 with u0*v0=I
        if len(A)!=1 or len(B)!=1:
            concl = False
        else:
            # nonzero element of each line is the last basis vector (A[0])
            u0=A[0]; v0=B[0]
            concl = (mul(u0,v0)==I2)  # I in F2 encoding bits (1,0,0,1)=1+8=9
    return scalar_cond, concl, ABzero

if __name__=="__main__":
    I2 = 1 | (1<<3)  # 9
    spaces=all_subspaces_f2_4()
    assert len(spaces)==67, len(spaces)
    total=0; cond_true=0; mismatches=0; zero_cases=0; line_cases=0
    for A in spaces:
        for B in spaces:
            total+=1
            sc,co,az=zero_or_line_pair(A,B)
            if sc: cond_true+=1
            if sc!=co:
                mismatches+=1
                print("MISMATCH",A,B,sc,co,az)
            if sc and az: zero_cases+=1
            if sc and not az: line_cases+=1
    print("k=2,n=1,M_2(F_2): total subspace pairs =", total)
    print("pairs with AB subset F_2 I =", cond_true)
    print("  of which AB=0 =", zero_cases)
    print("  of which nonzero scalar line pairs =", line_cases)
    print("mismatches with decomposition theorem =", mismatches)
    assert mismatches==0
