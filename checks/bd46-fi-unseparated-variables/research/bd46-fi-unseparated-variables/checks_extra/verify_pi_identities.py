#!/usr/bin/env python3
"""Exhaustive exact checks of the matrix identities used in the solution.

For p=2,3, exhausts all pairs A,B in M_2(F_p), verifying that [A,B]^2 is
a scalar matrix, exhibits [E_12,E_21]^2 = I, verifies the standard polynomial
s_4 on all tuples of matrix units (which suffices by multilinearity), checks
the polarized central polynomial C_{12|34} on matrix units, and exhibits
explicit failures of X Y and [X,Y] as identities.
No randomness, no floating point.
"""
from itertools import permutations, product
import sys

def fadd(x,y,p): return (x+y)%p
def fsub(x,y,p): return (x-y)%p
def fneg(x,p): return (-x)%p

# matrix as tuple (a,b,c,d) = [[a,b],[c,d]]
def mmul(A,B,p):
    a,b,c,d=A; e,f,g,h=B
    return ((a*e+b*g)%p, (a*f+b*h)%p, (c*e+d*g)%p, (c*f+d*h)%p)
def madd(A,B,p):
    return tuple((x+y)%p for x,y in zip(A,B))
def msub(A,B,p):
    return tuple((x-y)%p for x,y in zip(A,B))
def mscale(c,A,p):
    return tuple((c*x)%p for x in A)
def comm(A,B,p):
    return msub(mmul(A,B,p), mmul(B,A,p), p)
def is_scalar(A,p):
    a,b,c,d=A
    return b%p==0 and c%p==0 and a%p==d%p
def all_mats(p):
    return [tuple(x) for x in product(range(p), repeat=4)]

def parity(perm):
    inv=sum(perm[i]>perm[j] for i in range(len(perm)) for j in range(i+1,len(perm)))
    return -1 if inv%2 else 1

def mat_units(p):
    # 2x2 units
    return [(1,0,0,0),(0,1,0,0),(0,0,1,0),(0,0,0,1)]

def s4_eval(A1,A2,A3,A4,p):
    mats=[A1,A2,A3,A4]
    acc=(0,0,0,0)
    for perm in permutations(range(4)):
        prod=(1,0,0,1)
        for i in perm:
            prod=mmul(prod,mats[i],p)
        coeff=parity(perm)%p
        acc=madd(acc,mscale(coeff,prod,p),p)
    return acc

def c4_1234(A1,A2,A3,A4,p):
    # [A1,A3][A2,A4]+[A1,A4][A2,A3]+[A2,A3][A1,A4]+[A2,A4][A1,A3]
    terms=[
        mmul(comm(A1,A3,p),comm(A2,A4,p),p),
        mmul(comm(A1,A4,p),comm(A2,A3,p),p),
        mmul(comm(A2,A3,p),comm(A1,A4,p),p),
        mmul(comm(A2,A4,p),comm(A1,A3,p),p),
    ]
    acc=(0,0,0,0)
    for T in terms: acc=madd(acc,T,p)
    return acc


def e_eval(A1,A2,A3,A4,p):
    # [A1,A4][A2,A3]+[A2,A3][A1,A4]
    T1=mmul(comm(A1,A4,p),comm(A2,A3,p),p)
    T2=mmul(comm(A2,A3,p),comm(A1,A4,p),p)
    return madd(T1,T2,p)

def anti(A,B,p):
    return madd(mmul(A,B,p),mmul(B,A,p),p)

def p2_eval(A1,A2,A3,A4,p):
    # characteristic-2 extra: {A2,A3}[A1,A4]+{A2,A4}[A1,A3]+{A3,A4}[A1,A2]
    T1=mmul(anti(A2,A3,p),comm(A1,A4,p),p)
    T2=mmul(anti(A2,A4,p),comm(A1,A3,p),p)
    T3=mmul(anti(A3,A4,p),comm(A1,A2,p),p)
    return madd(madd(T1,T2,p),T3,p)

def run(p):
    mats=all_mats(p)
    print(f'=== M_2(F_{p}) ===')
    # 1. [A,B]^2 scalar for all A,B
    scalar_count=0; nonzero_count=0
    for A in mats:
        for B in mats:
            C=comm(A,B,p)
            C2=mmul(C,C,p)
            assert is_scalar(C2,p), (p,A,B,C,C2)
            scalar_count += 1
            if C2 != (0,0,0,0): nonzero_count += 1
    print(f'checked {scalar_count} pairs A,B: [A,B]^2 scalar in all cases '
          f'({nonzero_count} nonzero values)')
    E11,E12,E21,E22=mat_units(p)
    C=comm(E12,E21,p); C2=mmul(C,C,p)
    assert C2 == (1,0,0,1)
    print(f'witness A=E12,B=E21: [A,B]={C}, [A,B]^2={C2}=I')
    # 2. s4 on all matrix-unit 4-tuples
    units=mat_units(p)
    count=0
    for tup in product(units, repeat=4):
        val=s4_eval(*tup,p=p)
        assert val==(0,0,0,0), (p,tup,val)
        count+=1
    print(f'checked s4 on all {count} matrix-unit 4-tuples: identically 0')
    # 3. C4 on all matrix-unit 4-tuples
    count=0
    for tup in product(units, repeat=4):
        val=c4_1234(*tup,p=p)
        assert is_scalar(val,p), (p,tup,val)
        count+=1
    print(f'checked C_{{12|34}} on all {count} matrix-unit 4-tuples: scalar')
    # 3b. E is central in every characteristic; P_2 is central in characteristic 2
    count=0
    for tup in product(units, repeat=4):
        val=e_eval(*tup,p=p)
        assert is_scalar(val,p), (p,tup,val)
        count+=1
    print(f'checked E on all {count} matrix-unit 4-tuples: scalar')
    if p == 2:
        count=0
        for tup in product(units, repeat=4):
            val=p2_eval(*tup,p=p)
            assert is_scalar(val,p), (p,tup,val)
            count+=1
        print(f'checked P_2 (char 2) on all {count} matrix-unit 4-tuples: scalar')
    # 4. failures of XY and [X,Y] as identities
    XY=mmul(E11,E12,p)
    assert XY != (0,0,0,0)
    commv=comm(E11,E12,p)
    assert commv != (0,0,0,0)
    print(f'product is not a PI: E11*E12={XY}')
    print(f'commutator is not a PI: [E11,E12]={commv}')
    return 0

def main():
    for p in (2,3):
        run(p)
    print('ALL EXACT CHECKS PASSED')
    return 0

if __name__=='__main__':
    sys.exit(main())
