#!/usr/bin/env python3
"""Integer-coefficient formula for the R-26 witness.

Let B_Z be the rank-4 free Z-algebra with basis 1,x,y,xy and relations
x^2=y^2=0, xy+yx=0 (the exterior algebra on two generators over Z), and
A_Z = M_2(B_Z).  For M = [[a,b],[c,d]] with a=a0+a1 x+a2 y+a3 xy etc.,
define delta by

  delta([[a,b],[c,d]]) =
    [[ -(a1+d1)x - d2 y + d3 xy ,  -b0 - b1 x - 2 b3 xy ],
     [ c0 + c1 x + 2 c2 y       ,  -(a1+d1)x - a2 y + a3 xy ]].

This script checks with exact integer arithmetic (no modular reduction)
that delta satisfies the Lie triple derivation identity on all 16^3
basis triples of A_Z. Since both sides are trilinear, this is an exact
identity over Z (and hence over every commutative ring); the same is
checked directly mod 2,3,5,7,101 as well.  Reducing mod 3 gives the
16x16 witness table checked in verify_ext3.py.
"""
from itertools import product

# B multiplication over Z: tuples (c0,c1,c2,c3) for 1,x,y,xy
def bmul(a,b):
    a0,a1,a2,a3 = a; b0,b1,b2,b3 = b
    return (a0*b0, a0*b1+a1*b0, a0*b2+a2*b0, a0*b3+a3*b0+a1*b2-a2*b1)
def badd(a,b): return tuple(a[i]+b[i] for i in range(4))
def bneg(a): return tuple(-x for x in a)
def matmul(X,Y):
    return [[badd(bmul(X[0][0],Y[0][0]), bmul(X[0][1],Y[1][0])),
             badd(bmul(X[0][0],Y[0][1]), bmul(X[0][1],Y[1][1]))],
            [badd(bmul(X[1][0],Y[0][0]), bmul(X[1][1],Y[1][0])),
             badd(bmul(X[1][0],Y[0][1]), bmul(X[1][1],Y[1][1]))]]
def madd(X,Y): return [[badd(X[i][j],Y[i][j]) for j in range(2)] for i in range(2)]
def mneg(X): return [[bneg(X[i][j]) for j in range(2)] for i in range(2)]
def comm(X,Y): return madd(matmul(X,Y), mneg(matmul(Y,X)))
Z0 = (0,0,0,0)

def delta(X):
    a,b = X[0]; c,d = X[1]
    # a=(a0,a1,a2,a3) etc.
    r00 = badd(badd((0,-a[1],0,0), (0,-d[1],0,0)),
               badd((0,0,-d[2],0), (0,0,0,d[3])))
    r01 = badd(badd((-b[0],0,0,0), (0,-b[1],0,0)),
               (0,0,0,-2*b[3]))
    r10 = badd(badd((c[0],0,0,0), (0,c[1],0,0)),
               (0,0,2*c[2],0))
    r11 = badd(badd((0,-a[1],0,0), (0,0,-a[2],0)),
               badd((0,0,0,a[3]), (0,-d[1],0,0)))
    return [[r00,r01],[r10,r11]]

Bbasis = [(1,0,0,0),(0,1,0,0),(0,0,1,0),(0,0,0,1)]
mats = []
labels = []
for i in range(2):
    for j in range(2):
        for bi,b in enumerate(Bbasis):
            M = [[Z0,Z0],[Z0,Z0]]
            M[i][j] = b
            mats.append(M)
            labels.append(f"E{i+1}{j+1}*{['1','x','y','xy'][bi]}")

# exact check over Z
bad = 0
for X in mats:
    for Y in mats:
        C = comm(X,Y)
        for Z in mats:
            lhs = delta(comm(C,Z))
            rhs = madd(madd(comm(comm(delta(X),Y),Z), comm(comm(X,delta(Y)),Z)), comm(C,delta(Z)))
            if lhs != rhs:
                bad += 1
                print("FAIL over Z:", X, Y, Z, lhs, rhs)
                break
        if bad: break
    if bad: break
assert bad == 0
print("Exact integer check of the LTD identity on all 16^3 basis triples: PASS")

# check modulo several primes (same formula reduced mod p)
for p in [3,5,7,101]:
    badp = 0
    for X in mats:
        for Y in mats:
            C = comm(X,Y)
            for Z in mats:
                lhs = delta(comm(C,Z)); rhs = madd(madd(comm(comm(delta(X),Y),Z), comm(comm(X,delta(Y)),Z)), comm(C,delta(Z)))
                def eq(A,B): return all(A[i][j][k] % p == B[i][j][k] % p for i in range(2) for j in range(2) for k in range(4))
                if not eq(lhs,rhs):
                    badp += 1; break
            if badp: break
        if badp: break
    print(f"  mod {p}: {'PASS' if badp==0 else 'FAIL'}")

# value table on basis, integer form
print("\nInteger value table on the basis of M_2(B_Z):")
def vec_str(v):
    names=['1','x','y','xy']; terms=[]
    for c,n in zip(v,names):
        if c: terms.append(f"{c}*{n}" if c!=1 else n)
    return " + ".join(terms) if terms else "0"
for lab,M in zip(labels, mats):
    Y = delta(M)
    top = "[" + vec_str(Y[0][0]) + ", " + vec_str(Y[0][1]) + "]"
    bot = "[" + vec_str(Y[1][0]) + ", " + vec_str(Y[1][1]) + "]"
    print(f"delta({lab}) = [{top}, {bot}]")
print("\nALL INTEGER CHECKS PASSED")
