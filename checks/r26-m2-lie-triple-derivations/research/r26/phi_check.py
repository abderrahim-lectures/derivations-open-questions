#!/usr/bin/env python3
"""Exact check of the alternative even/odd witness Phi over Z (and mod 3,5,7).

B_Z = exterior algebra on x,y over Z, A_Z=M_2(B_Z), B_Z = B0 + B1 with
B0=<1,xy>, B1=<x,y>.  For X=[[a,b],[c,d]] write each entry as its even +
odd components; define

  Phi(X) = [[ d1 - a0 - d0,  -b0 - 2 b1 ],
            [ c0,             a1 - a0 - d0 ]].

Checks all 16^3 basis triples exactly over Z (hence over every commutative
ring), prints the F_3 value table and the key values used in the parity proof
Phi(E11)=-I, Phi(E11*x)=E22*x.
"""
from itertools import product

def bmul(a,b):
    a0,a1,a2,a3=a; b0,b1,b2,b3=b
    return (a0*b0,a0*b1+a1*b0,a0*b2+a2*b0,a0*b3+a3*b0+a1*b2-a2*b1)
def badd(a,b): return tuple(a[i]+b[i] for i in range(4))
def bneg(a): return tuple(-x for x in a)
def bscale(c,a): return tuple(c*x for x in a)
def matmul(X,Y):
    return [[badd(bmul(X[0][0],Y[0][0]),bmul(X[0][1],Y[1][0])),badd(bmul(X[0][0],Y[0][1]),bmul(X[0][1],Y[1][1]))],
            [badd(bmul(X[1][0],Y[0][0]),bmul(X[1][1],Y[1][0])),badd(bmul(X[1][0],Y[0][1]),bmul(X[1][1],Y[1][1]))]]
def madd(X,Y): return [[badd(X[i][j],Y[i][j]) for j in range(2)] for i in range(2)]
def mneg(X): return [[bneg(X[i][j]) for j in range(2)] for i in range(2)]
def comm(X,Y): return madd(matmul(X,Y),mneg(matmul(Y,X)))
def even(a): return (a[0],0,0,a[3])
def odd(a): return (0,a[1],a[2],0)
Z0=(0,0,0,0)
def Phi(X):
    a,b=X[0]; c,d=X[1]
    a0,a1=even(a),odd(a); b0,b1=even(b),odd(b); c0,c1=even(c),odd(c); d0,d1=even(d),odd(d)
    return [[badd(d1,badd(bneg(a0),bneg(d0))),
             badd(bneg(b0),bscale(-2,b1))],
            [c0,
             badd(a1,badd(bneg(a0),bneg(d0)))]]

Bbasis=[(1,0,0,0),(0,1,0,0),(0,0,1,0),(0,0,0,1)]
mats=[]; labels=[]
for i in range(2):
    for j in range(2):
        for bi,b in enumerate(Bbasis):
            M=[[Z0,Z0],[Z0,Z0]]; M[i][j]=b
            mats.append(M); labels.append(f"E{i+1}{j+1}*{['1','x','y','xy'][bi]}")

bad=0
for X in mats:
    for Y in mats:
        C=comm(X,Y)
        for Z in mats:
            lhs=Phi(comm(C,Z))
            rhs=madd(madd(comm(comm(Phi(X),Y),Z),comm(comm(X,Phi(Y)),Z)),comm(C,Phi(Z)))
            if lhs!=rhs:
                bad+=1; print("FAIL",X,Y,Z,lhs,rhs); break
        if bad: break
    if bad: break
assert bad==0
print("Exact integer check of Phi on all 16^3 basis triples: PASS")
for p in [3,5,7]:
    badp=0
    for X in mats:
        for Y in mats:
            C=comm(X,Y)
            for Z in mats:
                lhs=Phi(comm(C,Z)); rhs=madd(madd(comm(comm(Phi(X),Y),Z),comm(comm(X,Phi(Y)),Z)),comm(C,Phi(Z)))
                def eq(A,B): return all(A[i][j][k]%p==B[i][j][k]%p for i in range(2) for j in range(2) for k in range(4))
                if not eq(lhs,rhs): badp+=1; break
            if badp: break
        if badp: break
    print(f"  mod {p}: {'PASS' if badp==0 else 'FAIL'}")

print("Key values over Z: Phi(E11) = -I, Phi(E11*x) = E22*x")
assert Phi(mats[0]) == [[(-1,0,0,0),Z0],[Z0,(-1,0,0,0)]]
assert Phi(mats[1]) == [[Z0,Z0],[Z0,(0,1,0,0)]]
print("F_3 value table of Phi:")
def fmt_b(v,p=3):
    names=['1','x','y','xy']; terms=[]
    for c,n in zip(v,names):
        c%=p
        if c: terms.append(f"{c}*{n}" if c!=1 else n)
    return "+".join(terms) if terms else "0"
for lab,M in zip(labels,mats):
    Y=Phi(M)
    top="["+fmt_b(Y[0][0])+", "+fmt_b(Y[0][1])+"]"
    bot="["+fmt_b(Y[1][0])+", "+fmt_b(Y[1][1])+"]"
    print(f"Phi({lab}) = [{top}, {bot}]")
print("ALL PHI CHECKS PASSED")
