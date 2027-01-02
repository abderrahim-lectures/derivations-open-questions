#!/usr/bin/env python3
"""Exact symbolic cofactor checks for the cyclic Pare F_2 counterexample."""
import sympy as sp
for n in range(4,11):
    x=sp.symbols(f'x1:{n+1}')
    M=sp.zeros(n)
    for c in range(n):
        M[c,c]=x[(c+1)%n]
        M[(c+1)%n,c]=-x[c]
    tail=sp.prod(x[4:]) if n>=5 else sp.Integer(1)
    R13=sp.expand(M.minor(0,2))
    R23=sp.expand(M.minor(1,2))
    assert R13==sp.expand(x[0]**2*x[1]*tail),(n,R13)
    assert R23==sp.expand(-x[0]*x[1]**2*tail),(n,R23)
    B=M.copy();B[0,2]+=1;B[1,2]+=1
    D=sp.expand(B.det())
    expected=sp.expand(x[0]*x[1]*(x[0]+x[1])*tail)
    assert sp.expand(M.det())==0
    assert D==expected,(n,D,expected)
    print(f'n={n}: R13=x1^2*x2*tail; R23=-x1*x2^2*tail; det(M+B)=x1*x2*(x1+x2)*tail (exact over Z)')
    print('  hence in characteristic 2: det=x1*x2*(x1+x2)*tail, identically zero as a function on F_2^n')
print('All symbolic assertions passed for 4 <= n <= 10; the proof in bd63-n5.md is the general cofactor expansion.')
