"""Exact symbolic verification of the repaired M_5(C) classification proof.
All arithmetic is exact (SymPy over QQ); no floating point or randomness.
"""
import sympy as sp

def mat5(): return sp.zeros(5)
def E(i,j):
    T = sp.zeros(5); T[i-1,j-1] = 1; return T
def pair(nm):
    a,b = nm.split('+')
    return E(int(a[1]),int(a[2])) + E(int(b[1]),int(b[2]))
def trpow(X,k): return sp.factor(sp.expand((X**k).trace()))
def phi_fun(A,B):
    C = B*A; D = A*B
    return lambda T: T*C - B*T*A - A*T*B + D*T

print("=== M_5(C): exact trace computations for nilpotent B, B^2 != 0 ===")

# ---------- Type (5): B = J_5 ----------
nu,la,c,a2,a3,a4,a5 = sp.symbols('nu la c a2 a3 a4 a5')
B = mat5()
for i in range(4): B[i,i+1] = 1
A = mat5()
A[0,0]=nu; A[1,1]=la; A[0,1]=a2; A[2,2]=la; A[0,2]=a3; A[3,3]=la; A[0,3]=a4; A[4,4]=la; A[0,4]=a5; A[1,4]=c
P = phi_fun(A,B)
checks = [
 ('E11+E41',2,2*a3**2),
 ('E31+E42',2,2*a2**2),
 ('E11+E51',2,2*(a4**2+c**2)),
 ('E13+E51',2,2*(a4**2+c**2+(la-nu)**2)),
 ('E51',4,2*(a4**4+c**4)),
]
for nm,k,expected in checks:
    T = E(5,1) if nm=='E51' else pair(nm)
    got = trpow(P(T),k)
    assert sp.expand(got-expected)==0, (nm,k,got,expected)
    print(f"type(5) {nm} tr^{k} = {got}")
Arem = la*sp.eye(5) + a5*(B**4)
assert sp.expand(Arem*B - B*Arem) == sp.zeros(5)
print("type(5): a2=a3=a4=c=0, nu=la; remaining A=la I + a5 B^4 commutes with B")

# ---------- Type (4,1): B = J_4 + 0 ----------
al,la,c,p,q,r,s,u1,v1,u2,v2 = sp.symbols('al la c p q r s u1 v1 u2 v2')
B = mat5(); B[0,1]=1; B[1,2]=1; B[2,3]=1
A = mat5()
A[0,0]=al; A[0,4]=p; A[4,4]=q
A[0,1]=u1; A[1,1]=la; A[4,1]=v1
A[0,2]=u2; A[2,2]=la; A[4,2]=v2
A[0,3]=r;  A[1,3]=c; A[3,3]=la; A[4,3]=s
P = phi_fun(A,B)
checks = [
 ('E11+E35',2,2*v1**2),
 ('E11+E45',2,2*v2**2),
 ('E11+E41',2,2*(c**2+u2**2)),
 ('E12+E31',2,2*((al-la)*u2 + p*v2 + u1**2)),
 ('E11+E31',2,2*((al-la)**2 + (al-la)*u2 + p*v2 + u1**2)),
 ('E11+E41',4,2*(c**4+u2**4)),
]
for nm,k,expected in checks:
    got = trpow(P(pair(nm)),k)
    assert sp.expand(got-expected)==0, (nm,k,got,expected)
    print(f"type(4,1) {nm} tr^{k} = {got}")
Arem = sp.zeros(5)
Arem[0,0]=la; Arem[1,1]=la; Arem[2,2]=la; Arem[3,3]=la
Arem[0,4]=p; Arem[4,4]=q; Arem[0,3]=r; Arem[4,3]=s
assert sp.expand(Arem*B-B*Arem)==sp.zeros(5)
print("type(4,1): v1=v2=u1=0, al=la, c=u2=0; remaining A commutes with B")

# ---------- Type (3,2): B = J_3 + J_2 ----------
nu,mu,al,b,d,e,x,y,p,q,ga,w1a,w1b = sp.symbols('nu mu al b d e x y p q ga w1a w1b')
B = mat5(); B[0,1]=1; B[1,2]=1; B[3,4]=1
A = mat5()
A[0,0]=nu; A[3,3]=mu
A[0,1]=w1a; A[1,1]=al; A[3,1]=w1b
A[0,2]=x; A[1,2]=b; A[3,2]=y; A[4,2]=d
A[0,4]=p; A[1,4]=ga; A[3,4]=q; A[4,4]=e
P = phi_fun(A,B)
checks = [
 ('E11+E51',2,2*ga**2),
 ('E11+E34',2,2*(d**2+w1b**2)),
 ('E21+E34',2,2*((mu-al)*w1b + d**2+w1b**2)),
 ('E34+E41',2,2*((mu-al)**2 + d**2+w1b**2)),
 ('E34+E52',2,2*(-(mu-al)**2 + d**2 - e**2 + w1b**2)),
]
for nm,k,expected in checks:
    got = trpow(P(pair(nm)),k)
    assert sp.expand(got-expected)==0, (nm,k,got,expected)
    print(f"type(3,2) {nm} tr^{k} = {got}")
# trace^4 script for type (3,2)
w,Wb,b2,d2,x2,y2,p2,q2 = sp.symbols('w Wb b2 d2 x2 y2 p2 q2')
B4 = mat5(); B4[0,1]=1; B4[1,2]=1; B4[3,4]=1
A4 = mat5(); A4[0,1]=w; A4[3,1]=Wb; A4[0,2]=x2; A4[1,2]=b2; A4[3,2]=y2; A4[4,2]=d2; A4[0,4]=p2; A4[3,4]=q2
P4 = phi_fun(A4,B4)
got4 = trpow(P4(pair('E11+E34')),4)
assert sp.expand(got4 - 2*(Wb**4+d2**4))==0
print(f"type(3,2) E11+E34 tr^4 = {got4}")
# reduced trace^2 equations after mu=al, ga=0, e=0, d=w1b=0
nuR,alR,wR,bR,xR,yR,pR,qR = sp.symbols('nuR alR wR bR xR yR pR qR')
BR = mat5(); BR[0,1]=1; BR[1,2]=1; BR[3,4]=1
AR = mat5()
AR[0,0]=nuR; AR[3,3]=alR; AR[1,1]=alR
AR[0,1]=wR; AR[1,2]=bR; AR[0,2]=xR; AR[3,2]=yR; AR[0,4]=pR; AR[3,4]=qR
PR = phi_fun(AR,BR)
for nm,expected in [('E35+E51',2*alR**2), ('E24+E51',-2*(2*alR**2-2*alR*nuR+nuR**2)), ('E12+E31',2*(bR**2+bR*wR+nuR*xR+wR**2-2*alR*xR))]:
    got=trpow(PR(pair(nm)),2)
    assert sp.expand(got-expected)==0,(nm,got,expected)
    print(f"type(3,2) reduced {nm} tr^2 = {got}")
# reduced trace^3 (al=mu=e=ga=nu=d=w1b=0)
wT,bT,xT,yT,pT,qT = sp.symbols('wT bT xT yT pT qT')
AT = mat5(); AT[0,1]=wT; AT[0,2]=xT; AT[1,2]=bT; AT[3,2]=yT; AT[0,4]=pT; AT[3,4]=qT
PT = phi_fun(AT,BR)
got3 = trpow(PT(pair('E11+E31')),3)
assert sp.expand(got3 - (-3*bT*wT*(bT+wT)))==0
print(f"type(3,2) reduced E11+E31 tr^3 = {got3}")
ATrem = mat5(); ATrem[0,2]=xT; ATrem[3,2]=yT; ATrem[0,4]=pT; ATrem[3,4]=qT
assert sp.expand(ATrem*BR)==sp.zeros(5) and sp.expand(BR*ATrem)==sp.zeros(5) and sp.expand(ATrem*ATrem)==sp.zeros(5)
print("type(3,2): al=mu=nu=ga=e=d=w1b=b=w1a=0; remaining A has A^2=AB=BA=0")

# ---------- Type (3,1,1): B = J_3 + 0 + 0 ----------
nu,al,b,s,t,u,a1,a4,a5,b1,b4,b5,w1,w2,w3 = sp.symbols('nu al b s t u a1 a4 a5 b1 b4 b5 w1 w2 w3')
B = mat5(); B[0,1]=1; B[1,2]=1
A = mat5()
A[0,0]=nu; A[0,1]=w1; A[1,1]=al; A[3,1]=w2; A[4,1]=w3
A[0,2]=s; A[1,2]=b; A[3,2]=t; A[4,2]=u
A[0,3]=a1; A[3,3]=a4; A[4,3]=a5
A[0,4]=b1; A[3,4]=b4; A[4,4]=b5
P = phi_fun(A,B)
Pform = nu*s - 2*al*s + b**2 + b*w1 + t*a1 + u*b1 + w1**2
expected = {
 'E11+E34': 2*w2**2,
 'E11+E35': 2*w3**2,
 'E34+E41': 2*((al-a4)**2 + a5*b4 + w2**2),
 'E35+E51': 2*((al-b5)**2 + a5*b4 + w3**2),
 'E34+E51': 2*(b4*(a4+b5-2*al) + w2**2),
 'E35+E41': 2*(a5*(a4+b5-2*al) + w3**2),
 'E24+E31': 2*(Pform - w2*(a4+al-2*nu) - b4*w3),
 'E11+E31': 2*(Pform + (nu-al)**2),
 'E31+E33': 2*(Pform + al**2),
}
for nm in expected:
    got=trpow(P(pair(nm)),2)
    print(f"type(3,1,1) {nm} tr^2 = {got}")
    assert sp.expand(got-expected[nm])==0, (nm, got, expected[nm])
# reduced trace^3 and trace^4
w,b,s,t,u,a1,b1,d,Xr,Yr = sp.symbols('w b s t u a1 b1 d Xr Yr')
B = mat5(); B[0,1]=1; B[1,2]=1
A = mat5()
A[0,1]=w; A[0,2]=s; A[1,2]=b; A[3,2]=t; A[4,2]=u
A[0,3]=a1; A[3,3]=-d; A[4,3]=Xr
A[0,4]=b1; A[3,4]=Yr; A[4,4]=d
P = phi_fun(A,B)
got3 = trpow(P(pair('E11+E31')),3)
got4 = trpow(P(pair('E11+E31')),4)
R = a1*t + b1*u
assert sp.expand(got3 - (-3*(b+w)*(a1*t+b*w+b1*u)))==0
formula4 = (w**2+w*b+b**2+R)**2 + 2*w*b*R
assert sp.expand(got4 - 2*formula4)==0
print(f"type(3,1,1) reduced E11+E31 tr^3 = {got3}")
print(f"type(3,1,1) reduced E11+E31 tr^4 = 2*((w^2+wb+b^2+t*a1+u*b1)^2 + 2*w*b*(t*a1+u*b1))")
# remaining A after w=b=al=nu=w2=w3=0: check AB=BA=0
Arem = sp.zeros(5)
Arem[0,2]=s; Arem[3,2]=t; Arem[4,2]=u
Arem[0,3]=a1; Arem[3,3]=a4; Arem[4,3]=a5
Arem[0,4]=b1; Arem[3,4]=b4; Arem[4,4]=b5
Brem = mat5(); Brem[0,1]=1; Brem[1,2]=1
assert sp.expand(Arem*Brem)==sp.zeros(5) and sp.expand(Brem*Arem)==sp.zeros(5)
print("type(3,1,1): al=nu=w1=b=w2=w3=0; remaining A satisfies AB=BA=0")
print("ALL REPAIRED M_5(C) SYMBOLIC CHECKS PASSED")
