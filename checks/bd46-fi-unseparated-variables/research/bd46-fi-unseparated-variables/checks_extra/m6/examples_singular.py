#!/usr/bin/env python3
"""Exact symbolic and finite-field certificates for explicit singular-endpoint
solutions of E_xy: f(x)g(y)=h(xy) on M_2(F).

Example (any field, arbitrary scalar functions):
  lambda(x) = det(x)  (multiplicative, unital)
  f(x) = lambda(x) e11
  g(y) = lambda(y) e11 + c(y) e21
  h(z) = lambda(z) e11
Then f(x)g(y) = lambda(x)lambda(y) e11 = h(xy), because e11 e21 = 0.
f(1)=e11 and g(1)=e11+c(1)e21 are nonzero singular matrices; h is not zero.

Over F_2 with c(x)=1 iff x=e12 (so c(0)=c(1)=0), we also prove by an exact
finite exhaustion that this solution CANNOT be written as
f=F psi, g=psi G, h=F psi G with F=f(1),G=g(1) and psi unital
multiplicative (arbitrary map M_2(F_2)->M_2(F_2)). Thus the unit-endpoint
parametrization genuinely fails at singular endpoints.
"""
import json

# --- Part 1: symbolic check with sympy ---
import sympy as sp
x11,x12,x21,x22,y11,y12,y21,y22,c = sp.symbols('x11 x12 x21 x22 y11 y12 y21 y22 c')
X = sp.Matrix([[x11,x12],[x21,x22]])
Y = sp.Matrix([[y11,y12],[y21,y22]])
e11 = sp.Matrix([[1,0],[0,0]])
e21 = sp.Matrix([[0,0],[1,0]])
assert e11*e21 == sp.zeros(2,2)
lamX = X.det(); lamY = Y.det()
assert sp.expand(lamX*lamY - (X*Y).det()) == 0
fX = lamX*e11
gY = lamY*e11 + c*e21
lhs = sp.expand(fX*gY)
rhs = sp.expand((X*Y).det()*e11)
assert sp.expand(lhs - rhs) == sp.zeros(2,2)
sym_cert = {"e11_e21_zero": True, "det_multiplicative": True, "fX_gY_equals_hXY": True}

# --- Part 2: exact F_2 table check ---
def mm(x, y):
    a=x&1; b=(x>>1)&1; c0=(x>>2)&1; d=(x>>3)&1
    e=y&1; f=(y>>1)&1; g=(y>>2)&1; h=(y>>3)&1
    return ((a&e)^(b&g)) | (((a&f)^(b&h))<<1) | (((c0&e)^(d&g))<<2) | (((c0&f)^(d&h))<<3)
MUL=[[mm(x,y) for y in range(16)] for x in range(16)]
ONE=9  # e11 + e22
E11=1; E12=2; E21=4; E22=8

def det2(x):
    a=x&1; b=(x>>1)&1; c0=(x>>2)&1; d=(x>>3)&1
    # determinant ad - bc = ad + bc in F_2
    return (a&d) ^ (b&c0)

def det_table():
    # det is multiplicative on M_2(F_2)
    for x in range(16):
        for y in range(16):
            assert det2(MUL[x][y]) == (det2(x) & det2(y))
    return [det2(x) for x in range(16)]
DET=det_table()

# c = indicator of e12
C=[1 if x==E12 else 0 for x in range(16)]
f=[(DET[x]&1) and E11 or 0 for x in range(16)]
# build scalar multiples correctly
f=[E11 if DET[x]==1 else 0 for x in range(16)]
g=[(E11 if DET[y]==1 else 0) ^ (E21 if C[y]==1 else 0) for y in range(16)]
h=[E11 if DET[z]==1 else 0 for z in range(16)]
assert f[ONE]==E11 and g[ONE]==E11 and h[ONE]==E11
# exact check E_xy on all 16*16 pairs
for x in range(16):
    for y in range(16):
        assert MUL[f[x]][g[y]] == h[MUL[x][y]]
# check f,g,h not trivial: h nonconstant nonzero
assert any(h[z]==E11 for z in range(16)) and any(h[z]==0 for z in range(16))

# --- Part 3: exact nonexistence of psi in the unit-endpoint form ---
# f(1)=G(1)=e11 forces psi = [[det x,0],[c(x), b(x)]] (as derived in notes);
# enumerate all 2^16 functions b: M_2(F_2)->F_2 and check psi(1)=I, mult.
def check_psi(b):
    if b[ONE] != 1:
        return False
    # psi(x) = [[DET[x],0],[C[x],b[x]]] encoding rows: a=det, b=0, c=C, d=b
    psi=[DET[x] | (C[x]<<2) | (b[x]<<3) for x in range(16)]
    if psi[ONE] != ONE:
        return False
    for x in range(16):
        for y in range(16):
            if psi[MUL[x][y]] != MUL[psi[x]][psi[y]]:
                return False
    return True

num_psi=0
for mask in range(1<<16):
    b=[(mask>>i)&1 for i in range(16)]
    if check_psi(b):
        num_psi += 1
# The c(xy)=c(x)det(y)+b(x)c(y) equations force b uniquely on all 16 elements.
# Compute the forced table and exhibit an explicit multiplicativity violation.
forced_b={}
for x in range(16):
    for y in range(16):
        if C[y]==1:
            force = C[MUL[x][y]] ^ (C[x] & DET[y])
            if x in forced_b:
                assert forced_b[x] == force, (x,y,forced_b[x],force)
            forced_b[x]=force
assert len(forced_b)==16
violations=[]
for x in range(16):
    for y in range(16):
        if (forced_b[x] & forced_b[y]) != forced_b[MUL[x][y]]:
            violations.append((x,y,MUL[x][y],forced_b[x],forced_b[y],forced_b[MUL[x][y]]))
assert len(violations)>0
first_v=violations[0]
out={
    "symbolic": sym_cert,
    "F2_table_solution_verified": True,
    "F2_c_table": C,
    "F2_h_table": h,
    "F2_f_table": f,
    "F2_g_table": g,
    "num_psi_unital_multiplicative_in_form": num_psi,
    "forced_b_table": {str(k):v for k,v in sorted(forced_b.items())},
    "first_multiplicativity_violation": list(first_v),
}
print(json.dumps(out, indent=2))
with open("certificates/examples_singular.json","w") as fh:
    json.dump(out, fh, indent=2)
assert num_psi == 0
print("ALL ASSERTIONS PASSED")
