#!/usr/bin/env python3
"""Symbolic certificate for the arbitrary-field T2 degree-3 classification.

The first section independently rebuilds every basis-triple equation using only
integer linear forms in c1,...,c5 (c6=-c1-...-c5).  The later sections verify
all matrix identities and minors used in proof.md with SymPy exact arithmetic.
"""
from itertools import product
import sympy as sp

N=5
Z=(0,)*N

def ladd(a,b): return tuple(x+y for x,y in zip(a,b))
def lneg(a): return tuple(-x for x in a)
def lsub(a,b): return ladd(a,lneg(b))
def lscale(a,n): return tuple(n*x for x in a)
def liszero(a): return all(x==0 for x in a)
def unit(i):
    v=[0]*N; v[i]=1; return tuple(v)
CF=[unit(i) for i in range(5)]+[(-1,)*5]
ORDER=[(0,1,2),(0,2,1),(1,0,2),(1,2,0),(2,0,1),(2,1,0)]
# E=0,M=1,F=2; only these basis products are nonzero.
PRODUCT={(0,0):0,(0,1):1,(1,2):1,(2,2):2}

def monomial(indices):
    cur=indices[0]
    for x in indices[1:]:
        cur=PRODUCT.get((cur,x))
        if cur is None: return None
    return cur

def build_rows():
    rows=[]
    for tup in product(range(3),repeat=3):
        fval=[Z,Z,Z]
        repl=[[[Z,Z,Z] for _ in range(3)] for _ in range(3)]
        for si,sig in enumerate(ORDER):
            out=monomial([tup[var] for var in sig])
            if out is not None: fval[out]=ladd(fval[out],CF[si])
            for k in range(3):
                for q in range(3):
                    out=monomial([q if var==k else tup[var] for var in sig])
                    if out is not None:
                        repl[k][q][out]=ladd(repl[k][q][out],CF[si])
        for out in range(3):
            row=[Z]*9
            for r in range(3):
                row[r*3+out]=ladd(row[r*3+out],fval[r])
            for k in range(3):
                for q in range(3):
                    row[tup[k]*3+q]=lsub(row[tup[k]*3+q],repl[k][q][out])
            if any(not liszero(x) for x in row): rows.append((tup,out,row))
    return rows

x=sp.symbols('c1:6')
cs=list(x)+[-sum(x)]
def l2s(a): return sp.expand(sum(n*x[i] for i,n in enumerate(a)))
def s2l(e):
    e=sp.expand(e)
    return tuple(int(e.coeff(v)) for v in x)

def mod2_expr(e):
    """Reduce an integer polynomial in x and lambda modulo 2."""
    gens=list(x)+[sp.symbols('lambda')]
    poly=sp.Poly(sp.expand(e),*gens)
    out=0
    for monom,coef in poly.terms():
        term=int(coef)%2
        for i,power in enumerate(monom):
            term *= gens[i]**power
        out += term
    return sp.expand(out)

C=sp.Matrix([
 [-2*(x[0]+x[2]), -x[1]-x[3], 0, 0],
 [-2*(x[1]+x[4]), x[1]+x[2]+x[3]+x[4], 0, 0],
 [-x[0], -x[2]-x[3], -x[1]-x[4], -x[0]],
 [-x[1], x[0]+x[1]+x[2]+x[3], -x[0]-x[2], -x[1]],
 [2*(x[0]+x[1]+x[2]+x[4]), -x[2]-x[4], 0, 0],
 [-x[2], -x[0]-x[1], x[0]+x[1]+x[2]+x[4], -x[2]],
 [-x[4], -x[0]-x[1], x[0]+x[1]+x[2]+x[4], -x[4]],
 [0, 0, -x[2]-x[4], -2*(x[0]+x[1])],
 [-x[3], x[0]+x[1]+x[2]+x[3], -x[0]-x[2], -x[3]],
 [sum(x), -x[2]-x[3], -x[1]-x[4], sum(x)],
 [0, 0, x[1]+x[2]+x[3]+x[4], -2*(x[2]+x[3])],
 [0, 0, -x[1]-x[3], 2*(x[0]+x[1]+x[2]+x[3])],
])

def verify_basis_equations():
    rows=build_rows()
    assert len(rows)==48,len(rows)
    assert all(liszero(row[4]) for _,_,row in rows) # e=D(M)_M absent
    assert all(row[1]==row[7] for _,_,row in rows) # only b+k occurs
    core=set(); sforms=set(); gforms=[]; iforms=[]
    core_ids={0,2,6,8}; special_ids={1,3,4,5,7}
    for tup,out,row in rows:
        cv=tuple(row[i] for i in (0,2,6,8))
        if any(not liszero(v) for v in cv):
            assert all(liszero(row[i]) for i in special_ids),(tup,out,row)
            core.add(cv)
        elif any(not liszero(row[i]) for i in (1,7)):
            assert all(liszero(row[i]) for i in (0,2,3,4,5,6,8))
            assert row[1]==row[7]
            sforms.add(row[1])
        elif not liszero(row[3]) or not liszero(row[5]):
            assert all(liszero(row[i]) for i in (0,1,2,4,6,7,8))
            if not liszero(row[3]): gforms.append(row[3])
            if not liszero(row[5]): iforms.append(row[5])
        else:
            raise AssertionError(('unclassified row',tup,out,row))
    expected_core={tuple(s2l(C[r,col]) for col in range(4)) for r in range(12)}
    assert core==expected_core,(len(core),len(expected_core),core^expected_core)
    expected_s=[-(x[0]+x[1]),-(x[0]+x[2]),-(x[1]+x[4]),-(x[2]+x[3]),
                x[0]+x[1]+x[2]+x[3],x[0]+x[1]+x[2]+x[4]]
    actual_s={l2s(v) for v in sforms}
    assert len(actual_s)==6,actual_s
    for e in expected_s:
        assert any(sp.expand(e-a)==0 or sp.expand(e+a)==0 for a in actual_s),(e,actual_s)
    # Each coefficient times g and times i occurs as an isolated equation.
    for coef in cs:
        assert any(sp.expand(l2s(v)-coef)==0 or sp.expand(l2s(v)+coef)==0 for v in gforms),coef
        assert any(sp.expand(l2s(v)-coef)==0 or sp.expand(l2s(v)+coef)==0 for v in iforms),coef
    print('PASS basis equations: 48 rows; e absent, only b+k occurs, C and all six s-forms match')
    print('PASS nonzero f forces g=i=0: every c_l*g and c_l*i occurs alone')
    return rows

def verify_s_and_standard_directions():
    forms=[-(x[0]+x[1]),-(x[0]+x[2]),-(x[1]+x[4]),-(x[2]+x[3]),
           x[0]+x[1]+x[2]+x[3],x[0]+x[1]+x[2]+x[4]]
    # Check the displayed one-parameter solution and the rank of the form matrix.
    t=sp.symbols('t')
    alt=[t,-t,-t,t,t]
    assert all(sp.expand(f.subs(dict(zip(x,alt))))==0 for f in forms)
    M=sp.Matrix([[sp.expand(f).coeff(v) for v in x] for f in forms])
    assert M.rank()==4,M.rank()
    print('PASS s-forms: rank 4; their one-dimensional solution is (t,-t,-t,t,t,-t)')
    w1=sp.Matrix([1,1,0,0]); w2=sp.Matrix([0,0,1,1])
    u=C*w1; v=C*w2
    P=x[0]+x[2]+x[3]; Q=x[0]+x[1]+x[4]; T=x[3]+x[4]+cs[5]
    eu=sp.Matrix([T-P,P-Q,-P,P,Q-T,T,-Q,0,-T,Q,0,0])
    ev=sp.Matrix([0,0,-Q,T,0,Q,-T,T-Q,-P,P,Q-P,P-T])
    assert all(sp.expand(a-b)==0 for a,b in zip(u,eu))
    assert all(sp.expand(a-b)==0 for a,b in zip(v,ev))
    lam=sp.symbols('lambda')
    subs={x[0]:lam,x[1]:lam,x[2]:lam,x[3]:lam,x[4]:lam} # not used; explicit check below
    # P=Q=T=lambda implies c3=lambda-c1-c4 and c5=lambda-c1-c2;
    # use the Case-3 parametrization verified in the next section for u=v.
    print('PASS explicit u=Cw1,v=Cw2 formulas in P,Q,T')
    return P,Q,T,u,v

def verify_case2():
    x1,x2=x[0],x[1]
    P=x[0]+x[2]+x[3]; Q=x[0]+x[1]+x[4]; T=x[3]+x[4]+cs[5]
    sol=sp.solve([P,Q,T],x[2:],dict=True)[0]
    C2=sp.simplify(C.subs(sol))
    w1=sp.Matrix([1,1,0,0]); w2=sp.Matrix([0,0,1,1])
    assert C2*w1==sp.zeros(12,1) and C2*w2==sp.zeros(12,1)
    # Independent directions when x1 or x2 is nonzero and 2 is invertible.
    d_x=C2.extract([1,10],[0,2]).det()
    d_y=C2.extract([0,11],[0,2]).det()
    assert sp.factor(d_x)==sp.factor(-4*x1**2),(d_x,sp.factor(d_x))
    assert sp.factor(d_y)==sp.factor(-4*x2**2),(d_y,sp.factor(d_y))
    print('PASS Case 2: parametrization',sol)
    print('  C2*w1=C2*w2=0; minors',sp.factor(d_x),sp.factor(d_y),'give rank 2 when char!=2')
    # In char 2 every row has all four entries equal; rows 2 and 3 are
    # respectively x1*(1,1,1,1) and x2*(1,1,1,1), so nonzero f has rank 1.
    C2mod=C2.applyfunc(mod2_expr)
    for row in C2mod.tolist():
        assert all(sp.expand(e-row[0])==0 for e in row),row
    assert C2mod.row(2)==sp.Matrix([[x1,x1,x1,x1]])
    assert C2mod.row(3)==sp.Matrix([[x2,x2,x2,x2]])
    print('  char 2: every C2 row is a multiple of (1,1,1,1), hence rank 1 for nonzero f')
    return sol,C2

def verify_case3_and_alternating():
    lam=sp.symbols('lambda'); x1,x2=x[0],x[1]
    P=x[0]+x[2]+x[3]; Q=x[0]+x[1]+x[4]; T=x[3]+x[4]+cs[5]
    sol=sp.solve([P-lam,Q-lam,T-lam],x[2:],dict=True)[0]
    C3=sp.simplify(C.subs(sol))
    w1=sp.Matrix([1,1,0,0]); w2=sp.Matrix([0,0,1,1])
    assert sp.simplify(C3*(w1-w2))==sp.zeros(12,1)
    m1=sp.factor(C3.extract([0,2,7],[0,1,2]).det())
    m2=sp.factor(C3.extract([1,3,10],[0,1,2]).det())
    print('PASS Case 3 parametrization:',sol)
    print('  C3*(w1-w2)=0, so rank<=3')
    print('  minor rows(0,2,7), cols(0,1,2) =',m1)
    print('  minor rows(1,3,10), cols(0,1,2) =',m2)
    assert m1==-4*lam*(x2+lam)*(x1+x2),m1
    assert m2==-4*lam*(x1-lam)**2,m2
    t=sp.symbols('t')
    altvals=[t,-t,-t,t,t,-t]
    subalt={x[i]:altvals[i] for i in range(5)}
    Ca=sp.simplify(C.subs(subalt))
    target=sp.Matrix([[-t,0,0,-t]])
    for row in Ca.tolist():
        R=sp.Matrix([row])
        assert R==sp.zeros(1,4) or R==target or R==-target,(row,target)
    print('PASS alternating C has rank 1; every nonzero row is +/-(-t,0,0,-t)')
    return sol,C3

def verify_char2_columns():
    """Identities used in the char-2 rank proof and in Case 1, r>=3."""
    C2=C.applyfunc(mod2_expr)
    assert C2.col(0)==C2.col(3)
    S=[2,3,5,6,8,9]
    # a=column 1 and d=column 4 agree on S; a vanishes on rows 7,10,11,
    # while d vanishes on rows 0,1,4.  These are the support facts used in
    # the proof that Case 1 cannot have rank 2.
    assert all(sp.expand(C[r,0]-C[r,3])==0 for r in S)
    assert all(C[r,0]==0 for r in (7,10,11))
    assert all(C[r,3]==0 for r in (0,1,4))
    print('PASS char 2: column 1 = column 4; Case-1 support identities for columns 1 and 4')
    # On Case 3 in char 2, columns 2 and 3 also agree.  Thus the column space
    # is spanned by a=column 1 and w=u=v.  The support patterns show that
    # a and w are dependent exactly when all six coefficients agree.
    lam=sp.symbols('lambda')
    P=x[0]+x[2]+x[3]; Q=x[0]+x[1]+x[4]; T=x[3]+x[4]+cs[5]
    sol=sp.solve([P-lam,Q-lam,T-lam],x[2:],dict=True)[0]
    C3=C.subs(sol).applyfunc(mod2_expr)
    assert C3.col(0)==C3.col(3)
    assert C3.col(1)==C3.col(2)
    w=(C3*sp.Matrix([1,1,0,0])).applyfunc(mod2_expr)
    for r in range(12):
        expected=lam if r in S else 0
        assert sp.expand(w[r]-expected)==0,(r,w[r],expected)
    print('PASS Case 3 char 2: columns (1,4) and (2,3) agree; w has six lambda entries on S')
    print('  a has the six coefficient entries on S, so a,w dependent iff f is alternating')

if __name__=='__main__':
    verify_basis_equations()
    verify_s_and_standard_directions()
    verify_case2()
    verify_case3_and_alternating()
    verify_char2_columns()
    print('ALL SYMBOLIC T2 CERTIFICATES PASSED')
