"""Exact checks for the basic identities, counterexamples and M_2 censuses of BD-08.
All arithmetic is exact (SymPy over QQ/Z and integer enumeration); no randomness.
"""
import itertools, os, sys
import sympy as sp

root = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
print("=== BD-08 basic exact checks ===")

# 1. Source passage checks.
src = open(os.path.join(root, 'sources', 'BresarSemrl1999.txt'), encoding='utf-8', errors='replace').read()
flat = ' '.join(src.split())
assert 'is said to be dense on X if for each finite linearly independent set' in flat
assert 'We leave as an open question whether this remains true in more general algebras' in flat
assert 'It can be proved that on the algebra of n by n matrices for some small values of n' in flat
assert 'BA = B 2 = 0 and AB = αB' in flat or 'BA = B 2 = 0' in flat
print("PASS source: dense definition (p. 1258) and final open question (p. 1274) present")

# 2. Algebra identity [[T,B],A] = TBA - BTA - ATB + ABT in M_2 over a symbolic ring.
A = sp.Matrix(2, 2, lambda i, j: sp.Symbol(f'a{i}{j}'))
B = sp.Matrix(2, 2, lambda i, j: sp.Symbol(f'b{i}{j}'))
T = sp.Matrix(2, 2, lambda i, j: sp.Symbol(f't{i}{j}'))
lhs = (T*B - B*T)*A - A*(T*B - B*T)
rhs = T*B*A - B*T*A - A*T*B + A*B*T
assert sp.expand(lhs - rhs) == sp.zeros(2, 2)
print("PASS identity [[T,B],A] = TBA - BTA - ATB + ABT (symbolic 2x2)")

# 3. Canonical base example A=E11, B=E12 in M_n, n=2,3, symbolically in T.
for n in (2, 3):
    An = sp.zeros(n); An[0,0] = 1
    Bn = sp.zeros(n); Bn[0,1] = 1
    Tn = sp.Matrix(n, n, lambda i, j: sp.Symbol(f't{n}_{i}{j}'))
    Y = (Tn*Bn - Bn*Tn)*An - An*(Tn*Bn - Bn*Tn)
    assert sp.expand(Y*Y) == sp.zeros(n, n)
    # noncommutation of d=ad_A, g=ad_B on E11
    E11 = sp.zeros(n); E11[0,0] = 1
    dg = ((E11*Bn - Bn*E11)*An - An*(E11*Bn - Bn*E11))
    assert dg == -Bn or (n == 2 and dg == -Bn)
    gd = ((E11*An - An*E11)*Bn - Bn*(E11*An - An*E11))
    assert gd == sp.zeros(n)
print("PASS canonical base A=E11, B=E12: Q(T)^2=0 symbolically for n=2,3 and dg(E11)!=0=gd(E11)")

# 4. Non-dense T_2(F) example over Q: A=E11, B=E11+E12, d=ad_B, g=ad_A.
A2 = sp.Matrix([[1,0],[0,0]]); B2 = sp.Matrix([[1,1],[0,0]])
x,y,z = sp.symbols('x y z')
T2 = sp.Matrix([[x,y],[0,z]])
def ad(X,Y): return X*Y - Y*X
d = lambda S: ad(S,B2); g = lambda S: ad(S,A2)
assert sp.expand(d(T2) - (x-y-z)*sp.Matrix([[0,1],[0,0]])) == sp.zeros(2)
assert sp.expand(g(T2) + y*sp.Matrix([[0,1],[0,0]])) == sp.zeros(2)
assert sp.expand(d(g(T2)) - y*sp.Matrix([[0,1],[0,0]])) == sp.zeros(2)
assert sp.expand(g(d(T2)) + (x-y-z)*sp.Matrix([[0,1],[0,0]])) == sp.zeros(2)
# Neither implementing operator has a square-zero scalar shift over Q.
mu, c = sp.symbols('mu c')
M1 = c*A2 + mu*sp.eye(2); M2 = c*B2 + mu*sp.eye(2)
assert sp.expand(M1*M1) != sp.zeros(2) and sp.expand(M2*M2) != sp.zeros(2)
# More explicitly: the equations (cA+mu I)^2=0 and (cB+mu I)^2=0 have only c=mu=0 over C.
solsA = sp.solve([sp.expand(M1*M1)[i,j] for i in range(2) for j in range(2)], [c,mu], dict=True)
assert all(s.get(c, c)==0 and s.get(mu, mu)==0 for s in solsA)
solsB = sp.solve([sp.expand(M2*M2)[i,j] for i in range(2) for j in range(2)], [c,mu], dict=True)
assert all(s.get(c, c)==0 and s.get(mu, mu)==0 for s in solsB)
print("PASS T_2(Q): non-base pair, both products square-zero, no square-zero shift of E11 or E11+E12")

# 5. The T_2 pair does not extend to M_2: T=E21 gives d(g(T))^2=I_2.
T21 = sp.Matrix([[0,0],[1,0]])
M = sp.expand(d(g(T21)))
assert M == sp.Matrix([[-1,0],[1,1]])
assert sp.expand(M*M) == sp.eye(2)
print("PASS T_2 pair on M_2(Q): d(g(E21)) = [[-1,0],[1,1]], square = I_2")

# 6. Exhaustive M_2(F_p) recensus for p=2,3.
def mm(A,B,p,n):
    return tuple(tuple(sum(A[i][k]*B[k][j] for k in range(n))%p for j in range(n)) for i in range(n))
def comm2(A,B,p):
    AB=mm(A,B,p,2); BA=mm(B,A,p,2)
    return tuple(tuple((AB[i][j]-BA[i][j])%p for j in range(2)) for i in range(2))
def zero2(X): return all(all(v%p==0 for v in row) for row in X)
def scalar2(X,p):
    c=X[0][0]%p
    return all(X[i][j]%p==(c if i==j else 0) for i in range(2) for j in range(2))
def nilp2(X,p): return zero2(mm(X,X,p,2))
def prop(X,Y,p):
    if zero2(Y): return False
    for i in range(2):
        for j in range(2):
            if Y[i][j]%p:
                cc=X[i][j]*pow(Y[i][j],p-2,p)%p
                return cc!=0 and all(X[a][b]%p==cc*Y[a][b]%p for a in range(2) for b in range(2))
    return False
def base_type(A,B,p):
    for sa in range(p):
        for sb in range(p):
            AA=tuple(tuple((A[i][j]+(sa if i==j else 0))%p for j in range(2)) for i in range(2))
            BB=tuple(tuple((B[i][j]+(sb if i==j else 0))%p for j in range(2)) for i in range(2))
            if zero2(BB): continue
            if zero2(mm(BB,BB,p,2)) and zero2(mm(BB,AA,p,2)) and prop(mm(AA,BB,p,2),BB,p):
                return True
    return False
for p, expected in [(2,24),(3,432)]:
    mats=[tuple(tuple(v[i*2:(i+1)*2]) for i in range(2)) for v in itertools.product(range(p),repeat=4)]
    count=0; bad=0
    for A in mats:
        for B in mats:
            if scalar2(comm2(A,B,p),p): continue
            ok=True
            for T in mats:
                X=comm2(comm2(T,B,p),A,p)
                if not nilp2(X,p): ok=False; break
            if ok:
                count+=1
                if not base_type(A,B,p): bad+=1
    assert count==expected and bad==0, (p,count,bad)
    print(f"PASS M_2(F_{p}): noncommuting solutions={count}, base-type={count}, non-base=0")
print("ALL BASIC BD-08 EXACT CHECKS PASSED")
