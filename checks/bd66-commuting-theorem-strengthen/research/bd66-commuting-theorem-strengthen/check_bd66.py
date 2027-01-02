#!/usr/bin/env python3
"""Exact checker for BD-66 (Theorem 4.3 of Bresar's 2004 commuting survey).

All arithmetic is exact: integer modular arithmetic over prime fields,
sparse polynomial identities over F_p, and SymPy exact symbolic identities.
No floating point and no randomness are used.

Sections:
  1. Exact finite-field census: dimension of the space C_n of commuting
     traces of n-additive maps on S(M_m(F_p)) or K(M_m(F_p)), versus the
     space Std_n of standard-form traces, for orthogonal (transpose) and
     symplectic involutions.
  2. Pfaffian-cofactor counterexamples for K(M_{2r}(F)) in orthogonal type:
     exact polynomial identities XP = pf(X) I, P skew, degrees, and
     non-membership of P in Std.
  3. Degree-2 counterexamples: symplectic M_2 symmetric elements, and
     transposed M_2 skew elements over a quadratic extension.
  4. Exact finite-field linear-system check for the quadratic-extension
     skew counterexample over F_{p^2} for p=3,5,7 and n=1,2.
"""
import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import explore
import pfaffian_check
import sympy as sp

def inv_mod(a,p):
    return pow(a % p, p-2, p)

def rank_rows(rows, ncols, p):
    """Rank over F_p of equations given as sparse dicts col -> coeff."""
    piv = explore._eliminate(rows, p)
    return len(piv)

# ----------------------------------------------------------------------
# 1. Exact finite-field census
# ----------------------------------------------------------------------

CENSUS_CASES = [
    # (m, involution kind, n, p, expected dimC, expected dimStd, expected contained)
    (2, ('orth','S'), 1, 3, 4, 4, True),
    (2, ('orth','S'), 2, 3, 9, 9, True),
    (2, ('orth','S'), 3, 5, 16, 16, True),
    (3, ('orth','S'), 1, 3, 7, 7, True),
    (3, ('orth','S'), 2, 3, 28, 28, True),
    (3, ('orth','S'), 3, 5, 83, 83, True),
    (3, ('orth','S'), 4, 5, 203, 203, True),
    (3, ('orth','S'), 5, 7, 434, 434, True),
    (4, ('orth','S'), 1, 3, 11, 11, True),
    (4, ('orth','S'), 1, 5, 11, 11, True),
    (4, ('orth','S'), 2, 3, 66, 66, True),
    (5, ('orth','S'), 1, 3, 16, 16, True),
    (5, ('orth','S'), 2, 3, 136, 136, True),
    (6, ('orth','S'), 1, 3, 22, 22, True),
    (2, ('orth','K'), 1, 3, 2, 2, True),
    (2, ('orth','K'), 2, 3, 2, 2, True),
    (3, ('orth','K'), 1, 3, 4, 4, True),
    (3, ('orth','K'), 2, 3, 10, 10, True),
    (3, ('orth','K'), 3, 5, 19, 19, True),
    (3, ('orth','K'), 4, 5, 31, 31, True),
    (3, ('orth','K'), 5, 7, 46, 46, True),
    (4, ('orth','K'), 1, 3, 8, 7, False),
    (4, ('orth','K'), 1, 5, 8, 7, False),
    (4, ('orth','K'), 2, 3, 34, 28, False),
    (4, ('orth','K'), 2, 5, 34, 28, False),
    (4, ('orth','K'), 3, 5, 104, 84, False),
    (4, ('orth','K'), 4, 5, 259, 209, False),
    (5, ('orth','K'), 1, 3, 11, 11, True),
    (5, ('orth','K'), 2, 3, 66, 66, True),
    (5, ('orth','K'), 3, 5, 286, 286, True),
    (6, ('orth','K'), 1, 3, 16, 16, True),
    (6, ('orth','K'), 2, 3, 137, 136, False),
    (8, ('orth','K'), 1, 3, 29, 29, True),
    (2, ('sympl','S'), 1, 3, 4, 1, False),
    (2, ('sympl','S'), 2, 3, 4, 1, False),
    (4, ('sympl','S'), 1, 3, 17, 7, False),
    (4, ('sympl','S'), 1, 5, 17, 7, False),
    (4, ('sympl','S'), 2, 3, 82, 27, False),
    (6, ('sympl','S'), 1, 3, 16, 16, True),
    (6, ('sympl','S'), 2, 3, 157, 136, False),
    (2, ('sympl','K'), 1, 3, 4, 4, True),
    (2, ('sympl','K'), 2, 3, 9, 9, True),
    (2, ('sympl','K'), 3, 5, 16, 16, True),
    (4, ('sympl','K'), 1, 3, 11, 11, True),
    (4, ('sympl','K'), 2, 3, 66, 66, True),
    (4, ('sympl','K'), 3, 5, 286, 286, True),
    (6, ('sympl','K'), 1, 3, 22, 22, True),
]

def run_census():
    print("=== 1. Exact finite-field census (commuting traces vs standard form) ===")
    print("columns: m kind X n p dimX dimC dimStd contained")
    ok=True
    for (m,kind,n,p,dimC_exp,dimStd_exp,cont_exp) in CENSUS_CASES:
        res = explore.analyze(m,kind,n,p,verbose=False)
        good = (res['dimC']==dimC_exp and res['dimStd']==dimStd_exp and res['contained']==cont_exp)
        ok = ok and good
        label = kind[0] + (' transpose' if kind[0]=='orth' else '')
        print(f"m={m:2d} {label:12s} X={kind[1]} n={n} p={p} dimX={res['dX']:2d} "
              f"dimC={res['dimC']:4d} dimStd={res['dimStd']:4d} contained={str(res['contained']):5s} "
              f"{'OK' if good else 'MISMATCH'}")
    assert ok
    print("Census assertions: OK")
    return ok

# ----------------------------------------------------------------------
# 2. Pfaffian-cofactor counterexamples
# ----------------------------------------------------------------------

def poly_matrix_to_vector(P, m, deg, monos, p):
    """Flatten a polynomial matrix into coefficient vector over monomial basis."""
    idx = {mu:i for i,mu in enumerate(monos)}
    vec = [0]*(m*m*len(monos))
    for i in range(m):
        for j in range(m):
            for e,c in P[i][j].items():
                vec[(i*m+j)*len(monos) + idx[e]] = c % p
    # check all monomials have degree deg
    for i in range(m):
        for j in range(m):
            for e in P[i][j]:
                assert sum(e)==deg
    return vec

def check_pfaffian():
    print("\n=== 2. Pfaffian-cofactor counterexamples ===")
    for m in (4,6):
        for p in (3,5):
            assert pfaffian_check.run(m,p)
    # Non-membership of P in the standard space at the boundary n = r-1
    for (m,n,p) in [(4,1,3),(6,2,3)]:
        d = m*(m-1)//2
        # rebuild generic skew X and P over F_p
        X=[[{} for _ in range(m)] for _ in range(m)]
        idx=0
        for i in range(m):
            for j in range(i+1,m):
                e=[0]*d; e[idx]=1; e=tuple(e); idx+=1
                X[i][j]={e:1}; X[j][i]={e:p-1}
        pf,P = pfaffian_check.cofactor_matrix(X,m,d,p)
        res = explore.analyze(m,('orth','K'),n,p,verbose=False)
        monos = res['M_n']
        vecP = poly_matrix_to_vector(P,m,n,monos,p)
        rank_std = explore.rank_of_vectors(res['std_vecs'], res['nvars'], p)
        rank_with_P = explore.rank_of_vectors(res['std_vecs']+[vecP], res['nvars'], p)
        print(f"m={m} n={n} p={p}: dimStd={rank_std}, rank(Std + P)={rank_with_P}, "
              f"P outside Std={rank_with_P==rank_std+1}")
        assert rank_with_P == rank_std + 1
        assert res['dimC'] > res['dimStd']
    print("Pfaffian-cofactor assertions: OK")

# ----------------------------------------------------------------------
# 3. Symbolic degree-2 counterexamples
# ----------------------------------------------------------------------

def check_degree_two_symbolic():
    print("\n=== 3. Degree-2 symbolic counterexamples ===")
    # (a) Symplectic M_2, X = S(A) = F I
    a,b,c,d = sp.symbols('a b c d')
    X = sp.Matrix([[a,b],[c,d]])
    J = sp.Matrix([[0,1],[-1,0]])
    I = sp.eye(2)
    star_of = lambda Z: sp.simplify(J.inv()*Z.T*J)
    star = star_of(X)
    assert sp.simplify(star - (sp.trace(X)*I - X)) == sp.zeros(2)
    assert star_of(star) == X
    # symmetric iff a=d and b=c=0 (2 invertible)
    diff = (star - X).applyfunc(sp.expand)
    assert diff == sp.Matrix([[d-a, -2*b], [-2*c, a-d]])
    E12 = sp.Matrix([[0,1],[0,0]])
    E11 = sp.Matrix([[1,0],[0,0]])
    assert E11*E12 == E12 and E12*E11 == sp.zeros(2)
    # trace formulas t(aI)=a^n E12 commute and are additive traces
    a0 = sp.symbols('a0')
    for n in range(1,5):
        t = a0**n * E12
        x = a0*I
        assert sp.expand(t*x - x*t) == sp.zeros(2)
    print("Symplectic M_2: S=FI, t(aI)=a^n E12 commuting, t(I)=E12 noncentral: OK")

    # (b) Transposed M_2 over Q(delta), delta^2=2; K=FJ, t(aJ)=v^n J
    u,v = sp.symbols('u v')
    delta = sp.sqrt(2)
    Jsk = sp.Matrix([[0,1],[-1,0]])
    assert Jsk.T == -Jsk and Jsk*Jsk == -sp.eye(2)
    for n in range(1,8):
        # a = u+v delta; v^n is not divisible by a in Q(delta)[u,v]
        rem = sp.rem(v**n, u + v*delta, u)
        assert sp.simplify(rem - v**n) == 0
        assert sp.simplify(rem) != 0
    print("Transposed M_2 over Q(sqrt2): v^n not divisible by u+v*sqrt2 for n=1..7: OK")

# ----------------------------------------------------------------------
# 4. Exact finite-field linear-system check over F_{p^2}
# ----------------------------------------------------------------------

def f2_add(x,y,p): return ((x[0]+y[0])%p, (x[1]+y[1])%p)
def f2_sub(x,y,p): return ((x[0]-y[0])%p, (x[1]-y[1])%p)
def f2_mul(x,y,p,d):
    return ((x[0]*y[0] + d*x[1]*y[1])%p, (x[0]*y[1] + x[1]*y[0])%p)
def f2_scalar(c,x,p): return ((c*x[0])%p, (c*x[1])%p)
def f2_pow(x,e,p,d):
    r=(1,0); b=x
    while e:
        if e&1: r=f2_mul(r,b,p,d)
        b=f2_mul(b,b,p,d); e//=2
    return r


def check_m4_symplectic_charpoly():
    print("\n=== 3b. Symplectic M_4 symmetric generic characteristic polynomial is a square ===")
    a0,a1,a2,a3,a4,a5 = sp.symbols('a0:6')
    lam = sp.Symbol('lam')
    X = sp.Matrix([[a0,a1,0,a2],[a3,a4,-a2,0],[0,a5,a0,a3],[-a5,0,a1,a4]])
    cp = sp.factor(sp.expand((lam*sp.eye(4)-X).det()))
    # cp must be q(lam)^2 for a quadratic q
    q = lam**2 + (a0-a4)*lam + (a0*a4 - a0*a0 - a1*a3 - a2*a5) # placeholder, compare exact square
    # derive square by checking cp is a perfect square in F[a,lam]
    poly = sp.Poly(sp.expand(cp), lam)
    coeffs = poly.all_coeffs()
    # polynomial square test: leading coeff 1; solve square recursively
    # cp = (lam^2 + b1 lam + b0)^2
    c1 = sp.expand(coeffs[1]/2)
    c0 = sp.expand((coeffs[2] - c1**2)/2)
    sq = sp.expand((lam**2 + c1*lam + c0)**2 - cp)
    assert sq == 0
    print("Generic J-symmetric 4x4 matrix: charpoly is a square of a quadratic: OK")

def check_quadratic_field_system():
    print("\n=== 4. Exact F_{p^2} linear-system check for K(M_2) quadratic counterexample ===")
    print("columns: n p d variables equations rankA rankAug inconsistent")
    ok=True
    for p in (3,5,7):
        # find nonsquare d
        d=None
        for cand in range(2,p):
            if all(pow(cand,(p-1)//2,p)!=1 for _ in range(1)):
                # Legendre symbol != 1 and !=0
                if pow(cand,(p-1)//2,p)==p-1:
                    d=cand; break
        assert d is not None
        for n in (1,2):
            if p <= n: continue
            # variables: for i=0..n, coefficients of homogeneous degree i poly in u,v with F_p2 coeffs
            # c_{i,r} for r=0..i, each has two F_p coords (a,b).
            var_index={}
            nvars=0
            for i in range(n+1):
                for r in range(i+1):
                    var_index[(i,r,0)]=nvars; nvars+=1
                    var_index[(i,r,1)]=nvars; nvars+=1
            # equations indexed by x=(u,v) in F_p^2 (p^2 points) and 4 F_p coords of pair (alpha,beta) in F_p2^2
            # Represent value as (alpha0,alpha1,beta0,beta1) for alpha I + beta J.
            rows={}
            for uu in range(p):
                for vv in range(p):
                    # x = a J, a = uu + vv*delta
                    a=(uu,vv)
                    # powers (aJ)^(n-i) = scalar or J component: compute (aj)^k
                    # aj = a*J.  (aj)^2 = -a^2 I, (aj)^(2r)=(-1)^r a^(2r) I,
                    # (aj)^(2r+1)=(-1)^r a^(2r+1) J.
                    for i in range(n+1):
                        k=n-i
                        # compute (aJ)^k as pair (scalar, Jcoeff) in F_p2
                        if k==0:
                            power=((1,0),(0,0))  # alpha, beta
                        elif k%2==0:
                            r=k//2
                            alpha=f2_pow(a,2*r,p,d)
                            if r%2==1: alpha=f2_sub((0,0),alpha,p)
                            power=(alpha,(0,0))
                        else:
                            r=(k-1)//2
                            beta=f2_pow(a,2*r+1,p,d)
                            if r%2==1: beta=f2_sub((0,0),beta,p)
                            power=((0,0),beta)
                        # for each monomial coefficient lambda_i = c0 + c1 delta
                        for rr in range(i+1):
                            mono=pow(uu,rr,p)*pow(vv,i-rr,p)%p
                            # basis vectors for c0 and c1 (delta)
                            for coord in (0,1):
                                col=var_index[(i,rr,coord)]
                                if coord==0:
                                    lam=((1,0),(0,0))  # c0 part contributes 1
                                else:
                                    lam=((0,1),(0,0))  # c1 part contributes delta
                                lam_mono=f2_scalar(mono,lam[0],p)
                                prod=f2_mul(lam_mono,power[0],p,d)
                                prod2=f2_mul(lam_mono,power[1],p,d)
                                vals=[prod[0],prod[1],prod2[0],prod2[1]]
                                for kk,val in enumerate(vals):
                                    if val:
                                        key=(uu*p+vv,kk)
                                        row=rows.get(key)
                                        if row is None: row={}; rows[key]=row
                                        nv=(row.get(col,0)+val)%p
                                        if nv: row[col]=nv
                                        elif col in row: del row[col]
            # target t(aJ)=v^n J -> (alpha=0,beta=(v^n,0))
            augrows=[]
            rows_list=[]
            for (pt,kk),row in rows.items():
                rows_list.append(row)
                vv_coord=pt%p
                uu_coord=pt//p
                rhs=0
                if kk==2:
                    rhs=pow(vv_coord,n,p)  # beta0
                ar=dict(row)
                if rhs: ar[nvars]=rhs
                augrows.append(ar)
            rankA=rank_rows(rows_list,nvars,p)
            rankAug=rank_rows(augrows,nvars+1,p)
            inconsistent = rankAug > rankA
            ok = ok and inconsistent
            print(f"n={n} p={p} d={d} variables={nvars} equations={4*p*p} "
                  f"rankA={rankA} rankAug={rankAug} inconsistent={inconsistent}")
    assert ok
    print("F_{p^2} linear-system assertions: OK")

if __name__ == '__main__':
    run_census()
    check_pfaffian()
    check_degree_two_symbolic()
    check_m4_symplectic_charpoly()
    check_quadratic_field_system()
    print("\nALL BD-66 CHECKS PASSED")
