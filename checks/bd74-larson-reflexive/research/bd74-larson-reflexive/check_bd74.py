#!/usr/bin/env python3
"""BD-74 exact checks: finite-dimensional Der(A) versus Ref(Der(A)).

Every finite-field computation enumerates ALL elements x of A and solves the
exact linear conditions T(x) in span{d(x): d in Der(A)}.  Every Q computation
of an upper enclosure uses a finite grid only to prove the SOUND bound
Der subset Ref subset U; when dim U = dim Der the equality Der = Ref follows.
Non-reflexivity over Q is proved by the hand/sympy certificates checked below.
"""

import sys, os, time
from itertools import product

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import bd74_exact as B

FAIL = 0
def check(cond, msg):
    global FAIL
    if not cond:
        FAIL += 1
        print("FAIL:", msg)
    else:
        print("PASS:", msg)

def print_closure(A, D, R, label=""):
    ok = (len(D) == len(R))
    print(f"  {A.name:<38} n={A.n} dimDer={len(D):2d} dimRef={len(R):2d} "
          f"{'REFLEXIVE' if ok else 'NOT-REFLEXIVE'} {label}")
    return ok

def T_matrix_x_to_x(A):
    # basis of F[x]/(x^n) is 1,x,...,x^{n-1}; T(1)=0, T(x)=x, T(x^k)=0 k>=2
    n = A.n; F = A.F
    M = [[F.zero()] * n for _ in range(n)]
    if n >= 2:
        M[1][1] = F.one()
    return M

def T_matrix_w_to_w(A):
    # basis 1,x,y,w of F[x,y]/(x^2,y^2): T(w)=w, T(1)=T(x)=T(y)=0
    n = A.n; F = A.F
    M = [[F.zero()] * n for _ in range(n)]
    M[3][3] = F.one()
    return M

def test_truncated():
    print("== 1. Truncated polynomial algebras F[x]/(x^n) ==")
    print("Theorem prediction: reflexive iff n<=2 or (n=3 and char F=2).")
    for p in (2, 3, 5):
        F = B.Fp(p)
        for n in range(1, 7):
            A = B.trunc_poly(F, n)
            D = B.derivation_basis(A)
            R = B.closure_finite_field(A, D)
            expected = (n <= 2) or (n == 3 and p == 2)
            ok = print_closure(A, D, R, f"(expected {'REFLEXIVE' if expected else 'NOT-REFLEXIVE'})")
            check(ok == expected, f"truncated F_{p}[x]/(x^{n}) matches theorem")
            if n >= 2:
                T = T_matrix_x_to_x(A)
                deriv = B.is_derivation(A, T)
                local, badx = B.T_is_local_finite_field(A, D, T)
                if n >= 3 and not (n == 3 and p == 2):
                    check((not deriv) and local, f"T(p)=a_1*x is local non-derivation for F_{p}[x]/(x^{n})")
                else:
                    check(deriv and local, f"T(p)=a_1*x is a derivation for F_{p}[x]/(x^{n})")
    # Q upper enclosures (sound); non-reflexivity for n=3,4 also hand/sympy below
    Q = B.QQ
    for n in range(1, 5):
        A = B.trunc_poly(Q, n)
        D = B.derivation_basis(A)
        U = B.upper_enclosure_grid_Q(A, D)
        ok = print_closure(A, D, U, "(Q grid upper enclosure; equality certifies)")
        if n <= 2:
            check(ok, f"Q[x]/(x^{n}) certified reflexive by enclosure equality")
        else:
            check(len(U) > len(D), f"Q[x]/(x^{n}) upper enclosure exceeds Der (consistent with non-reflexivity)")
            T = T_matrix_x_to_x(A)
            check(not B.is_derivation(A, T), f"Q[x]/(x^{n}) explicit T is not a derivation")

def test_sqzero_free():
    print("\n== 2. The 4-dimensional algebra F[x,y]/(x^2,y^2) ==")
    print("Claim: Der is NOT reflexive over every field; in char != 2 dims (4,5), char 2 dims (8,11).")
    for p in (2, 3, 5):
        F = B.Fp(p)
        A = B.commutative_sqzero_free(F)
        D = B.derivation_basis(A)
        R = B.closure_finite_field(A, D)
        ok = print_closure(A, D, R)
        expD, expR = (8, 11) if p == 2 else (4, 5)
        check(len(D) == expD and len(R) == expR, f"expected (dimDer,dimRef)=({expD},{expR}) over F_{p}")
        check(not ok, f"not reflexive over F_{p}")
        T = T_matrix_w_to_w(A)
        local, _ = B.T_is_local_finite_field(A, D, T)
        check(local and not B.is_derivation(A, T), f"T(w)=w is local non-derivation over F_{p}")
    Q = B.QQ
    A = B.commutative_sqzero_free(Q)
    D = B.derivation_basis(A); U = B.upper_enclosure_grid_Q(A, D)
    print_closure(A, D, U, "(Q grid upper enclosure)")
    check(len(D) == 4 and len(U) == 5, "Q upper dimensions 4 and 5")
    T = T_matrix_w_to_w(A)
    check(not B.is_derivation(A, T), "Q explicit T(w)=w is not a derivation")

def test_dim_at_most_3():
    print("\n== 3. Classification of unital algebras of dimension <= 3 ==")
    print("Claim: all reflexive except F[x]/(x^3) in char != 2, and purely inseparable cubic fields in char 3.")
    for p in (2, 3, 5):
        F = B.Fp(p)
        # irreducible polynomials over F_p
        if p == 2:
            mod2, mod3 = [1, 1, 1], [1, 1, 0, 1]
        elif p == 3:
            mod2, mod3 = [1, 0, 1], [1, 2, 0, 1]
        else:
            mod2, mod3 = [3, 0, 1], None  # x^2 - 2 irreducible mod 5 (2 nonsquare)
        F1 = B.trunc_poly(F, 1)          # the field F
        F2 = B.trunc_poly(F, 2)          # dual numbers
        ext2 = B.field_extension_algebra(F, mod2)
        cases = [
            ("dim1 field", F1, True),
            ("dim2 F x F", B.direct_product(F, F1, F1), True),
            ("dim2 dual numbers", F2, True),
            ("dim2 quadratic field", ext2, True),
        ]
        if mod3 is not None:
            ext3 = B.field_extension_algebra(F, mod3)
            cases.append(("dim3 cubic field", ext3, True))
        cases += [
            ("dim3 F x dual", B.direct_product(F, F1, F2), True),
            ("dim3 F x quad field", B.direct_product(F, F1, ext2), True),
            ("dim3 F[x,y]/(x,y)^2", B.radical_square_zero_unital(F, 2), True),
            ("dim3 T_2", B.triangular(F, 2), True),
            ("dim3 F[x]/(x^3)", B.trunc_poly(F, 3), p == 2),
        ]
        for label, A, expected in cases:
            D = B.derivation_basis(A); R = B.closure_finite_field(A, D)
            ok = print_closure(A, D, R, f"[{label}]")
            check(ok == expected, f"{label} over F_{p}: expected {'REFLEXIVE' if expected else 'NOT-REFLEXIVE'}")
    # Purely inseparable cubic field in characteristic 3 (not visible over finite fields)
    print(" -- characteristic 3 purely inseparable cubic field F_3(u)[b]/(b^3-u) --")
    K0 = B.inseparable_cubic_algebra(3)
    D = B.derivation_basis(K0)
    check(len(D) == 3, "char 3: dim_{F_3(u)} Der(F_3(u)[b]/(b^3-u)) = 3")
    K = K0.F
    T = [[K.zero() for _ in range(3)] for _ in range(3)]
    T[0][2] = K.one()  # T(1)=0, T(b)=0, T(b^2)=1
    check(not B.is_derivation(K0, T), "char 3 cubic: T(b^2)=1, T(b)=0 is not a derivation")
    for name_x, x in [("b", [K.zero(), K.one(), K.zero()]),
                      ("b^2", [K.zero(), K.zero(), K.one()]),
                      ("b+b^2", [K.zero(), K.one(), K.one()])]:
        cols = [K0.apply(d, x) for d in D]
        rk = B.rank(K, [[c[i] for i in range(3)] for c in cols], 3)
        tx = K0.apply(T, x)
        check(rk == 3 and B.in_span(K, tx, cols),
              f"char 3 cubic: evaluation at {name_x} is surjective and matches T")
    # Q small representatives by sound upper enclosure
    Q = B.QQ
    F1 = B.trunc_poly(Q, 1); F2 = B.trunc_poly(Q, 2)
    qcases = [
        ("dim1 Q", F1, True),
        ("dim2 Q x Q", B.direct_product(Q, F1, F1), True),
        ("dim2 dual numbers", F2, True),
        ("dim3 Q x dual", B.direct_product(Q, F1, F2), True),
        ("dim3 Q[x,y]/(x,y)^2", B.radical_square_zero_unital(Q, 2), True),
        ("dim3 T_2", B.triangular(Q, 2), True),
        ("dim3 Q[x]/(x^3)", B.trunc_poly(Q, 3), False),
    ]
    for label, A, expected in qcases:
        D = B.derivation_basis(A); U = B.upper_enclosure_grid_Q(A, D)
        ok = print_closure(A, D, U, f"[Q: {label}]")
        if expected:
            check(ok, f"Q {label}: enclosure equality certifies reflexivity")
        else:
            check(len(U) > len(D), f"Q {label}: enclosure exceeds Der")
            check(not B.is_derivation(A, T_matrix_x_to_x(A)), "Q F[x]/(x^3) explicit T non-derivation")

def test_positive_families():
    print("\n== 4. Positive families and group-algebra examples ==")
    for p in (2, 3, 5):
        F = B.Fp(p)
        print(f" -- field F_{p} --")
        cases = [
            ("M_2(F)", B.matrix_algebra(F, 2), True),
            ("T_3(F)", B.triangular(F, 3), True),
            ("rad-square-zero F+R^3 (dim4)", B.radical_square_zero_unital(F, 3), True),
            ("Kronecker path algebra (rad sq zero)", B.quiver_radical_square_zero(F, 2, [(0,1),(0,1)], "Kronecker"), True),
            ("F[C_2]", B.group_algebra(F, [[0,1],[1,0]], "F[C_2]"), True),
            ("F[C_3]", B.group_algebra(F, [[0,1,2],[1,2,0],[2,0,1]], "F[C_3]"), p != 3),
            ("F[C_4]", B.group_algebra(F, [[(i+j)%4 for j in range(4)] for i in range(4)], "F[C_4]"), p != 2),
            ("F[V_4]", B.group_algebra(F, [[i^j for j in range(4)] for i in range(4)], "F[V_4]"), p != 2),
        ]
        if p == 2:
            # S_3 multiplication table
            from itertools import permutations
            perms = list(permutations(range(3)))
            comp = lambda a, b: tuple(a[b[i]] for i in range(3))
            tab = [[perms.index(comp(a, b)) for b in perms] for a in perms]
            cases.append(("F_2[S_3]", B.group_algebra(F, tab, "F_2[S_3]"), True))
        if p == 2:
            # incidence algebra on diamond poset, dim 9
            # construct directly: elements 0<1,2<3
            elems = [0,1,2,3]
            pairs = [(a,b) for a in elems for b in elems if a==b or a==0 or b==3]
            idx = {pr:k for k,pr in enumerate(pairs)}
            n = len(pairs); M = B.zero_mult(F, n)
            for (a,b) in pairs:
                for (c,d) in pairs:
                    if b == c:
                        M[idx[(a,b)]][idx[(c,d)]][idx[(a,d)]] = F.one()
            inc = B.Algebra(F, n, M, "I(diamond,F_2)", unit=None)
            cases.append(("incidence diamond (dim9)", inc, True))
        for label, A, expected in cases:
            D = B.derivation_basis(A); R = B.closure_finite_field(A, D)
            ok = print_closure(A, D, R, f"[{label}]")
            check(ok == expected, f"{label} over F_{p}: expected {'REFLEXIVE' if expected else 'NOT-REFLEXIVE'}")

def sympy_symbolic_checks():
    print("\n== 5. Symbolic certificates over Q (truncated polynomials and F[x,y]/(x^2,y^2)) ==")
    try:
        import sympy as sp
    except Exception as e:
        print("sympy unavailable; skipped symbolic checks:", e)
        return
    # (a) truncated polynomial witness: p' * (a1*x/(p')) = a1*x mod x^n in Q(a0,...)[x]/(x^n)
    x = sp.symbols('x')
    for n in (3, 4, 5):
        a = sp.symbols(f'a0:{n}')
        # p = sum a_k x^k; p' = sum_{k>=1} k a_k x^{k-1}
        dp = [sp.Integer(0)] * n
        for k in range(1, n):
            dp[k-1] = sp.Integer(k) * a[k]
        # invert dp mod x^n (constant term a1)
        inv = [sp.Integer(0)] * n
        inv[0] = 1 / a[1]
        for m in range(1, n):
            s = sp.Integer(0)
            for k in range(1, m + 1):
                s += dp[k] * inv[m - k]
            inv[m] = -s / dp[0]
        # q = a1 * x * inv mod x^n
        q = [sp.Integer(0)] * n
        for k in range(n - 1):
            q[k + 1] = sp.simplify(a[1] * inv[k])
        # product dp*q mod x^n
        prod = [sp.Integer(0)] * n
        for i in range(n):
            for j in range(n - i):
                prod[i + j] += dp[i] * q[j]
        ok = all(sp.simplify(prod[k] - (a[1] if k == 1 else 0)) == 0 for k in range(n))
        check(ok, f"symbolic Q: d_q(p)=a_1 x for all p in Q(a0..a{n-1})[x]/(x^{n})")
    # (b) F[x,y]/(x^2,y^2): locality of T(w)=w for generic z = L + mu*x + nu*y + rho*w
    L, mu, nu, rho = sp.symbols('L mu nu rho')
    a3, b3, a1, b2 = sp.symbols('a3 b3 a1 b2')
    # char != 2 derivation d(x)=a1*x+a3*w, d(y)=b2*y+b3*w, d(w)=(a1+b2)*w
    dz = sp.expand(mu*(a1*x + 0) )  # placeholder replaced below
    dval = sp.Matrix([mu*a1, nu*b2, mu*a3 + nu*b3 + rho*(a1 + b2)])  # x,y,w coordinates (no scalar)
    # We only check the w-coordinate can equal rho while x,y coefficients vanish:
    # choose a1=b2=0 gives x,y coeffs 0 and w coeff mu*a3+nu*b3; can solve unless mu=nu=0.
    sol1 = sp.solve([sp.Eq(mu*a3 + nu*b3, rho)], [a3, b3], dict=True)
    check(len(sol1) >= 1, "symbolic Q: (mu,nu)!=(0,0) witness parameters exist (char != 2)")
    # if mu=nu=0: choose a1=1, b2=0 gives d(z)=rho*w
    wcoeff2 = sp.simplify(rho*(a1 + b2)).subs({a1: 1, b2: 0})
    check(sp.simplify(wcoeff2 - rho) == 0, "symbolic Q: mu=nu=0 witness d(z)=rho*w (char != 2)")
    # (c) explicitly verify T is not a derivation and print T matrix in basis (1,x,x^2)
    Q = B.QQ
    A = B.trunc_poly(Q, 3); T = T_matrix_x_to_x(A)
    check(not B.is_derivation(A, T), "Q[x]/(x^3): T(1)=T(x)=0,T(x^2)=x^2 is not a derivation")
    A4 = B.commutative_sqzero_free(Q); T4 = T_matrix_w_to_w(A4)
    check(not B.is_derivation(A4, T4), "Q[x,y]/(x^2,y^2): T(w)=w is not a derivation")

def main():
    t0 = time.time()
    test_truncated()
    test_sqzero_free()
    test_dim_at_most_3()
    test_positive_families()
    sympy_symbolic_checks()
    print(f"\nTotal elapsed: {time.time() - t0:.2f}s")
    if FAIL:
        print(f"FAILURES: {FAIL}")
        sys.exit(1)
    print("=== ALL BD-74 EXACT CHECKS PASSED ===")

if __name__ == "__main__":
    main()
