#!/usr/bin/env python3
"""Exact, deterministic checks for the BD-44 report.

All arithmetic is integer arithmetic or arithmetic in a prime field F_p
(never floating point, never randomized).  The script checks:

  A. The explicit Cayley--Hamilton degree-3 functional identity on M_2(Z),
     on all 64 basis triples, and exhaustively on M_2(F_2) and M_2(F_3).
     By trilinearity the 64 integer basis checks also prove the identity
     on M_2(F_p) for every prime p (in particular p=5).
  B. The direct-factor lift of the degree-3 nonstandard identity to the
     finite product A = M_2(F_2) x F_2, exhaustively on all 32^3 triples.
  C. The d=1 theorem on unital rings, exhaustively over all set-theoretic
     functions for m <= 3 on A = F_2, and the nonunital counterexamples
     (zero multiplication on F_2, and 2Z).
  D. The degree-2 failure for nonzero commutative unital rings and for
     upper triangular 2x2 matrices over F_2 and F_3.
"""

import itertools

if not __debug__:
    raise SystemExit("run check_bd44.py without -O: the assertions are the checks")

# ---------------------------------------------------------------------------
# 2x2 integer matrices as 4-tuples (a,b,c,d) = [[a,b],[c,d]]
# ---------------------------------------------------------------------------

I2 = (1, 0, 0, 1)
Z2 = (0, 0, 0, 0)
E11 = (1, 0, 0, 0)
E12 = (0, 1, 0, 0)
E21 = (0, 0, 1, 0)
E22 = (0, 0, 0, 1)
BASIS = [E11, E12, E21, E22]


def mulZ(X, Y):
    a, b, c, d = X
    e, f, g, h = Y
    return (a * e + b * g, a * f + b * h, c * e + d * g, c * f + d * h)


def addZ(X, Y):
    return tuple(x + y for x, y in zip(X, Y))


def subZ(X, Y):
    return tuple(x - y for x, y in zip(X, Y))


def negZ(X):
    return tuple(-x for x in X)


def smulZ(k, X):
    return tuple(k * x for x in X)


def trZ(X):
    return X[0] + X[3]


def T1Z(X):
    """T_1(X) = X - tr(X) I_2."""
    return subZ(X, smulZ(trZ(X), I2))


def E1Z(X2, X3):
    return negZ(mulZ(X3, T1Z(X2)))


def E2Z(X1, X3):
    return negZ(mulZ(X3, T1Z(X1)))


def E3Z(X1, X2):
    return addZ(mulZ(T1Z(X2), X1), mulZ(T1Z(X1), X2))


def SZ(X1, X2):
    return addZ(mulZ(T1Z(X2), X1), mulZ(T1Z(X1), X2))


def fi_sum_Z(X1, X2, X3):
    return addZ(addZ(mulZ(E1Z(X2, X3), X1), mulZ(E2Z(X1, X3), X2)),
                mulZ(E3Z(X1, X2), X3))


def run_A():
    print("A. Explicit Cayley--Hamilton degree-3 FI on M_2 (n=2, d=3)")
    count = 0
    for X1 in BASIS:
        for X2 in BASIS:
            for X3 in BASIS:
                assert fi_sum_Z(X1, X2, X3) == Z2, (X1, X2, X3)
                count += 1
    print("  integer basis triples checked:", count, "(all give 0)")
    # S(X1,X2) = (tr(X1 X2) - tr(X1) tr(X2)) I_2 on all basis pairs
    scount = 0
    for X1 in BASIS:
        for X2 in BASIS:
            scalar = trZ(mulZ(X1, X2)) - trZ(X1) * trZ(X2)
            assert SZ(X1, X2) == smulZ(scalar, I2), (X1, X2)
            scount += 1
    print("  scalar identity S(X1,X2)=(tr(X1X2)-tr(X1)tr(X2))I on basis pairs:",
          scount, "(all pass)")
    assert E1Z(E12, I2) == (0, -1, 0, 0)
    assert E3Z(E12, E21) == I2
    print("  E1(E12,I) =", E1Z(E12, I2), "!= 0 (so E1 is a nonzero function)")
    print("  E3(E12,E21) =", E3Z(E12, E21), "= I")
    print("  I={1,2,3}, J=empty, max(|I|,|J|)=3; standard solution has all E_i=0")


def elem_list(p):
    return [(a, b, c, d) for a in range(p) for b in range(p)
            for c in range(p) for d in range(p)]


def mulp(X, Y, p):
    a, b, c, d = X
    e, f, g, h = Y
    return ((a * e + b * g) % p, (a * f + b * h) % p,
            (c * e + d * g) % p, (c * f + d * h) % p)


def addp(X, Y, p):
    return tuple((x + y) % p for x, y in zip(X, Y))


def negp(X, p):
    return tuple((-x) % p for x in X)


def trp(X, p):
    return (X[0] + X[3]) % p


def T1p_mat(X, p):
    t = trp(X, p)
    return ((X[0] - t) % p, X[1] % p, X[2] % p, (X[3] - t) % p)


def E1p(X2, X3, p):
    return negp(mulp(X3, T1p_mat(X2, p), p), p)


def E2p(X1, X3, p):
    return negp(mulp(X3, T1p_mat(X1, p), p), p)


def E3p(X1, X2, p):
    return addp(mulp(T1p_mat(X2, p), X1, p),
                mulp(T1p_mat(X1, p), X2, p), p)


def check_exhaustive_M2(p):
    els = elem_list(p)
    idx = {X: i for i, X in enumerate(els)}
    n = len(els)
    zero = idx[(0, 0, 0, 0)]
    MT = [[idx[mulp(els[i], els[j], p)] for j in range(n)] for i in range(n)]
    AT = [[idx[addp(els[i], els[j], p)] for j in range(n)] for i in range(n)]
    E1i = [[idx[E1p(els[x2], els[x3], p)] for x3 in range(n)] for x2 in range(n)]
    E2i = [[idx[E2p(els[x1], els[x3], p)] for x3 in range(n)] for x1 in range(n)]
    E3i = [[idx[E3p(els[x1], els[x2], p)] for x2 in range(n)] for x1 in range(n)]
    bad = 0
    count = 0
    for x1 in range(n):
        for x2 in range(n):
            for x3 in range(n):
                t1 = MT[E1i[x2][x3]][x1]
                t2 = MT[E2i[x1][x3]][x2]
                t3 = MT[E3i[x1][x2]][x3]
                tot = AT[AT[t1][t2]][t3]
                if tot != zero:
                    bad += 1
                count += 1
    return count, bad


def run_A_exhaustive():
    for p in (2, 3):
        count, bad = check_exhaustive_M2(p)
        assert bad == 0
        print(f"  exhaustive M_2(F_{p}): {count} triples checked, {bad} failures")
    # E1 nonzero modulo 5 too (same integer value 2 mod 5? E1(E12,I)=(0,-1,0,0))
    assert E1p(E12, I2, 5) == (0, 4, 0, 0)
    print("  M_2(F_5): identity follows from the 64 integer basis triples "
          "(the expression is trilinear in X1,X2,X3); E1(E12,I)=(0,4,0,0) != 0")


# ---------------------------------------------------------------------------
# B. Direct-factor lift to A = M_2(F_2) x F_2
# ---------------------------------------------------------------------------

def run_B():
    print("B. Direct-factor lift of the degree-3 FI to A = M_2(F_2) x F_2")
    p = 2
    els = elem_list(p)
    idx = {X: i for i, X in enumerate(els)}
    n = len(els)
    zero = idx[(0, 0, 0, 0)]
    MT = [[idx[mulp(els[i], els[j], p)] for j in range(n)] for i in range(n)]
    AT = [[idx[addp(els[i], els[j], p)] for j in range(n)] for i in range(n)]
    E1i = [[idx[E1p(els[x2], els[x3], p)] for x3 in range(n)] for x2 in range(n)]
    E2i = [[idx[E2p(els[x1], els[x3], p)] for x3 in range(n)] for x1 in range(n)]
    E3i = [[idx[E3p(els[x1], els[x2], p)] for x2 in range(n)] for x1 in range(n)]
    # elements of A as (matrix index, scalar bit)
    A = [(m, c) for m in range(n) for c in range(2)]
    bad = 0
    count = 0
    for (m1, c1) in A:
        for (m2, c2) in A:
            for (m3, c3) in A:
                # lifted E1 depends on (x2,x3), E2 on (x1,x3), E3 on (x1,x2)
                l1 = (E1i[m2][m3], 0)
                l2 = (E2i[m1][m3], 0)
                l3 = (E3i[m1][m2], 0)
                t1 = (MT[l1[0]][m1], l1[1] * c1 % 2)
                t2 = (MT[l2[0]][m2], l2[1] * c2 % 2)
                t3 = (MT[l3[0]][m3], l3[1] * c3 % 2)
                s0 = AT[AT[t1[0]][t2[0]]][t3[0]]
                s1 = (t1[1] + t2[1] + t3[1]) % 2
                if (s0, s1) != (zero, 0):
                    bad += 1
                count += 1
    assert bad == 0
    print(f"  all triples in A checked: {count}, failures: {bad}")
    # lifted E1 is nonzero as a function: at x2=(E12,0), x3=(I,0)
    iE12 = idx[E12]
    iI = idx[I2]
    val = (E1i[iE12][iI], 0)
    print("  lifted E1(((E12,0),(I,0))) =", els[val[0]], "x", val[1], "!= zero")
    assert els[val[0]] != Z2
    print("  Since J is empty, standard solution on A requires all E_i=0;")
    print("  the lift is a nonstandard solution at degree 3 (max(|I|,|J|)=3).")


# ---------------------------------------------------------------------------
# C. d=1 theorem on A=F_2 (exhaustive over functions for m <= 3) and
#    nonunital counterexamples.
# ---------------------------------------------------------------------------

def funcs_on_A_pow(k):
    """All functions from A^k (A=F_2) to A; A^0 is a one-point set."""
    domain = list(itertools.product((0, 1), repeat=k)) if k >= 1 else [()]
    npts = len(domain)
    return domain, [tuple(vals) for vals in itertools.product((0, 1), repeat=npts)]


def apply_f(f, domain, point):
    return f[domain.index(point)]


def run_C():
    print("C. Condition (a) at d=1 on A=F_2: exhaustive over all functions for m<=3")
    total_shapes = 0
    total_solutions = 0
    for m in (1, 2, 3):
        domain_m1, all_funcs = funcs_on_A_pow(m - 1)
        npts = len(domain_m1)
        tuples_m = list(itertools.product((0, 1), repeat=m))
        shapes = [((), ())]
        for i in range(1, m + 1):
            shapes.append(((i,), ()))
            shapes.append(((), (i,)))
        for i in range(1, m + 1):
            for j in range(1, m + 1):
                shapes.append(((i,), (j,)))
        for I, J in shapes:
            total_shapes += 1
            if I == () and J == ():
                cand = [((), ())]
            elif len(I) == 1 and J == ():
                cand = [((E,), ()) for E in all_funcs]
            elif I == () and len(J) == 1:
                cand = [((), (F,)) for F in all_funcs]
            else:
                cand = [((E,), (F,)) for E in all_funcs for F in all_funcs]
            for fI, fJ in cand:
                ok = True
                for xs in tuples_m:
                    s = 0
                    for i in I:
                        arg = tuple(xs[t] for t in range(m) if t != i - 1)
                        s += apply_f(fI[I.index(i)], domain_m1, arg) * xs[i - 1]
                    for j in J:
                        arg = tuple(xs[t] for t in range(m) if t != j - 1)
                        s += xs[j - 1] * apply_f(fJ[J.index(j)], domain_m1, arg)
                    if s % 2 != 0:
                        ok = False
                        break
                if not ok:
                    continue
                total_solutions += 1
                if I == () and J == ():
                    continue
                if len(I) == 1 and J == ():
                    assert fI[0] == tuple([0] * npts), (m, I, J, fI)
                elif I == () and len(J) == 1:
                    assert fJ[0] == tuple([0] * npts), (m, I, J, fJ)
                else:
                    i, j = I[0], J[0]
                    E, F = fI[0], fJ[0]
                    if i == j:
                        for idxp in range(npts):
                            assert E[idxp] == F[idxp]
                    else:
                        dom_p = (list(itertools.product((0, 1), repeat=m - 2))
                                 if m >= 2 else [()])
                        rem_idx = [t for t in range(m) if t not in (i - 1, j - 1)]
                        pvals = []
                        for rem in dom_p:
                            xs = [0] * m
                            xs[j - 1] = 1
                            for pos, t in enumerate(rem_idx):
                                xs[t] = rem[pos]
                            argE = tuple(xs[t] for t in range(m) if t != i - 1)
                            pvals.append(apply_f(E, domain_m1, argE))
                        for xs in tuples_m:
                            rem = tuple(xs[t] for t in rem_idx)
                            p = pvals[dom_p.index(rem)]
                            argE = tuple(xs[t] for t in range(m) if t != i - 1)
                            argF = tuple(xs[t] for t in range(m) if t != j - 1)
                            assert apply_f(E, domain_m1, argE) == (xs[j - 1] * p) % 2
                            assert apply_f(F, domain_m1, argF) == (p * xs[i - 1]) % 2
        print(f"  m={m}: {len(shapes)} shapes, all solutions standard "
              f"(functions per variable: {len(all_funcs)})")
    print(f"  total shapes checked: {total_shapes}; total solutions: {total_solutions}")
    print("  C2. Nonunital counterexamples:")
    zs = (0, 1)
    zmul = lambda x, y: 0
    assert all(zmul(x, y) == 0 for x in zs for y in zs)
    assert all(zmul(1, x) == 0 for x in zs)
    print("     A=F_2 with zero multiplication: E_1=1 gives E_1*x=0 for all x,")
    print("     while standard solution of I={1},J=empty is E_1=0; nonstandard.")
    for q in range(-20, 21):
        assert 2 * (2 * q) != 2
    print("     A=2Z: E_1(x_2)=x_2, F_2(x_1)=-x_1 (m=2,I={1},J={2}) solves")
    print("     x_2*x_1 - x_2*x_1=0. Standard would need p in 2Z with x_2*p=x_2")
    print("     for all x_2 in 2Z; x_2=2 forces 2p=2 with p=2q, i.e. 4q=2,")
    print("     impossible in Z (4 does not divide 2).")


# ---------------------------------------------------------------------------
# D. Degree-2 failure: commutative and upper triangular rings
# ---------------------------------------------------------------------------

def run_D():
    print("D. Degree-2 failures (max(|I|,|J|)=2, J=empty)")
    for p in (2, 3):
        A = list(range(p))
        bad = 0
        for x1 in A:
            for x2 in A:
                # E1(x2)=-x2, E2(x1)=x1: E1 x1 + E2 x2 = -x2*x1 + x1*x2 = 0
                if (-x2 * x1 + x1 * x2) % p != 0:
                    bad += 1
        assert bad == 0
        assert (-1) % p != 0
        print(f"  commutative A=F_{p}: E1(x2)=-x2, E2(x1)=x1; "
              f"{p*p} pairs checked, {bad} failures; E2(1)=1 != 0")
    # Upper triangular 2x2 matrices over F_p: triples (a,b,d)
    for p in (2, 3):
        els = [(a, b, d) for a in range(p) for b in range(p)
               for d in range(p)]
        def umul(X, Y, p=p):
            a, b, d = X
            e, f, h = Y
            return ((a * e) % p, (a * f + b * h) % p, (d * h) % p)
        def E_up(X, p=p):
            # e_{12} X = [[0, d],[0, 0]] for X = [[a,b],[0,d]]
            a, b, d = X
            return (0, d % p, 0)
        bad = 0
        count = 0
        for X1 in els:
            for X2 in els:
                lhs1 = umul(E_up(X1), X2)   # E(x1)*x2
                lhs2 = umul(E_up(X2), X1)   # E(x2)*x1
                # the FI with I={1,2}, J=empty is E(x1)*x2 - E(x2)*x1 = 0
                diff = tuple((lhs1[t] - lhs2[t]) % p for t in range(3))
                if diff != (0, 0, 0):
                    bad += 1
                count += 1
        assert bad == 0
        assert E_up((1, 0, 0)) == (0, 0, 0)
        assert E_up((0, 0, 1)) == (0, 1, 0)
        print(f"  upper triangular T_2(F_{p}): E(X)=e12*X satisfies "
              f"E(x1)x2-E(x2)x1=0 on {count} pairs, {bad} failures; "
              f"E(E11)={E_up((1,0,0))}, E(E22)={E_up((0,0,1))} (E nonzero)")
    # Regression check: E(X)=e12*X fails over noncommutative S=M_2(F_2),
    # T_2(S) inside M_4(F_2) (blocks 2x2).  This is why Theorem 2(ii)
    # assumes S commutative.
    N = 4
    def pmul(A, B):
        out = [0] * (N * N)
        for i in range(N):
            for k in range(N):
                if A[i * N + k]:
                    for j in range(N):
                        out[i * N + j] ^= (A[i * N + k] & B[k * N + j])
        return tuple(out)
    def put(entries):
        M = [0] * (N * N)
        for (i, j) in entries:
            M[i * N + j] = 1
        return tuple(M)
    X = put([(2, 3)])          # diag(0, E12) in T_2(M_2(F_2))
    Y = put([(3, 2)])          # diag(0, E21)
    e = put([(0, 2), (1, 3)])  # block e_{12} with identity block I_2
    XY = pmul(X, Y)
    YX = pmul(Y, X)
    comm = tuple(a ^ b for a, b in zip(XY, YX))
    lhs = pmul(e, comm)
    nz = [(i, j) for i in range(N) for j in range(N) if lhs[i * N + j]]
    assert nz == [(0, 2), (1, 3)], nz
    for Z in (X, Y):
        assert all(Z[i * N + j] == 0 for i in (2, 3) for j in (0, 1))
    print("  noncommutative S=M_2(F_2), T_2(S) inside M_4(F_2): with")
    print("    X=diag(0,E12), Y=diag(0,E21), e=block e12, e[X,Y] has nonzero")
    print("    entries", nz, "; so E(X)=e*X fails E(X)Y-E(Y)X=0.")
    print("    Theorem 2(ii) is therefore stated only for commutative S;")
    print("    the noncommutative-S case at d=2 is recorded as open.")


if __name__ == "__main__":
    run_A()
    run_A_exhaustive()
    run_B()
    run_C()
    run_D()
    print("ALL BD44 CHECKS PASSED")
