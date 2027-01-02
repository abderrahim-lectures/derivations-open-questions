#!/usr/bin/env python3
"""BD-57 exact checks on explicit Lie algebras over Q, F_2 and F_3.

Only exact Fraction / integer-mod-p arithmetic is used.  No floating point,
no randomized checks.  Run from the repository root:
    python3 research/bd57-span-cl-kl-ml/check_examples.py
"""
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

from bd57_core import Field, LieAlgebra, make_lie, rref_basis, rank_matrix


def check_identities(name, L):
    inv = L.invariants()
    F = L.F
    n = L.n
    # exact decomposition identities of Theorem A/B
    assert inv['dim_Sym2'] == n * (n + 1) // 2
    assert inv['dim_M'] == n * n - inv['dim_derived']
    assert inv['dim_Z2'] == n * (n - 1) // 2 - inv['dim_derived']
    assert inv['dim_spanK'] == inv['dim_Sym2'] + inv['dim_Kprime']
    assert inv['dim_Cplus'] == inv['dim_Sym2'] + inv['dim_B2']
    assert inv['dim_M'] == inv['dim_Sym2'] + inv['dim_Z2']
    assert inv['dim_H2'] == inv['dim_Z2'] - inv['dim_B2']
    assert inv['dim_M_minus_Cplus'] == inv['dim_H2']
    assert inv['dim_M_minus_spanK'] == inv['dim_Z2'] - inv['dim_Kprime']
    assert inv['dim_B2_plus_Kprime'] == inv['dim_B2'] + inv['dim_Kprime'] - inv['dim_B2_intersect_Kprime']
    assert inv['dim_Cplus_plus_spanK'] == inv['dim_Sym2'] + inv['dim_B2_plus_Kprime']
    assert inv['dim_Cplus_intersect_spanK'] == inv['dim_Sym2'] + inv['dim_B2_intersect_Kprime']
    assert inv['dim_Cplus_plus_spanK_direct'] == inv['dim_Cplus_plus_spanK']
    assert inv['zpd'] == (inv['dim_spanK'] == inv['dim_M']) == (inv['dim_Kprime'] == inv['dim_Z2'])
    assert inv['centrally_closed'] == (inv['dim_B2'] == inv['dim_Z2']) == (inv['dim_Cplus'] == inv['dim_M'])
    assert inv['dim_B2_intersect_Kprime'] <= min(inv['dim_B2'], inv['dim_Kprime'])
    assert inv['codim_B2_plus_Kprime_in_Z2'] <= min(inv['dim_H2'], inv['dim_M_minus_spanK'])
    if F.p != 2:
        assert inv['dim_C'] == inv['dim_Cplus']
    else:
        assert inv['dim_C'] <= inv['dim_Cplus']
    assert 0 <= inv['dim_C_plus_spanK'] <= inv['dim_M']
    print(f"{name:16s} F={('Q' if F.p == 0 else 'F'+str(F.p)):3s} n={n} "
          f"M={inv['dim_M']:2d} K={inv['dim_spanK']:2d} C={inv['dim_C']:2d} "
          f"C+={inv['dim_Cplus']:2d} Z={inv['dim_Z2']:2d} B={inv['dim_B2']:2d} "
          f"K'={inv['dim_Kprime']:2d} H2={inv['dim_H2']:2d} "
          f"int={inv['dim_B2_intersect_Kprime']:2d} sum={inv['dim_B2_plus_Kprime']:2d} "
          f"delta={inv['codim_B2_plus_Kprime_in_Z2']:2d} "
          f"zpd={int(inv['zpd'])} cc={int(inv['centrally_closed'])} "
          f"B<=K'={int(inv['B2_subset_Kprime'])} K'<=B={int(inv['Kprime_subset_B2'])} "
          f"C+K=M={int(inv['C_plus_spanK_eq_M'])}")
    return inv


def direct_sum(brs1, n1, brs2, n2):
    brs = list(brs1) + [(i + n1, j + n1, k + n1, c) for (i, j, k, c) in brs2]
    return brs, n1 + n2


# ---------------------------------------------------------------------------
# explicit Lie algebras (0-based indices; (i,j,k,c) means [e_i,e_j] += c e_k)

def abelian(n):
    return [], n


def heisenberg(m):
    """Standard Heisenberg of dimension 2m+1: [x_i,y_i]=z (i=0..m-1)."""
    n = 2 * m + 1
    z = n - 1
    brs = [(2 * i, 2 * i + 1, z, 1) for i in range(m)]
    return brs, n


def filiform(n):
    # [e_0,e_i] = e_{i+1}, i=1..n-2
    return [(0, i, i + 1, 1) for i in range(1, n - 1)], n


def free_2step(r):
    # generators e_0..e_{r-1}; central brackets e_{i,j}
    import itertools
    pairs = list(itertools.combinations(range(r), 2))
    n = r + len(pairs)
    brs = [(i, j, r + t, 1) for t, (i, j) in enumerate(pairs)]
    return brs, n


L5_BRACKETS = [(0, 1, 2, 1), (0, 2, 3, 1), (0, 3, 4, 1), (1, 2, 4, 1)]
# age(1)=b(2)=b ltimes V(2) as in Bresar et al. 2019 p.15:
# basis H=0, E=1, u=2, v=3; [H,E]=2E, [H,u]=u, [H,v]=-v, [E,v]=u
AGE1_BRACKETS = [(0, 1, 1, 2), (0, 2, 2, 1), (0, 3, 3, -1), (1, 3, 2, 1)]
# Q over F_2 (BD-34 m6): [h,e]=e, [h,v]=v, [e,u]=v, [e,v]=u
Q_BRACKETS = [(0, 1, 1, 1), (0, 3, 3, 1), (1, 2, 3, 1), (1, 3, 2, 1)]
# E_6 central extension of L_5: basis e1..e5,z0 = 0..5
E6_BRACKETS = [(0, 1, 2, 1), (0, 2, 3, 1), (0, 3, 4, 1), (0, 3, 5, 1), (1, 2, 4, 1)]
# N3(1) over F_3: [z,x]=y, [w,x]=x+z, [w,y]=y, [w,z]=x (indices z=0,w=1,x=2,y=3)
N3_XI1 = [(0, 2, 3, 1), (1, 2, 2, 1), (1, 2, 0, 1), (1, 3, 3, 1), (1, 0, 2, 1)]
# N2 over F_3: indices x=0,y=1,z=2,w=3: [z,x]=y, [w,x]=x, [w,y]=2y, [w,z]=z
N2_BR = [(2, 0, 1, 1), (3, 0, 0, 1), (3, 1, 1, 2), (3, 2, 2, 1)]


def alt_eval(F, phi, x, y):
    """phi is dict (i,j)->value for i<j, extended by skew symmetry."""
    ans = F.zero()
    for (i, j), val in phi.items():
        term = F.sub(F.mul(x[i], y[j]), F.mul(x[j], y[i]))
        ans = F.add(ans, F.mul(val, term))
    return ans


def wedge_basis_vectors(L):
    n = L.n
    pairs = [(i, j) for i in range(n) for j in range(i + 1, n)]
    return pairs


def check_alt_cocycle_and_kprime(name, L, phi, require_cocycle=True):
    """Certify phi is an alternating form vanishing on K'_L and, if requested,
    satisfies the 2-cocycle identity."""
    F = L.F
    n = L.n
    if require_cocycle:
        for i in range(n):
            ei = [F.zero()] * n
            ei[i] = F.one()
            for j in range(n):
                ej = [F.zero()] * n
                ej[j] = F.one()
                bij = L.br_vec(ei, ej)
                for l in range(n):
                    el = [F.zero()] * n
                    el[l] = F.one()
                    bjl = L.br_vec(ej, el)
                    bli = L.br_vec(el, ei)
                    val = F.add(F.add(alt_eval(F, phi, bij, el),
                                      alt_eval(F, phi, bjl, ei)),
                                alt_eval(F, phi, bli, ej))
                    assert F.iszero(val), (name, "cocycle fails", i, j, l, val)
    # check vanishing on the computed basis of K'_L
    Z2, B2, Kp, N = L.exterior_subspaces()
    pairs = wedge_basis_vectors(L)
    pidx = {p: t for t, p in enumerate(pairs)}
    for vec in Kp:
        val = F.zero()
        for (i, j), t in pidx.items():
            c = vec[t]
            if not F.iszero(c):
                pv = phi.get((i, j), F.zero())
                val = F.add(val, F.mul(c, pv))
        assert F.iszero(val), (name, "phi does not vanish on K'")
    return Z2, B2, Kp, pairs, pidx


def check_explicit_certificates():
    print("\n=== explicit counterexamples and certificates ===")
    # 1. characteristic-2 defect of Remark 2.4: one-dimensional abelian over F_2
    L = make_lie(1, [], 2)
    inv = check_identities("F2^1 (abelian)", L)
    assert inv['dim_M'] == 1 and inv['dim_spanK'] == 1 and inv['dim_C'] == 0
    assert inv['dim_Cplus'] == 1 and inv['dim_H2'] == 0
    assert inv['zpd'] and inv['centrally_closed']
    print("  Remark 2.4 characteristic-2 counterexample: F_2 one-dimensional abelian has "
          "H^2=0 and span C_L=0 != M_L=F_2(e tensor e).")

    # 2. L5: strict chain B_2 < K' < Z_2, delta = 1, every characteristic
    for p in (0, 2, 3):
        L = make_lie(5, L5_BRACKETS, p)
        assert L.is_lie()
        inv = check_identities("L5", L)
        assert inv['dim_Z2'] == 7 and inv['dim_B2'] == 4 and inv['dim_Kprime'] == 6
        assert inv['dim_B2_intersect_Kprime'] == 4
        assert inv['B2_subset_Kprime'] and not inv['Kprime_subset_B2']
        assert inv['codim_B2_plus_Kprime_in_Z2'] == 1
        assert not inv['zpd'] and not inv['centrally_closed']
        assert inv['dim_M'] == 22 and inv['dim_spanK'] == 21 and inv['dim_Cplus'] == 19
        # phi_5(e1,e4)=1 on basis indices 0,3; all other basis values 0
        F = L.F
        phi = {(0, 3): F.one()}
        Z2, B2, Kp, pairs, pidx = check_alt_cocycle_and_kprime("L5", L, phi)
        # w = e1^e4 - e2^e3 = pair (0,3) - pair (1,2)
        w = [F.zero()] * len(pairs)
        w[pidx[(0, 3)]] = F.one()
        w[pidx[(1, 2)]] = F.neg(F.one())
        # verify w in Z_2 via d1
        okZ = True
        for k in range(5):
            s = F.zero()
            for (i, j), t in pidx.items():
                c = L.br[i][j][k]
                if not F.iszero(c) and not F.iszero(w[t]):
                    s = F.add(s, F.mul(w[t], c))
            if not F.iszero(s):
                okZ = False
        assert okZ
        val = F.zero()
        for (i, j), t in pidx.items():
            pv = phi.get((i, j), F.zero())
            val = F.add(val, F.mul(w[t], pv))
        assert val == F.one()
        print(f"  L5 cocycle certificate over {'Q' if p == 0 else 'F'+str(p)}: "
              f"phi_5 is a cocycle, vanishes on K'_L, phi_5(e1^e4-e2^e3)=1 with "
              f"e1^e4-e2^e3 in Z_2; delta=1.")

    # 3. Q over F_2: centrally closed, not zpd, phi_Q(h,v)=1
    L = make_lie(4, Q_BRACKETS, 2)
    assert L.is_lie()
    inv = check_identities("Q (F2)", L)
    assert inv['dim_Z2'] == 3 and inv['dim_B2'] == 3 and inv['dim_H2'] == 0
    assert inv['dim_Kprime'] == 2 and not inv['zpd'] and inv['centrally_closed']
    assert inv['dim_B2_intersect_Kprime'] == 2 and inv['Kprime_subset_B2']
    assert inv['dim_M'] == 13 and inv['dim_spanK'] == 12
    assert inv['dim_C'] == 10 and inv['dim_Cplus'] == 13
    F = L.F
    phi = {(0, 3): F.one()}  # phi(h,v)=1
    Z2, B2, Kp, pairs, pidx = check_alt_cocycle_and_kprime("Q", L, phi, require_cocycle=False)
    w = [F.zero()] * len(pairs)
    w[pidx[(0, 3)]] = F.one()  # h^v
    w[pidx[(1, 2)]] = F.one()  # e^u
    val = F.zero()
    for (i, j), t in pidx.items():
        pv = phi.get((i, j), F.zero())
        val = F.add(val, F.mul(w[t], pv))
    assert val == F.one()
    print("  Q over F_2: the alternating form phi_Q(h,v)=1 vanishes on K'_L and is "
          "nonzero on h^v+e^u in Z_2; H^2(Q,F_2)=0, so Q is centrally closed but not zpd.")
    # phi_Q is necessarily not a 2-cocycle (H^2=0 would force every cocycle
    # to vanish on Z_2); verify this explicitly on one triple.
    F = L.F
    e = [[F.one() if j == i else F.zero() for j in range(4)] for i in range(4)]
    val = F.add(F.add(alt_eval(F, phi, L.br_vec(e[0], e[1]), e[2]),
                      alt_eval(F, phi, L.br_vec(e[1], e[2]), e[0])),
                alt_eval(F, phi, L.br_vec(e[2], e[0]), e[1]))
    assert not F.iszero(val)
    print("  phi_Q fails the 2-cocycle identity on (h,e,u), as forced by H^2(Q,F_2)=0.")

    # 4. E_6 zpd with non-zpd central quotient L_5
    for p in (2, 3):
        L = make_lie(6, E6_BRACKETS, p)
        assert L.is_lie()
        inv = check_identities("E6", L)
        assert inv['zpd'] and not inv['centrally_closed']
        assert inv['dim_M'] == 32 and inv['dim_spanK'] == 32
        assert inv['dim_Cplus'] == 28 and inv['dim_H2'] == 4
        assert inv['dim_Z2'] == 11 and inv['dim_B2'] == 7 and inv['dim_Kprime'] == 11
        assert inv['B2_subset_Kprime']
    print("  E6 is zpd over F_2 and F_3 with non-zpd quotient L5 and H^2 dimension 4.")

    # 5. age(1)=b(2) over Q, F_3, F_2; N3(1) and N2 over F_3
    for p in (0, 2, 3):
        L = make_lie(4, AGE1_BRACKETS, p)
        assert L.is_lie()
        inv = check_identities("age(1)=b(2)", L)
        if p == 3:
            assert inv['dim_Z2'] == 3 and inv['dim_B2'] == 1 and inv['dim_Kprime'] == 2
            assert inv['dim_B2_intersect_Kprime'] == 0
            assert inv['codim_B2_plus_Kprime_in_Z2'] == 0
            assert not inv['B2_subset_Kprime'] and not inv['Kprime_subset_B2']
        if p == 0:
            assert inv['dim_Z2'] == 3 and inv['dim_B2'] == 2 and inv['dim_Kprime'] == 2
            assert inv['dim_B2_intersect_Kprime'] == 1
            assert inv['codim_B2_plus_Kprime_in_Z2'] == 0
        if p == 2:
            # characteristic 2 degeneration: b(2) becomes zpd
            assert inv['zpd'] and not inv['centrally_closed']
    L = make_lie(4, N3_XI1, 3)
    assert L.is_lie()
    inv = check_identities("N3(1) F3", L)
    assert inv['dim_Z2'] == 3 and inv['dim_B2'] == 3 and inv['dim_Cplus'] == inv['dim_M']
    assert inv['dim_Kprime'] == 2 and inv['Kprime_subset_B2']
    assert inv['centrally_closed'] and not inv['zpd']
    print("  N3(1) over F_3 is centrally closed, not zpd, with K' < B_2 = Z_2 (char != 2).")
    L = make_lie(4, N2_BR, 3)
    assert L.is_lie()
    inv = check_identities("N2 F3", L)
    assert inv['dim_Z2'] == 3 and inv['dim_B2'] == 1 and inv['dim_Kprime'] == 2
    assert inv['dim_B2_intersect_Kprime'] == 0
    assert inv['codim_B2_plus_Kprime_in_Z2'] == 0

    # 6. N3(1) over Q? use different structure; skip.
    print("  age(1) over F_3 has B_2 cap K'=0, age(1) over Q has dim(B_2 cap K')=1; "
          "both have B_2+K'=Z_2.")


def check_direct_sums():
    print("\n=== direct sums and unbounded delta ===")

    def verify_sum(name, brs1, n1, brs2, n2, p):
        brs, n = direct_sum(brs1, n1, brs2, n2)
        L = make_lie(n, brs, p)
        assert L.is_lie()
        inv = check_identities(name, L)
        L1 = make_lie(n1, brs1, p)
        L2 = make_lie(n2, brs2, p)
        i1 = L1.invariants()
        i2 = L2.invariants()
        r1, r2 = i1['dim_derived'], i2['dim_derived']
        a1, a2 = n1 - r1, n2 - r2
        assert inv['dim_Z2'] == i1['dim_Z2'] + n1 * n2 + i2['dim_Z2']
        assert inv['dim_Kprime'] == i1['dim_Kprime'] + n1 * n2 + i2['dim_Kprime']
        assert inv['dim_B2'] == i1['dim_B2'] + (n1 * n2 - a1 * a2) + i2['dim_B2']
        assert inv['codim_B2_plus_Kprime_in_Z2'] == (
            i1['codim_B2_plus_Kprime_in_Z2'] + i2['codim_B2_plus_Kprime_in_Z2'])
        assert inv['dim_M_minus_spanK'] == (
            i1['dim_M_minus_spanK'] + i2['dim_M_minus_spanK'])
        return inv

    verify_sum("h3+h3", heisenberg(1)[0], 3, heisenberg(1)[0], 3, 2)
    # print again last invariant line appropriate? check_identities already printed.

    # L5 + h3 over F_2
    brs1, n1 = L5_BRACKETS, 5
    brs2, n2 = heisenberg(1)
    verify_sum("L5+h3", brs1, n1, brs2, n2, 2)

    # L5 + L5 over F_2: full exact computation, delta = 2
    brs, n = direct_sum(L5_BRACKETS, 5, L5_BRACKETS, 5)
    L = make_lie(n, brs, 2)
    assert L.is_lie()
    inv = check_identities("L5+L5", L)
    assert inv['dim_Z2'] == 39 and inv['dim_B2'] == 29 and inv['dim_Kprime'] == 37
    assert inv['dim_B2_intersect_Kprime'] == 29
    assert inv['codim_B2_plus_Kprime_in_Z2'] == 2
    assert inv['dim_M_minus_spanK'] == 2
    assert inv['B2_subset_Kprime'] and not inv['Kprime_subset_B2']
    print("  L5+L5 over F_2: exact delta = 2, with B_2 < K' < Z_2 strict.")
    print("  General theorem: delta(L1 direct_sum L2) = delta(L1)+delta(L2); hence "
          "delta(L5^k)=k for every k >= 0 and every field.")


def main():
    print("=== BD-57 explicit example checks (exact arithmetic) ===")
    # table of named examples
    examples = []
    examples.append(("F2^1 abelian", [], 1, 2))
    examples.append(("F2^2 abelian", [], 2, 2))
    examples.append(("F3^2 abelian", [], 2, 3))
    examples.append(("Q^2 abelian", [], 2, 0))
    examples.append(("h3", heisenberg(1)[0], 3, 0))
    examples.append(("h3", heisenberg(1)[0], 3, 2))
    examples.append(("h3", heisenberg(1)[0], 3, 3))
    examples.append(("h5", heisenberg(2)[0], 5, 2))
    examples.append(("filiform4", filiform(4)[0], 4, 2))
    examples.append(("filiform4", filiform(4)[0], 4, 3))
    examples.append(("sl2", [(1, 0, 0, 2), (1, 2, 2, -2), (0, 2, 1, 1)], 3, 0))
    examples.append(("age(1)=b(2)", AGE1_BRACKETS, 4, 0))
    examples.append(("age(1)=b(2)", AGE1_BRACKETS, 4, 2))
    examples.append(("age(1)=b(2)", AGE1_BRACKETS, 4, 3))
    examples.append(("L5", L5_BRACKETS, 5, 2))
    examples.append(("L5", L5_BRACKETS, 5, 3))
    examples.append(("L5", L5_BRACKETS, 5, 0))
    examples.append(("Q", Q_BRACKETS, 4, 2))
    examples.append(("E6", E6_BRACKETS, 6, 2))
    examples.append(("E6", E6_BRACKETS, 6, 3))
    examples.append(("N3(1)", N3_XI1, 4, 3))
    examples.append(("N2", N2_BR, 4, 3))
    examples.append(("free2step3", free_2step(3)[0], 6, 2))
    for name, brs, n, p in examples:
        L = make_lie(n, brs, p)
        assert L.is_lie(), name
        check_identities(name, L)

    check_explicit_certificates()
    check_direct_sums()
    print("\n=== ALL BD-57 EXAMPLE CHECKS PASSED ===")


if __name__ == '__main__':
    main()
