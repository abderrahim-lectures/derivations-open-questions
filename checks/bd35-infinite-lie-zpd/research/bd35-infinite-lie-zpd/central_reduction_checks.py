#!/usr/bin/env python3
"""Exact checks for the central-reduction theorem and finite-core theorem.

All arithmetic is exact over F_p.  Decomposable 2-vectors are enumerated
exactly as 2-dimensional subspaces in reduced row echelon form, avoiding any
probabilistic or floating-point step.
"""
import os
import sys
from itertools import product

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
sys.path.insert(0, os.path.join(ROOT, "research", "bd34-which-lie-algebras-zpd"))
import zpd_core as zc  # noqa: E402


def center_basis(F, L):
    """Basis of Z(L) for a finite-dimensional LieAlgebra L."""
    n = L.n
    rows = []
    # z central iff ad(z) has all columns zero: [z, e_j] = 0 for all j.
    for j in range(n):
        # coordinates of [z, e_j] in k: sum_i z_i B[i][j][k]
        for k in range(n):
            row = [L.brackets[i][j][k] for i in range(n)]
            if any(not F.is_zero(x) for x in row):
                rows.append(row)
    if not rows:
        return [[F.one() if i == k else F.zero() for i in range(n)]
                for k in range(n)]
    return zc.nullspace(F, rows, n)


def wedge_coords(u, v, d):
    out = []
    for i in range(d):
        for j in range(i + 1, d):
            out.append((u[i] * v[j] - u[j] * v[i]))
    return out


def decomposable_wedges(F, d):
    """All decomposable coordinate vectors u^v (one per 2-dim subspace), exact."""
    p = F.p
    wedges = []
    # RREF 2 x d matrices: pivot columns c1 < c2; row1 has 1 in c1, 0 before c1,
    # 0 in c2; row2 has 1 in c2, 0 before c2. Entries to the right are free.
    for c1 in range(d):
        for c2 in range(c1 + 1, d):
            free1 = list(range(c1 + 1, d))
            free2 = list(range(c2 + 1, d))
            # row1: pivot c1, entries right of c1 except c2=0 fixed
            # row2: pivot c2, entries right of c2 free
            f1 = [x for x in free1 if x != c2]
            ranges = [range(p)] * (len(f1) + len(free2))
            for vals in product(*ranges) if ranges else [()]:
                u = [0] * d
                v = [0] * d
                u[c1] = 1
                v[c2] = 1
                for idx, col in enumerate(f1):
                    u[col] = vals[idx]
                for idx, col in enumerate(free2):
                    v[col] = vals[len(f1) + idx]
                w = tuple((x % p) for x in wedge_coords(u, v, d))
                wedges.append(w)
    return wedges


def beta_and_kernel(F, L, Z, U_info):
    """Compute beta on Lambda^2 U in coordinates.

    Z is a basis of a central ideal (z-basis).  L_basis is the original basis.
    U_basis are vectors of L whose cosets form a basis of L/Z; here we assume
    Z is the full center and choose a complement basis from rref.
    """
    pass


def central_reduction_test(F, L, label, Z=None):
    """Compare grid zpd with the decomposable-span rank of ker(beta)."""
    n = L.n
    if Z is None:
        Z = center_basis(F, L)
    dz = len(Z)
    # Find a complement basis of Z in F^n: extend Z to a basis of F^n.
    # Use standard coordinate vectors not in span Z.
    rows = [list(z) for z in Z]
    basis_L = [list(z) for z in Z]
    piv = zc.rref(F, rows, n)[1] if rows else []
    pivset = set(piv)
    complement = []
    cur_rows = [list(z) for z in Z]
    for k in range(n):
        if len(complement) == n - dz:
            break
        e = [F.one() if i == k else F.zero() for i in range(n)]
        # check if e in span(cur_rows)
        trial = cur_rows + [e]
        r = zc.rank(F, trial, n)
        if r > len(cur_rows):
            complement.append(e)
            cur_rows.append(e)
    d = len(complement)
    # Bracket of complement basis vectors expressed in L basis.
    # beta: Lambda^2 U -> L (subspace [L,L]); we just need beta(w) = 0 test.
    # Coordinates of beta in full L; kernel of matrix with columns beta(e_i^e_j).
    m = d * (d - 1) // 2
    cols = []
    for i in range(d):
        for j in range(i + 1, d):
            cols.append(L.bracket(complement[i], complement[j]))
    # rows are coordinate functions
    M = [[cols[c][r] for c in range(m)] for r in range(n)]
    K_basis = zc.nullspace(F, M, m)
    dimK = len(K_basis)

    def beta_vec(vec):
        # vec length m coordinates in wedge basis of U; return L vector
        out = [F.zero()] * n
        for c, coeff in enumerate(vec):
            if not F.is_zero(coeff):
                col = cols[c]
                for r in range(n):
                    if not F.is_zero(col[r]):
                        out[r] = F.add(out[r], F.mul(coeff, col[r]))
        return out

    dec = decomposable_wedges(F, d)
    # filter beta(w)=0 and collect spanning vectors in W-space
    good = [w for w in dec if all(F.is_zero(x) for x in beta_vec(w))]
    if good:
        rankD = zc.rank(F, [list(w) for w in good], m)
    else:
        rankD = 0
    zpd_grid, info = L.is_zpd()
    zpd_beta = (rankD == dimK)
    return {
        "label": label, "n": n, "dimZ": dz, "dimU": d,
        "dimK": dimK, "rankD": rankD, "dim_derived": info["dim_bracket_image"],
        "zpd_grid": zpd_grid, "zpd_beta": zpd_beta,
        "agree": (zpd_grid == zpd_beta),
    }


def mk(F, n, brackets, name):
    L = zc.LieAlgebra(F, n, brackets, name)
    ok, why = L.check_lie()
    assert ok, (name, why)
    return L


def bracket_table(F, n, pairs):
    """pairs: list of (i,j,vector) with [e_i,e_j]=vector; fill antisymmetry."""
    z = F.zero()
    B = [[[z] * n for _ in range(n)] for _ in range(n)]
    for i, j, vec in pairs:
        B[i][j] = [F.mul(c, F.one()) for c in vec]
        B[j][i] = [F.neg(c) for c in vec]
    return B


def main():
    rows = []
    for p in (2, 3, 5):
        F = zc.Field("mod", p)
        o = F.one()
        two = F.add(o, o)
        neg = F.neg
        # Heisenberg 5-dimensional: [e1,e2]=e3, [e1,e4]=e5
        B = bracket_table(F, 5, [(0, 1, [0, 0, o, 0, 0]),
                                 (0, 3, [0, 0, 0, 0, o])])
        L = mk(F, 5, B, "heisenberg5")
        rows.append(central_reduction_test(F, L, f"heis5(F_{p})"))
        # L5 (5-dim nilpotent non-zpd): [e1,e2]=e3,[e1,e3]=e4,[e1,e4]=e5,[e2,e3]=e5
        B = bracket_table(F, 5, [(0, 1, [0, 0, o, 0, 0]),
                                 (0, 2, [0, 0, 0, o, 0]),
                                 (0, 3, [0, 0, 0, 0, o]),
                                 (1, 2, [0, 0, 0, 0, o])])
        L = mk(F, 5, B, "L5")
        rows.append(central_reduction_test(F, L, f"L5(F_{p})"))
        if p == 5:
            continue
        # 7-dim two-step non-zpd example from BD-34 m4
        # [e1,e4]=w1,[e2,e3]=-w1,[e2,e4]=w2,[e3,e4]=w3; basis e1..e4,w1,w2,w3 = 0..6
        B = bracket_table(F, 7, [(0, 3, [0, 0, 0, 0, o, 0, 0]),
                                 (1, 2, [0, 0, 0, 0, neg(o), 0, 0]),
                                 (1, 3, [0, 0, 0, 0, 0, o, 0]),
                                 (2, 3, [0, 0, 0, 0, 0, 0, o])])
        L = mk(F, 7, B, "twostep7")
        rows.append(central_reduction_test(F, L, f"twostep7(F_{p})"))
        # age(1): basis K=0,E=1,U=2,V=3; [K,E]=2E,[K,U]=U,[K,V]=-V,[E,V]=U
        B = bracket_table(F, 4, [(0, 1, [0, two, 0, 0]),
                                 (0, 2, [0, 0, o, 0]),
                                 (0, 3, [0, 0, 0, neg(o)]),
                                 (1, 3, [0, 0, o, 0])])
        L = mk(F, 4, B, "age1")
        rows.append(central_reduction_test(F, L, f"age1(F_{p})"))
        # 7-dim filiform (zpd, derived dim 3? [e1,e2]=e3..)
        B = bracket_table(F, 7, [(0, 1, [0, 0, o, 0, 0, 0, 0]),
                                 (0, 2, [0, 0, 0, o, 0, 0, 0]),
                                 (0, 3, [0, 0, 0, 0, o, 0, 0]),
                                 (0, 4, [0, 0, 0, 0, 0, o, 0]),
                                 (0, 5, [0, 0, 0, 0, 0, 0, o])])
        L = mk(F, 7, B, "fil7")
        rows.append(central_reduction_test(F, L, f"fil7(F_{p})"))

    print("=== central-reduction lemma checks ===")
    print("algebra | dim | dimZ | dimU | dimK | rankD | dimL' | grid zpd | beta zpd | agree")
    all_ok = True
    for r in rows:
        print(f"{r['label']} | {r['n']} | {r['dimZ']} | {r['dimU']} | {r['dimK']} | "
              f"{r['rankD']} | {r['dim_derived']} | {r['zpd_grid']} | "
              f"{r['zpd_beta']} | {r['agree']}", flush=True)
        all_ok &= r["agree"]

    # Test every central extension with center dim 1 over F_2 and F_3, U dim 2
    # (3 alternating bracket entries) and a few dim-3 U cases.
    print("=== small central extensions: dim U <= 3 are zpd ===")
    ext_ok = True
    for p in (2, 3):
        F = zc.Field("mod", p)
        # U dim 3 (ei = 0,1,2), center z (index 3). All 3 bracket coeffs in F_p.
        count = 0
        for a, b, c in product(range(p), repeat=3):
            B = bracket_table(F, 4, [(0, 1, [0, 0, 0, a]),
                                     (0, 2, [0, 0, 0, b]),
                                     (1, 2, [0, 0, 0, c])])
            L = mk(F, 4, B, "ext")
            zpd, info = L.is_zpd()
            if not zpd:
                ext_ok = False
                print("COUNTEREXAMPLE", p, a, b, c, flush=True)
            count += 1
        print(f"F_{p}: all {count} central extensions with dim U=3, dim Z=1 are zpd: {ext_ok}", flush=True)
    print("=== direct sum with abelian summand preserves zpd (finite instances) ===")
    ds_ok = True
    for p in (2, 3):
        F = zc.Field("mod", p)
        o = F.one()
        # L5 (non-zpd over every field) direct sum A_s for s=1,2
        for s in (1, 2):
            n = 5 + s
            B = bracket_table(F, n, [(0, 1, [0, 0, o] + [0] * (n - 3)),
                                     (0, 2, [0, 0, 0, o] + [0] * (n - 4)),
                                     (0, 3, [0, 0, 0, 0, o] + [0] * (n - 5)),
                                     (1, 2, [0, 0, 0, 0, o] + [0] * (n - 5))])
            L = mk(F, n, B, "L5+ab")
            zpd, _ = L.is_zpd()
            if zpd:
                ds_ok = False
            print(f"F_{p}: L5 + A_{s} zpd={zpd} (expected False)", flush=True)
        # age1 + A_1: non-zpd in char != 2, zpd in char 2
        n = 5
        B = bracket_table(F, n, [(0, 1, [0, F.add(o, o)] + [0] * (n - 2)),
                                 (0, 2, [0, 0, o] + [0] * (n - 3)),
                                 (0, 3, [0, 0, 0, F.neg(o)] + [0] * (n - 4)),
                                 (1, 3, [0, 0, o] + [0] * (n - 3))])
        L = mk(F, n, B, "age1+ab")
        zpd, _ = L.is_zpd()
        expected = (p == 2)
        if zpd != expected:
            ds_ok = False
        print(f"F_{p}: age1 + A_1 zpd={zpd} (expected {expected})", flush=True)
        # heisenberg3 + A_1 (zpd)
        n = 4
        B = bracket_table(F, n, [(0, 1, [0, 0, o, 0])])
        L = mk(F, n, B, "heis3+ab")
        zpd, _ = L.is_zpd()
        if not zpd:
            ds_ok = False
        print(f"F_{p}: heis3 + A_1 zpd={zpd} (expected True)", flush=True)
    print(f"CENTRAL REDUCTION ALL AGREE: {all_ok}; extensions zpd: {ext_ok}; direct sums: {ds_ok}", flush=True)
    return 0 if (all_ok and ext_ok and ds_ok) else 1


if __name__ == "__main__":
    sys.exit(main())
