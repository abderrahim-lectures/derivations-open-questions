#!/usr/bin/env python3
"""Exact finite checks for BD-65 (semilocal/subset formulas).

All arithmetic is exact: bitmasks over F_2, tuples over F_3.  No floating
point and no random choices.
"""
import itertools

from strong_degree import (
    AlgF2, algebra_from_mult_table_f2, tensor_matrix_algebra_f2,
    direct_product_f2, ops_f2, strong_degree_f2,
    commutator_subspace_f2, enumerate_subspace_f2,
    independent_f2, ops_generic, strong_degree_generic, rref_fp,
)


def F2_base():
    return AlgF2(1, [[1]], unit=0)


def matrix_algebra_f2(n):
    return tensor_matrix_algebra_f2(F2_base(), n)


def matrix_algebra_fp(p, n):
    """M_n(F_p) with basis e_0=I and the remaining matrix units."""
    pairs = [(i, j) for i in range(n) for j in range(n)]
    # Put (0,0) at index 0, representing I.  The remaining entries are E_ij.
    basis_pairs = [(0, 0)] + [ij for ij in pairs if ij != (0, 0)]
    idx = {ij: k for k, ij in enumerate(basis_pairs)}
    d = len(basis_pairs)

    def dense(k):
        a = [[0] * n for _ in range(n)]
        if k == 0:
            for i in range(n):
                a[i][i] = 1
        else:
            i, j = basis_pairs[k]
            a[i][j] = 1
        return a

    dense_basis = [dense(k) for k in range(d)]

    def product_dense(A, B):
        C = [[0] * n for _ in range(n)]
        for i in range(n):
            for k in range(n):
                if A[i][k]:
                    for j in range(n):
                        C[i][j] = (C[i][j] + A[i][k] * B[k][j]) % p
        return C

    table = [[None] * d for _ in range(d)]
    for r in range(d):
        for s in range(d):
            C = product_dense(dense_basis[r], dense_basis[s])
            # C = C[0][0]*I + sum_{(i,j)!=(0,0)} C'_{ij} E_ij,
            # where C = C00 I is subtracted first, so diagonal residual is
            # C[i][i] - C[0][0] for i > 0.
            coeff = [0] * d
            coeff[0] = C[0][0] % p
            for i in range(n):
                for j in range(n):
                    if (i, j) != (0, 0):
                        val = C[i][j] - (C[0][0] if i == j else 0)
                        coeff[idx[(i, j)]] = val % p
            table[r][s] = tuple(coeff)
    return GenericAlgVec(p, table)


class GenericAlgVec:
    """Small F_p algebra with identity e_0."""
    def __init__(self, p, table):
        self.p = p
        self.d = len(table)
        self.table = [[tuple(c % p for c in table[i][j]) for j in range(self.d)]
                      for i in range(self.d)]
        self.unit = 0
        self.one = tuple(1 if k == 0 else 0 for k in range(self.d))

    def mul(self, a, b):
        p, d = self.p, self.d
        out = [0] * d
        for i, ai in enumerate(a):
            if ai:
                row = self.table[i]
                for j, bj in enumerate(b):
                    if bj:
                        c = ai * bj % p
                        tij = row[j]
                        for k, t in enumerate(tij):
                            if t:
                                out[k] = (out[k] + c * t) % p
        return tuple(out)

    def basis(self):
        return [tuple(1 if k == i else 0 for k in range(self.d))
                for i in range(self.d)]


def hist_f2(A, elems, ops):
    h = {}
    for x in elems:
        n = strong_degree_f2(A, x, ops)
        h[n] = h.get(n, 0) + 1
    return dict(sorted(h.items()))


def pow_f2(A, x, k):
    out = A.one
    for _ in range(k):
        out = A.mul(out, x)
    return out


def is_nilpotent_f2(A, x):
    cur = A.one
    for _ in range(A.d):
        cur = A.mul(cur, x)
        if cur == 0:
            return True
    return False


def is_idempotent_f2(A, x):
    return A.mul(x, x) == x


def is_unit_f2(A, x):
    imgs = [A.mul(x, b) for b in A.basis()]
    return independent_f2(imgs)


def center_scalars_f2(A):
    # In every M_n(F_2) used here the center is {0, I}.
    return [0, A.one]


def subset_stats_f2(A, elems, ops, name):
    h = hist_f2(A, elems, ops)
    print(f"  {name}: count={len(elems)}, histogram={h}")
    return h


def powers_f3(A, x, m):
    out = [A.one]
    cur = A.one
    for _ in range(m):
        cur = A.mul(cur, x)
        out.append(cur)
    return out


def invertibility_f3(A, x):
    # x is a unit iff x*e_0,...,x*e_{d-1} are F_3-independent.
    imgs = [A.mul(x, b) for b in A.basis()]
    rb = rref_fp([list(v) for v in imgs], 3)
    return len(rb) == A.d


def all_f3(A):
    for v in itertools.product(range(A.p), repeat=A.d):
        yield tuple(v)


def strong_degree_subset_f3(A, elems, ops):
    h = {}
    for x in elems:
        n = strong_degree_generic(A, x, ops)
        h[n] = h.get(n, 0) + 1
    return dict(sorted(h.items()))


def commutator_basis_f3(A):
    basis = A.basis()
    vecs = []
    for a in basis:
        for b in basis:
            c1 = A.mul(a, b)
            c2 = A.mul(b, a)
            vecs.append([(x - y) % 3 for x, y in zip(c1, c2)])
    rb = rref_fp(vecs, 3)
    return [v for _, v in rb]


def enumerate_span_f3(basis, p):
    out = [tuple([0] * len(basis[0]))] if basis else [tuple([0] * 0)]
    for b in basis:
        additions = []
        for x in out:
            for c in range(1, p):
                additions.append(tuple((xi + c * bi) % p for xi, bi in zip(x, b)))
        out += additions
    return out


def check_m2_f2():
    print("== M_2(F_2), 16 elements ==")
    A = matrix_algebra_f2(2)
    ops = ops_f2(A)
    all_e = list(range(1 << A.d))
    whole = subset_stats_f2(A, all_e, ops, "whole ring")
    assert whole == {1: 2, 2: 14}
    center = center_scalars_f2(A)
    assert subset_stats_f2(A, center, ops, "center") == {1: 2}
    comm = enumerate_subspace_f2(commutator_subspace_f2(A))
    assert subset_stats_f2(A, comm, ops, "commutator subspace") == {1: 2, 2: 6}
    idem = [x for x in all_e if is_idempotent_f2(A, x)]
    assert subset_stats_f2(A, idem, ops, "idempotents") == {1: 2, 2: 6}
    nil = [x for x in all_e if is_nilpotent_f2(A, x)]
    assert subset_stats_f2(A, nil, ops, "nilpotents") == {1: 1, 2: 3}
    units = [x for x in all_e if is_unit_f2(A, x)]
    assert subset_stats_f2(A, units, ops, "units") == {1: 1, 2: 5}
    # Every nonzero noncentral matrix is a nonzero off-diagonal/matrix unit?
    # Explicit matrix units E_12 and E_11 have degree 2, I degree 1.
    assert strong_degree_f2(A, A.one, ops) == 1


def check_m3_f2():
    print("== M_3(F_2), 512 elements ==")
    A = matrix_algebra_f2(3)
    ops = ops_f2(A)
    all_e = list(range(1 << A.d))
    # Use already-known full histogram, recomputed here exactly.
    whole = subset_stats_f2(A, all_e, ops, "whole ring")
    assert whole == {1: 2, 2: 98, 3: 412}
    assert subset_stats_f2(A, center_scalars_f2(A), ops, "center") == {1: 2}
    comm = enumerate_subspace_f2(commutator_subspace_f2(A))
    hcomm = subset_stats_f2(A, comm, ops, "commutator subspace")
    assert max(hcomm) == 3
    idem = [x for x in all_e if is_idempotent_f2(A, x)]
    hidem = subset_stats_f2(A, idem, ops, "idempotents")
    assert max(hidem) == 2  # strict drop from ring strong degree 3
    nil = [x for x in all_e if is_nilpotent_f2(A, x)]
    hnil = subset_stats_f2(A, nil, ops, "nilpotents")
    assert max(hnil) == 3
    units = [x for x in all_e if is_unit_f2(A, x)]
    hunits = subset_stats_f2(A, units, ops, "units")
    assert max(hunits) == 3
    print("  certificate: M_3(F_2) has ring s-deg 3, but idempotents have max 2")


def check_m2_f3():
    print("== M_2(F_3), 81 elements ==")
    A = matrix_algebra_fp(3, 2)
    ops = ops_generic(A)
    all_e = list(all_f3(A))
    h = strong_degree_subset_f3(A, all_e, ops)
    print(f"  whole ring: count={len(all_e)}, histogram={h}")
    assert h == {1: 3, 2: 78}
    # Center = scalar matrices: aI corresponds to (a,0,0,0) in our basis.
    center = [(a, 0, 0, 0) for a in range(3)]
    hc = strong_degree_subset_f3(A, center, ops)
    print(f"  center: histogram={hc}")
    assert hc == {1: 3}
    # commutator subspace
    cb = commutator_basis_f3(A)
    print(f"  commutator basis rows={len(cb)} (expected 3)")
    comm = enumerate_span_f3(cb, 3)
    hcomm = strong_degree_subset_f3(A, comm, ops)
    print(f"  commutator subspace: count={len(comm)}, histogram={hcomm}")
    assert len(cb) == 3 and max(hcomm) == 2
    idem = [x for x in all_e if A.mul(x, x) == x]
    hidem = strong_degree_subset_f3(A, idem, ops)
    print(f"  idempotents: count={len(idem)}, histogram={hidem}")
    assert max(hidem) == 2
    nil = []
    for x in all_e:
        cur = A.one
        ok = False
        for _ in range(A.d):
            cur = A.mul(cur, x)
            if cur == (0, 0, 0, 0):
                ok = True
                break
        if ok:
            nil.append(x)
    hnil = strong_degree_subset_f3(A, nil, ops)
    print(f"  nilpotents: count={len(nil)}, histogram={hnil}")
    assert max(hnil) == 2
    units = [x for x in all_e if invertibility_f3(A, x)]
    hunits = strong_degree_subset_f3(A, units, ops)
    print(f"  units: count={len(units)}, histogram={hunits}")
    assert len(units) == 48 and max(hunits) == 2  # |GL_2(F_3)|=48


def check_products():
    print("== products over F_2 ==")
    M2 = matrix_algebra_f2(2)
    F2 = F2_base()
    P1 = direct_product_f2(M2, F2)
    ops1 = ops_f2(P1)
    all1 = list(range(1 << P1.d))
    h1 = subset_stats_f2(P1, all1, ops1, "M_2(F_2) x F_2")
    assert h1 == {1: 32}
    nil1 = [x for x in all1 if is_nilpotent_f2(P1, x)]
    idem1 = [x for x in all1 if is_idempotent_f2(P1, x)]
    units1 = [x for x in all1 if is_unit_f2(P1, x)]
    assert max(hist_f2(P1, nil1, ops1)) == 1
    assert max(hist_f2(P1, idem1, ops1)) == 1
    assert max(hist_f2(P1, units1, ops1)) == 1
    print("  M2 x F2 subsets all confirm min formula 1")

    P2 = direct_product_f2(M2, M2)
    ops2 = ops_f2(P2)
    all2 = list(range(1 << P2.d))
    h2 = subset_stats_f2(P2, all2, ops2, "M_2(F_2) x M_2(F_2)")
    assert h2 == {1: 60, 2: 196}
    comm2 = enumerate_subspace_f2(commutator_subspace_f2(P2))
    hc2 = subset_stats_f2(P2, comm2, ops2, "commutator subspace")
    assert max(hc2) == 2
    nil2 = [x for x in all2 if is_nilpotent_f2(P2, x)]
    hnil2 = subset_stats_f2(P2, nil2, ops2, "nilpotents")
    assert max(hnil2) == 2
    idem2 = [x for x in all2 if is_idempotent_f2(P2, x)]
    hidem2 = subset_stats_f2(P2, idem2, ops2, "idempotents")
    assert max(hidem2) == 2
    units2 = [x for x in all2 if is_unit_f2(P2, x)]
    hunits2 = subset_stats_f2(P2, units2, ops2, "units")
    assert max(hunits2) == 2

    # Direct product formula for element degrees: deg(x,y)=min(deg x, deg y).
    Aops = ops_f2(M2)
    deg_single = {x: strong_degree_f2(M2, x, Aops) for x in range(1 << M2.d)}
    for x in range(1 << M2.d):
        for y in range(1 << M2.d):
            t = x | (y << M2.d)
            assert strong_degree_f2(P2, t, ops2) == min(deg_single[x], deg_single[y])
    print("  elementwise min formula checked on all 256 tuples")


def check_proper_ideal():
    print("== proper two-sided ideal ==")
    # M_2(F_2) x 0 is a proper two-sided ideal of M_2(F_2) x M_2(F_2).
    M2 = matrix_algebra_f2(2)
    P = direct_product_f2(M2, M2)
    ops = ops_f2(P)
    ideal = list(range(1 << M2.d))  # second coordinate 0
    h = subset_stats_f2(P, ideal, ops, "M_2(F_2) x 0")
    assert h == {1: 16}


def main():
    check_m2_f2()
    check_m2_f3()
    check_m3_f2()
    check_products()
    check_proper_ideal()
    print("ALL BD-65 FINITE CHECKS PASSED")


if __name__ == "__main__":
    main()
