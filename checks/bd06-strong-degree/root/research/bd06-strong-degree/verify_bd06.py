#!/usr/bin/env python3
"""Exact finite checks for BD-06 (strong degree of matrix rings).

All computations are exact over F_2 or F_3.  They verify:
  * the finite-algebra strong-degree implementation on standard controls;
  * the complete census of three-dimensional unital F_2-algebras and their
    2x2 matrix rings;
  * selected noncommutative finite-dimensional examples, including a
    non-simple four-dimensional algebra and the full matrix ring over it;
  * the exact elementwise radical-invariance check on a split
    radical-square-zero extension of M_2(F_2);
  * finite-product and truncated-free-algebra sanity checks.
No floating point and no randomness are used.
"""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from strong_degree import (
    AlgF2,
    GenericAlg,
    algebra_from_mult_table_f2,
    commutator_subspace_f2,
    direct_product_f2,
    enumerate_subspace_f2,
    ops_f2,
    ops_generic,
    strong_degree_f2,
    strong_degree_generic,
    tensor_matrix_algebra_f2,
)


def hist_f2(A, elements=None, ops=None):
    """Histogram of s-deg over all elements or over a supplied list."""
    if ops is None:
        ops = ops_f2(A)
    if elements is None:
        elements = range(1 << A.d)
    hist = {}
    for t in elements:
        sd = strong_degree_f2(A, t, ops)
        hist[sd] = hist.get(sd, 0) + 1
    return dict(sorted(hist.items()))


def check_identity_f2(A):
    """Exact check that A.one is a two-sided identity on all basis vectors."""
    for i in range(A.d):
        b = 1 << i
        assert A.mul(A.one, b) == b, (i, "left identity")
        assert A.mul(b, A.one) == b, (i, "right identity")


def build_alg_from_matrices_f2(mats):
    """Build an F_2 algebra from a linearly independent matrix basis, identity first."""
    n = len(mats[0])
    d = len(mats)
    I = [[1 if i == j else 0 for j in range(n)] for i in range(n)]
    assert mats[0] == I
    vecs = [tuple(x for row in M for x in row) for M in mats]
    # Map every matrix in the span (and all 2^(n*n) vectors if small) to coordinates.
    lookup = {}
    for coeff in range(1 << d):
        v = [0] * (n * n)
        for k in range(d):
            if (coeff >> k) & 1:
                for r in range(n * n):
                    v[r] ^= vecs[k][r]
        lookup[tuple(v)] = coeff

    def matmul(A, B):
        return [[sum(A[i][k] * B[k][j] for k in range(n)) % 2 for j in range(n)]
                for i in range(n)]

    table = [[None] * d for _ in range(d)]
    for i in range(d):
        for j in range(d):
            prod = matmul(mats[i], mats[j])
            tv = tuple(x for row in prod for x in row)
            assert tv in lookup, "basis is not closed under multiplication"
            coeff = lookup[tv]
            table[i][j] = [(coeff >> k) & 1 for k in range(d)]
    return algebra_from_mult_table_f2(table)


def upper_triangular_mats(n):
    I = [[1 if i == j else 0 for j in range(n)] for i in range(n)]
    mats = [I]
    for i in range(n):
        for j in range(i, n):
            if i == 0 and j == 0:
                continue
            E = [[0] * n for _ in range(n)]
            E[i][j] = 1
            mats.append(E)
    return mats


def full_matrix_mats(n):
    I = [[1 if i == j else 0 for j in range(n)] for i in range(n)]
    mats = [I]
    for i in range(n):
        for j in range(n):
            if i == 0 and j == 0:
                continue
            E = [[0] * n for _ in range(n)]
            E[i][j] = 1
            mats.append(E)
    return mats


# ---------- Three-dimensional unital F_2 algebra census ----------

def table_from_bits(bits):
    d = 3
    table = [[[0] * d for _ in range(d)] for __ in range(d)]
    for i in range(d):
        table[0][i][i] = 1
        table[i][0][i] = 1
    prods = [(1, 1), (1, 2), (2, 1), (2, 2)]
    for k, (i, j) in enumerate(prods):
        v = (bits >> (3 * k)) & 7
        table[i][j] = [(v >> t) & 1 for t in range(3)]
    return table


def check_associative3(table):
    d = 3

    def mul(a, b):
        out = [0] * d
        for i in range(d):
            if a[i]:
                for j in range(d):
                    if b[j]:
                        for k in range(d):
                            out[k] ^= table[i][j][k]
        return out

    basis = [[1 if k == i else 0 for k in range(d)] for i in range(d)]
    for i in range(d):
        for j in range(d):
            for k in range(d):
                if mul(table[i][j], basis[k]) != mul(basis[i], table[j][k]):
                    return False
    return True


def canonical_rep3(table):
    """Canonical minimum structure table over all unital basis changes."""
    d = 3

    def mul(a, b):
        out = [0] * d
        for i in range(d):
            if a[i]:
                for j in range(d):
                    if b[j]:
                        for k in range(d):
                            out[k] ^= table[i][j][k]
        return out

    quotient_bases = [
        ((1, 0), (0, 1)), ((1, 0), (1, 1)), ((0, 1), (1, 0)),
        ((0, 1), (1, 1)), ((1, 1), (1, 0)), ((1, 1), (0, 1)),
    ]
    best = None
    for p1, p2 in quotient_bases:
        for a0 in range(2):
            for b0 in range(2):
                imgs = [(1, 0, 0), (a0, p1[0], p1[1]), (b0, p2[0], p2[1])]
                lookup = {}
                for coeff in range(8):
                    cs = [(coeff >> k) & 1 for k in range(3)]
                    v = [0, 0, 0]
                    for k in range(3):
                        if cs[k]:
                            v = [v[t] ^ imgs[k][t] for t in range(3)]
                    lookup[tuple(v)] = tuple(cs)
                entries = []
                for i in range(3):
                    for j in range(3):
                        entries.append(lookup[tuple(mul(imgs[i], imgs[j]))])
                key = tuple(entries)
                if best is None or key < best:
                    best = key
    return best


def main():
    print("=== BD-06 exact finite checks ===")

    # 1. Controls
    M2 = build_alg_from_matrices_f2(full_matrix_mats(2))
    M3 = build_alg_from_matrices_f2(full_matrix_mats(3))
    check_identity_f2(M2)
    hM2 = hist_f2(M2)
    assert hM2 == {1: 2, 2: 14}, hM2
    cbM2 = commutator_subspace_f2(M2)
    hM2c = hist_f2(M2, enumerate_subspace_f2(cbM2))
    assert len(cbM2) == 3 and hM2c == {1: 2, 2: 6}, (len(cbM2), hM2c)
    hM3 = hist_f2(M3)
    assert hM3 == {1: 2, 2: 98, 3: 412}, hM3
    print("M_2(F_2): 16 elements, s-deg histogram", hM2, "; max = 2")
    print("M_2(F_2) commutator subspace: dim 3, s-deg histogram", hM2c, "; max = 2")
    print("M_3(F_2): 512 elements, s-deg histogram", hM3, "; max = 3")

    # 2. Upper triangular rings over F_2 and F_3
    for n in (2, 3, 4):
        Tn = build_alg_from_matrices_f2(upper_triangular_mats(n))
        h = hist_f2(Tn)
        assert h == {1: 1 << Tn.d}, (n, h)
        print(f"T_{n}(F_2): {1 << Tn.d} elements, all s-deg 1")

    # T_2(F_3) with generic arithmetic
    T2f3_table = [[[0] * 3 for _ in range(3)] for __ in range(3)]
    # basis 1, e11, e12: 1*anything, e11^2=e11, e11*e12=e12, e12*e11=0, e12^2=0
    for i in range(3):
        T2f3_table[0][i][i] = 1
        T2f3_table[i][0][i] = 1
    T2f3_table[1][1][1] = 1
    T2f3_table[1][2][2] = 1
    T2f3 = GenericAlg(3, T2f3_table, 0)
    opsT2f3 = ops_generic(T2f3)
    histT2f3 = {}
    for code in range(27):
        x = code
        v = []
        for _ in range(3):
            v.append(x % 3)
            x //= 3
        sd = strong_degree_generic(T2f3, tuple(v), opsT2f3)
        histT2f3[sd] = histT2f3.get(sd, 0) + 1
    assert histT2f3 == {1: 27}, histT2f3
    print("T_2(F_3): 27 elements, all s-deg 1")

    # 3. Census of all three-dimensional unital F_2 algebras
    assoc_tables = []
    reps = {}
    rep_counts = {}
    for bits in range(1 << 12):
        table = table_from_bits(bits)
        if not check_associative3(table):
            continue
        assoc_tables.append(bits)
        key = canonical_rep3(table)
        reps[key] = bits
        rep_counts[key] = rep_counts.get(key, 0) + 1
    assert len(assoc_tables) == 76, len(assoc_tables)
    assert len(reps) == 7, len(reps)
    for bits in assoc_tables:
        A = algebra_from_mult_table_f2(table_from_bits(bits))
        assert hist_f2(A) == {1: 1 << A.d}
    print("3-dimensional unital F_2 algebras: 76 associative tables, 7 isomorphism classes; every element of every table has s-deg 1")
    class_hist = []
    for key in sorted(reps):
        bits = reps[key]
        table = table_from_bits(bits)
        commutative = all(table[1][2][k] == table[2][1][k] for k in range(3))
        A = algebra_from_mult_table_f2(table)
        Q = tensor_matrix_algebra_f2(A, 2)
        hQ = hist_f2(Q)
        assert max(hQ) == 2, (bits, hQ)
        label = f"0x{bits:03x}"
        print(f"  class {label}: oriented={rep_counts[key]}, commutative={commutative}, all 4096 elements of M_2(A) have s-deg <= 2, histogram={hQ}")
        class_hist.append(hQ)

    # 4. Noncommutative matrix example: M_2(T_2(F_2)) and its commutator subspace
    T2 = build_alg_from_matrices_f2(upper_triangular_mats(2))
    Q = tensor_matrix_algebra_f2(T2, 2)
    check_identity_f2(Q)
    hQ = hist_f2(Q)
    assert hQ == {1: 960, 2: 3136}, hQ
    cbQ = commutator_subspace_f2(Q)
    hQc = hist_f2(Q, enumerate_subspace_f2(cbQ))
    assert len(cbQ) == 10 and hQc == {1: 448, 2: 576}, (len(cbQ), hQc)
    print("M_2(T_2(F_2)): dim 12, 4096 elements, histogram", hQ, "; max = 2 = 2*s-deg(T_2(F_2))")
    print("  commutator subspace: dim 10, s-deg histogram", hQc, "; max = 2")

    # 5. Non-simple four-dimensional noncommutative algebra A4 and M_2(A4)
    A4 = AlgF2(4, [[0] * 4 for _ in range(4)], 0)
    for i in range(4):
        A4.mult[0][i] = 1 << i
        A4.mult[i][0] = 1 << i
    # basis 1, x, y, z=xy; x^2=y^2=yx=0, xy=z, all products with z zero
    A4.mult[1][2] = 1 << 3
    hA4 = hist_f2(A4)
    assert hA4 == {1: 16}, hA4
    Q4 = tensor_matrix_algebra_f2(A4, 2)
    check_identity_f2(Q4)
    hQ4 = hist_f2(Q4)
    assert hQ4 == {1: 8192, 2: 57344}, hQ4
    cbQ4 = commutator_subspace_f2(Q4)
    hQ4c = hist_f2(Q4, enumerate_subspace_f2(cbQ4))
    assert len(cbQ4) == 13 and hQ4c == {1: 2048, 2: 6144}, (len(cbQ4), hQ4c)
    print("A4 = F_2<1,x,y,xy>/(x^2,y^2,yx): dim 4, 16 elements, histogram", hA4)
    print("M_2(A4): dim 16, 65536 elements, histogram", hQ4, "; max = 2 = 2*s-deg(A4)")
    print("  commutator subspace: dim 13, s-deg histogram", hQ4c, "; max = 2")

    # 6. Split square-zero extension A = M_2(F_2) ltimes M_2(F_2)
    d = M2.d
    dim = 2 * d
    mult = [[0] * dim for _ in range(dim)]
    for i in range(dim):
        for j in range(dim):
            if i < d and j < d:
                mult[i][j] = M2.mult[i][j]
            elif i < d and j >= d:
                mult[i][j] = M2.mult[i][j - d] << d
            elif i >= d and j < d:
                mult[i][j] = M2.mult[i - d][j] << d
            else:
                mult[i][j] = 0
    E = AlgF2(dim, mult, 0)
    check_identity_f2(E)
    hE = hist_f2(E)
    assert hE == {1: 32, 2: 224}, hE
    mismatches = 0
    radical_bad = 0
    base_mask = (1 << d) - 1
    opsE = ops_f2(E)
    opsM2 = ops_f2(M2)
    for t in range(1 << dim):
        sdA = strong_degree_f2(E, t, opsE)
        img = t & base_mask
        if img:
            sdB = strong_degree_f2(M2, img, opsM2)
            if sdA != sdB:
                mismatches += 1
        elif t != 0 and sdA != 1:
            radical_bad += 1
    assert mismatches == 0 and radical_bad == 0
    print("Split square-zero extension M_2(F_2) ltimes M_2(F_2): dim 8, 256 elements, histogram", hE)
    print("  radical-invariance mismatches = 0, nonzero radical elements not of degree 1 = 0")

    # 7. Finite products
    F2 = AlgF2(1, [[1]], 0)
    P1 = direct_product_f2(M2, F2)
    hP1 = hist_f2(P1)
    assert hP1 == {1: 32}, hP1
    P2 = direct_product_f2(M2, M2)
    hP2 = hist_f2(P2)
    assert hP2 == {1: 60, 2: 196}, hP2
    P3 = direct_product_f2(M2, M3)
    hP3 = hist_f2(P3)
    assert hP3 == {1: 1052, 2: 7140}, hP3
    print("Products: M_2(F_2)xF_2 histogram", hP1, "(max 1 = min(2,1))")
    print("          M_2(F_2)xM_2(F_2) histogram", hP2, "(max 2 = min(2,2))")
    print("          M_2(F_2)xM_3(F_2) histogram", hP3, "(max 2 = min(2,3))")

    # 8. Truncated free algebra F_2<x,y>/(words of length >= 3)
    words = ["", "x", "y", "xx", "xy", "yx", "yy"]
    widx = {w: i for i, w in enumerate(words)}
    d = len(words)
    mult = [[0] * d for _ in range(d)]
    for i, w1 in enumerate(words):
        for j, w2 in enumerate(words):
            w = w1 + w2
            if len(w) <= 2:
                mult[i][j] = 1 << widx[w]
    Tfree = AlgF2(d, mult, 0)
    hTfree = hist_f2(Tfree)
    assert hTfree == {1: 128}, hTfree
    Qfree = tensor_matrix_algebra_f2(Tfree, 2)
    check_identity_f2(Qfree)
    # Basis index ((i*2+j)*d+k).  T = E_{01}(1) + E_{10}(x).
    idx = lambda i, j, k: ((i * 2 + j) * d + k)
    Twit = (1 << idx(0, 1, 0)) | (1 << idx(1, 0, 1))
    opsQfree = ops_f2(Qfree)
    sdT = strong_degree_f2(Qfree, Twit, opsQfree)
    assert sdT == 2, sdT
    print("Truncated free algebra F_2<x,y>/(length>=3): dim 7, 128 elements, histogram", hTfree)
    print("  T=E_01*1+E_10*x in M_2(A): s-deg =", sdT)

    print("ALL BD-06 FINITE CHECKS PASSED")


if __name__ == "__main__":
    main()
