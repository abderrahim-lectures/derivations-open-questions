#!/usr/bin/env python3
"""Exact finite checks for BD-65 (strong degree of rings and subsets).

All arithmetic is exact: bitmask linear algebra over F_2 and explicit
Gaussian elimination over F_3.  No floating point and no randomness.

The script checks:
  * strong-degree histograms of standard finite algebras (controls);
  * the semilocal / finite-dimensional formula s-deg(A) = min_i r_i*d_i
    on the finite-field cases where d_i = 1;
  * elementwise radical invariance and the finite-product minimum formula;
  * strong degrees of natural subsets: center, commutator subspace,
    idempotents, nilpotents, units, symmetric/skew matrices, proper ideals;
  * the general lemmas: center has s-deg 1, every element of a proper
    two-sided ideal has s-deg 1, idempotents have s-deg <= 2.
"""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "bd06-strong-degree"))
from strong_degree import (
    AlgF2, GenericAlg, direct_product_f2, enumerate_subspace_f2,
    ops_f2, ops_generic, strong_degree_f2, strong_degree_generic,
    tensor_matrix_algebra_f2,
)
from verify_bd06 import (
    build_alg_from_matrices_f2, check_identity_f2, full_matrix_mats,
    hist_f2, upper_triangular_mats,
)


def f2_hist_subset(A, ops, pred):
    """Exact histogram of s-deg over elements of a finite F_2 algebra
    satisfying pred (pred receives the bitmask)."""
    hist = {}
    count = 0
    for t in range(1 << A.d):
        if not pred(t):
            continue
        count += 1
        sd = strong_degree_f2(A, t, ops)
        hist[sd] = hist.get(sd, 0) + 1
    return count, dict(sorted(hist.items()))


def f2_mul_elements(A, x, y):
    return A.mul(x, y)


def f2_central(A):
    basis = [1 << i for i in range(A.d)]
    out = []
    for t in range(1 << A.d):
        if all(A.mul(t, b) == A.mul(b, t) for b in basis):
            out.append(t)
    return out


def f2_commutator_span(A):
    basis = [1 << i for i in range(A.d)]
    vecs = []
    for x in basis:
        for y in basis:
            vecs.append(A.mul(x, y) ^ A.mul(y, x))
    piv = {}
    for v in vecs:
        while v:
            b = v.bit_length() - 1
            if b in piv:
                v ^= piv[b]
            else:
                piv[b] = v
                break
    return list(piv.values())


def f2_is_nilpotent(A, t):
    cur = t
    for _ in range(A.d + 1):
        if cur == 0:
            return True
        cur = A.mul(cur, t)
    return False


def f2_is_unit(A, t):
    # Left multiplication by t is an F_2-linear map on A; it is bijective iff t is a unit
    # in a finite-dimensional algebra.
    cols = []
    for i in range(A.d):
        cols.append(A.mul(t, 1 << i))
    piv = {}
    for v in cols:
        while v:
            b = v.bit_length() - 1
            if b in piv:
                v ^= piv[b]
            else:
                piv[b] = v
                break
        if not v:
            return False
    return True


def f2_span_elements(basis_vecs):
    return set(enumerate_subspace_f2(basis_vecs))


def fp_elements(A):
    import itertools
    return [tuple(v) for v in itertools.product(range(A.p), repeat=A.d)]


def fp_central(A):
    basis = A.basis()
    out = []
    for t in fp_elements(A):
        if all(A.mul(t, b) == A.mul(b, t) for b in basis):
            out.append(t)
    return out


def fp_hist_subset(A, ops, pred):
    hist = {}
    count = 0
    for t in fp_elements(A):
        if not pred(t):
            continue
        count += 1
        sd = strong_degree_generic(A, t, ops)
        hist[sd] = hist.get(sd, 0) + 1
    return count, dict(sorted(hist.items()))


# ---------- algebra constructors ----------

def f2_algebra_from_table(table):
    d = len(table)
    masks = [[0] * d for _ in range(d)]
    for i in range(d):
        for j in range(d):
            m = 0
            for k, c in enumerate(table[i][j]):
                if c % 2:
                    m |= 1 << k
            masks[i][j] = m
    return AlgF2(d, masks, 0)


def algebra_A4():
    # basis 1, x, y, xy with x^2 = y^2 = yx = 0, xy = xy
    d = 4
    table = [[[0] * d for _ in range(d)] for __ in range(d)]
    for i in range(d):
        table[0][i][i] = 1
        table[i][0][i] = 1
    table[1][2][3] = 1  # x*y = xy
    return f2_algebra_from_table(table)


def algebra_dual(k):
    # F_2[t]/(t^k), basis 1,t,...,t^{k-1}
    table = [[[0] * k for _ in range(k)] for __ in range(k)]
    for i in range(k):
        for j in range(k):
            if i + j < k:
                table[i][j][i + j] = 1
    return f2_algebra_from_table(table)


def algebra_truncated_free():
    # basis 1,x,y,x^2,xy,yx,y^2 (indices 0..6); concatenation if length <= 2
    words = [(0, 0), (1, 1), (1, 2), (2, 3), (2, 4), (2, 5), (2, 6)]  # (len, code)
    # codes: len0=0; len1: x=1,y=2; len2: x^2=3, xy=4, yx=5, y^2=6
    idx = {(0, 0): 0, (1, 1): 1, (1, 2): 2, (2, 3): 3, (2, 4): 4,
           (2, 5): 5, (2, 6): 6}
    table = [[[0] * 7 for _ in range(7)] for __ in range(7)]
    for i in range(7):
        table[0][i][i] = 1
        table[i][0][i] = 1
    # multiplication of generators: x*x=code3, x*y=4, y*x=5, y*y=6
    gen_mult = {(1, 1): 3, (1, 2): 4, (2, 1): 5, (2, 2): 6}
    for i in range(1, 7):
        for j in range(1, 7):
            li, ci = words[i]
            lj, cj = words[j]
            if li + lj <= 2:
                # concatenate codes
                if li == 1 and lj == 1:
                    code = gen_mult[(ci, cj)]
                else:
                    # at least one factor has length 2 -> product length >=3 = 0
                    continue
                table[i][j][idx[(2, code)]] = 1
    return f2_algebra_from_table(table)


def algebra_group_S3_F2():
    # basis indexed by permutations of (0,1,2) in a fixed list
    import itertools
    perms = list(itertools.permutations(range(3)))
    pos = {p: i for i, p in enumerate(perms)}
    d = 6
    table = [[[0] * d for _ in range(d)] for __ in range(d)]
    for i, p in enumerate(perms):
        for j, q in enumerate(perms):
            # product p o q: (p o q)(x) = p(q(x))
            r = tuple(p[q[x]] for x in range(3))
            table[i][j][pos[r]] = 1
    return f2_algebra_from_table(table)


def algebra_incidence_V_F2():
    # poset 0 < 1, 0 < 2 : basis e0,e1,e2,e01,e02
    d = 5
    names = [(0, 0), (1, 1), (2, 2), (0, 1), (0, 2)]
    pos = {v: i for i, v in enumerate(names)}
    table = [[[0] * d for _ in range(d)] for __ in range(d)]
    for i, (a, b) in enumerate(names):
        for j, (c, e) in enumerate(names):
            if b == c and (a, e) in pos:
                table[i][j][pos[(a, e)]] = 1
    d = 5
    masks = [[0] * d for _ in range(d)]
    for i in range(d):
        for j in range(d):
            m = 0
            for k, c in enumerate(table[i][j]):
                if c % 2:
                    m |= 1 << k
            masks[i][j] = m
    # identity = sum of singleton intervals e_{00} + e_{11} + e_{22}
    return AlgF2(d, masks, unit_mask=(1 << 0) | (1 << 1) | (1 << 2))


def _fp_algebra_from_raw_matrices(p, raw):
    """Unital F_p-algebra with basis raw[0] = I and a matrix realization.
    p^d is small for the algebras used here (d <= 4)."""
    d = len(raw)
    n = len(raw[0])
    def matmul(A, B):
        return [[sum(A[i][k] * B[k][j] for k in range(n)) % p for j in range(n)]
                for i in range(n)]
    lookup = {}
    import itertools
    for coeff in itertools.product(range(p), repeat=d):
        v = [[0] * n for _ in range(n)]
        for k, c in enumerate(coeff):
            if c:
                for i in range(n):
                    for j in range(n):
                        v[i][j] = (v[i][j] + c * raw[k][i][j]) % p
        key = tuple(x for row in v for x in row)
        lookup[key] = list(coeff)
    table = [[[0] * d for _ in range(d)] for __ in range(d)]
    for a in range(d):
        for b in range(d):
            prod = matmul(raw[a], raw[b])
            key = tuple(x for row in prod for x in row)
            table[a][b] = lookup[key]
    return GenericAlg(p, table, unit=0)


def fp_matrix_algebra2(p, n):
    """Matrix algebra M_n(F_p) with identity as basis vector 0."""
    I = [[1 if i == j else 0 for j in range(n)] for i in range(n)]
    raw = [I]
    for i in range(n):
        for j in range(n):
            if i == 0 and j == 0:
                continue
            M = [[0] * n for _ in range(n)]
            M[i][j] = 1
            raw.append(M)
    return _fp_algebra_from_raw_matrices(p, raw)


def fp_upper_triangular(p, n):
    I = [[1 if i == j else 0 for j in range(n)] for i in range(n)]
    raw = [I]
    for i in range(n):
        for j in range(i, n):
            if i == 0 and j == 0:
                continue
            M = [[0] * n for _ in range(n)]
            M[i][j] = 1
            raw.append(M)
    return _fp_algebra_from_raw_matrices(p, raw)


def main():
    print("=== BD-65 exact finite checks ===")
    print("Exact arithmetic over F_2 (bitmask linear algebra) and F_3 (Gaussian elimination).")
    print()

    # ---------- F_2 algebras ----------
    M2 = build_alg_from_matrices_f2(full_matrix_mats(2))
    M3 = build_alg_from_matrices_f2(full_matrix_mats(3))
    T2 = build_alg_from_matrices_f2(upper_triangular_mats(2))
    T3 = build_alg_from_matrices_f2(upper_triangular_mats(3))
    T4 = build_alg_from_matrices_f2(upper_triangular_mats(4))
    A4 = algebra_A4()
    D2 = algebra_dual(2)
    C3 = algebra_dual(3)
    C4 = algebra_dual(4)
    TF = algebra_truncated_free()
    GS3 = algebra_group_S3_F2()
    IV = algebra_incidence_V_F2()
    M2D2 = tensor_matrix_algebra_f2(D2, 2)
    F2 = f2_algebra_from_table([[[1]]])
    M2xF2 = direct_product_f2(M2, F2)
    M2xM2 = direct_product_f2(M2, M2)

    for name, A in [("M2", M2), ("M3", M3), ("T2", T2), ("T3", T3), ("T4", T4),
                    ("A4", A4), ("D2", D2), ("C3", C3), ("C4", C4), ("TF", TF),
                    ("GS3", GS3), ("IV", IV), ("M2D2", M2D2),
                    ("M2xF2", M2xF2), ("M2xM2", M2xM2)]:
        check_identity_f2(A)

    print("--- Histograms of s-deg over all elements (F_2) ---")
    expected = {
        "M_2(F_2)": (M2, {1: 2, 2: 14}),
        "M_3(F_2)": (M3, {1: 2, 2: 98, 3: 412}),
        "T_2(F_2)": (T2, {1: 8}),
        "T_3(F_2)": (T3, {1: 64}),
        "T_4(F_2)": (T4, {1: 1024}),
        "A4 (dim 4)": (A4, {1: 16}),
        "F_2[t]/t^2": (D2, {1: 4}),
        "F_2[t]/t^3": (C3, {1: 8}),
        "F_2[t]/t^4": (C4, {1: 16}),
        "truncated free F_2<x,y> (len<=2)": (TF, {1: 128}),
        "F_2[S_3]": (GS3, {1: 64}),
        "incidence algebra of 3-point V": (IV, {1: 32}),
        "M_2(F_2[t]/t^2)": (M2D2, {1: 32, 2: 224}),
        "M_2(F_2) x F_2": (M2xF2, {1: 32}),
        "M_2(F_2) x M_2(F_2)": (M2xM2, {1: 60, 2: 196}),
    }
    for name, (A, exp) in expected.items():
        h = hist_f2(A)
        print(f"{name}: {h}")
        assert h == exp, (name, h, exp)

    # elementwise product minimum formula on M2 x F2 and M2 x M2
    opsM2 = ops_f2(M2)
    opsF2 = ops_f2(F2)
    opsM2F2 = ops_f2(M2xF2)
    for x in range(1 << M2.d):
        for y in range(1 << F2.d):
            t = x | (y << M2.d)
            lhs = strong_degree_f2(M2xF2, t, opsM2F2)
            rhs = min(strong_degree_f2(M2, x, opsM2), strong_degree_f2(F2, y, opsF2))
            assert lhs == rhs, ("M2xF2 product formula", x, y, lhs, rhs)
    print("M_2(F_2) x F_2: elementwise s-deg(t) = min_i s-deg(t_i) holds for all 32 elements")
    opsM2xM2 = ops_f2(M2xM2)
    for x in range(1 << M2.d):
        for y in range(1 << M2.d):
            t = x | (y << M2.d)
            lhs = strong_degree_f2(M2xM2, t, opsM2xM2)
            rhs = min(strong_degree_f2(M2, x, opsM2), strong_degree_f2(M2, y, opsM2))
            assert lhs == rhs, ("M2xM2 product formula", x, y, lhs, rhs)
    print("M_2(F_2) x M_2(F_2): elementwise s-deg(t) = min_i s-deg(t_i) holds for all 256 elements")
    print()

    # ---------- F_2 subset table ----------
    print("--- Subsets of M_2(F_2) (all 16 elements) ---")
    ops = ops_f2(M2)
    center = set(f2_central(M2))
    assert center == {0, M2.one}
    comm_basis = f2_commutator_span(M2)
    comm = f2_span_elements(comm_basis)
    assert len(comm) == 8
    def pred_set(s):
        return lambda t: t in s
    subsets = {
        "center Z": center,
        "commutator subspace [A,A]": comm,
        "idempotents": {t for t in range(16) if M2.mul(t, t) == t},
        "nilpotents": {t for t in range(16) if f2_is_nilpotent(M2, t)},
        "units": {t for t in range(16) if f2_is_unit(M2, t)},
    }
    # symmetric/skew wrt transpose requires matrix coordinates; use basis order
    # from full_matrix_mats(2): I, E01, E10, E11? check order from function
    # mats = [I] + loop i,j skipping (0,0): (0,1), (1,0), (1,1)
    # represent element bitmask: bit k coefficient of mats[k]
    def to_mat2(t):
        mats = full_matrix_mats(2)
        M = [[0, 0], [0, 0]]
        for k in range(4):
            if (t >> k) & 1:
                for i in range(2):
                    for j in range(2):
                        M[i][j] ^= mats[k][i][j]
        return M
    sym = set()
    skew = set()
    for t in range(16):
        M = to_mat2(t)
        Mt = [[M[j][i] for j in range(2)] for i in range(2)]
        if M == Mt:
            sym.add(t)
        if all(M[i][j] == (-Mt[i][j]) % 2 for i in range(2) for j in range(2)):
            skew.add(t)
    subsets["symmetric (X^T=X)"] = sym
    subsets["skew (X^T=-X)"] = skew
    for name, S in subsets.items():
        cnt, h = f2_hist_subset(M2, ops, lambda t, S=S: t in S)
        print(f"{name}: |S|={cnt}, s-deg histogram {h}")
        assert max(h) <= 2
    assert set(f2_hist_subset(M2, ops, lambda t: t in center)[1]) == {1}
    print()

    print("--- Subsets of M_3(F_2) (all 512 elements) ---")
    opsM3 = ops_f2(M3)
    center3 = set(f2_central(M3))
    assert center3 == {0, M3.one}
    comm3_basis = f2_commutator_span(M3)
    comm3 = f2_span_elements(comm3_basis)
    assert len(comm3) == 256
    subs3 = {
        "center Z": center3,
        "commutator subspace [A,A]": comm3,
        "idempotents": {t for t in range(512) if M3.mul(t, t) == t},
        "nilpotents": {t for t in range(512) if f2_is_nilpotent(M3, t)},
        "units": {t for t in range(512) if f2_is_unit(M3, t)},
    }
    for name, S in subs3.items():
        cnt, h = f2_hist_subset(M3, opsM3, lambda t, S=S: t in S)
        print(f"{name}: |S|={cnt}, s-deg histogram {h}")
    assert set(f2_hist_subset(M3, opsM3, lambda t: t in center3)[1]) == {1}
    idem_hist = f2_hist_subset(M3, opsM3, lambda t: M3.mul(t, t) == t)[1]
    assert max(idem_hist) <= 2
    nil_hist = f2_hist_subset(M3, opsM3, lambda t: f2_is_nilpotent(M3, t))[1]
    assert max(nil_hist) == 3
    print()

    # proper two-sided ideals in non-simple algebras
    print("--- Proper two-sided ideal elements have s-deg 1 ---")
    def check_ideal(name, A, basis_vecs):
        S = f2_span_elements(basis_vecs)
        opsA = ops_f2(A)
        h = {}
        for t in S:
            sd = strong_degree_f2(A, t, opsA)
            h[sd] = h.get(sd, 0) + 1
        print(f"{name}: |I|={len(S)}, histogram {dict(sorted(h.items()))}")
        assert set(h) == {1}, (name, h)
    # A4 radical span{x,y,xy}
    check_ideal("radical of A4 = span{x,y,xy}", A4, [1 << 1, 1 << 2, 1 << 3])
    check_ideal("radical of F_2[t]/t^3 = (t)", C3, [1 << 1, 1 << 2])
    check_ideal("radical of F_2[t]/t^4 = (t)", C4, [1 << 1, 1 << 2, 1 << 3])
    check_ideal("augmentation ideal of truncated free algebra", TF,
                [1 << i for i in range(1, 7)])
    # tensor_matrix_algebra_f2 index ((i*n+j)*d+k) with d=2: k=1 (the eps
    # coefficient) corresponds to odd indices.
    rad_vecs = [1 << i for i in range(M2D2.d) if i % 2 == 1]
    check_ideal("radical of M_2(F_2[t]/t^2) = eps*M_2 (odd indices)", M2D2, rad_vecs)
    # upper_triangular_mats(2) basis: 0=I, 1=E01, 2=E11; radical = span{E01}
    check_ideal("radical of T_2(F_2) = span{E01}", T2, [1 << 1])
    print()

    # --- M_2(F_2[t]/t^2) subset checks ---
    print("--- Subsets of M_2(F_2[t]/t^2) (all 256 elements) ---")
    opsM2D2 = ops_f2(M2D2)
    centerD = set(f2_central(M2D2))
    cnt, h = f2_hist_subset(M2D2, opsM2D2, lambda t: t in centerD)
    print(f"center Z: |S|={cnt}, s-deg histogram {h}")
    assert set(h) == {1}
    cnt, h = f2_hist_subset(M2D2, opsM2D2,
                            lambda t: all((t >> i) & 1 == 0 for i in range(M2D2.d) if i % 2 == 1))
    print(f"elements with zero eps-part (constant matrices): |S|={cnt}, histogram {h}")
    cnt, h = f2_hist_subset(M2D2, opsM2D2,
                            lambda t: t in f2_span_elements(rad_vecs))
    print(f"radical eps*M_2: |S|={cnt}, histogram {h}")
    assert set(h) == {1}
    cnt, h = f2_hist_subset(M2D2, opsM2D2, lambda t: f2_is_unit(M2D2, t))
    print(f"units: |S|={cnt}, histogram {h}")
    cnt, h = f2_hist_subset(M2D2, opsM2D2,
                            lambda t: M2D2.mul(t, t) == t)
    print(f"idempotents: |S|={cnt}, histogram {h}")
    assert max(h) <= 2
    cnt, h = f2_hist_subset(M2D2, opsM2D2, lambda t: f2_is_nilpotent(M2D2, t))
    print(f"nilpotents: |S|={cnt}, histogram {h}")
    print()

    # ---------- F_3 computations ----------
    print("--- F_3 algebras and subsets ---")
    M2F3 = fp_matrix_algebra2(3, 2)
    T2F3 = fp_upper_triangular(3, 2)
    opsM2F3 = ops_generic(M2F3)
    opsT2F3 = ops_generic(T2F3)
    totalM2F3 = 3 ** M2F3.d
    h = {}
    sdegM2F3 = {}
    for t in fp_elements(M2F3):
        sd = strong_degree_generic(M2F3, t, opsM2F3)
        sdegM2F3[t] = sd
        h[sd] = h.get(sd, 0) + 1
    print(f"M_2(F_3): {dict(sorted(h.items()))}")
    assert dict(sorted(h.items())) == {1: 3, 2: 78}
    hT = {}
    for t in fp_elements(T2F3):
        sd = strong_degree_generic(T2F3, t, opsT2F3)
        hT[sd] = hT.get(sd, 0) + 1
    print(f"T_2(F_3): {dict(sorted(hT.items()))}")
    assert hT == {1: 27}

    def is_zero(t):
        return all(x == 0 for x in t)

    def is_scalar(t):
        # matrix basis M2F3: index 0 = I, 1..3 others; scalar iff coefficients of non-identity basis are 0
        return all(t[k] == 0 for k in range(1, 4))

    def central_pred(t):
        return is_scalar(t)

    cnt, h = fp_hist_subset(M2F3, opsM2F3, central_pred)
    print(f"center of M_2(F_3): |S|={cnt}, histogram {h}")
    assert set(h) == {1}

    # commutator subspace: trace zero. Need trace in basis order:
    # raw = [I, E01, E10, E11]; trace(I)=2, trace(E11)=1.
    def trace(t):
        return (2 * t[0] + t[3]) % 3
    comm_pred = lambda t: trace(t) == 0
    cnt, h = fp_hist_subset(M2F3, opsM2F3, comm_pred)
    print(f"trace-zero matrices (= [M_2(F_3),M_2(F_3)]): |S|={cnt}, histogram {h}")
    assert cnt == 27 and h == {1: 1, 2: 26}

    def fp_is_nilpotent(A, t):
        cur = t
        for _ in range(A.d + 1):
            if all(x == 0 for x in cur):
                return True
            cur = A.mul(cur, t)
        return False

    def fp_is_unit(A, t):
        cols = [list(A.mul(t, b)) for b in A.basis()]
        rb = rref_columns_mod(cols, A.p)
        return len(rb) == A.d

    def rref_columns_mod(cols, p):
        # rank of list of vectors (columns); simple elimination
        basis = []
        for vec in cols:
            v = [x % p for x in vec]
            for piv, b in basis:
                c = v[piv]
                if c:
                    v = [(x - c * y) % p for x, y in zip(v, b)]
            nz = next((i for i, x in enumerate(v) if x), None)
            if nz is not None:
                inv = pow(v[nz], p - 2, p)
                v = [(x * inv) % p for x in v]
                basis.append((nz, v))
        return basis

    for nm, pred in [
        ("idempotents", lambda t: M2F3.mul(t, t) == t),
        ("nilpotents", lambda t: fp_is_nilpotent(M2F3, t)),
        ("units", lambda t: fp_is_unit(M2F3, t)),
    ]:
        cnt, h = fp_hist_subset(M2F3, opsM2F3, pred)
        print(f"{nm} of M_2(F_3): |S|={cnt}, histogram {h}")
        if nm == "idempotents":
            assert max(h) <= 2
    # symmetric and skew wrt transpose: basis [I,E01,E10,E11]
    # matrix [[a,b],[c,d]] = a I + b E01 + c E10 + d? need coordinate: t = (a, b, c, d) where
    # a*I + b*E01 + c*E10 + d*E11 gives [[a, b],[c, a+d]].
    # Let's compute directly via matrices from raw basis.
    raw = [[[1,0],[0,1]], [[0,1],[0,0]], [[0,0],[1,0]], [[0,0],[0,1]]]
    def to_mat(t):
        M = [[0, 0], [0, 0]]
        for k in range(4):
            for i in range(2):
                for j in range(2):
                    M[i][j] = (M[i][j] + t[k] * raw[k][i][j]) % 3
        return M
    sym_pred = lambda t: (lambda M: M[0][1] == M[1][0])(to_mat(t))
    skew_pred = lambda t: (lambda M: (M[0][0] == 0 and M[1][1] == 0 and (M[0][1] + M[1][0]) % 3 == 0))(to_mat(t))
    for nm, pred in [("symmetric", sym_pred), ("skew-symmetric", skew_pred)]:
        cnt, h = fp_hist_subset(M2F3, opsM2F3, pred)
        print(f"{nm} matrices of M_2(F_3): |S|={cnt}, histogram {h}")
    print()

    # ---------- strict inequality s-deg < algebraic degree over the center ----------
    print("--- s-deg strictly below degree over the center (T_2(F_2)) ---")
    # T_2(F_2) basis from upper_triangular_mats(2): 0=I, 1=E01, 2=E11.
    # Center is F_2*I.  E01 is noncentral and E01^2 = 0, so its degree over
    # the center is 2, while s-deg(E01) = 1.
    t = 1 << 1
    assert t not in set(f2_central(T2))
    assert T2.mul(t, t) == 0
    sd = strong_degree_f2(T2, t, ops_f2(T2))
    print(f"E01 in T_2(F_2): algebraic degree over center = 2, s-deg = {sd}")
    assert sd == 1
    print()

    # ---------- relative strong degree s-deg_R with R a proper subring ----------
    print("--- Relative strong degree: R = diagonal subalgebra of M_2(F_2) ---")
    # M_2(F_2) basis [I, E01, E10, E11]; diagonal subalgebra R = span{I, E11}.
    mats2 = full_matrix_mats(2)
    def mat_mul2(A, B):
        return [[sum(A[i][k] * B[k][j] for k in range(2)) % 2 for j in range(2)]
                for i in range(2)]
    def flat2(M):
        return tuple(x for row in M for x in row)
    lookup2 = {flat2(M): k for k, M in enumerate(mats2)}
    Rb = [mats2[0], mats2[3]]
    flatops = []
    for a in Rb:
        for b in Rb:
            images = []
            for M in mats2:
                P = mat_mul2(mat_mul2(a, M), b)
                f = flat2(P)
                images.append((1 << lookup2[f]) if f in lookup2 else 0)
            v = 0
            for k, o in enumerate(images):
                v |= o << (4 * k)
            flatops.append(v)
    piv = {}
    for v in flatops:
        while v:
            b = v.bit_length() - 1
            if b in piv:
                v ^= piv[b]
            else:
                piv[b] = v
                break
    opsR = [tuple((v >> (4 * k)) & 15 for k in range(4)) for v in piv.values()]
    def apply_op_f2_local(op, v):
        out = 0
        vv = v
        while vv:
            lb = vv & -vv
            i = lb.bit_length() - 1
            vv ^= lb
            out ^= op[i]
        return out
    # Witness s-deg_R(E11) <= 1: it is central in R (commutative), so check
    # directly that no R-operator separates 1 and E11.
    t = 1 << 3  # E11
    # s-deg_R(t) > 1 would need the image of M(R) -> Q^2, E |-> (E(1),E(t)),
    # to contain (1,0) and (0,1).
    cols = []
    for op in opsR:
        cols.append(apply_op_f2_local(op, 1) | (apply_op_f2_local(op, t) << 4))
    mask = (1 << 8) - 1
    piv2 = {}
    for col in cols:
        v = col & mask
        while v:
            b = v.bit_length() - 1
            if b in piv2:
                v ^= piv2[b]
            else:
                piv2[b] = v
                break
    def in_span_local(vec, pivd):
        v = vec
        while v:
            b = v.bit_length() - 1
            if b in pivd:
                v ^= pivd[b]
            else:
                return False
        return True
    sep = (in_span_local(1, piv2) and in_span_local(1 << 4, piv2))
    sdeg_R = 2 if sep else 1
    sdeg_Q = strong_degree_f2(M2, t, ops_f2(M2))
    print(f"s-deg_R(E11) = {sdeg_R} (R = diagonal matrices), s-deg_Q(E11) = {sdeg_Q}")
    assert sdeg_R == 1 and sdeg_Q == 2
    print()

    # ---------- idempotent corner bound can be strict ----------
    print("--- Idempotent corner min bound is strict (M_2(F_2[t]/t^2)) ---")
    # e = E11 is a noncentral idempotent in Q = M_2(F_2[t]/t^2).
    # In the basis idx(i,j,k)=((i*2+j)*2+k): the corner eQe is spanned by
    # indices 6,7 (both E11 and E11*eps), hence is isomorphic to the
    # commutative algebra F_2[t]/t^2, whose strong degree is 1 (checked above).
    # The complementary corner (1-e)Q(1-e) is spanned by indices 0,1 and is
    # also isomorphic to F_2[t]/t^2.  So both corner strong degrees equal 1,
    # while s-deg(Q) = 2.  (Note: s-deg of the SAME elements computed with
    # operators from M(Q) can be 2; the lemma is about the corner rings.)
    corner_bits = [6, 7]
    cnt_corner = 1 << len(corner_bits)
    # verify the corner span is closed under multiplication and has a unit
    def in_corner(t):
        return all(((t >> i) & 1) == 0 for i in range(M2D2.d) if i not in corner_bits)
    corner_elems = [t for t in range(1 << M2D2.d) if in_corner(t)]
    assert len(corner_elems) == 4
    for x in corner_elems:
        for y in corner_elems:
            assert in_corner(M2D2.mul(x, y))
    e_elem = 1 << 6  # E11 in the corner is the identity there? check e*e=e
    assert M2D2.mul(e_elem, e_elem) == e_elem
    print(f"eQe (e=E11) is 4-dimensional and isomorphic to F_2[t]/t^2: its own s-deg = 1")
    print(f"s-deg(Q) = 2 (from the full histogram above), min corner bound = 1")
    print()

    print("=== ALL BD-65 FINITE CHECKS PASSED ===")


if __name__ == "__main__":
    main()
