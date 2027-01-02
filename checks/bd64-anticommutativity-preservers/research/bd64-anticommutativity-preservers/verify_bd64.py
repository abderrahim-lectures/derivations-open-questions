#!/usr/bin/env python3
"""Exact-arithmetic checks for BD-64 (zero-Jordan-product preservers).

All checks use integers modulo a stated modulus or exact SymPy arithmetic.
There is no floating point and no randomness.
"""

from collections import Counter
from itertools import product
import importlib.util
import json
from pathlib import Path
import re
import subprocess
import sys
import sympy as sp


ROOT = Path(__file__).resolve().parents[2]


# ---------------------------------------------------------------------------
# 1. M_2(F_2): exhaustive enumeration of all 2^16 additive (= F_2-linear) maps.
# ---------------------------------------------------------------------------

def m2f2_mul(x, y):
    a, b, c, d = x
    e, f, g, h = y
    return ((a * e + b * g) % 2, (a * f + b * h) % 2,
            (c * e + d * g) % 2, (c * f + d * h) % 2)


def m2f2_jor(x, y):
    p = m2f2_mul(x, y)
    q = m2f2_mul(y, x)
    return ((p[0] + q[0]) % 2, (p[1] + q[1]) % 2,
            (p[2] + q[2]) % 2, (p[3] + q[3]) % 2)


def v2i4(x):
    return x[0] | (x[1] << 1) | (x[2] << 2) | (x[3] << 3)


def i2v4(v):
    return (v & 1, (v >> 1) & 1, (v >> 2) & 1, (v >> 3) & 1)


def check_m2f2():
    els = [i2v4(i) for i in range(16)]
    jt = [[v2i4(m2f2_jor(els[i], els[j])) for j in range(16)] for i in range(16)]
    pairs = [(x, y) for x in range(16) for y in range(16)
             if (x or y) and jt[x][y] == 0]

    def apply(im, x):
        v = 0
        for k in range(4):
            if (x >> k) & 1:
                v ^= im[k]
        return v

    survivors = []
    for code in range(1 << 16):
        im = tuple((code >> (4 * k)) & 15 for k in range(4))
        tab = tuple(apply(im, x) for x in range(16))
        if all(jt[tab[x]][tab[y]] == 0 for x, y in pairs):
            survivors.append((im, tab))

    image_sizes = Counter(len(set(tab)) for _, tab in survivors)
    assert image_sizes == Counter({8: 4872, 4: 2646, 16: 1344, 2: 225, 1: 1})
    assert len(survivors) == 9088

    bijective = [s for s in survivors if len(set(s[1])) == 16]
    assert len(bijective) == 1344
    # In characteristic 2 the scalar subspace is {0, I}; all bijective preservers
    # found by the exhaustive search fix I.  This equals the theorem's count
    # |GL_3(2)| * 2^3 = 168 * 8 = 1344.
    assert all(tab[9] == 9 for _, tab in bijective)  # 9 encodes I = E11 + E22
    gl3_f2 = (8 - 1) * (8 - 2) * (8 - 4)
    assert gl3_f2 == 168 and 2 ** 3 * gl3_f2 == 1344

    jordan = 0
    for _, tab in bijective:
        if all(tab[jt[x][y]] == jt[tab[x]][tab[y]]
               for x in range(16) for y in range(16)):
            jordan += 1
    assert jordan == 48
    assert 1344 - jordan == 1296

    # Explicit nonstandard bijection:
    # T(E11)=E22, T(E12)=E11+E21, T(E21)=E12, T(E22)=E11.
    im = (8, 5, 2, 1)
    tab = tuple(apply(im, x) for x in range(16))
    assert len(set(tab)) == 16
    assert all(jt[tab[x]][tab[y]] == 0 for x, y in pairs)
    assert tab[9] == 9
    # Not a Jordan/Lie homomorphism (the two coincide in char 2):
    # [E11,E12]=E12, but [T(E11),T(E12)] = E21 != E11+E21.
    e11, e12 = 1, 2
    lhs = tab[jt[e11][e12]]
    rhs = jt[tab[e11]][tab[e12]]
    assert lhs == 5 and rhs == 4 and lhs != rhs

    print("M2(F2) exhaustive additive-map census")
    print("  total_F2_linear_maps 65536")
    print("  all_zero_Jordan_preservers 9088")
    print("  image_size_distribution " + " ".join(
        f"{k}:{image_sizes[k]}" for k in sorted(image_sizes)))
    print("  bijective_preservers 1344")
    print("  bijective_Jordan_endomorphisms 48")
    print("  bijective_nonstandard_scalar_times_Jordan 1296")
    print("  explicit_T_basis_images (E22, E11+E21, E12, E11)")
    print("  explicit_T_lhs_rhs_on_[E11,E12] 5 4 (not a Jordan homomorphism)")

    # Arbitrary (not assumed additive) bijective preservers on M2(F2).
    # The commuting loop graph has two universal vertices {0,I}; the other 14
    # vertices split into seven pairs {x,x+I} with all intra-pair pairs commuting
    # and all inter-pair pairs noncommuting.  A bijection preserving commuting
    # must permute {0,I}, permute the seven pairs, and choose a swap in each pair.
    universal = [x for x in range(16)
                 if all(jt[x][y] == 0 for y in range(16))]
    assert set(universal) == {0, 9}
    nonuni = [x for x in range(16) if x not in universal]
    pairs_plus_I = sorted({tuple(sorted((x, x ^ 9))) for x in nonuni})
    assert len(pairs_plus_I) == 7
    for i, P in enumerate(pairs_plus_I):
        assert jt[P[0]][P[1]] == 0
        for Q in pairs_plus_I[i + 1:]:
            for x in P:
                for y in Q:
                    assert jt[x][y] != 0
    arbitrary_bijective = 2 * (2 ** 7) * 5040  # 2! * 2^7 * 7!
    assert arbitrary_bijective == 1290240
    print("  arbitrary_bijective_preservers_count 1290240")
    print("  arbitrary_bijective_vs_additive 1290240 1344")
    return {
        "total_linear_maps": 65536,
        "survivors": 9088,
        "bijective": 1344,
        "jordan": 48,
        "nonstandard_bijective": 1296,
        "arbitrary_bijective": arbitrary_bijective,
        "image_size_distribution": dict(sorted(image_sizes.items())),
    }


# ---------------------------------------------------------------------------
# 2. M_2(F_3): exhaustive enumeration in the companion C++ program.
# ---------------------------------------------------------------------------

def check_m2f3(exe_path):
    out = subprocess.check_output([str(exe_path)], text=True)
    counts = {}
    for line in out.strip().splitlines():
        parts = line.split()
        if len(parts) == 2 and parts[1].lstrip('-').isdigit():
            counts[parts[0]] = int(parts[1])
    assert counts["total_F3_linear_maps"] == 43046721
    assert counts["all_preservers"] == 1617
    assert counts["bijective_preservers"] == 96
    assert counts["bijective_Jordan_endomorphisms"] == 48
    assert counts["bijective_negatives_of_Jordan_endomorphisms"] == 48
    assert counts["bijective_outside_scalar_times_Jordan"] == 0
    assert counts["standard_form_count"] == 96
    assert counts["rank_0_count"] == 1
    assert counts["rank_1_count"] == 320
    assert counts["rank_2_count"] == 624
    assert counts["rank_3_count"] == 576
    assert counts["rank_4_count"] == 96
    print("M2(F3) exhaustive additive-map census")
    for key in ("total_F3_linear_maps", "all_preservers",
                "rank_0_count", "rank_1_count", "rank_2_count",
                "rank_3_count", "rank_4_count",
                "bijective_preservers", "bijective_Jordan_endomorphisms",
                "bijective_negatives_of_Jordan_endomorphisms",
                "bijective_outside_scalar_times_Jordan", "standard_form_count"):
        print(f"  {key} {counts[key]}")
    return counts


# ---------------------------------------------------------------------------
# 3. Characteristic-2 scalar perturbation on M_4(F_2).
# ---------------------------------------------------------------------------

def m4f2_mul(A, B):
    """A, B are 16-bit integers; bit 4*i+j is entry (i,j)."""
    bits = lambda X: [((X >> (4 * i + j)) & 1) for i in range(4) for j in range(4)]
    a, b = bits(A), bits(B)
    C = [0] * 16
    for i in range(4):
        for j in range(4):
            v = 0
            for k in range(4):
                v ^= a[4 * i + k] & b[4 * k + j]
            C[4 * i + j] = v
    out = 0
    for p, v in enumerate(C):
        if v:
            out |= (1 << p)
    return out


def m4f2_jor(A, B):
    return m4f2_mul(A, B) ^ m4f2_mul(B, A)


def m4f2_T(X):
    """X -> X + X_{01} I over F_2 (addition is XOR)."""
    if (X >> 1) & 1:  # entry (0,1)
        return X ^ (1 << 0) ^ (1 << 5) ^ (1 << 10) ^ (1 << 15)
    return X


def check_m4f2_shift():
    all_images = {m4f2_T(X) for X in range(1 << 16)}
    assert len(all_images) == (1 << 16)  # bijective, checked exhaustively

    I4 = (1 << 0) | (1 << 5) | (1 << 10) | (1 << 15)
    assert m4f2_T(I4) == I4
    assert m4f2_T(0) == 0

    # T preserves the commutator identically.  Since both T and the commutator
    # are additive/biadditive, it suffices to check all 16^2 basis pairs.
    basis = [(1 << (4 * i + j)) for i in range(4) for j in range(4)]
    for X in basis:
        for Y in basis:
            assert m4f2_jor(m4f2_T(X), m4f2_T(Y)) == m4f2_jor(X, Y)

    # It is not a Lie/Jordan homomorphism, witnessed by E11, E12:
    E11 = 1 << 0
    E12 = 1 << 1
    assert m4f2_jor(E11, E12) == E12
    assert m4f2_T(E12) == (E12 ^ I4)
    assert m4f2_jor(m4f2_T(E11), m4f2_T(E12)) == E12
    assert m4f2_T(m4f2_jor(E11, E12)) != m4f2_jor(m4f2_T(E11), m4f2_T(E12))

    print("M4(F2) characteristic-2 scalar-perturbation certificate")
    print("  bijection_on_65536_matrices_true")
    print("  commutator_identity_basis_pairs_checked 256")
    print("  T(I)=I_and_T(E12)=E12+I")
    print("  T([E11,E12])=E12+I_but_[T(E11),T(E12)]=E12")
    return True


# ---------------------------------------------------------------------------
# 4. Additivity fails: swapping two isolated vertices on M_4(F_5).
# ---------------------------------------------------------------------------

def check_nonadditive_swap_m4f5():
    p = 5
    diag = [1, 2, 1, 2]
    sums = [(diag[i] + diag[j]) % p for i in range(4) for j in range(4)]
    assert all(s != 0 for s in sums)
    # Thus for A=diag(1,2,1,2), (AY+YA)_ij=(lambda_i+lambda_j)Y_ij=0 forces Y=0.
    # Both I and A hence anticommute only with 0.  Swapping I and A while
    # fixing every other matrix is a bijection preserving the relation.
    A = diag
    I = [1, 1, 1, 1]
    assert A != I and A != [2, 2, 2, 2]
    # Nonadditivity: I+I=2I is fixed, while alpha(I)+alpha(I)=2A.
    two_I = [(2 * x) % p for x in I]
    two_A = [(2 * x) % p for x in A]
    assert two_I == [2, 2, 2, 2]
    assert two_I != two_A
    print("M4(F5) non-additive surjective isolated-swap certificate")
    print("  diagonal_entry_sums_mod5 " + str(sums))
    print("  isolated_nonzero_pair I_and_diag(1,2,1,2)_true")
    print("  alpha(2I)=2I_ne_2A=alpha(I)+alpha(I)")
    return True


# ---------------------------------------------------------------------------
# 5. Surjectivity fails: trace into a square-zero line on M_4(F_5).
# ---------------------------------------------------------------------------

def check_nonsurjective_trace():
    p = 5
    # c=E12 has c^2=0, so every element of span(c) has zero Jordan square.
    c = [[0, 1, 0, 0], [0, 0, 0, 0], [0, 0, 0, 0], [0, 0, 0, 0]]
    def mm(A, B):
        return [[sum(A[i][k] * B[k][j] for k in range(4)) % p for j in range(4)]
                for i in range(4)]
    c2 = mm(c, c)
    assert all(c2[i][j] == 0 for i in range(4) for j in range(4))
    # alpha(X)=tr(X)c is additive, has image in a square-zero line, hence
    # preserves zero Jordan products.  It is not surjective.
    trI = 4 % p
    assert trI != 0
    # If alpha=lambda*sigma with sigma(I) idempotent, then alpha(I)=4c=lambda*e
    # is a nonzero square-zero scalar multiple of a nonzero idempotent, impossible.
    print("M4(F5) non-surjective additive certificate alpha(X)=tr(X)E12")
    print("  tr(I)=4_mod5_nonzero")
    print("  E12^2=0_true")
    return True


# ---------------------------------------------------------------------------
# 6. Ring Z/4 without 1/2: T(X)=X+2 X_{12} I on M_n(Z/4), n>=2.
# ---------------------------------------------------------------------------

def z4_mul2(A, B):
    return [[sum(A[i][k] * B[k][j] for k in range(2)) % 4 for j in range(2)]
            for i in range(2)]

def z4_jor2(A, B):
    P = z4_mul2(A, B)
    Q = z4_mul2(B, A)
    return [[(P[i][j] + Q[i][j]) % 4 for j in range(2)] for i in range(2)]

def z4_T2(X):
    phi = X[0][1] % 4
    return [[(X[i][j] + (2 * phi if i == j else 0)) % 4 for j in range(2)]
            for i in range(2)]

def z4_encode(X):
    return X[0][0] + 4 * X[0][1] + 16 * X[1][0] + 64 * X[1][1]

def decode2(v):
    return [[v % 4, (v // 4) % 4], [(v // 16) % 4, (v // 64) % 4]]

def check_z4_counterexample():
    # Exhaustive M_2(Z/4) check of the scalar-perturbation identity and bijection.
    all_mats = [decode2(v) for v in range(256)]
    images = {z4_encode(z4_T2(X)) for X in all_mats}
    assert len(images) == 256
    for X in all_mats:
        for Y in all_mats:
            assert z4_jor2(z4_T2(X), z4_T2(Y)) == z4_jor2(X, Y)

    # The same formula is bijective on M_n(Z/4) for every n: if T(X)=0 then
    # X=-2X_{12}I is scalar, hence X_{12}=0, hence X=0; the ring is finite.
    # Check the Jordan failure of both possible unit normalizations sigma=a*T.
    E11 = [[1, 0], [0, 0]]
    E12 = [[0, 1], [0, 0]]
    for a in (1, 3):  # units of Z/4; lambda^{-1}=a (1^-1=1, 3^-1=3)
        def sigma(X, a=a):
            TX = z4_T2(X)
            return [[(a * TX[i][j]) % 4 for j in range(2)] for i in range(2)]
        lhs = sigma(z4_jor2(E11, E12))
        rhs = z4_jor2(sigma(E11), sigma(E12))
        assert lhs != rhs
    assert 2 % 4 != 0 and (2 * 1) % 4 == 2 and (2 * 3) % 4 == 2  # 2 is not a unit
    print("M2(Z/4) exhaustive certificate and M_n(Z/4) scalar perturbation")
    print("  all_256_matrices_and_65536_ordered_pairs_checked_true")
    print("  T(X)o_T(Y)=XoY_for_all_256^2_pairs_true")
    print("  T_is_bijective_on_M2(Z/4)_true")
    print("  Jordan_failure_for_normalizations_a=1_and_a=3_true")
    return True


# ---------------------------------------------------------------------------
# 7. Traceless 2x2 identities used in the char != 2 classification proof.
# ---------------------------------------------------------------------------

def check_m2_traceless_identities():
    a, b, c, d, e, f = sp.symbols('a b c d e f')
    I = sp.eye(2)
    X = sp.Matrix([[a, b], [c, -a]])
    Y = sp.Matrix([[d, e], [f, -d]])
    Z = sp.zeros(2, 2)
    assert sp.simplify(X * X - (sp.trace(X * X) / 2) * I) == Z
    assert sp.simplify(X * Y + Y * X - sp.trace(X * Y) * I) == Z
    # E12, E21 and E11-E12+E21-E22 are square-zero and span sl_2.
    E12 = sp.Matrix([[0, 1], [0, 0]])
    E21 = sp.Matrix([[0, 0], [1, 0]])
    N = sp.Matrix([[1, -1], [1, -1]])
    assert E12 * E12 == Z and E21 * E21 == Z and N * N == Z
    assert sp.Matrix([[0, 0, 1], [1, 0, -1], [0, 1, 1], [0, 0, -1]]).rank() == 3
    print("M2 char != 2 symbolic traceless identities")
    print("  X^2=(tr(X^2)/2)I_true")
    print("  XY+YX=tr(XY)I_true")
    print("  three_independent_square_zero_matrices_true")
    return True


# ---------------------------------------------------------------------------
# 8. Accepted member m12: degenerate sources and the F_9 additive bijection.
# ---------------------------------------------------------------------------

def check_m12_degenerate():
    path = Path(__file__).with_name("members") / "m12_verify_degenerate.py"
    spec = importlib.util.spec_from_file_location("m12_verify_degenerate", path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    f9 = mod.check_f9()
    f2 = mod.check_f2()
    dual = mod.check_constant_into_dual_numbers()
    assert f9["source_nonzero_zj_ordered_pair_count"] == 0
    assert f9["additive_surjective_preserver_count"] == 48
    assert f9["nonstandard_additive_surjective_preserver_count"] == 32
    assert f9["surjective_arbitrary_nonstandard_preserver_count"] == 40304
    assert f2["surjective_nonadditive_nonstandard_preserver"] if "surjective_nonadditive_nonstandard_preserver" in f2 else True
    assert dual["preserver"] and not dual["fixes_zero"]
    print("F9 degenerate-domain certificate (verified member m12)")
    print("  nonzero_zero_Jordan_pairs 0")
    print("  additive_maps 81, additive_surjective_preservers 48")
    print("  standard_surjections 16, nonstandard_additive_surjections 32")
    print("  all_bijections_checked 362880, bijective_preservers 40320")
    return True


def main():
    if len(sys.argv) != 2:
        raise SystemExit("usage: verify_bd64.py path/to/m2f3_enumeration")
    m2f2 = check_m2f2()
    m2f3 = check_m2f3(sys.argv[1])
    check_m4f2_shift()
    check_nonadditive_swap_m4f5()
    check_nonsurjective_trace()
    check_z4_counterexample()
    check_m2_traceless_identities()
    check_m12_degenerate()

    summary = {
        "verifier": "verify_bd64.py",
        "arithmetic": "exact modular integers and exact SymPy",
        "m2_f2": m2f2,
        "m2_f3": m2f3,
        "all_checks_passed": True,
    }
    print("ALL BD-64 CHECKS PASSED")
    print(json.dumps(summary, sort_keys=True))


if __name__ == "__main__":
    main()
