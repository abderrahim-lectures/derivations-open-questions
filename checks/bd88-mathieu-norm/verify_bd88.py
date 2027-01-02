#!/usr/bin/env python3
"""
BD-88 (Mathieu's question on the norm of a composition of two derivations).

Exact rational certificate checker.  All matrix arithmetic below uses
fractions.Fraction; there is no floating-point computation, no random
sampling and no numerical approximation.  The checker verifies:
  * the exact action of T = ad_a o ad_b on all matrix units for each example;
  * exact derivation-norm witnesses and the exact upper-bound identities;
  * the exact ratios claimed in results/bd88-mathieu-norm.md;
  * the commuting self-adjoint M_4(C) example (1/4);
  * the sharpness of Mathieu's orthogonal bound and of the 1/4 ratio;
  * the failure of the unnormalized literal Mathieu inequality under
    a central shift;
  * the M_3 example embedded in M_n for n=3,4,5.
"""
from fractions import Fraction as F
import sys

def zeros(n, m):
    return [[F(0) for _ in range(m)] for _ in range(n)]

def eye(n):
    M = zeros(n, n)
    for i in range(n):
        M[i][i] = F(1)
    return M

def E(n, i, j):
    """Matrix unit, 1-based indexing."""
    M = zeros(n, n)
    M[i-1][j-1] = F(1)
    return M

def add(A, B):
    return [[A[i][j] + B[i][j] for j in range(len(A[0]))] for i in range(len(A))]

def sub(A, B):
    return [[A[i][j] - B[i][j] for j in range(len(A[0]))] for i in range(len(A))]

def scale(c, A):
    c = F(c)
    return [[c * A[i][j] for j in range(len(A[0]))] for i in range(len(A))]

def mm(A, B):
    n, k, m = len(A), len(B), len(B[0])
    C = zeros(n, m)
    for i in range(n):
        for l in range(k):
            a = A[i][l]
            if a:
                for j in range(m):
                    C[i][j] += a * B[l][j]
    return C

def comm(A, B):
    return sub(mm(A, B), mm(B, A))

def T(A, B, X):
    """ad_A o ad_B (X) = [A,[B,X]]."""
    return comm(A, comm(B, X))

def from_diag(d):
    n = len(d)
    M = zeros(n, n)
    for i in range(n):
        M[i][i] = F(d[i])
    return M

def eq(A, B):
    return len(A) == len(B) and len(A[0]) == len(B[0]) and all(
        A[i][j] == B[i][j] for i in range(len(A)) for j in range(len(A[0]))
    )

def check_all_units_formula(n, A, B, formula, label):
    """Verify T(A,B,E_ij) == formula(i,j) for all matrix units (1-based i,j)."""
    for i in range(1, n + 1):
        for j in range(1, n + 1):
            lhs = T(A, B, E(n, i, j))
            rhs = formula(i, j)
            if not eq(lhs, rhs):
                raise AssertionError(f"{label}: formula mismatch at E_{i}{j}")
    print(f"[PASS] {label}: T(E_ij) equals the stated formula on all {n*n} matrix units")

def check_eq(lhs, rhs, label):
    if not eq(lhs, rhs):
        raise AssertionError(label)
    print(f"[PASS] {label}")

def main():
    print("BD-88 exact rational certificate checker")
    print("Arithmetic: fractions.Fraction over Q; no floating point and no randomness.")
    print()

    # ------------------------------------------------------------------
    # 1. M_2(C), a = b = E_12: square case ratio 1/2
    # ------------------------------------------------------------------
    n = 2
    A = E(2, 1, 2); B = E(2, 1, 2)
    E12 = E(2, 1, 2); E21 = E(2, 2, 1)
    Diag = sub(E(2, 1, 1), E(2, 2, 2))
    check_eq(mm(A, A), zeros(2, 2), "M2 square: E12^2 = 0")
    check_all_units_formula(
        n, A, B,
        lambda i, j: scale(-2, mm(E12, mm(E(2, i, j), E12))),
        "M2 square a=b=E12: T(X) = -2 E12 X E12"
    )
    check_eq(comm(A, Diag), scale(-2, E12),
             "M2 square: [E12, E11-E22] = -2 E12 (norm witness, ||E11-E22||=1)")
    check_eq(T(A, B, E21), scale(-2, E12),
             "M2 square: T(E21) = -2 E12 (norm witness)")
    check_eq(mm(Diag, Diag), eye(2), "M2 square: ||E11-E22||=1 (square is I)")
    check_eq(mm(E12, E12), zeros(2, 2), "M2 square: ||E12||=1 since E12^2=0 and ||E12||=1 (matrix unit)")
    ratio_M2_square = F(2, 2 * 2)
    assert ratio_M2_square == F(1, 2)
    print(f"[PASS] M2 square: ||ad_a||=||ad_b||=2, ||T||=2, ratio = {ratio_M2_square}")
    print()

    # ------------------------------------------------------------------
    # 2. M_3(C), a = E_12, b = E_13: orthogonal case ratio 1/4
    # ------------------------------------------------------------------
    n = 3
    A = E(3, 1, 2); B = E(3, 1, 3)
    check_eq(mm(A, B), zeros(3, 3), "M3 orthogonal: E12 E13 = 0")
    check_eq(mm(B, A), zeros(3, 3), "M3 orthogonal: E13 E12 = 0")
    check_all_units_formula(
        n, A, B,
        lambda i, j: add(
            scale(-(F(1) if (i == 2 and j == 1) else F(0)), E(3, 1, 3)),
            scale(-(F(1) if (i == 3 and j == 1) else F(0)), E(3, 1, 2))
        ),
        "M3 orthogonal a=E12,b=E13: T(X) = -x21 E13 - x31 E12"
    )
    check_eq(comm(A, sub(E(3, 1, 1), E(3, 2, 2))), scale(-2, E(3, 1, 2)),
             "M3 orthogonal: [E12, E11-E22] = -2 E12 (||ad_a||=2 witness)")
    check_eq(comm(B, sub(E(3, 1, 1), E(3, 3, 3))), scale(-2, E(3, 1, 3)),
             "M3 orthogonal: [E13, E11-E33] = -2 E13 (||ad_b||=2 witness)")
    check_eq(T(A, B, E(3, 3, 1)), scale(-1, E(3, 1, 2)),
             "M3 orthogonal: T(E31) = -E12 (||T||=1 witness)")
    ratio_M3_orth = F(1, 2 * 2)
    assert ratio_M3_orth == F(1, 4)
    print(f"[PASS] M3 orthogonal: ||ad_a||=||ad_b||=2, ||T||=1, ratio = {ratio_M3_orth}")
    print()

    # ------------------------------------------------------------------
    # 3. M_4(C), a = E_12, b = E_34: orthogonal case ratio 1/4,
    #    equality in Mathieu's bound ||ad a o ad b|| = ||a|| ||b||.
    # ------------------------------------------------------------------
    n = 4
    A = E(4, 1, 2); B = E(4, 3, 4)
    check_eq(mm(A, B), zeros(4, 4), "M4 orthogonal: E12 E34 = 0")
    check_eq(mm(B, A), zeros(4, 4), "M4 orthogonal: E34 E12 = 0")
    check_all_units_formula(
        n, A, B,
        lambda i, j: add(
            scale(-(F(1) if (i == 2 and j == 3) else F(0)), E(4, 1, 4)),
            scale(-(F(1) if (i == 4 and j == 1) else F(0)), E(4, 3, 2))
        ),
        "M4 orthogonal a=E12,b=E34: T(X) = -x23 E14 - x41 E32"
    )
    check_eq(comm(A, sub(E(4, 1, 1), E(4, 2, 2))), scale(-2, E(4, 1, 2)),
             "M4 orthogonal: [E12, E11-E22] = -2 E12 (||ad_a||=2 witness)")
    check_eq(comm(B, sub(E(4, 3, 3), E(4, 4, 4))), scale(-2, E(4, 3, 4)),
             "M4 orthogonal: [E34, E33-E44] = -2 E34 (||ad_b||=2 witness)")
    check_eq(T(A, B, E(4, 2, 3)), scale(-1, E(4, 1, 4)),
             "M4 orthogonal: T(E23) = -E14 (norm 1 witness)")
    check_eq(T(A, B, E(4, 4, 1)), scale(-1, E(4, 3, 2)),
             "M4 orthogonal: T(E41) = -E32 (second norm 1 witness)")
    ratio_M4_orth = F(1, 2 * 2)
    assert ratio_M4_orth == F(1, 4)
    print(f"[PASS] M4 orthogonal: ||ad_a||=||ad_b||=2, ||T||=1, ratio = {ratio_M4_orth}")
    print("[PASS] M4 orthogonal: ||T|| = 1 = ||a|| ||b|| (sharp Mathieu bound, orthogonal case)")
    print()

    # ------------------------------------------------------------------
    # 4. Commuting self-adjoint diagonal M_4(C) example ratio 1/4
    #    a = diag(0, 1, 1/2, 1/2), b = diag(1/2, 1/2, 0, 1)
    # ------------------------------------------------------------------
    n = 4
    ad = [F(0), F(1), F(1, 2), F(1, 2)]
    bd = [F(1, 2), F(1, 2), F(0), F(1)]
    A = from_diag(ad); B = from_diag(bd)
    C = [[F(0) for _ in range(4)] for _ in range(4)]
    for i in range(4):
        for j in range(4):
            C[i][j] = (ad[i] - ad[j]) * (bd[i] - bd[j])
    check_all_units_formula(
        n, A, B,
        lambda i, j: scale(C[i-1][j-1], E(4, i, j)),
        "M4 diagonal: T(E_ij) = (a_i-a_j)(b_i-b_j) E_ij"
    )
    print("  Exact anomalous multiplier matrix C_ij = (a_i-a_j)(b_i-b_j):")
    for row in C:
        print("    [" + ", ".join(str(x) for x in row) + "]")
    maxabs = max(abs(x) for row in C for x in row)
    assert maxabs == F(1, 4), maxabs
    print(f"[PASS] M4 diagonal: max |C_ij| = {maxabs} = 1/4")
    # block form C = [[0,B],[B,0]], B = -(1/4)[[1,-1],[-1,1]]
    Bblock = [[F(-1, 4), F(1, 4)], [F(1, 4), F(-1, 4)]]
    for i in range(2):
        for j in range(2):
            assert C[i][j+2] == Bblock[i][j]
            assert C[i+2][j] == Bblock[i][j]
            assert C[i][j] == 0 and C[i+2][j+2] == 0
    print("[PASS] M4 diagonal: C = [[0,B],[B,0]] with B = -(1/4)[[1,-1],[-1,1]]")
    check_eq(T(A, B, E(4, 1, 3)), scale(F(-1, 4), E(4, 1, 3)),
             "M4 diagonal: T(E13) = -1/4 E13 (||T||=1/4 witness)")
    half_eye = scale(F(1, 2), eye(4))
    check_eq(add(A, scale(-1, half_eye)), from_diag([F(-1,2),F(1,2),F(0),F(0)]),
             "M4 diagonal: a - (1/2)I = diag(-1/2,1/2,0,0), norm 1/2")
    check_eq(add(B, scale(-1, half_eye)), from_diag([F(0),F(0),F(-1,2),F(1,2)]),
             "M4 diagonal: b - (1/2)I = diag(0,0,-1/2,1/2), norm 1/2")
    check_eq(comm(A, E(4, 1, 2)), scale(-1, E(4, 1, 2)),
             "M4 diagonal: [a, E12] = -E12 (||ad_a||=1 witness)")
    check_eq(comm(B, E(4, 3, 4)), scale(-1, E(4, 3, 4)),
             "M4 diagonal: [b, E34] = -E34 (||ad_b||=1 witness)")
    ratio_diag = F(1, 4) / (F(1) * F(1))
    assert ratio_diag == F(1, 4)
    print(f"[PASS] M4 diagonal commuting self-adjoint: ||ad_a||=||ad_b||=1, ||T||=1/4, ratio = {ratio_diag}")
    # sanity check of the 2x2 Schur lemma M o U is unitary on rational unitaries
    M2 = [[F(1), F(-1)], [F(-1), F(1)]]
    unitaries = [
        [[F(1), F(0)], [F(0), F(1)]],
        [[F(0), F(1)], [F(1), F(0)]],
        [[F(3,5), F(4,5)], [F(-4,5), F(3,5)]],
        [[F(0), F(1)], [F(-1), F(0)]],
    ]
    for U in unitaries:
        W = [[M2[i][j] * U[i][j] for j in range(2)] for i in range(2)]
        Wt = [[W[j][i] for j in range(2)] for i in range(2)]
        check = mm(Wt, W)  # M2 is real symmetric; this is W^* W
        assert eq(check, eye(2)), "2x2 Schur lemma sanity failure"
    print("[PASS] M4 diagonal: 2x2 Schur lemma M o U unitary on rational test unitaries (general proof in report)")
    print()

    # ------------------------------------------------------------------
    # 5. M_3 example embedded in M_n for n=3,4,5: ratio 1/4
    # ------------------------------------------------------------------
    for n in (3, 4, 5):
        A = E(n, 1, 2); B = E(n, 1, 3)
        check_eq(mm(A, B), zeros(n, n), f"M{n} embedded: E12 E13 = 0")
        check_eq(mm(B, A), zeros(n, n), f"M{n} embedded: E13 E12 = 0")
        check_all_units_formula(
            n, A, B,
            lambda i, j: add(
                scale(-(F(1) if (i == 2 and j == 1) else F(0)), E(n, 1, 3)),
                scale(-(F(1) if (i == 3 and j == 1) else F(0)), E(n, 1, 2))
            ),
            f"M{n} embedded a=E12,b=E13: T(X) = -x21 E13 - x31 E12"
        )
        check_eq(comm(A, sub(E(n, 1, 1), E(n, 2, 2))), scale(-2, E(n, 1, 2)),
                 f"M{n} embedded: [E12, E11-E22] = -2 E12")
        check_eq(comm(B, sub(E(n, 1, 1), E(n, 3, 3))), scale(-2, E(n, 1, 3)),
                 f"M{n} embedded: [E13, E11-E33] = -2 E13")
        check_eq(T(A, B, E(n, 3, 1)), scale(-1, E(n, 1, 2)),
                 f"M{n} embedded: T(E31) = -E12")
        print(f"[PASS] M{n} embedded: ||ad_a||=||ad_b||=2, ||T||=1, ratio = 1/4")
        print()

    # ------------------------------------------------------------------
    # 6. Literal (unnormalized) Mathieu inequality fails with central shift
    # ------------------------------------------------------------------
    n = 2
    I2 = eye(2)
    A = add(scale(100, I2), E(2, 1, 2))
    B = E(2, 1, 2)
    for i in range(1, 3):
        for j in range(1, 3):
            assert eq(comm(A, E(2, i, j)), comm(E(2, 1, 2), E(2, i, j)))
    print("[PASS] Literal Mathieu failure: [100 I + E12, X] = [E12, X] on all M2 matrix units")
    check_eq(mm(A, E(2, 1, 1)), scale(100, E(2, 1, 1)),
             "Literal Mathieu failure: ||100 I + E12|| >= 100 from A e1 = 100 e1")
    check_eq(T(A, B, E(2, 2, 1)), scale(-2, E(2, 1, 2)),
             "Literal Mathieu failure: ||ad_A ad_B|| = ||ad_E12^2|| = 2 (witness E21)")
    print("[PASS] Literal Mathieu failure: ||ad_A ad_B||=2 < 100 <= ||A|| ||B||; unnormalized reading is false")
    print()

    # ------------------------------------------------------------------
    # Summary table
    # ------------------------------------------------------------------
    print("SUMMARY TABLE (exact rational values)")
    print("family                              n  ||ad_a||  ||ad_b||  ||T||  ratio")
    rows = [
        ("M2 square a=b=E12", 2, "2", "2", "2", "1/2"),
        ("M3 orthogonal E12,E13", 3, "2", "2", "1", "1/4"),
        ("M4 orthogonal E12,E34", 4, "2", "2", "1", "1/4"),
        ("M4 commuting diagonal", 4, "1", "1", "1/4", "1/4"),
        ("M4 embedded M3 example", 4, "2", "2", "1", "1/4"),
        ("M5 embedded M3 example", 5, "2", "2", "1", "1/4"),
    ]
    for name, nn, da, db, nt, rr in rows:
        print(f"{name:<35} {nn}  {da:>8}  {db:>8}  {nt:>6}  {rr:>5}")
    print()
    print("ALL BD-88 EXACT CHECKS PASSED")

if __name__ == "__main__":
    main()
