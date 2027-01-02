#!/usr/bin/env python3
"""Exact checks for the BD-59 counterexamples.

All arithmetic is over a finite prime field or with Python integers.
No floating point and no randomized computations are used.
"""

from fractions import Fraction


def mat_zero(n):
    return tuple(0 for _ in range(n * n))


def mat_eij(n, p, i, j):
    v = [0] * (n * n)
    v[i * n + j] = 1 % p
    return tuple(v)


def mat_add(a, b, p):
    return tuple((x + y) % p for x, y in zip(a, b))


def mat_neg(a, p):
    return tuple((-x) % p for x in a)


def mat_sub(a, b, p):
    return tuple((x - y) % p for x, y in zip(a, b))


def mat_scale(c, a, p):
    c %= p
    return tuple((c * x) % p for x in a)


def mat_mul(a, b, n, p):
    out = [0] * (n * n)
    for i in range(n):
        for k in range(n):
            aik = a[i * n + k]
            if aik == 0:
                continue
            for j in range(n):
                out[i * n + j] = (out[i * n + j] + aik * b[k * n + j]) % p
    return tuple(out)


def mat_transpose(a, n):
    return tuple(a[j * n + i] for i in range(n) for j in range(n))


def mat_trace(a, n, p):
    return sum(a[i * n + i] for i in range(n)) % p


def bracket(a, b, n, p):
    return mat_sub(mat_mul(a, b, n, p), mat_mul(b, a, n, p), p)


def rank_mod(vectors, p, width):
    """Exact row rank over F_p."""
    rows = [list(v) for v in vectors]
    r = 0
    for col in range(width):
        pivot = None
        for i in range(r, len(rows)):
            if rows[i][col] % p:
                pivot = i
                break
        if pivot is None:
            continue
        rows[r], rows[pivot] = rows[pivot], rows[r]
        inv = pow(rows[r][col], p - 2, p)
        rows[r] = [(x * inv) % p for x in rows[r]]
        for i in range(len(rows)):
            if i != r and rows[i][col] % p:
                factor = rows[i][col] % p
                rows[i] = [(x - factor * y) % p for x, y in zip(rows[i], rows[r])]
        r += 1
        if r == len(rows):
            break
    return r


def in_span(vec, basis, p):
    width = len(vec)
    r0 = rank_mod(basis, p, width)
    r1 = rank_mod(list(basis) + [vec], p, width)
    return r1 == r0


def sl_bases(n, p):
    """Bases of skew-traceless L_0 and symmetric-traceless L_1."""
    L0 = []
    L1 = []
    for i in range(n):
        for j in range(i + 1, n):
            eij = mat_eij(n, p, i, j)
            eji = mat_eij(n, p, j, i)
            L0.append(mat_sub(eij, eji, p))
            L1.append(mat_add(eij, eji, p))
    for i in range(n - 1):
        eii = mat_eij(n, p, i, i)
        ejj = mat_eij(n, p, i + 1, i + 1)
        L1.append(mat_sub(eii, ejj, p))
    return L0, L1


def check_dual_numbers(p):
    """Literal commutative counterexample over F_p, valid in every characteristic."""
    # Algebra A = F_p[x]/(x^2), represented as coefficient pairs a + b x.
    # Multiplication: (a,b)*(c,d) = (ac, ad+bc).
    def mul_dual(u, v):
        a, b = u
        c, d = v
        return ((a * c) % p, (a * d + b * c) % p)

    # Lie bracket is identically zero because A is commutative.
    basis_L0 = [(0, 1)]  # span{x}
    basis_L1 = [(1, 0)]  # span{1}
    # Direct sum: determinant [[1,0],[0,1]] = 1.
    assert rank_mod(basis_L0 + basis_L1, p, 2) == 2
    # Every bracket vanishes, so all three grading closure conditions hold trivially.
    for u in basis_L0 + basis_L1:
        for v in basis_L0 + basis_L1:
            assert mul_dual(u, v) == mul_dual(v, u)
    # If induced with L=A, then A_0=L_0 and A_1=L_1.  But x in A_0 and 1 in A_1
    # give x*1=x, which is not in A_1=span{1}.
    x = (0, 1)
    one = (1, 0)
    prod = mul_dual(x, one)
    assert prod == x
    assert not in_span(prod, basis_L1, p)
    return True


def check_matrix_counterexample(n, p):
    """Robust counterexample A=M_n(F_p), L=sl_n(F_p), G=C_2, char F_p != 2."""
    assert p != 2 and n >= 3
    L0, L1 = sl_bases(n, p)
    dim_L = n * n - 1

    # Each component lies in the trace-zero space and has the required symmetry.
    for v in L0:
        assert mat_trace(v, n, p) == 0
        assert mat_transpose(v, n) == mat_neg(v, p)
    for v in L1:
        assert mat_trace(v, n, p) == 0
        assert mat_transpose(v, n) == v

    # Both lists are linearly independent and together exhaust the trace-zero space.
    assert rank_mod(L0, p, n * n) == len(L0) == n * (n - 1) // 2
    assert rank_mod(L1, p, n * n) == len(L1) == n * (n + 1) // 2 - 1
    assert rank_mod(L0 + L1, p, n * n) == dim_L
    # Comparison basis of sl_n: all E_ij (i != j) and E_ii - E_{i+1,i+1}.
    sl_basis = []
    for i in range(n):
        for j in range(n):
            if i != j:
                sl_basis.append(mat_eij(n, p, i, j))
    for i in range(n - 1):
        sl_basis.append(mat_sub(mat_eij(n, p, i, i),
                                mat_eij(n, p, i + 1, i + 1), p))
    assert rank_mod(sl_basis, p, n * n) == dim_L

    # Exhaustive bracket-closure check on the graded bases.
    groups = [L0, L1]
    for a_deg in (0, 1):
        for b_deg in (0, 1):
            target = groups[(a_deg + b_deg) % 2]
            for a in groups[a_deg]:
                for b in groups[b_deg]:
                    assert in_span(bracket(a, b, n, p), target, p)

    # Check that L is perfect: brackets of a basis of L span L.
    brackets_L = []
    for a in sl_basis:
        for b in sl_basis:
            brackets_L.append(bracket(a, b, n, p))
    assert rank_mod(brackets_L, p, n * n) == dim_L

    # Under any supposed inducing grading, the sign automorphism theta would send
    # every E_ij (i != j) to -E_ji.  For distinct i,j,k, multiplicativity gives
    # theta(E_ik) = theta(E_ij E_jk) = theta(E_ij) theta(E_jk), but the right side is 0.
    i, j, k = 0, 1, 2
    Eij = mat_eij(n, p, i, j)
    Ejk = mat_eij(n, p, j, k)
    Eik = mat_eij(n, p, i, k)
    assert mat_mul(Eij, Ejk, n, p) == Eik

    theta_Eij = mat_neg(mat_eij(n, p, j, i), p)
    theta_Ejk = mat_neg(mat_eij(n, p, k, j), p)
    theta_Eik = mat_neg(mat_eij(n, p, k, i), p)
    assert mat_mul(theta_Eij, theta_Ejk, n, p) == mat_zero(n)
    assert theta_Eik != mat_zero(n)
    return len(L0), len(L1), dim_L



def q_zero(n):
    return tuple(Fraction(0) for _ in range(n * n))


def q_eij(n, i, j):
    v = [Fraction(0)] * (n * n)
    v[i * n + j] = Fraction(1)
    return tuple(v)


def q_add(a, b):
    return tuple(x + y for x, y in zip(a, b))


def q_sub(a, b):
    return tuple(x - y for x, y in zip(a, b))


def q_neg(a):
    return tuple(-x for x in a)


def q_scale(c, a):
    c = Fraction(c)
    return tuple(c * x for x in a)


def q_mul(a, b, n):
    out = [Fraction(0)] * (n * n)
    for i in range(n):
        for k in range(n):
            aik = a[i * n + k]
            if aik == 0:
                continue
            for j in range(n):
                out[i * n + j] += aik * b[k * n + j]
    return tuple(out)


def q_bracket(a, b, n):
    return q_sub(q_mul(a, b, n), q_mul(b, a, n))


def q_rank(vectors, width):
    rows = [list(v) for v in vectors]
    r = 0
    for col in range(width):
        pivot = None
        for i in range(r, len(rows)):
            if rows[i][col] != 0:
                pivot = i
                break
        if pivot is None:
            continue
        rows[r], rows[pivot] = rows[pivot], rows[r]
        inv = Fraction(1, 1) / rows[r][col]
        rows[r] = [x * inv for x in rows[r]]
        for i in range(len(rows)):
            if i != r and rows[i][col] != 0:
                factor = rows[i][col]
                rows[i] = [x - factor * y for x, y in zip(rows[i], rows[r])]
        r += 1
        if r == len(rows):
            break
    return r


def q_in_span(vec, basis):
    width = len(vec)
    return q_rank(list(basis) + [vec], width) == q_rank(basis, width)


def check_rational_m3():
    """Exact Fraction check of the M_3(Q) robust counterexample."""
    n = 3
    L0 = []
    L1 = []
    for i in range(n):
        for j in range(i + 1, n):
            eij = q_eij(n, i, j)
            eji = q_eij(n, j, i)
            L0.append(q_sub(eij, eji))
            L1.append(q_add(eij, eji))
    for i in range(n - 1):
        L1.append(q_sub(q_eij(n, i, i), q_eij(n, i + 1, i + 1)))
    assert q_rank(L0, 9) == 3
    assert q_rank(L1, 9) == 5
    assert q_rank(L0 + L1, 9) == 8
    groups = [L0, L1]
    for a_deg in (0, 1):
        for b_deg in (0, 1):
            target = groups[(a_deg + b_deg) % 2]
            for a in groups[a_deg]:
                for b in groups[b_deg]:
                    assert q_in_span(q_bracket(a, b, n), target)
    # Matrix-unit E01*E02 obstruction in exact rational arithmetic.
    E01 = q_eij(n, 0, 1)
    E12 = q_eij(n, 1, 2)
    E02 = q_eij(n, 0, 2)
    E10 = q_eij(n, 1, 0)
    E21 = q_eij(n, 2, 1)
    E20 = q_eij(n, 2, 0)
    assert q_mul(E01, E12, n) == E02
    assert q_mul(q_neg(E10), q_neg(E21), n) == q_zero(n)
    assert q_neg(E20) != q_zero(n)
    return True


def check_char2_m2():
    """Characteristic-2 simple-algebra counterexample with L=[A,A]."""
    p = 2
    n = 2
    E00 = mat_eij(n, p, 0, 0)
    E11 = mat_eij(n, p, 1, 1)
    E01 = mat_eij(n, p, 0, 1)
    E10 = mat_eij(n, p, 1, 0)
    I = mat_add(E00, E11, p)
    L0 = [E10]
    L1 = [E01, I]
    assert rank_mod(L0, p, 4) == 1
    assert rank_mod(L1, p, 4) == 2
    assert rank_mod(L0 + L1, p, 4) == 3
    # L=[A,A]: span of all commutators has dimension 3.
    comms = []
    units = [E00, E01, E10, E11]
    for a in units:
        for b in units:
            comms.append(bracket(a, b, n, p))
    assert rank_mod(comms, p, 4) == 3
    groups = [L0, L1]
    for a_deg in (0, 1):
        for b_deg in (0, 1):
            target = groups[(a_deg + b_deg) % 2]
            for a in groups[a_deg]:
                for b in groups[b_deg]:
                    assert in_span(bracket(a, b, n, p), target, p)
    # The identity I lies in L_1 but not in L_0; any associative grading has I in A_0.
    assert in_span(I, L1, p)
    assert not in_span(I, L0, p)
    return 3

def main():
    print("=== BD-59 exact checks ===")
    print("\n1. Literal commutative counterexample: A=F_p[x]/(x^2), L=A, G=C_2,")
    print("   L_0=span{x}, L_1=span{1}.")
    for p in (2, 3, 5, 7, 11):
        check_dual_numbers(p)
        print(f"   p={p}: Lie grading valid; x*1=x is not in L_1; no induced grading [PASS]")

    print("\n2. Robust matrix counterexamples: A=M_n(F_p), L=sl_n(F_p)=[A,A], G=C_2,")
    print("   L_0=skew-symmetric, L_1=symmetric traceless.")
    for n in (3, 4):
        for p in (3, 5, 7, 11):
            d0, d1, d = check_matrix_counterexample(n, p)
            print(f"   n={n}, p={p}: dims L0={d0}, L1={d1}, L={d}; "
                  f"all 3 bracket closures, perfectness, and E01*E12 obstruction [PASS]")

    print("\n3. Rational certificate: A=M_3(Q), L=sl_3(Q).")
    check_rational_m3()
    print("   dims L0=3, L1=5, L=8; exact Fraction bracket closure and E01*E12 obstruction [PASS]")

    print("\n4. Characteristic-2 simple-algebra counterexample: A=M_2(F_2), L=[A,A].")
    dim_l = check_char2_m2()
    print(f"   dims L0=1, L1=2, L={dim_l}; [A,A]=L, brackets graded; I in L1 not L0 [PASS]")

    print("\nALL BD-59 CHECKS PASSED")


if __name__ == "__main__":
    main()
