#!/usr/bin/env python3
"""Exact checks for the arithmetic strong-degree examples.

All arithmetic is exact over prime fields F_p or over Z.  No floating point
and no randomization are used.
"""
from collections import Counter
from itertools import product


def mat_mul(A, B, p):
    n = len(A)
    m = len(B[0])
    k = len(B)
    C = [[0] * m for _ in range(n)]
    for i in range(n):
        for t in range(k):
            a = A[i][t] % p
            if a:
                Bt = B[t]
                Ci = C[i]
                for j in range(m):
                    Ci[j] = (Ci[j] + a * Bt[j]) % p
    return C


def mat_scale(A, c, p):
    return [[(c * x) % p for x in row] for row in A]


def identity(n, p):
    return [[(1 if i == j else 0) % p for j in range(n)] for i in range(n)]


def flatten(A):
    return [x for row in A for x in row]


def rank_mod(rows, p):
    """Exact rank of a list of vectors over F_p (p prime)."""
    if not rows:
        return 0
    M = [[x % p for x in row] for row in rows]
    nr = len(M)
    nc = len(M[0])
    r = 0
    for c in range(nc):
        piv = None
        for i in range(r, nr):
            if M[i][c] % p:
                piv = i
                break
        if piv is None:
            continue
        M[r], M[piv] = M[piv], M[r]
        inv = pow(M[r][c], p - 2, p)
        M[r] = [(x * inv) % p for x in M[r]]
        for i in range(r + 1, nr):
            f = M[i][c] % p
            if f:
                M[i] = [(M[i][j] - f * M[r][j]) % p for j in range(nc)]
        r += 1
        if r == nr:
            break
    return r


def minimal_polynomial_degree(A, p):
    """Degree over F_p of the monic minimal polynomial of square matrix A."""
    n = len(A)
    I = identity(n, p)
    powers = []
    cur = I
    for d in range(0, n + 1):
        powers.append(flatten(cur))
        if rank_mod(powers, p) < d + 1:
            return d
        cur = mat_mul(cur, A, p)
    raise AssertionError("Cayley-Hamilton bound was not detected")


def jordan_block_nilpotent(n, p):
    J = [[0] * n for _ in range(n)]
    for i in range(n - 1):
        J[i + 1][i] = 1 % p
    return J


def check_jordan_blocks():
    primes = [2, 3, 5, 7]
    print("Jordan blocks J_n over prime fields")
    for n in range(2, 5):
        vals = []
        for q in primes:
            d = minimal_polynomial_degree(jordan_block_nilpotent(n, q), q)
            assert d == n, (n, q, d)
            vals.append((q, d))
        print(f"  n={n}: min-poly degrees over F_2,F_3,F_5,F_7 = {vals}")

    print("Scalar multiples p0*J_n in finite simple quotients M_n(F_q)")
    for p0 in [2, 3, 5]:
        for n in [2, 3]:
            vals = []
            for q in primes:
                J = jordan_block_nilpotent(n, q)
                A = mat_scale(J, p0 % q, q)
                d = minimal_polynomial_degree(A, q)
                expected = 1 if q == p0 else n
                assert d == expected, (p0, n, q, d, expected)
                vals.append((q, d))
            print(f"  p0={p0}, n={n}: degrees over F_2,F_3,F_5,F_7 = {vals} (q=p0 gives zero matrix)")


def check_m2_histograms():
    print("Minimal-polynomial degree histograms for all of M_2(F_q)")
    for q in [2, 3, 5]:
        hist = Counter()
        for a, b, c, d in product(range(q), repeat=4):
            A = [[a, b], [c, d]]
            hist[minimal_polynomial_degree(A, q)] += 1
        assert hist[1] == q and hist[2] == q ** 4 - q
        print(f"  F_{q}: {dict(sorted(hist.items()))}")


def check_multiplication_algebra_dimension():
    print("Dimension of M(M_2(F_q)) as an F_q-vector space of maps")
    for q in [2, 3]:
        n = 2
        elems = []
        for a, b, c, d in product(range(q), repeat=4):
            elems.append([[a, b], [c, d]])
        basis_mats = []
        for i in range(n):
            for j in range(n):
                E = [[0] * n for _ in range(n)]
                E[i][j] = 1 % q
                basis_mats.append(E)
        vectors = []
        for a in elems:
            for b in elems:
                # Map X -> a X b, represented on the n^2-dimensional basis.
                cols = []
                for X in basis_mats:
                    Y = mat_mul(mat_mul(a, X, q), b, q)
                    cols.extend(flatten(Y))
                vectors.append(cols)
        rk = rank_mod(vectors, q)
        assert rk == n ** 4, (q, rk)
        print(f"  F_{q}: rank = {rk} = 2^4 = n^4")


def check_quaternion_order():
    print("Lipschitz quaternion order reductions")
    # Basis 0=1, 1=i, 2=j, 3=k=ij.  Each table entry is (index, sign).
    # sign is an integer +/-1.
    def mul(a, b):
        if a == 0:
            return (b, 1)
        if b == 0:
            return (a, 1)
        table = {
            (1, 1): (0, -1),
            (2, 2): (0, -1),
            (3, 3): (0, -1),
            (1, 2): (3, 1),
            (2, 1): (3, -1),
            (2, 3): (1, 1),
            (3, 2): (1, -1),
            (3, 1): (2, 1),
            (1, 3): (2, -1),
        }
        return table[(a, b)]

    # Check associativity on basis triples, extending bilinearly.
    for a, b, c in product(range(4), repeat=3):
        ab, s1 = mul(a, b)
        bc, s2 = mul(b, c)
        left, sl = mul(ab, c)
        right, sr = mul(a, bc)
        assert left == right and s1 * sl == s2 * sr, (a, b, c)

    # The unital homomorphism Lambda -> F_2 sends 1,i,j,k all to 1.
    for a, b in product(range(4), repeat=2):
        idx, sign = mul(a, b)
        lhs = sign % 2
        rhs = (1 * 1) % 2
        assert lhs == rhs

    # i is not rational and satisfies i^2 + 1 = 0, hence deg_Q(i)=2.
    idx, sign = mul(1, 1)
    assert idx == 0 and sign == -1
    print("  multiplication table associative on 4^3 basis triples: yes")
    print("  map Lambda -> F_2 (1,i,j,k -> 1) respects all 16 basis products: yes")
    print("  i satisfies i^2+1=0 and i is not in Q*1: deg_Q(i)=2")


def main():
    check_jordan_blocks()
    check_m2_histograms()
    check_multiplication_algebra_dimension()
    check_quaternion_order()
    print("ALL EXACT ARITHMETIC CHECKS PASSED")


if __name__ == "__main__":
    main()
