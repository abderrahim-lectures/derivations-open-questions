#!/usr/bin/env python3
"""Exact finite checks for BD-65 subset computations.

All arithmetic is over F_2 (bitmasks) or F_p (explicit modular Gaussian
elimination).  There is no floating point and no randomness.  The strong-degree
routines are the evaluation-map implementation copied from the project's BD-06
work; this file independently checks the subset theorems proved in report.md.
"""
from itertools import product
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parent))
from strong_degree import (
    AlgF2, GenericAlg, algebra_from_mult_table_f2, commutator_subspace_f2,
    direct_product_f2, enumerate_subspace_f2, ops_f2, ops_generic,
    rref_fp, strong_degree_f2, strong_degree_generic,
)


def hist(values):
    out = {}
    for value in values:
        out[value] = out.get(value, 0) + 1
    return dict(sorted(out.items()))


def ceil_div(a, b):
    return (a + b - 1) // b


# ---------- construction of matrix and triangular algebras ----------

def algebra_from_matrices_generic(p, mats):
    """Coordinates with the identity as basis vector 0."""
    n = len(mats[0])
    d = len(mats)
    eye = tuple(1 if i == j else 0 for i in range(n) for j in range(n))
    flat = [tuple(x for row in m for x in row) for m in mats]
    assert flat[0] == eye
    lookup = {}
    for coeff in product(range(p), repeat=d):
        vec = [0] * (n * n)
        for k, c in enumerate(coeff):
            if c:
                for r in range(n * n):
                    vec[r] = (vec[r] + c * flat[k][r]) % p
        lookup[tuple(vec)] = coeff
    assert len(lookup) == p ** d, "matrix basis is not independent"

    def mul_mat(a, b):
        return tuple(sum(a[i * n + k] * b[k * n + j] for k in range(n)) % p
                     for i in range(n) for j in range(n))

    table = [[None] * d for _ in range(d)]
    for i in range(d):
        for j in range(d):
            table[i][j] = lookup[mul_mat(flat[i], flat[j])]
    return GenericAlg(p, table, 0)


def matrix_algebra_generic(p, n):
    mats = [[[1 if i == j else 0 for j in range(n)] for i in range(n)]]
    for i in range(n):
        for j in range(n):
            if (i, j) == (0, 0):
                continue
            mats.append([[1 if (r, s) == (i, j) else 0 for s in range(n)]
                         for r in range(n)])
    return algebra_from_matrices_generic(p, mats)


def upper_triangular_generic(p, n):
    mats = [[[1 if i == j else 0 for j in range(n)] for i in range(n)]]
    for i in range(n):
        for j in range(i, n):
            if (i, j) == (0, 0):
                continue
            mats.append([[1 if (r, s) == (i, j) else 0 for s in range(n)]
                         for r in range(n)])
    return algebra_from_matrices_generic(p, mats)


def as_f2(A):
    return algebra_from_mult_table_f2(A.table)


def split_square_zero_f2(A):
    """A ltimes A, with the second summand square-zero."""
    d = A.d
    dim = 2 * d
    mult = [[0] * dim for _ in range(dim)]
    for i in range(dim):
        for j in range(dim):
            if i < d and j < d:
                mult[i][j] = A.mult[i][j]
            elif i < d and j >= d:
                mult[i][j] = A.mult[i][j - d] << d
            elif i >= d and j < d:
                mult[i][j] = A.mult[i - d][j] << d
            else:
                mult[i][j] = 0
    return AlgF2(dim, mult, 0)


# ---------- F_2 exact subset tests ----------

def rank_f2(vectors):
    piv = {}
    for v in vectors:
        while v:
            b = v.bit_length() - 1
            if b in piv:
                v ^= piv[b]
            else:
                piv[b] = v
                break
    return len(piv)


def ideal_full_f2(A, t):
    basis = A.basis()
    vectors = [A.mul(A.mul(a, t), b) for a in basis for b in basis]
    return rank_f2(vectors) == A.d


def is_unit_f2(A, t):
    return rank_f2([A.mul(t, b) for b in A.basis()]) == A.d


def is_nilpotent_f2(A, t):
    cur = t
    for _ in range(A.d + 1):
        if cur == 0:
            return True
        cur = A.mul(cur, t)
    return False


def pow_f2(A, t, m):
    out = A.one
    for _ in range(m):
        out = A.mul(out, t)
    return out


def commutator_elements_f2(A):
    return enumerate_subspace_f2(commutator_subspace_f2(A))


def center_elements_f2(A):
    basis = A.basis()
    return [t for t in range(1 << A.d)
            if all(A.mul(t, b) == A.mul(b, t) for b in basis)]


def check_f2(name, A, expected):
    print(f"\n{name}: dimension {A.d}, {1 << A.d} elements")
    ops = ops_f2(A)
    elements = list(range(1 << A.d))
    sd = {t: strong_degree_f2(A, t, ops) for t in elements}
    full = {t: ideal_full_f2(A, t) for t in elements}
    units = [t for t in elements if is_unit_f2(A, t)]
    nils = [t for t in elements if is_nilpotent_f2(A, t)]
    idems = [t for t in elements if A.mul(t, t) == t]
    square_zero = [t for t in elements if A.mul(t, t) == 0]
    comms = commutator_elements_f2(A)
    center = center_elements_f2(A)

    for t in elements:
        if not full[t]:
            assert sd[t] == 1, (name, "proper generated ideal", t, sd[t])
        if A.mul(t, t) == t:
            predicted = 2 if full[t] and full[A.one ^ t] else 1
            assert sd[t] == predicted, (name, "idempotent", t, sd[t], predicted)
        if A.mul(t, t) == 0:
            predicted = 2 if full[t] else 1
            assert sd[t] == predicted, (name, "square zero", t, sd[t], predicted)
        for m in (2, 3):
            sdpower = strong_degree_f2(A, pow_f2(A, t, m), ops)
            assert ceil_div(sd[t], m) <= sdpower <= sd[t], (
                name, "power bounds", t, m, sd[t], sdpower)
    assert all(sd[t] == 1 for t in center)

    groups = {
        "all": elements, "units": units, "nilpotents": nils,
        "idempotents": idems, "commutators": comms, "center": center,
    }
    for key, values in groups.items():
        h = hist(sd[t] for t in values)
        print(f"  {key:11s} count={len(values):5d} histogram={h}")
        if key in expected:
            assert max(h) == expected[key], (name, key, h, expected[key])
    print(f"  proper-generated-ideal exceptions=0; idempotent criterion exceptions=0; "
          f"square-zero criterion exceptions=0 ({len(square_zero)} elements); power-bound exceptions=0")
    return sd


# ---------- F_p exact subset tests ----------

def elements_generic(A):
    return list(product(range(A.p), repeat=A.d))


def zero_generic(A):
    return (0,) * A.d


def add_generic(A, a, b):
    return tuple((x + y) % A.p for x, y in zip(a, b))


def neg_generic(A, a):
    return tuple((-x) % A.p for x in a)


def pow_generic(A, t, m):
    out = A.one
    for _ in range(m):
        out = A.mul(out, t)
    return out


def ideal_full_generic(A, t):
    basis = A.basis()
    vectors = [A.mul(A.mul(a, t), b) for a in basis for b in basis]
    return len(rref_fp(vectors, A.p)) == A.d


def is_unit_generic(A, t):
    return len(rref_fp([A.mul(t, b) for b in A.basis()], A.p)) == A.d


def is_nilpotent_generic(A, t):
    cur = t
    for _ in range(A.d + 1):
        if not any(cur):
            return True
        cur = A.mul(cur, t)
    return False


def subspace_basis_generic(vectors, p):
    return [v for _, v in rref_fp(vectors, p)]


def enumerate_subspace_generic(basis, p, dimension=None):
    if not basis:
        assert dimension is not None
        return [tuple(0 for _ in range(dimension))]
    out = []
    for coeff in product(range(p), repeat=len(basis)):
        v = [0] * len(basis[0])
        for c, b in zip(coeff, basis):
            for i in range(len(v)):
                v[i] = (v[i] + c * b[i]) % p
        out.append(tuple(v))
    return out


def commutator_elements_generic(A):
    basis = A.basis()
    vectors = []
    for a in basis:
        for b in basis:
            ab = A.mul(a, b)
            ba = A.mul(b, a)
            vectors.append([(x - y) % A.p for x, y in zip(ab, ba)])
    cb = subspace_basis_generic(vectors, A.p)
    return enumerate_subspace_generic(cb, A.p, A.d)


def center_elements_generic(A, elements):
    basis = A.basis()
    return [t for t in elements if all(A.mul(t, b) == A.mul(b, t) for b in basis)]


def check_generic(name, A, expected):
    print(f"\n{name}: dimension {A.d}, {A.p ** A.d} elements over F_{A.p}")
    ops = ops_generic(A)
    elements = elements_generic(A)
    sd = {t: strong_degree_generic(A, t, ops) for t in elements}
    full = {t: ideal_full_generic(A, t) for t in elements}
    units = [t for t in elements if is_unit_generic(A, t)]
    nils = [t for t in elements if is_nilpotent_generic(A, t)]
    idems = [t for t in elements if A.mul(t, t) == t]
    square_zero = [t for t in elements if not any(A.mul(t, t))]
    comms = commutator_elements_generic(A)
    center = center_elements_generic(A, elements)
    one_minus = lambda t: add_generic(A, A.one, neg_generic(A, t))

    for t in elements:
        if not full[t]:
            assert sd[t] == 1, (name, "proper generated ideal", t, sd[t])
        if A.mul(t, t) == t:
            predicted = 2 if full[t] and full[one_minus(t)] else 1
            assert sd[t] == predicted, (name, "idempotent", t, sd[t], predicted)
        if not any(A.mul(t, t)):
            predicted = 2 if full[t] else 1
            assert sd[t] == predicted, (name, "square zero", t, sd[t], predicted)
        for m in (2, 3):
            sdpower = strong_degree_generic(A, pow_generic(A, t, m), ops)
            assert ceil_div(sd[t], m) <= sdpower <= sd[t], (
                name, "power bounds", t, m, sd[t], sdpower)
    assert all(sd[t] == 1 for t in center)

    groups = {
        "all": elements, "units": units, "nilpotents": nils,
        "idempotents": idems, "commutators": comms, "center": center,
    }
    for key, values in groups.items():
        h = hist(sd[t] for t in values)
        print(f"  {key:11s} count={len(values):5d} histogram={h}")
        if key in expected:
            assert max(h) == expected[key], (name, key, h, expected[key])
    print(f"  proper-generated-ideal exceptions=0; idempotent criterion exceptions=0; "
          f"square-zero criterion exceptions=0 ({len(square_zero)} elements); power-bound exceptions=0")
    return sd


def main():
    F2 = AlgF2(1, [[1]], 0)
    M2F2 = as_f2(matrix_algebra_generic(2, 2))
    M3F2 = as_f2(matrix_algebra_generic(2, 3))
    T3F2 = as_f2(upper_triangular_generic(2, 3))
    P1 = direct_product_f2(M2F2, F2)
    P2 = direct_product_f2(M2F2, M2F2)
    E2 = split_square_zero_f2(M2F2)

    check_f2("F_2", F2, {"all": 1, "units": 1, "nilpotents": 1,
                         "idempotents": 1, "commutators": 1, "center": 1})
    check_f2("M_2(F_2)", M2F2, {"all": 2, "units": 2, "nilpotents": 2,
                                "idempotents": 2, "commutators": 2, "center": 1})
    check_f2("M_3(F_2)", M3F2, {"all": 3, "units": 3, "nilpotents": 3,
                                "idempotents": 2, "commutators": 3, "center": 1})
    check_f2("T_3(F_2)", T3F2, {"all": 1, "units": 1, "nilpotents": 1,
                                "idempotents": 1, "commutators": 1, "center": 1})
    check_f2("M_2(F_2) x F_2", P1, {"all": 1, "units": 1, "nilpotents": 1,
                                    "idempotents": 1, "commutators": 1, "center": 1})
    check_f2("M_2(F_2) x M_2(F_2)", P2, {"all": 2, "units": 2, "nilpotents": 2,
                                         "idempotents": 2, "commutators": 2, "center": 1})
    check_f2("M_2(F_2) ltimes M_2(F_2)", E2, {"all": 2, "units": 2, "nilpotents": 2,
                                              "idempotents": 2, "commutators": 2, "center": 1})

    for p in (3, 5):
        F = matrix_algebra_generic(p, 1)
        M2 = matrix_algebra_generic(p, 2)
        check_generic(f"F_{p}", F, {"all": 1, "units": 1, "nilpotents": 1,
                                    "idempotents": 1, "commutators": 1, "center": 1})
        check_generic(f"M_2(F_{p})", M2, {"all": 2, "units": 2, "nilpotents": 2,
                                          "idempotents": 2, "commutators": 2, "center": 1})
    T3F3 = upper_triangular_generic(3, 3)
    check_generic("T_3(F_3)", T3F3, {"all": 1, "units": 1, "nilpotents": 1,
                                     "idempotents": 1, "commutators": 1, "center": 1})
    print("\nALL BD-65 EXACT SUBSET CHECKS PASSED")


if __name__ == "__main__":
    main()
