#!/usr/bin/env python3
"""Exact certificates for BD-65's prime-PI family Q_{D,I}.

No floating point and no randomness are used.  Matrix arithmetic is done in
DomainMatrix over GF(p)[x] or a multivariate polynomial ring over GF(p).

The script checks the explicit nilpotent certificate q = x J_n, the
noncommutativity certificate, and a generic augmentation/product identity.
It does not replace the proofs of primeness, the center computation, or the
strong-degree operator obstruction in bd65-prime-pi.md.
"""

from itertools import product
import sympy as sp
from sympy.polys.matrices import DomainMatrix


def matrix(rows, ring):
    n = len(rows)
    assert n and all(len(row) == n for row in rows)
    return DomainMatrix(rows, (n, n), ring)


def zero(n, ring):
    return matrix([[ring.zero for _ in range(n)] for _ in range(n)], ring)


def eye(n, ring):
    return matrix(
        [[ring.one if i == j else ring.zero for j in range(n)] for i in range(n)],
        ring,
    )


def entry(r, c, n, ring, value=None):
    return matrix(
        [
            [value if (i, j) == (r, c) else ring.zero for j in range(n)]
            for i in range(n)
        ],
        ring,
    )


def power(a, k):
    result = eye(a.shape[0], a.domain)
    for _ in range(k):
        result = result * a
    return result


def nonzero(a):
    return any(entry != a.domain.zero for row in a.to_list() for entry in row)


def same(a, b):
    return a.to_list() == b.to_list()


def check_jordan_and_commutator(p, n):
    ring = sp.GF(p).poly_ring("x")
    x = ring.gens[0]
    ident = eye(n, ring)

    # J_n has ones on the superdiagonal; q=xJ_n lies in x M_n(GF(p)[x]).
    jordan = matrix(
        [
            [ring.one if j == i + 1 else ring.zero for j in range(n)]
            for i in range(n)
        ],
        ring,
    )
    q = x * jordan

    assert all(
        entry.evaluate(x, ring.zero) == ring.zero
        for row in q.to_list()
        for entry in row
    ), "q is not in x M_n(D)"
    assert not nonzero(power(q, n)), "q^n is not zero"
    assert nonzero(power(q, n - 1)), "q^(n-1) is zero"

    # charpoly returns descending coefficients; this certifies chi_q(T)=T^n.
    coeffs = q.charpoly()
    assert coeffs == [ring.one] + [ring.zero] * n, coeffs

    # A direct noncommutativity certificate inside Q_{D,(x)}.
    a = x * entry(0, 1, n, ring, ring.one)
    b = x * entry(1, 0, n, ring, ring.one)
    commutator = a * b - b * a
    expected = x**2 * (entry(0, 0, n, ring, ring.one) - entry(1, 1, n, ring, ring.one))
    assert nonzero(commutator)
    assert same(commutator, expected)

    # The identity matrix is not in x M_n(D), so the augmentation is proper.
    assert any(
        entry.evaluate(x, ring.zero) != ring.zero
        for row in ident.to_list()
        for entry in row
    )
    return "q^n=0, q^(n-1)!=0, chi_q=T^%d, commutator nonzero" % n


def check_generic_augmentation(p, n):
    """Prove the augmentation identity with generic polynomial entries.

    Here D=GF(p)[x,d,e,a_ij,b_ij], I=(x), and the two generic elements are
    dI+xA and eI+xB.  Specialization gives every element of this Q_{D,I}.
    Evaluation at x=0 has commutative image GF(p)[d,e,a_ij,b_ij].
    """
    names = ["x", "d", "e"]
    names += [f"a{i}{j}" for i in range(n) for j in range(n)]
    names += [f"b{i}{j}" for i in range(n) for j in range(n)]
    ring = sp.GF(p).poly_ring(*names)
    g = dict(zip(names, ring.gens))
    x, d, e = g["x"], g["d"], g["e"]
    ident = eye(n, ring)

    a = matrix([[g[f"a{i}{j}"] for j in range(n)] for i in range(n)], ring)
    b = matrix([[g[f"b{i}{j}"] for j in range(n)] for i in range(n)], ring)
    q = d * ident + x * a
    r = e * ident + x * b

    # Closure formula used in the report.
    expected_product = d * e * ident + x * (d * b + e * a + x * a * b)
    assert same(q * r, expected_product)

    def evaluate_x(mat):
        # PolyElement.evaluate removes x from the parent ring.  Convert back
        # so that equality is tested in one and the same polynomial ring.
        return matrix(
            [
                [ring.convert(entry.evaluate(x, ring.zero)) for entry in row]
                for row in mat.to_list()
            ],
            ring,
        )

    eq = evaluate_x(q)
    er = evaluate_x(r)
    assert same(eq, d * ident)
    assert same(er, e * ident)
    assert same(evaluate_x(q * r), eq * er)
    assert same(evaluate_x(q * r), d * e * ident)
    return "generic closure and augmentation multiplicativity verified"


def main():
    matrix_cases = list(product((2, 3, 5), (2, 3, 4)))
    for p, n in matrix_cases:
        message = check_jordan_and_commutator(p, n)
        print(f"GF({p})[x], n={n}: {message}")

    for p, n in product((2, 3, 5), (2, 3)):
        message = check_generic_augmentation(p, n)
        print(f"generic GF({p}) case, n={n}: {message}")

    print(f"ALL {len(matrix_cases) + 6} EXACT CHECKS PASSED")
    print("Scope: matrix/augmentation certificates only; see report for the full proofs.")


if __name__ == "__main__":
    main()
