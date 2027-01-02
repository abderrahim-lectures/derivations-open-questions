#!/usr/bin/env python3
"""Additional exact census for prime-power diagonals on small F_p-algebras.

Run from this directory: python3 finite_char_census.py
Uses only integer/modular arithmetic and deterministic exhaustive enumeration.
"""
from itertools import product
from finite_char_diagonal import (diagonal_matrix, mat_vec, rank_mod,
                                  prime_power_exponent)


class Algebra:
    def __init__(self, p, d, unit, mul, name):
        self.p, self.d, self.unit, self.mul, self.name = p, d, unit, mul, name

    def power(self, x, n):
        ans = self.unit
        for _ in range(n):
            ans = self.mul(ans, x)
        return ans


def truncated(p, d):
    # F_p[e]/(e^d), coordinates in the basis 1,e,...,e^(d-1).
    def mul(x, y):
        out = [0] * d
        for i in range(d):
            for j in range(d):
                if i + j < d:
                    out[i + j] = (out[i + j] + x[i] * y[j]) % p
        return tuple(out)
    return Algebra(p, d, (1,) + (0,) * (d - 1), mul,
                   f"F_{p}[e]/(e^{d})")


def product_algebra(p, d):
    def mul(x, y):
        return tuple(x[i] * y[i] % p for i in range(d))
    return Algebra(p, d, (1,) * d, mul, f"F_{p}^{d}")


def field4():
    # F_4=F_2[a]/(a^2+a+1), so a^2=a+1 in characteristic 2.
    def mul(x, y):
        a, b, c, d = x[0], x[1], y[0], y[1]
        return ((a*c + b*d) % 2, (a*d + b*c + b*d) % 2)
    return Algebra(2, 2, (1, 0), mul, "F_4 (a^2=a+1)")


def field9():
    # F_9=F_3[a]/(a^2+1), so a^2=2; x^2+1 has no root in F_3.
    def mul(x, y):
        a, b, c, d = x[0], x[1], y[0], y[1]
        return ((a*c + 2*b*d) % 3, (a*d + b*c) % 3)
    return Algebra(3, 2, (1, 0), mul, "F_9 (a^2=2)")


def census(A, n):
    p, d = A.p, A.d
    assert prime_power_exponent(n, p) is not None
    alphas, xs, matrix = diagonal_matrix(p, d, n)
    N = len(alphas)
    powers = [A.power(x, n) for x in xs]
    basis = [tuple(1 if i == j else 0 for i in range(d)) for j in range(d)]
    f_matrix = [[A.power(basis[j], n)[i] for j in range(d)] for i in range(d)]
    rank_f = rank_mod(f_matrix, p)
    kernel_indices = [i for i, value in enumerate(powers)
                      if all(v == 0 for v in value)]
    assert len(kernel_indices) == p ** (d - rank_f)

    factorizable = set()
    for tau in product(range(p), repeat=d):
        factorizable.add(tuple(
            sum(tau[k] * powers[row][k] for k in range(d)) % p
            for row in range(len(xs))))

    total = 0
    factorable_forms = 0
    diagonals = set()
    for coefficients in product(range(p), repeat=N):
        total += 1
        diagonal = mat_vec(matrix, coefficients, p)
        diagonals.add(diagonal)
        is_factorable = diagonal in factorizable
        # Independent check of the proved criterion ker(F_n) subset ker(P).
        kernel_criterion = all(diagonal[i] == 0 for i in kernel_indices)
        assert is_factorable == kernel_criterion
        if is_factorable:
            factorable_forms += 1

    assert len(diagonals) == p ** d
    assert len(factorizable) == p ** rank_f
    assert factorable_forms == p ** (N - d + rank_f)
    print(f"{A.name:22s} p={p} n={n} d={d} N={N:2d} "
          f"rankF={rank_f} | forms {factorable_forms}/{total} factorable; "
          f"nonfactorable={total-factorable_forms}; "
          f"diagonals {len(factorizable)}/{len(diagonals)} factorable")


def main():
    for n in (2, 4):
        census(truncated(2, 2), n)
        census(truncated(2, 3), n)
        census(product_algebra(2, 2), n)
        census(product_algebra(2, 3), n)
        census(field4(), n)
    census(truncated(3, 2), 3)
    census(truncated(3, 3), 3)
    census(product_algebra(3, 2), 3)
    census(product_algebra(3, 3), 3)
    census(field9(), 3)
    print("ALL CENSUS AND KERNEL-CRITERION CHECKS PASSED")


if __name__ == "__main__":
    main()
