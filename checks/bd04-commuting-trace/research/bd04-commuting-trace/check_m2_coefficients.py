#!/usr/bin/env python3
"""Check the direct M_2(F_p) coefficient construction on exact spaces."""

import argparse
from collections import Counter

import numpy as np

from bd04_finite_registry import (
    FiniteField, linear_coordinate_matrix, matrix_polynomial_powers,
    monomials, build_standard_generators, build_commuting_constraints,
    rref, nullspace_from_rref,
)


def add_entry(a, b, p, sign=1):
    result = dict(a)
    for alpha, value in b.items():
        new_value = (result.get(alpha, 0) + sign * value) % p
        if new_value:
            result[alpha] = new_value
        elif alpha in result:
            del result[alpha]
    return result


def multiply_entry(a, b, p):
    result = {}
    for alpha, value in a.items():
        for beta, other in b.items():
            gamma = tuple(x + y for x, y in zip(alpha, beta))
            new_value = (result.get(gamma, 0) + value * other) % p
            if new_value:
                result[gamma] = new_value
            elif gamma in result:
                del result[gamma]
    return result


def vector_to_matrix(vector, monomial_index, monomial_count):
    matrix = [[{} for _ in range(2)] for _ in range(2)]
    for i in range(2):
        for j in range(2):
            output = 2 * i + j
            for alpha, index in monomial_index.items():
                value = int(vector[output * monomial_count + index])
                if value:
                    matrix[i][j][alpha] = value
    return matrix


def quotient_by_variable(entry, variable):
    quotient = {}
    for alpha, value in entry.items():
        assert alpha[variable] >= 1, (alpha, variable)
        beta = list(alpha)
        beta[variable] -= 1
        quotient[tuple(beta)] = value
    return quotient


def linear_entry(variable, d):
    alpha = [0] * d
    alpha[variable] = 1
    return {tuple(alpha): 1}


def construct_coefficients(vector, p, n):
    d = 4
    monomials_n = monomials(d, n)
    monomial_index = {alpha: i for i, alpha in enumerate(monomials_n)}
    T = vector_to_matrix(vector, monomial_index, len(monomials_n))
    # Variable order is X11, X12, X21, X22.
    b1 = quotient_by_variable(T[0][1], 1)
    b2 = quotient_by_variable(T[1][0], 2)
    X11 = linear_entry(0, d)
    X22 = linear_entry(3, d)
    a1 = add_entry(T[0][0], multiply_entry(b1, X11, p), p, -1)
    a2 = add_entry(T[1][1], multiply_entry(b1, X22, p), p, -1)
    h = add_entry(a1, a2, p, -1)
    return b1, b2, h


def run(p, n):
    assert p > n
    field = FiniteField(p, 1)
    d = 4
    monomials_n = monomials(d, n)
    monomial_index = {alpha: i for i, alpha in enumerate(monomials_n)}
    X = linear_coordinate_matrix(2, d, field)
    powers = matrix_polynomial_powers(X, n, field)
    standard, _ = build_standard_generators(2, n, field, powers, monomial_index)
    constraints, _ = build_commuting_constraints(2, n, field, X, monomials_n)
    R, pivots = rref(constraints, p)
    basis, _ = nullspace_from_rref(R, pivots, constraints.shape[1], p)
    SR, Spivots = rref(standard, p)
    counts = Counter()
    examples = {}
    for label, vectors in (("C", basis), ("S generators", standard)):
        for vector in vectors:
            try:
                b1, b2, h = construct_coefficients(vector, p, n)
            except AssertionError:
                counts[(label, "not_divisible")] += 1
                continue
            key = (label, "b_equal" if b1 == b2 else "b_DIFFERENT",
                   "h_zero" if not h else "h_NONZERO")
            counts[key] += 1
            examples.setdefault(key, (vector, b1, b2, h))
    print(f"M_2(F_{p}), n={n}, p-n={p-n}: dim C={len(basis)}, dim S={len(Spivots)}")
    for key, value in sorted(counts.items(), key=str):
        print(" ", key, value)
    for key, (vector, b1, b2, h) in examples.items():
        if "DIFFERENT" in key or "NONZERO" in key:
            print("Example", key, "b1 terms", len(b1), "b2 terms", len(b2), "h terms", len(h))
            print("h =", h)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--p", type=int, required=True)
    parser.add_argument("--n", type=int, required=True)
    args = parser.parse_args()
    run(args.p, args.n)


if __name__ == "__main__":
    main()
