#!/usr/bin/env python3
"""Deterministic exact search for 6-dimensional two-step examples over Q.

For V=Q^4 and B:Lambda^2 V->Q^2 of rank two, K=ker B has dimension four.
The decomposable vectors in K are exactly the isotropic vectors of the
Pluecker quadratic form q=af-be+cd restricted to K.  This script enumerates
B in deterministic coordinate normal forms, computes the radical of q|K,
and asks PARI's exact `qfsolve` whether the induced nondegenerate quotient
form is anisotropic.  No floating point or randomness is used.
"""
from itertools import product
import json
import sympy as sp
from cypari2 import Pari

pari = Pari()
# Wedge order: a=e12, b=e13, c=e14, d=e23, e=e24, f=e34.
# P is the polar matrix: v^T P v = 2q(v).
P = sp.Matrix([
    [0, 0, 0, 0, 0, 1],
    [0, 0, 0, 0, -1, 0],
    [0, 0, 0, 1, 0, 0],
    [0, 0, 1, 0, 0, 0],
    [0, -1, 0, 0, 0, 0],
    [1, 0, 0, 0, 0, 0],
])


def pari_matrix(matrix):
    entries = [str(matrix[i, j]) for i in range(matrix.rows)
               for j in range(matrix.cols)]
    return pari.matrix(matrix.rows, matrix.cols, entries)


def complement_basis(general, subspace):
    """Columns of `general` extending the column space of `subspace`."""
    chosen = [list(subspace[:, i]) for i in range(subspace.cols)]
    rank = sp.Matrix.hstack(*[sp.Matrix(c) for c in chosen]).rank() if chosen else 0
    result = []
    for i in range(general.cols):
        column = list(general[:, i])
        trial = chosen + [column]
        new_rank = sp.Matrix.hstack(*[sp.Matrix(c) for c in trial]).rank()
        if new_rank > rank:
            result.append(column)
            chosen = trial
            rank = new_rank
    return sp.Matrix.hstack(*[sp.Matrix(c) for c in result]) if result else sp.Matrix(
        general.rows, 0, [])


def induced_anisotropic_data(bmatrix):
    """Return exact data if q|ker B has anisotropic nondegenerate quotient."""
    b = sp.Matrix(bmatrix)
    if b.rank() != 2:
        return None
    kernel = sp.Matrix.hstack(*b.nullspace())
    if kernel.cols != 4:
        return None
    gram = kernel.T * P * kernel
    radical = sp.Matrix.hstack(*gram.nullspace()) if gram.nullspace() else sp.Matrix(4, 0, [])
    if radical.cols == 4:
        return None
    complement = complement_basis(sp.eye(4), radical)
    induced = complement.T * gram * complement
    assert induced.rank() == induced.rows
    solution = pari.qfsolve(pari_matrix(induced))
    # A scalar is PARI's exact no-solution return; a vector/matrix is a solution.
    if solution.type() == 't_INT':
        return {
            "B": [[str(x) for x in row] for row in bmatrix],
            "kernel_columns": [[str(kernel[i, j]) for i in range(6)]
                               for j in range(4)],
            "gram": [[str(gram[i, j]) for j in range(4)] for i in range(4)],
            "radical_columns": [[str(radical[i, j]) for i in range(4)]
                                for j in range(radical.cols)],
            "complement_columns": [[str(complement[i, j]) for i in range(4)]
                                   for j in range(complement.cols)],
            "induced_gram": [[str(induced[i, j]) for j in range(induced.cols)]
                             for i in range(induced.rows)],
            "pari_qfsolve": str(solution),
        }
    return None


def search():
    tested = 0
    rank_two = 0
    # B1 is a coordinate functional.  B2 has small integer coefficients.
    # This deterministic family includes every pair after a GL(2) change only
    # in special cases; no completeness of the search is claimed.
    values = range(-2, 3)
    for pivot in range(6):
        for coefficients in product(values, repeat=6):
            if all(x == 0 for x in coefficients):
                continue
            row1 = [0] * 6
            row1[pivot] = 1
            row2 = list(coefficients)
            bmatrix = [row1, row2]
            tested += 1
            if sp.Matrix(bmatrix).rank() != 2:
                continue
            rank_two += 1
            data = induced_anisotropic_data(bmatrix)
            if data is not None:
                data.update({"tested": tested, "rank_two_tested": rank_two,
                             "pivot": pivot, "coefficients": coefficients})
                return data
            if tested % 1000 == 0:
                print("tested", tested, "rank_two", rank_two, flush=True)
    return {"tested": tested, "rank_two_tested": rank_two, "candidate": None}


if __name__ == "__main__":
    result = search()
    print(json.dumps(result, indent=2))
    with open("v4w2-q-search-result.json", "w") as handle:
        json.dump(result, handle, indent=2)
