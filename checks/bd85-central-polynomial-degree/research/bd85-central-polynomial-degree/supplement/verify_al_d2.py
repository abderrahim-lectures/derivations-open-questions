#!/usr/bin/env python3
"""Exact matrix-unit certificate for multilinear AL uniqueness for M_2, degree 4."""
from fractions import Fraction
from itertools import permutations, product
import numpy as np

WORDS = list(permutations(range(4)))
INDEX = {word: i for i, word in enumerate(WORDS)}


def sign(word):
    inversions = sum(word[i] > word[j] for i in range(4) for j in range(i + 1, 4))
    return -1 if inversions % 2 else 1


def rank(rows, p=None):
    basis = {}
    for row in rows:
        if p is None:
            v = {col: Fraction(value) for col, value in row.items() if value}
        else:
            v = {col: value % p for col, value in row.items() if value % p}
        while v:
            pivot = min(v)
            if pivot not in basis:
                scale = v[pivot] if p is None else pow(v[pivot], -1, p)
                if p is None:
                    v = {col: value / scale for col, value in v.items()}
                elif scale != 1:
                    v = {col: (value * scale) % p for col, value in v.items()}
                basis[pivot] = v
                break
            factor = v[pivot]
            for col, value in basis[pivot].items():
                if p is None:
                    updated = v.get(col, Fraction(0)) - factor * value
                else:
                    updated = (v.get(col, 0) - factor * value) % p
                if updated:
                    v[col] = updated
                elif col in v:
                    del v[col]
    return len(basis)


def main():
    units = []
    for i, j in product(range(2), repeat=2):
        E = np.zeros((2, 2), dtype=np.int64)
        E[i, j] = 1
        units.append(E)
    rows = []
    for tuple_indices in product(range(4), repeat=4):
        values = []
        for word in WORDS:
            value = np.eye(2, dtype=np.int64)
            for variable in word:
                value = value @ units[tuple_indices[variable]]
            values.append(value)
        for i, j in product(range(2), repeat=2):
            rows.append({col: int(values[col][i, j]) for col in range(24) if values[col][i, j]})
    standard = {col: sign(word) for word, col in INDEX.items()}
    for row in rows:
        assert sum(coefficient * standard[col] for col, coefficient in row.items()) == 0
    print("s_4 vanishes on all 256 matrix-unit tuples (1024 entry constraints)")
    ranks = [rank(rows)] + [rank(rows, p) for p in (2, 3, 5, 7)]
    print("ranks over Q,F2,F3,F5,F7:", ranks)
    assert ranks == [23, 23, 23, 23, 23]
    print("nullity is 1 in each case; the nonzero standard polynomial spans the PI space")
    print("ALL M2 MULTILINEAR DEGREE-4 AL UNIQUENESS CHECKS PASSED")


if __name__ == "__main__":
    main()
