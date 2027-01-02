#!/usr/bin/env python3
"""Audit degree-7 consequences of s_6 and the polarized counterexample.

The valid generators permute six items, five single variables and one ordered
pair.  The invalid generators in research/bd14/part5/verify_id47.py instead
append the pair after an s_5 sum; an explicit nonzero evaluation is printed.
"""
from itertools import permutations, product
from pathlib import Path
import numpy as np

HERE = Path(__file__).resolve().parent
PERMS = list(permutations(range(7)))
INDEX = {word: i for i, word in enumerate(PERMS)}


def sign(perm):
    inversions = sum(perm[i] > perm[j] for i in range(7) for j in range(i + 1, 7))
    return -1 if inversions % 2 else 1


def sign6(perm):
    inversions = sum(perm[i] > perm[j] for i in range(6) for j in range(i + 1, 6))
    return -1 if inversions % 2 else 1


def sign5(perm):
    inversions = sum(perm[i] > perm[j] for i in range(5) for j in range(i + 1, 5))
    return -1 if inversions % 2 else 1


def build_valid():
    polys = []
    for miss in range(7):
        variables = [x for x in range(7) if x != miss]
        for side in (0, 1):
            row = {}
            for perm in permutations(range(6)):
                if side == 0:
                    word = (miss,) + tuple(variables[perm[t]] for t in range(6))
                else:
                    word = tuple(variables[perm[t]] for t in range(6)) + (miss,)
                row[INDEX[word]] = sign6(perm)
            polys.append(row)
    for a, b in product(range(7), repeat=2):
        if a == b:
            continue
        variables = [x for x in range(7) if x not in (a, b)]
        arguments = [(v,) for v in variables] + [(a, b)]
        row = {}
        for perm in permutations(range(6)):
            word = tuple(x for t in perm for x in arguments[t])
            row[INDEX[word]] = sign6(perm)
        polys.append(row)
    assert len(polys) == 56
    assert all(len(row) == 720 for row in polys)
    return polys


def build_invalid():
    """Reproduce the incorrect generators in verify_id47.py."""
    polys = []
    for miss in range(7):
        variables = [x for x in range(7) if x != miss]
        for side in (0, 1):
            row = {}
            for perm in permutations(range(6)):
                word = ((miss,) + tuple(variables[perm[t]] for t in range(6))) if side == 0 else (tuple(variables[perm[t]] for t in range(6)) + (miss,))
                row[INDEX[word]] = sign6(perm)
            polys.append(row)
    for a, b in product(range(7), repeat=2):
        if a == b:
            continue
        variables = [x for x in range(7) if x not in (a, b)]
        row = {}
        for perm in permutations(range(5)):
            word = tuple(variables[perm[t]] for t in range(5)) + (a, b)
            row[INDEX[word]] = sign5(perm)
        polys.append(row)
    return polys


def rank_mod(rows, p):
    basis = {}
    for row in rows:
        v = {col: value % p for col, value in row.items() if value % p}
        while v:
            pivot = min(v)
            if pivot not in basis:
                inverse = pow(v[pivot], -1, p)
                if inverse != 1:
                    v = {col: (value * inverse) % p for col, value in v.items()}
                basis[pivot] = v
                break
            factor = v[pivot]
            for col, value in basis[pivot].items():
                updated = (v.get(col, 0) - factor * value) % p
                if updated:
                    v[col] = updated
                elif col in v:
                    del v[col]
    return len(basis)


def rank_gf2_bits(rows):
    basis = {}
    for row in rows:
        value = sum((coefficient & 1) << col for col, coefficient in row.items())
        while value:
            pivot = value.bit_length() - 1
            if pivot in basis:
                value ^= basis[pivot]
            else:
                basis[pivot] = value
                break
    return len(basis)


def read_saved_valid():
    rows = [{} for _ in range(56)]
    for line in (HERE / "valid_s6_consequences_degree7.tsv").read_text().splitlines():
        if not line or line.startswith("#"):
            continue
        ri, col, coefficient = map(int, line.split())
        rows[ri][col] = coefficient
    return rows


def read_words():
    words = []
    for line in (HERE / "gf2_d3_n2_degree7_witness.txt").read_text().splitlines():
        line = line.strip()
        if line and not line.startswith("#") and set(line) <= {"0", "1"}:
            words.append(tuple(map(int, line)))
    return words


def polarize_top(words):
    candidate = {}
    for word in words:
        if len(word) != 7:
            continue
        assert (word.count(0), word.count(1)) == (4, 3)
        for xp in permutations(range(4)):
            for yp in permutations(range(4, 7)):
                xi = yi = 0
                polarized = []
                for variable in word:
                    if variable == 0:
                        polarized.append(xp[xi])
                        xi += 1
                    else:
                        polarized.append(yp[yi])
                        yi += 1
                polarized = tuple(polarized)
                candidate[polarized] = candidate.get(polarized, 0) ^ 1
    return {word: coefficient for word, coefficient in candidate.items() if coefficient}


def read_saved_candidate():
    candidate = {}
    for line in (HERE / "top_polarization_degree7.tsv").read_text().splitlines():
        line = line.strip()
        if not line or line.startswith("#"):
            continue
        word = tuple(map(int, line))
        candidate[word] = candidate.get(word, 0) ^ 1
    return candidate


def evaluate_invalid_row(row):
    matrices = [np.eye(3, dtype=np.int64), np.eye(3, dtype=np.int64)]
    for i, j in ((0, 0), (0, 1), (1, 1), (1, 2), (2, 2)):
        E = np.zeros((3, 3), dtype=np.int64)
        E[i, j] = 1
        matrices.append(E)
    value = np.zeros((3, 3), dtype=np.int64)
    for col, coefficient in row.items():
        term = np.eye(3, dtype=np.int64)
        for variable in PERMS[col]:
            term = term @ matrices[variable]
        value += coefficient * term
    return value % 2


def main():
    valid = build_valid()
    invalid = build_invalid()
    assert read_saved_valid() == valid
    candidate_words = polarize_top(read_words())
    assert candidate_words == read_saved_candidate()
    assert len(candidate_words) == 2880
    candidate = {INDEX[word]: coefficient for word, coefficient in candidate_words.items()}
    print("valid generators: 56; saved file agrees term by term")
    print("top polarization: 2880 distinct nonzero terms; saved file agrees")

    value = evaluate_invalid_row(invalid[14])
    expected = np.zeros((3, 3), dtype=np.int64)
    expected[0, 2] = 1
    assert np.array_equal(value, expected)
    print("invalid generator 14 evaluates to E_13, not zero:")
    print(value.tolist())

    for p, expected_valid, expected_with in ((2, 42, 42), (3, 48, 49), (5, 48, 49), (7, 48, 49)):
        valid_rank = rank_mod(valid, p)
        with_rank = rank_mod(valid + [candidate], p)
        invalid_rank = rank_mod(invalid, p)
        print(f"p={p}: valid rank={valid_rank}, valid+polarized={with_rank}, invalid rank={invalid_rank}")
        assert (valid_rank, with_rank, invalid_rank) == (expected_valid, expected_with, 48)
    assert rank_gf2_bits(valid) == 42
    assert rank_gf2_bits(valid + [candidate]) == 42
    print("independent GF(2) bit-elimination ranks: 42 and 42")
    print("ALL DEGREE-7 GENERATOR AND RANK AUDITS PASSED")


if __name__ == "__main__":
    main()
