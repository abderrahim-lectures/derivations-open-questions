#!/usr/bin/env python3
"""Exact rank of the five degree-five contractions on 120 word coefficients."""
from fractions import Fraction
from itertools import permutations


def standardize(word):
    order = {value: rank for rank, value in enumerate(sorted(set(word)))}
    return tuple(order[value] for value in word)


words = list(permutations(range(5)))
outputs = [(j, word) for j in range(5) for word in permutations(range(4))]
row_index = {item: index for index, item in enumerate(outputs)}
rows = [[Fraction(0) for _ in words] for _ in outputs]
for column, word in enumerate(words):
    for j in range(5):
        output = (j, standardize(tuple(value for value in word if value != j)))
        rows[row_index[output]][column] = 1

pivot_row = 0
for column in range(len(words)):
    pivot = next((r for r in range(pivot_row, len(rows)) if rows[r][column]), None)
    if pivot is None:
        continue
    rows[pivot_row], rows[pivot] = rows[pivot], rows[pivot_row]
    scale = rows[pivot_row][column]
    rows[pivot_row] = [value / scale for value in rows[pivot_row]]
    for r in range(len(rows)):
        if r != pivot_row and rows[r][column]:
            factor = rows[r][column]
            rows[r] = [a - factor * b for a, b in zip(rows[r], rows[pivot_row])]
    pivot_row += 1

assert pivot_row == 76, pivot_row
assert len(words) - pivot_row == 44
print("contraction matrix: 120 rows, 120 columns")
print("exact rank over Q: 76")
print("common contraction-kernel dimension: 44")
print("KERNEL RANK CHECK PASSED")
