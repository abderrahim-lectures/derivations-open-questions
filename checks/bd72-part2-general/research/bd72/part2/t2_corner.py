#!/usr/bin/env python3
"""Exact split triangular algebras T_2(B) over a finite corner algebra B."""
from __future__ import annotations
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[3]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from research.bd72.exact_linear import FiniteAlgebra


def t2_over_corner(B: FiniteAlgebra) -> FiniteAlgebra:
    """Return [[B,B],[0,B]] with basis L_i,M_i,R_i, each indexed by B.basis."""
    p, d = B.p, B.dim
    n = 3 * d

    def index(block, i):
        return block * d + i

    mult = [[[0] * n for _ in range(n)] for _ in range(n)]

    def add_product(i, j, block, structure_row):
        out = mult[i][j]
        for k, coeff in enumerate(structure_row):
            if coeff:
                out[index(block, k)] = (out[index(block, k)] + coeff) % p

    for i in range(d):
        for j in range(d):
            # Left corner multiplication.
            add_product(index(0, i), index(0, j), 0, B.mult[i][j])
            # Left corner acts on the bimodule M=B by left multiplication.
            add_product(index(0, i), index(1, j), 1, B.mult[i][j])
            # M=B acts on the right corner by right multiplication.
            add_product(index(1, i), index(2, j), 1, B.mult[i][j])
            # Right corner multiplication.
            add_product(index(2, i), index(2, j), 2, B.mult[i][j])
    mult = [[tuple(row) for row in matrix] for matrix in mult]
    unit = [0] * n
    for i, coeff in enumerate(B.unit):
        unit[index(0, i)] = coeff % p
        unit[index(2, i)] = coeff % p
    return FiniteAlgebra(p, n, mult, tuple(unit), name=f"T_2({B.name})")
