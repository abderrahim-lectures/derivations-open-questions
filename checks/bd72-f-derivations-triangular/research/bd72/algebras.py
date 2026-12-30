#!/usr/bin/env python3
"""Small triangular algebras as exact FiniteAlgebra objects over F_p."""
from .exact_linear import FiniteAlgebra


def zero_mult(d: int):
    return [[[0] * d for _ in range(d)] for _ in range(d)]


def set_basis_product(mult, i: int, j: int, k: int, val: int = 1, p: int = 2):
    mult[i][j][k] = (mult[i][j][k] + val) % p


def upper_triangular(n: int, p: int) -> FiniteAlgebra:
    """T_n(F_p), basis ordered by rows then columns (i<=j), e_{ij}."""
    idx = {}
    pairs = []
    for i in range(n):
        for j in range(i, n):
            idx[(i, j)] = len(pairs)
            pairs.append((i, j))
    d = len(pairs)
    mult = zero_mult(d)
    for (i, j), a in idx.items():
        for (k, l), b in idx.items():
            if j == k:
                set_basis_product(mult, a, b, idx[(i, l)], 1, p)
    unit = [0] * d
    for i in range(n):
        unit[idx[(i, i)]] = 1
    # turn mult[i][j] into tuple
    mult = [[tuple(v) for v in row] for row in mult]
    return FiniteAlgebra(p, d, mult, tuple(unit), name=f"T_{n}(F_{p})")


def block_upper(middle_dim: int, p: int) -> FiniteAlgebra:
    """Block triangular algebra [[K, K^middle_dim], [0, K]], dimension middle_dim+2.

    Basis: 0=e (top-left), 1=f (bottom-right), 2..2+middle_dim-1 = module basis.
    Products: e^2=e, f^2=f, e*m_i=m_i, m_i*f=m_i, all else zero.
    """
    d = middle_dim + 2
    mult = zero_mult(d)
    set_basis_product(mult, 0, 0, 0, 1, p)
    set_basis_product(mult, 1, 1, 1, 1, p)
    for r in range(middle_dim):
        b = 2 + r
        set_basis_product(mult, 0, b, b, 1, p)
        set_basis_product(mult, b, 1, b, 1, p)
    mult = [[tuple(v) for v in row] for row in mult]
    unit = tuple([1, 1] + [0] * middle_dim)
    return FiniteAlgebra(p, d, mult, unit, name=f"BlockUpper({middle_dim},F_{p})")


def incidence_algebra(poset_elems, leq, p: int, name: str = "") -> FiniteAlgebra:
    """Incidence algebra I(P,F_p), basis e_{xy} for x <= y. Product e_{xy} e_{uv}=delta_{y,u}e_{xv}."""
    pairs = []
    idx = {}
    for x in poset_elems:
        for y in poset_elems:
            if leq(x, y):
                idx[(x, y)] = len(pairs)
                pairs.append((x, y))
    d = len(pairs)
    mult = zero_mult(d)
    for (x, y), a in idx.items():
        for (u, v), b in idx.items():
            if y == u:
                set_basis_product(mult, a, b, idx[(x, v)], 1, p)
    unit = [0] * d
    for x in poset_elems:
        unit[idx[(x, x)]] = 1
    mult = [[tuple(v) for v in row] for row in mult]
    return FiniteAlgebra(p, d, mult, tuple(unit), name=name or f"I(P,F_{p})")


def chain(n: int, p: int) -> FiniteAlgebra:
    elems = list(range(n))
    return incidence_algebra(elems, lambda x, y: x <= y, p, f"Chain({n},F_{p})")


def v3(p: int) -> FiniteAlgebra:
    # elements 0 (minimum), 1,2 incomparable
    elems = [0, 1, 2]
    rel = {(0, 0), (0, 1), (0, 2), (1, 1), (2, 2)}
    return incidence_algebra(elems, lambda x, y: (x, y) in rel, p, f"V3(F_{p})")


def diamond4(p: int) -> FiniteAlgebra:
    # 0 < 1,2 < 3
    elems = [0, 1, 2, 3]
    rel = {(0, 0), (0, 1), (0, 2), (0, 3), (1, 1), (1, 3), (2, 2), (2, 3), (3, 3)}
    return incidence_algebra(elems, lambda x, y: (x, y) in rel, p, f"Diamond4(F_{p})")


def fork4_min(p: int) -> FiniteAlgebra:
    # minimum 0; 1<2; 0<1<2 and 0<3 incomparable with 1,2.  Poset 0<1<2, 0<3.
    elems = [0, 1, 2, 3]
    rel = {(0, 0), (0, 1), (0, 2), (0, 3), (1, 1), (1, 2), (2, 2), (3, 3)}
    return incidence_algebra(elems, lambda x, y: (x, y) in rel, p, f"Fork4(F_{p})")


def two_chain_plus_top(p: int) -> FiniteAlgebra:
    # diamond without edge? Need a 4-point poset with minimum other shape: 0<a<b and 0<c<b? that's diamond.
    # Shape: 0<1<2 and 0<1<3 (two above 1) e.g. "Y" with minimum.
    elems = [0, 1, 2, 3]
    rel = {(0, 0), (0, 1), (0, 2), (0, 3), (1, 1), (1, 2), (1, 3), (2, 2), (3, 3)}
    return incidence_algebra(elems, lambda x, y: (x, y) in rel, p, f"TwoAbove1(F_{p})")


def star3_min(p: int) -> FiniteAlgebra:
    # 4 points: minimum 0 below three pairwise incomparable vertices 1,2,3
    elems = [0, 1, 2, 3]
    rel = {(0, 0), (0, 1), (0, 2), (0, 3), (1, 1), (2, 2), (3, 3)}
    return incidence_algebra(elems, lambda x, y: (x, y) in rel, p, f"Star3Min(F_{p})")
