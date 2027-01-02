#!/usr/bin/env python3
"""Independent recomputation using nullspace constraints and exhaustive sums."""
import os
import sys
from itertools import permutations, product

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "../../.."))
if ROOT not in sys.path:
    sys.path.insert(0, ROOT)

from research.bd72.algebras import upper_triangular
from research.bd72.exact_linear import span_basis, in_span
from research.bd72.run_all import check_f_derivation_tuples

PERMS = list(permutations(range(3)))
VECTORS = list(product(range(2), repeat=6))


def projection(al, e):
    f = tuple((al.unit[i] - e[i]) % 2 for i in range(al.dim))
    out = []
    for x in al.basis():
        a = al.mul(al.mul(e, x), e)
        b = al.mul(al.mul(f, x), f)
        out.extend((a[i] + b[i]) % 2 for i in range(al.dim))
    return out


def linear_combination(al, vectors, coefficients):
    out = [0] * (al.dim * al.dim)
    for c, v in zip(coefficients, vectors):
        if c:
            for j in range(len(out)):
                out[j] = (out[j] + v[j]) % 2
    return tuple(out)


def check(n, cut):
    al = upper_triangular(n, 2)
    pairs = [(i, j) for i in range(n) for j in range(i, n)]
    e = tuple(1 if i == j and i < cut else 0 for i, j in pairs)
    D = tuple(projection(al, e))
    nvar = al.dim * al.dim

    # Method 2: constrain the whole map by the independent nullspace code.
    for bits in VECTORS:
        V = al.f_derivation_space(dict(zip(PERMS, bits)), 3)
        assert in_span(D, span_basis(V, 2, nvar), 2, nvar), (al.name, bits)
    print(f"{al.name}: independent nullspace method passed all 64 coefficient vectors")

    # Method 3: exhaustively enumerate Der + all central-valued maps, without
    # using a span-membership test, and verify that D is never attained.
    maps = al.derivation_space_vectors() + al.gamma_every_space()
    for coefficients in product(range(2), repeat=len(maps)):
        assert linear_combination(al, maps, coefficients) != D
    print(f"{al.name}: exhaustive enumeration of 2^{len(maps)} derivation/central sums excludes pi")

    if n == 2:
        # Method 4: check all element triples, not merely basis triples.
        elements = list(product(range(2), repeat=al.dim))
        tuples = list(product(elements, repeat=3))
        for bits in VECTORS:
            ok, bad, lhs, rhs = check_f_derivation_tuples(
                al, D, dict(zip(PERMS, bits)), 3, tuples)
            assert ok, (bits, bad, lhs, rhs)
        print(f"T_2(F_2): all-element method passed 64 forms x {len(tuples)} element triples")


def main():
    check(2, 1)
    check(3, 1)
    print("ALL INDEPENDENT RECOMPUTATIONS PASSED")


if __name__ == "__main__":
    main()
