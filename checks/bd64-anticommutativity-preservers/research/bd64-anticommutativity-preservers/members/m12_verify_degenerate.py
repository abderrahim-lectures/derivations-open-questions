#!/usr/bin/env python3
"""Exact-arithmetic checks for degenerate zero-Jordan-product preservers.

No floating point, randomness, or external packages are used.  Run from any
directory; the JSON report is written beside this script.
"""

from itertools import permutations, product
import json
import math
from pathlib import Path

# F9 = F3(i), i^2 = 2 = -1.  Elements are pairs (a, b), meaning a + b*i.
P = 3
F9 = [(a, b) for a in range(P) for b in range(P)]
Z9 = (0, 0)
ONE9 = (1, 0)
I9 = (0, 1)
INDEX9 = {x: k for k, x in enumerate(F9)}


def add9(x, y):
    return ((x[0] + y[0]) % P, (x[1] + y[1]) % P)


def smul9(k, x):
    return ((k * x[0]) % P, (k * x[1]) % P)


def mul9(x, y):
    a, b = x
    c, d = y
    return ((a * c + 2 * b * d) % P, (a * d + b * c) % P)


def jord9(x, y):
    return add9(mul9(x, y), mul9(y, x))


def additive_map(u, v):
    """The F3-linear map sending 1 to u and i to v, as an image tuple."""
    return tuple(add9(smul9(x[0], u), smul9(x[1], v)) for x in F9)


def apply_map(f, x):
    return f[INDEX9[x]]


def is_additive9(f):
    return all(apply_map(f, add9(x, y)) == add9(apply_map(f, x), apply_map(f, y))
               for x in F9 for y in F9)


def is_surjective9(f):
    return set(f) == set(F9)


def source_zj_pairs():
    return [(x, y) for x in F9 for y in F9 if jord9(x, y) == Z9]


ZJ9_PAIRS = source_zj_pairs()


def is_preserver9(f, pairs=None):
    if pairs is None:
        pairs = ((x, y) for x in F9 for y in F9)
    return all(jord9(apply_map(f, x), apply_map(f, y)) == Z9
               for x, y in pairs if jord9(x, y) == Z9)


def is_jordan9(f):
    return all(apply_map(f, jord9(x, y)) ==
               jord9(apply_map(f, x), apply_map(f, y))
               for x in F9 for y in F9)


def frob9(x):
    return mul9(mul9(x, x), x)


def check_f9():
    assert len(F9) == 9 and len(set(F9)) == 9
    # Independently check the field axioms needed here, exhaustively.
    assert all(mul9(x, ONE9) == x for x in F9)
    assert all(mul9(x, y) == mul9(y, x) for x in F9 for y in F9)
    assert all(mul9(mul9(x, y), z) == mul9(x, mul9(y, z))
               for x in F9 for y in F9 for z in F9)
    assert all(mul9(x, add9(y, z)) == add9(mul9(x, y), mul9(x, z))
               for x in F9 for y in F9 for z in F9)
    for x in F9:
        if x != Z9:
            assert any(mul9(x, y) == ONE9 for y in F9)
    assert mul9(I9, I9) == (2, 0)

    nonzero_pairs = [(x, y) for x in F9 for y in F9
                     if x != Z9 and y != Z9 and jord9(x, y) == Z9]
    assert nonzero_pairs == []
    assert len(ZJ9_PAIRS) == 17  # 9 + 9 - 1 pairs with a zero coordinate.

    # alpha(a + b*i) = (a + b) + b*i; matrix [[1,1],[0,1]] in basis (1,i).
    alpha = additive_map(ONE9, add9(ONE9, I9))
    alpha_inverse = additive_map(ONE9, (2, 1))
    assert all(apply_map(alpha_inverse, apply_map(alpha, x)) == x for x in F9)
    assert is_additive9(alpha)
    assert is_surjective9(alpha)
    assert is_preserver9(alpha)
    assert apply_map(alpha, ONE9) == ONE9
    assert apply_map(alpha, I9) == (1, 1)

    additives = [additive_map(u, v) for u in F9 for v in F9]
    assert len(additives) == 81 and len(set(additives)) == 81
    assert all(is_additive9(f) for f in additives)
    assert all(is_preserver9(f) for f in additives)
    additive_surjections = [f for f in additives if is_surjective9(f)]
    assert len(additive_surjections) == 48  # |GL(2,3)| = (9-1)(9-3).

    jordans = [f for f in additives if is_jordan9(f)]
    zero_map = (Z9,) * 9
    identity_map = tuple(F9)
    frob_map = tuple(frob9(x) for x in F9)
    assert set(jordans) == {zero_map, identity_map, frob_map}
    assert len(jordans) == 3

    standard_candidates = []
    for lam in F9:
        for sigma in jordans:
            standard_candidates.append(tuple(mul9(lam, apply_map(sigma, x)) for x in F9))
    standard = set(standard_candidates)
    assert len(standard_candidates) == 27
    assert len(standard) == 17
    assert all(is_additive9(f) and is_preserver9(f) for f in standard)
    standard_surjections = {f for f in standard if is_surjective9(f)}
    assert len(standard_surjections) == 16
    assert alpha not in standard
    assert len(set(additive_surjections) - standard) == 32

    # Exhaust all 9! surjections F9 -> F9 (surjective = bijective here).
    surjective_preservers = 0
    surjective_standard_preservers = 0
    for f in permutations(F9):
        preserves = is_preserver9(f, ZJ9_PAIRS)
        fixes_zero = f[INDEX9[Z9]] == Z9
        # This proves the arbitrary-surjective classification by exhaustion.
        assert preserves == fixes_zero
        if preserves:
            surjective_preservers += 1
            if f in standard:
                surjective_standard_preservers += 1
    assert surjective_preservers == math.factorial(8) == 40320
    assert surjective_standard_preservers == 16

    return {
        "field": "F9 = F3(i), i^2 = 2",
        "elements_order": F9,
        "source_zj_ordered_pair_count": len(ZJ9_PAIRS),
        "source_nonzero_zj_ordered_pair_count": len(nonzero_pairs),
        "explicit_alpha_images_in_element_order": alpha,
        "explicit_alpha_additive": True,
        "explicit_alpha_surjective": True,
        "explicit_alpha_preserver_all_81_ordered_pairs": True,
        "explicit_alpha_standard_form": False,
        "additive_map_count": len(additives),
        "additive_preserver_count": len(additives),
        "additive_surjection_count": len(additive_surjections),
        "additive_surjective_preserver_count": len(additive_surjections),
        "jordan_endomorphism_count": len(jordans),
        "standard_candidate_representation_count": len(standard_candidates),
        "distinct_standard_map_count": len(standard),
        "distinct_standard_surjection_count": len(standard_surjections),
        "nonstandard_additive_surjective_preserver_count": 32,
        "all_bijections_checked": math.factorial(9),
        "surjective_arbitrary_preserver_count": surjective_preservers,
        "surjective_arbitrary_standard_preserver_count": surjective_standard_preservers,
        "surjective_arbitrary_nonstandard_preserver_count": (
            surjective_preservers - surjective_standard_preservers),
        "all_functions_fixing_zero_count_by_proof": 9 ** 8,
    }


# Characteristic 2: F2 is commutative and x o y = 2xy = 0 for all x,y.
def check_f2():
    elements = (0, 1)

    def jord(x, y):
        return (x * y + y * x) % 2

    assert all(jord(x, y) == 0 for x in elements for y in elements)
    maps = list(product(elements, repeat=2))  # images of 0 and 1

    def preserves(f):
        return all(jord(f[x], f[y]) == 0
                   for x in elements for y in elements if jord(x, y) == 0)

    def additive(f):
        return all(f[(x + y) % 2] == (f[x] + f[y]) % 2
                   for x in elements for y in elements)

    assert all(preserves(f) for f in maps)
    additive_maps = {f for f in maps if additive(f)}
    assert additive_maps == {(0, 0), (0, 1)}
    surjections = {f for f in maps if set(f) == set(elements)}
    assert surjections == {(0, 1), (1, 0)}
    swap = (1, 0)
    assert preserves(swap) and not additive(swap)
    # Every standard map lambda*sigma is additive, so swap is nonstandard.
    return {
        "all_4_functions_checked": True,
        "preserver_count": 4,
        "additive_map_count": 2,
        "surjective_preserver_count": 2,
        "explicit_swap_images_of_0_1": swap,
        "swap_surjective_nonadditive_nonstandard_preserver": True,
    }


# D = F3[e]/(e^2), pairs (a,b) = a + b*e.  The constant map F9 -> D,
# x |-> e, shows that fixing zero is not necessary for an arbitrary target.
def check_constant_into_dual_numbers():
    def add(x, y):
        return ((x[0] + y[0]) % 3, (x[1] + y[1]) % 3)

    def mul(x, y):
        return ((x[0] * y[0]) % 3,
                (x[0] * y[1] + x[1] * y[0]) % 3)

    def jord(x, y):
        return add(mul(x, y), mul(y, x))

    eps = (0, 1)
    assert mul(eps, eps) == (0, 0)
    assert jord(eps, eps) == (0, 0)
    constant_eps = {x: eps for x in F9}
    assert all(jord(constant_eps[x], constant_eps[y]) == (0, 0)
               for x in F9 for y in F9 if jord9(x, y) == Z9)
    # Additivity would force constant_eps[0] = 0, which is false.
    assert constant_eps[Z9] != (0, 0)
    return {
        "target": "F3[e]/(e^2)",
        "constant_map_value": eps,
        "all_81_source_ordered_pairs_checked": True,
        "preserver": True,
        "fixes_zero": False,
        "additive": False,
        "standard_form": False,
    }


def main():
    report = {
        "arithmetic": "exact integer modular arithmetic; no randomness or floating point",
        "F9": check_f9(),
        "F2": check_f2(),
        "constant_into_dual_numbers": check_constant_into_dual_numbers(),
    }
    output = Path(__file__).with_name("verification_results.json")
    output.write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(report, indent=2))
    print(f"Wrote {output}")


if __name__ == "__main__":
    main()
