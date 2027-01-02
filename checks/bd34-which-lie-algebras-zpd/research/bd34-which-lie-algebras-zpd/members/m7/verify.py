#!/usr/bin/env python3
"""Deterministic exact checks for proof.md (Witt/Virasoro zpd certificates).

Run with: python3 verify.py
Only exact integers, Fraction, and SymPy symbolic expressions are used.
"""

from collections import defaultdict
from fractions import Fraction

import sympy as sp


def E(n):
    return ("e", n)


C = ("c", 0)


def add_scaled(target, source, scale=Fraction(1)):
    """Add scale*source to target, removing exact zero coefficients."""
    scale = Fraction(scale)
    for key, value in source.items():
        target[key] += scale * value
        if target[key] == 0:
            del target[key]


def wedge(left, right):
    """One decomposable wedge in canonical basis coordinates."""
    if left == right:
        return {}
    sign = Fraction(1)
    if left > right:
        left, right = right, left
        sign = Fraction(-1)
    return {(left, right): sign}


def bracket(left, right):
    """Virasoro bracket using the convention in proof.md, equation (7)."""
    if left == C or right == C:
        return {}
    if left[0] != "e" or right[0] != "e":
        raise ValueError("unknown basis element")
    m, n = left[1], right[1]
    result = {E(m + n): Fraction(m - n)}
    if m + n == 0:
        result[C] = Fraction(m**3 - m, 12)
    return {key: value for key, value in result.items() if value != 0}


def bracket_on_wedge(element):
    """Extend the bracket linearly from Lambda^2 to Vir."""
    result = defaultdict(Fraction)
    for (left, right), coefficient in element.items():
        add_scaled(result, bracket(left, right), coefficient)
    return dict(result)


def certificate_form(element):
    """The alternating form phi: coordinate of e_1 wedge e_3."""
    return element.get(tuple(sorted((E(1), E(3)))), Fraction(0))


def scaled_wedge(left, right, scalar):
    result = defaultdict(Fraction)
    add_scaled(result, wedge(left, right), scalar)
    return result


def eta_r(r):
    result = defaultdict(Fraction)
    add_scaled(result, wedge(E(0), E(r)), 2 - r)
    add_scaled(result, wedge(E(1), E(r - 1)), r)
    return dict(result)


def check_virasoro_certificate():
    eta = defaultdict(Fraction)
    add_scaled(eta, wedge(E(1), E(3)), 2)
    add_scaled(eta, wedge(E(0), E(4)), -1)
    eta = dict(eta)
    assert bracket_on_wedge(eta) == {}
    assert certificate_form(eta) == 2
    # Every basis wedge involving c is a commuting wedge and has phi-value 0.
    for other in [E(n) for n in range(-8, 9)] + [C]:
        assert bracket(C, other) == {}
        assert certificate_form(wedge(C, other)) == 0
    print("Virasoro eta =", eta)
    print("bracket(eta) = 0; phi(eta) = 2; phi(c wedge W) = 0")


def check_symbolic_eta_identity():
    r = sp.symbols("r", integer=True)
    # B(eta_r) = ((2-r)(0-r) + r(1-(r-1))) e_r.
    coefficient = sp.expand((2 - r) * (0 - r) + r * (1 - (r - 1)))
    assert coefficient == 0
    # Both index sums are r, so the Virasoro central cocycle vanishes when r != 0.
    assert sp.simplify(0 + r) == r
    assert sp.simplify(1 + (r - 1)) == r
    print("Symbolic coefficient of e_r in B(eta_r):", coefficient)
    print("Both index sums in eta_r are r; central terms vanish for r >= 3")


def check_finite_segment():
    # This independently exercises the formula used in the general proof.
    family = {r: eta_r(r) for r in range(3, 31)}
    for r, element in family.items():
        assert bracket_on_wedge(element) == {}
        unique_key = tuple(sorted((E(0), E(r))))
        assert element[unique_key] == 2 - r
        assert element[unique_key] != 0
        for s in range(3, 31):
            if s != r:
                assert unique_key not in family[s]
    # A direct leading-coordinate check proves independence of this segment.
    for r in range(3, 31):
        previous_coordinates = set()
        for s in range(3, r):
            previous_coordinates.update(family[s])
        assert tuple(sorted((E(0), E(r)))) not in previous_coordinates
    print("Checked eta_r bracket/central identities and unique coordinates for 3 <= r <= 30")


def check_derivation_bracket_samples():
    # Deterministic spot checks of [e_m,e_n]=(m-n)e_(m+n) using derivatives.
    t = sp.symbols("t")
    for m, n in [(-3, 2), (-1, -1), (0, 4), (1, 3), (2, 5), (4, -4)]:
        f = -t ** (m + 1)
        g = -t ** (n + 1)
        wronskian = sp.expand(f * sp.diff(g, t) - sp.diff(f, t) * g)
        expected = sp.expand(-(m - n) * t ** (m + n + 1))
        assert sp.simplify(wronskian - expected) == 0
    print("Checked derivation bracket on 6 deterministic index pairs")


def main():
    check_virasoro_certificate()
    check_symbolic_eta_identity()
    check_finite_segment()
    check_derivation_bracket_samples()
    print("ALL EXACT CHECKS PASSED")


if __name__ == "__main__":
    main()
