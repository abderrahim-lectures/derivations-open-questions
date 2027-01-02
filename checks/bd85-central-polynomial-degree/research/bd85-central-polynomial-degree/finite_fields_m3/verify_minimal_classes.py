#!/usr/bin/env python3
"""Minimal-polynomial-class verification for one-variable M_3 functions.

Run from the member directory:
    python3 research/bd85-central-polynomial-degree/finite_fields_m3/verify_minimal_classes.py

Ranks use only constructive class representatives: scalar matrices, diagonal
and Jordan representatives of reducible quadratics, and companion matrices of
all cubics. An exhaustive audit separately proves that no occurring minimal
polynomial is missing. No rank is computed by sampling.
"""

import itertools
import json
from pathlib import Path

D = 3
HERE = Path(__file__).resolve().parent
RESULT_DIR = HERE / "output"


def mat_mul(a, b, q):
    return tuple(sum(a[3*i+k] * b[3*k+j] for k in range(3)) % q
                 for i in range(3) for j in range(3))


def matrix_powers(a, max_degree, q):
    value = (1, 0, 0, 0, 1, 0, 0, 0, 1)
    result = [value]
    for _ in range(max_degree):
        value = mat_mul(value, a, q)
        result.append(value)
    return result


def minimal_polynomial(a, q):
    """Return low-to-high coefficients, including the leading 1."""
    powers = matrix_powers(a, 3, q)
    for degree in (1, 2, 3):
        for coefficients in itertools.product(range(q), repeat=degree):
            value = powers[degree]
            for j in range(degree):
                if coefficients[j]:
                    value = tuple((x + coefficients[j] * y) % q
                                  for x, y in zip(value, powers[j]))
            if not any(value):
                return coefficients + (1,)
    raise AssertionError("Cayley-Hamilton degree at most 3 failed")


def scalar(a, value, q):
    return tuple(value if i == j else 0 for i in range(3) for j in range(3))


def constructive_classes(q):
    """Construct one representative of every possible minimal polynomial."""
    classes = {}

    def add(expected, matrix):
        actual = minimal_polynomial(matrix, q)
        assert actual == expected, (expected, actual, matrix)
        assert expected not in classes, expected
        classes[expected] = matrix

    # Degree 1: m=t-a.
    for a in range(q):
        add((-a % q, 1), scalar(a, a, q))

    # Degree 2 with distinct roots a,b: diag(a,b,a) has minimal polynomial
    # (t-a)(t-b). Repeated root a: J_2(a)oplus[a] has minimal (t-a)^2.
    for a in range(q):
        for b in range(a + 1, q):
            matrix = (a, 0, 0, 0, b, 0, 0, 0, a)
            expected = (a * b % q, (-a - b) % q, 1)
            add(expected, matrix)
    for a in range(q):
        matrix = (a, 1, 0, 0, a, 0, 0, 0, a)
        expected = (a * a % q, -2 * a % q, 1)
        add(expected, matrix)

    # Every monic cubic occurs as the minimal polynomial of its companion.
    for c0, c1, c2 in itertools.product(range(q), repeat=3):
        matrix = (0, 0, -c0 % q, 1, 0, -c1 % q, 0, 1, -c2 % q)
        add((c0, c1, c2, 1), matrix)

    expected_count = q + q * (q + 1) // 2 + q ** 3
    assert len(classes) == expected_count
    return classes


def audit_complete(q, classes):
    """Exhaustively prove that the constructive class list misses nothing."""
    count = 0
    for a in itertools.product(range(q), repeat=9):
        assert minimal_polynomial(a, q) in classes
        count += 1
    assert count == q ** 9
    return count


def is_scalar(value):
    return (all(value[3*i+j] == 0 for i in range(3) for j in range(3) if i != j)
            and value[0] == value[4] == value[8])


def offer_row(basis, row, q):
    degree = len(basis)
    value = [x % q for x in row]
    for pivot, old in enumerate(basis):
        if old is not None and value[pivot]:
            factor = value[pivot]
            for j in range(pivot, degree):
                value[j] = (value[j] - factor * old[j]) % q
    pivot = next((j for j, x in enumerate(value) if x), None)
    if pivot is not None:
        inverse = pow(value[pivot], -1, q)
        basis[pivot] = [x * inverse % q for x in value]


def ranks(representative_powers, q, degree):
    entry_basis = [None] * degree
    central_basis = [None] * degree
    for powers in representative_powers:
        values = powers[1:degree+1]
        for entry in range(9):
            offer_row(entry_basis, [values[k][entry] for k in range(degree)], q)
        for i in range(3):
            for j in range(3):
                if i != j:
                    offer_row(central_basis, [values[k][3*i+j] for k in range(degree)], q)
        for i in range(2):
            offer_row(central_basis,
                      [(values[k][3*i+i] - values[k][3*(i+1)+(i+1)]) % q
                       for k in range(degree)], q)
    return (sum(x is not None for x in entry_basis),
            sum(x is not None for x in central_basis))


def eval_mask(powers, mask):
    value = [0] * 9
    for k in range(10):
        if (mask >> k) & 1:
            for entry in range(9):
                value[entry] ^= powers[k+1][entry]
    return tuple(value)


def check_field(q, max_degree, expected):
    classes = constructive_classes(q)
    matrix_count = audit_complete(q, classes)
    representatives = list(classes.values())
    powers = [matrix_powers(a, max_degree, q) for a in representatives]
    table = {}
    for degree in range(1, max_degree + 1):
        table[degree] = ranks(powers, q, degree)
        assert table[degree] == expected[degree], (q, degree, table[degree])
    print(f"q={q}: {len(classes)} constructive minimal-polynomial classes; "
          f"exhaustive audit covered {matrix_count} matrices")
    for degree in range(1, max_degree + 1):
        print(f"  degree {degree}: class-rank entry/central = {table[degree]}")

    unique_mask = None
    if q == 2:
        central = []
        for mask in range(1, 1 << 10):
            values = [eval_mask(p, mask) for p in powers]
            if all(is_scalar(value) for value in values):
                central.append((mask, values))
        assert [mask for mask, _ in central] == [952]
        unique_mask = 952
        assert any(any(value) for value in central[0][1])
        print("  class enumeration also gives the unique central mask 952")
    return {
        "class_count": len(classes),
        "matrix_count_audited": matrix_count,
        "ranks_entry_central_by_degree": table,
        "unique_f2_central_mask": unique_mask,
        "classes": [
            {"minimal_polynomial_low_to_high": list(mp), "representative": list(a)}
            for mp, a in sorted(classes.items())
        ],
    }


def main():
    expected2 = {m: (m, m) for m in range(1, 10)}
    expected2[10] = (10, 9)
    expected3 = {m: (m, m) for m in range(1, 9)}
    result = {
        "scope": "One-variable functions; ranks use constructive minimal-polynomial class representatives.",
        "F2": check_field(2, 10, expected2),
        "F3": check_field(3, 8, expected3),
    }
    RESULT_DIR.mkdir(parents=True, exist_ok=True)
    path = RESULT_DIR / "minimal-classes.json"
    path.write_text(json.dumps(result, indent=2) + "\n")
    print("Certificate written to", path)
    print("ALL MINIMAL-POLYNOMIAL-CLASS CHECKS PASSED")


if __name__ == "__main__":
    main()
