#!/usr/bin/env python3
"""Exact checks for the BD-50 matrix and idempotent arguments.

The arithmetic is over the rationals in a free associative algebra.  No
floating-point numbers, random inputs, or numerical approximations are used.
The general proofs are in the accompanying report; these checks verify the
algebraic identities and generic matrix decompositions for the listed sizes.
"""

from __future__ import annotations

from fractions import Fraction
from typing import Iterable


Word = tuple[str, ...]


class NP:
    """A noncommutative polynomial with rational coefficients."""

    def __init__(self, terms: dict[Word, Fraction | int] | None = None):
        self.terms: dict[Word, Fraction] = {}
        if terms:
            for word, coefficient in terms.items():
                value = Fraction(coefficient)
                if value:
                    self.terms[tuple(word)] = self.terms.get(tuple(word), Fraction(0)) + value
            self.terms = {word: value for word, value in self.terms.items() if value}

    @staticmethod
    def scalar(value: Fraction | int) -> "NP":
        return NP({(): Fraction(value)})

    @staticmethod
    def symbol(name: str) -> "NP":
        return NP({(name,): Fraction(1)})

    def __add__(self, other: "NP") -> "NP":
        result = dict(self.terms)
        for word, coefficient in other.terms.items():
            result[word] = result.get(word, Fraction(0)) + coefficient
        return NP(result)

    def __neg__(self) -> "NP":
        return NP({word: -coefficient for word, coefficient in self.terms.items()})

    def __sub__(self, other: "NP") -> "NP":
        return self + (-other)

    def __mul__(self, other: "NP | Fraction | int") -> "NP":
        if not isinstance(other, NP):
            return NP({word: coefficient * Fraction(other) for word, coefficient in self.terms.items()})
        result: dict[Word, Fraction] = {}
        for left, a in self.terms.items():
            for right, b in other.terms.items():
                word = left + right
                result[word] = result.get(word, Fraction(0)) + a * b
        return NP(result)

    def __rmul__(self, other: Fraction | int) -> "NP":
        return self * other

    def square(self) -> "NP":
        return self * self

    def reduced(self, idempotents: Iterable[str] = ()) -> "NP":
        """Reduce by e^2=e for each named idempotent, exactly."""
        idempotent_set = set(idempotents)
        result: dict[Word, Fraction] = {}
        for original, coefficient in self.terms.items():
            word = list(original)
            changed = True
            while changed:
                changed = False
                index = 0
                while index + 1 < len(word):
                    if word[index] == word[index + 1] and word[index] in idempotent_set:
                        del word[index + 1]
                        changed = True
                    else:
                        index += 1
            reduced_word = tuple(word)
            result[reduced_word] = result.get(reduced_word, Fraction(0)) + coefficient
        return NP(result)

    def is_zero(self) -> bool:
        return not self.terms


ZERO = NP()
ONE = NP.scalar(1)


def symbol(name: str) -> NP:
    return NP.symbol(name)


def commutator(a: NP, b: NP) -> NP:
    return a * b - b * a


def assert_np_zero(value: NP, label: str, idempotents: Iterable[str] = ()) -> None:
    reduced = value.reduced(idempotents)
    if not reduced.is_zero():
        raise AssertionError(f"{label}: nonzero remainder {reduced.terms}")
    print(f"PASS: {label}")


def assert_contains_input_once(value: NP, input_name: str, label: str) -> None:
    for word, coefficient in value.terms.items():
        if coefficient and word.count(input_name) != 1:
            raise AssertionError(f"{label}: word {word} does not contain {input_name} exactly once")
    print(f"PASS: {label} (every term contains {input_name} exactly once)")


def check_free_algebra_identities() -> None:
    e = symbol("e")
    f = symbol("f")
    x = symbol("x")
    one = ONE
    relations = ("e", "f")

    single_summands = [e * x * (one - e), (e - one) * x * e]
    assert_np_zero(
        commutator(e, x) - (single_summands[0] + single_summands[1]),
        "[e,x] equals its two-square-zero decomposition",
        relations,
    )
    single_factors = [(e * x, one - e), ((e - one) * x, e)]

    product_summands = [
        e * f * x * (one - e),
        (e - one) * f * x * e,
        f * x * e * (one - f),
        (f - one) * x * e * f,
    ]
    assert_np_zero(
        commutator(e * f, x) - sum_np(product_summands),
        "[ef,x] equals its four-square-zero decomposition",
        relations,
    )
    product_factors = [
        (e * f * x, one - e),
        ((e - one) * f * x, e),
        (f * x * e, one - f),
        ((f - one) * x * e, f),
    ]

    for index, (summand, (u, v)) in enumerate(
        zip(single_summands + product_summands, single_factors + product_factors), start=1
    ):
        assert_np_zero(summand.square(), f"square-zero summand S{index}", relations)
        assert_np_zero(summand - u * v, f"S{index} factorization", relations)
        assert_np_zero(v * u, f"S{index} reverse product vanishes", relations)
        assert_contains_input_once(summand, "x", f"S{index} ideal awareness")

    print("PASS: all 6 summands are orthogonally factorizable square-zero elements")


def sum_np(values: Iterable[NP]) -> NP:
    result = ZERO
    for value in values:
        result = result + value
    return result


Matrix = list[list[NP]]


def matrix_zero(n: int) -> Matrix:
    return [[ZERO for _ in range(n)] for _ in range(n)]


def matrix_identity(n: int) -> Matrix:
    result = matrix_zero(n)
    for index in range(n):
        result[index][index] = ONE
    return result


def matrix_add(a: Matrix, b: Matrix) -> Matrix:
    return [[a[i][j] + b[i][j] for j in range(len(a))] for i in range(len(a))]


def matrix_neg(a: Matrix) -> Matrix:
    return [[-entry for entry in row] for row in a]


def matrix_sub(a: Matrix, b: Matrix) -> Matrix:
    return matrix_add(a, matrix_neg(b))


def matrix_mul(a: Matrix, b: Matrix) -> Matrix:
    n = len(a)
    result = matrix_zero(n)
    for i in range(n):
        for k in range(n):
            if a[i][k].is_zero():
                continue
            for j in range(n):
                if not b[k][j].is_zero():
                    result[i][j] = result[i][j] + a[i][k] * b[k][j]
    return result


def matrix_sum(values: Iterable[Matrix], n: int) -> Matrix:
    result = matrix_zero(n)
    for value in values:
        result = matrix_add(result, value)
    return result


def assert_matrix_zero(value: Matrix, label: str) -> None:
    for i, row in enumerate(value):
        for j, entry in enumerate(row):
            if not entry.is_zero():
                raise AssertionError(f"{label}: entry ({i},{j}) is {entry.terms}")
    print(f"PASS: {label}")


def assert_idempotent(value: Matrix, label: str) -> None:
    assert_matrix_zero(matrix_sub(matrix_mul(value, value), value), label)


def block_matrix(a: Matrix, b: Matrix, c: Matrix, d: Matrix) -> Matrix:
    k = len(a)
    result = matrix_zero(2 * k)
    for block, row0, col0 in ((a, 0, 0), (b, 0, k), (c, k, 0), (d, k, k)):
        for i in range(k):
            for j in range(k):
                result[row0 + i][col0 + j] = block[i][j]
    return result


def matrix_blocks(a: Matrix) -> tuple[Matrix, Matrix, Matrix, Matrix]:
    n = len(a)
    k = n // 2
    return (
        [[a[i][j] for j in range(k)] for i in range(k)],
        [[a[i][k + j] for j in range(k)] for i in range(k)],
        [[a[k + i][j] for j in range(k)] for i in range(k)],
        [[a[k + i][k + j] for j in range(k)] for i in range(k)],
    )


def generic_matrix(n: int) -> Matrix:
    return [[symbol(f"a_{i}_{j}") for j in range(n)] for i in range(n)]


def decomposition_expression(
    n: int,
    products: list[tuple[Matrix, Matrix]],
    singles: list[tuple[int, Matrix]],
) -> Matrix:
    terms = [matrix_mul(e, f) for e, f in products]
    terms.extend(matrix_neg(m) if sign < 0 else m for sign, m in singles)
    return matrix_sum(terms, n)


def check_decomposition(
    a: Matrix,
    products: list[tuple[Matrix, Matrix]],
    singles: list[tuple[int, Matrix]],
    label: str,
) -> None:
    n = len(a)
    assert_matrix_zero(
        matrix_sub(decomposition_expression(n, products, singles), a),
        f"{label}: decomposition equality",
    )
    for index, (e, f) in enumerate(products, start=1):
        assert_idempotent(e, f"{label}: product {index} left idempotent")
        assert_idempotent(f, f"{label}: product {index} right idempotent")
    for index, (_, e) in enumerate(singles, start=1):
        assert_idempotent(e, f"{label}: single {index} idempotent")


def even_raw_decomposition(a: Matrix) -> tuple[list[tuple[Matrix, Matrix]], list[tuple[int, Matrix]]]:
    """Lemma 4.1 in 2x2 block form; returns 2 products and 2 signed singles."""
    n = len(a)
    if n % 2:
        raise ValueError("even_raw_decomposition requires even size")
    a11, a12, a21, a22 = matrix_blocks(a)
    k = n // 2
    identity = matrix_identity(k)
    zero = matrix_zero(k)
    e1 = block_matrix(identity, a11, zero, zero)
    e2 = block_matrix(identity, zero, identity, zero)
    e3 = block_matrix(zero, zero, a22, identity)
    e4 = block_matrix(zero, identity, zero, identity)
    e5 = block_matrix(identity, matrix_neg(a12), zero, zero)
    e6 = block_matrix(zero, zero, matrix_neg(a21), identity)
    return [(e1, e2), (e3, e4)], [(-1, e5), (-1, e6)]


def embed_lower_right(value: Matrix, n: int) -> Matrix:
    result = matrix_zero(n)
    offset = n - len(value)
    for i in range(len(value)):
        for j in range(len(value)):
            result[offset + i][offset + j] = value[i][j]
    return result


def odd_raw_decomposition(a: Matrix) -> tuple[list[tuple[Matrix, Matrix]], list[tuple[int, Matrix]]]:
    """Proposition 4.2's odd-size reduction; returns 3 products and 5 singles."""
    n = len(a)
    if n % 2 == 0 or n < 3:
        raise ValueError("odd_raw_decomposition requires odd size at least 3")
    row = matrix_zero(n)
    column = matrix_zero(n)
    for j in range(n):
        row[0][j] = a[0][j]
    for i in range(1, n):
        column[i][0] = a[i][0]
    remainder = matrix_sub(matrix_sub(a, row), column)
    lower = [[remainder[i][j] for j in range(1, n)] for i in range(1, n)]
    lower_products, lower_singles = even_raw_decomposition(lower)
    products = [
        (embed_lower_right(e, n), embed_lower_right(f, n)) for e, f in lower_products
    ]
    singles = [(sign, embed_lower_right(e, n)) for sign, e in lower_singles]

    e = matrix_zero(n)
    e[0][0] = ONE
    e[0][1] = a[0][0]
    f = matrix_zero(n)
    f[0][0] = ONE
    f[1][0] = ONE
    g = matrix_zero(n)
    g[0][0] = ONE
    for j in range(1, n):
        g[0][j] = -a[0][j]
    h = matrix_zero(n)
    h[0][0] = ONE
    for i in range(1, n):
        h[i][0] = a[i][0]
    k = matrix_zero(n)
    k[0][0] = ONE

    assert_matrix_zero(matrix_sub(matrix_sub(matrix_mul(e, f), g), row), "odd row identity")
    assert_matrix_zero(matrix_sub(matrix_sub(h, k), column), "odd column identity")
    for name, value in (("E", e), ("F", f), ("G", g), ("H", h), ("K", k)):
        assert_idempotent(value, f"odd row/column idempotent {name}")

    products.append((e, f))
    singles = [(1, h)] + singles + [(-1, g), (-1, k)]
    return products, singles


def raw_decomposition(a: Matrix) -> tuple[list[tuple[Matrix, Matrix]], list[tuple[int, Matrix]]]:
    if len(a) % 2 == 0:
        return even_raw_decomposition(a)
    return odd_raw_decomposition(a)


def padded_decomposition(a: Matrix) -> tuple[list[tuple[Matrix, Matrix]], list[tuple[int, Matrix]]]:
    products, singles = raw_decomposition(a)
    n = len(a)
    while len(products) < 3:
        products.append((matrix_zero(n), matrix_zero(n)))
    while len(singles) < 5:
        singles.append((1, matrix_zero(n)))
    return products, singles


def check_matrix_decompositions() -> None:
    for n in range(2, 8):
        a = generic_matrix(n)
        products, singles = raw_decomposition(a)
        expected_count = 12 if n % 2 == 0 else 22
        actual_count = 4 * len(products) + 2 * len(singles)
        if actual_count != expected_count:
            raise AssertionError(f"n={n}: raw count {actual_count}, expected {expected_count}")
        check_decomposition(a, products, singles, f"generic M_{n} raw decomposition")
        print(f"PASS: M_{n} raw construction uses {actual_count} square-zero summands")

        padded_products, padded_singles = padded_decomposition(a)
        if len(padded_products) != 3 or len(padded_singles) != 5:
            raise AssertionError(f"n={n}: padding failed")
        check_decomposition(a, padded_products, padded_singles, f"generic M_{n} padded decomposition")
        print(f"PASS: M_{n} padded construction has uniform count 22")


def main() -> None:
    print("BD-50 exact free-algebra and generic-matrix checks")
    check_free_algebra_identities()
    check_matrix_decompositions()
    print("ALL BD-50 EXACT CHECKS PASSED")


if __name__ == "__main__":
    main()
