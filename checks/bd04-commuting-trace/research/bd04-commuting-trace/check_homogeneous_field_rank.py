#!/usr/bin/env python3
"""Exact registry for homogeneous polynomial evaluation over finite fields.

For every listed field F_q and r >= 2, this program builds the evaluation
matrix of all monomials of a fixed homogeneous degree D on F_q^r.  Exact
Gaussian elimination computes its rank and nullspace.  The theorem proved in
finite-field-and-central-simple.md predicts full column rank for D <= q and
a nonzero nullspace for D = q + 1.  No floating point or randomness is used.
"""

from itertools import product
from pathlib import Path


class FiniteField:
    """F_p[X]/(modulus), with elements encoded as base-p integers."""

    def __init__(self, p, modulus):
        self.p = p
        self.modulus = modulus[:]  # Low-to-high coefficients; leading coefficient is 1.
        self.degree = len(modulus) - 1
        self.q = p ** self.degree
        self.zero = 0
        self.one = 1

    def digits(self, a):
        out = []
        for _ in range(self.degree):
            out.append(a % self.p)
            a //= self.p
        assert a == 0
        return out

    def encode(self, coefficients):
        a = 0
        for c in reversed(coefficients):
            a = self.p * a + (c % self.p)
        return a

    def add(self, a, b):
        aa, bb = self.digits(a), self.digits(b)
        return self.encode([(x + y) % self.p for x, y in zip(aa, bb)])

    def neg(self, a):
        return self.encode([(-x) % self.p for x in self.digits(a)])

    def sub(self, a, b):
        return self.add(a, self.neg(b))

    def mul(self, a, b):
        aa, bb = self.digits(a), self.digits(b)
        work = [0] * (2 * self.degree - 1)
        for i, x in enumerate(aa):
            for j, y in enumerate(bb):
                work[i + j] = (work[i + j] + x * y) % self.p
        while len(work) > self.degree:
            leading = work[-1] % self.p
            shift = len(work) - 1 - self.degree
            if leading:
                for j, c in enumerate(self.modulus):
                    work[shift + j] = (work[shift + j] - leading * c) % self.p
            work.pop()
        return self.encode(work)

    def power(self, a, exponent):
        result = self.one
        base = a
        while exponent:
            if exponent & 1:
                result = self.mul(result, base)
            base = self.mul(base, base)
            exponent >>= 1
        return result

    def inv(self, a):
        assert a != self.zero
        return self.power(a, self.q - 2)


FIELDS = {
    2: FiniteField(2, [0, 1]),
    3: FiniteField(3, [0, 1]),
    4: FiniteField(2, [1, 1, 1]),       # X^2 + X + 1
    5: FiniteField(5, [0, 1]),
    7: FiniteField(7, [0, 1]),
    8: FiniteField(2, [1, 1, 0, 1]),    # X^3 + X + 1
    9: FiniteField(3, [1, 0, 1]),       # X^2 + 1
}


def monomial_exponents(r, degree):
    """All exponent vectors in r variables of the given total degree."""
    out = []

    def visit(prefix, remaining):
        if len(prefix) == r - 1:
            out.append(tuple(prefix + [remaining]))
            return
        for exponent in range(remaining + 1):
            visit(prefix + [exponent], remaining - exponent)

    visit([], degree)
    return out


def evaluate_monomial(field, exponents, point):
    value = field.one
    for exponent, coordinate in zip(exponents, point):
        value = field.mul(value, field.power(coordinate, exponent))
    return value


def rref_nullspace(field, matrix, column_count):
    """Return (rank, nullspace basis) using exact field arithmetic."""
    a = [row[:] for row in matrix]
    row_count = len(a)
    pivot_columns = []
    pivot_row = 0
    for column in range(column_count):
        selected = next((r for r in range(pivot_row, row_count)
                         if a[r][column] != field.zero), None)
        if selected is None:
            continue
        a[pivot_row], a[selected] = a[selected], a[pivot_row]
        scale = field.inv(a[pivot_row][column])
        a[pivot_row] = [field.mul(scale, x) for x in a[pivot_row]]
        for r in range(row_count):
            if r == pivot_row or a[r][column] == field.zero:
                continue
            factor = a[r][column]
            a[r] = [field.sub(x, field.mul(factor, y))
                    for x, y in zip(a[r], a[pivot_row])]
        pivot_columns.append(column)
        pivot_row += 1
        if pivot_row == row_count:
            break
    pivots = set(pivot_columns)
    free_columns = [c for c in range(column_count) if c not in pivots]
    basis = []
    for free in free_columns:
        vector = [field.zero] * column_count
        vector[free] = field.one
        for r, pivot in enumerate(pivot_columns):
            value = field.zero
            for c in free_columns:
                value = field.add(value, field.mul(a[r][c], vector[c]))
            vector[pivot] = field.neg(value)
        basis.append(vector)
    return len(pivot_columns), basis


def check_case(field, r, degree):
    exponents = monomial_exponents(r, degree)
    points = list(product(range(field.q), repeat=r))
    matrix = [[evaluate_monomial(field, e, point) for e in exponents]
              for point in points]
    rank, nullspace = rref_nullspace(field, matrix, len(exponents))
    for vector in nullspace:
        assert any(x != field.zero for x in vector)
        for row in matrix:
            value = field.zero
            for coefficient, entry in zip(vector, row):
                value = field.add(value, field.mul(coefficient, entry))
            assert value == field.zero
    return len(exponents), rank, len(nullspace), nullspace


def main():
    lines = ["q\tr\tD\tmonomials\trank\tnullity\tprediction"]
    for q, field in FIELDS.items():
        # Keep the exact elimination registry small; the proof covers all r.
        r_values = (2, 3) if q <= 5 else (2,)
        for r in r_values:
            for degree in range(1, q + 2):
                columns, rank, nullity, _ = check_case(field, r, degree)
                if degree <= q:
                    prediction = "full-rank"
                    assert rank == columns and nullity == 0, (q, r, degree, rank, columns)
                else:
                    prediction = "sharp-counterexample"
                    assert nullity >= 1, (q, r, degree)
                lines.append(f"{q}\t{r}\t{degree}\t{columns}\t{rank}\t{nullity}\t{prediction}")

    # Independently check the explicit degree-(q+1) polynomial
    # x_1^q x_2 - x_1 x_2^q on every point of F_q^2.
    for q, field in FIELDS.items():
        for x, y in product(range(q), repeat=2):
            left = field.mul(field.power(x, q), y)
            right = field.mul(x, field.power(y, q))
            assert field.sub(left, right) == field.zero
    lines.append("All rank, nullspace, and explicit sharpness assertions passed.")
    output = "\n".join(lines) + "\n"
    Path("finite-field-registry.txt").write_text(output, encoding="utf-8")
    print(output, end="")


if __name__ == "__main__":
    main()
