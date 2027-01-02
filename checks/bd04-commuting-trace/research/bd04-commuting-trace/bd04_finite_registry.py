#!/usr/bin/env python3
"""Exact BD-04 tests on M_m(F_q), including non-prime finite fields.

For q=p^r and p>n, traces of n-additive maps are homogeneous degree-n
polynomial maps over F_p.  This program compares the space C of commuting
such traces with the space S of standard forms.  It uses only integer
arithmetic modulo p.  Commuting polynomials are reduced by x_i^p=x_i,
so their coefficients give exactly the equations obtained by evaluating at
every matrix, including when n+1=p.

The quadratic field F_{p^2} is F_p[u]/(u^2-rho), where rho is an exact
nonsquare modulo p.  No randomness or floating-point arithmetic is used.
"""

import argparse
import itertools
import json
from pathlib import Path

import numpy as np


class FiniteField:
    """F_p or F_{p^2}, with elements encoded as nonnegative integers."""

    def __init__(self, p, r):
        assert r in (1, 2)
        self.p = p
        self.r = r
        self.q = p ** r
        if r == 1:
            self.rho = None
            self.scalar_basis = [1]
        else:
            self.rho = next(a for a in range(2, p)
                            if all((x * x) % p != a for x in range(p)))
            # Encoding a+b*u is a+p*b.  Thus 1 and u are 1 and p.
            self.scalar_basis = [1, p]
        self.add_table = [[self._add(x, y) for y in range(self.q)]
                          for x in range(self.q)]
        self.mul_table = [[self._mul(x, y) for y in range(self.q)]
                          for x in range(self.q)]

    def _add(self, x, y):
        if self.r == 1:
            return (x + y) % self.p
        a, b = self.components(x)
        c, d = self.components(y)
        return (a + c) % self.p + self.p * ((b + d) % self.p)

    def _mul(self, x, y):
        if self.r == 1:
            return (x * y) % self.p
        a, b = self.components(x)
        c, d = self.components(y)
        real = (a * c + self.rho * b * d) % self.p
        imag = (a * d + b * c) % self.p
        return real + self.p * imag

    def add(self, x, y):
        return self.add_table[x][y]

    def mul(self, x, y):
        return self.mul_table[x][y]

    def neg(self, x):
        if self.r == 1:
            return (-x) % self.p
        a, b = self.components(x)
        return ((-a) % self.p) + self.p * ((-b) % self.p)

    def components(self, x):
        if self.r == 1:
            return (x,)
        b, a = divmod(x, self.p)
        return (a, b)

    def u_power(self, h):
        assert 0 <= h < self.r
        return self.scalar_basis[h]

    def description(self):
        if self.r == 1:
            return f"F_{self.p}"
        return f"F_{self.p}^2 = F_{self.p}[u]/(u^2-{self.rho})"


def exponent_add(a, b):
    return tuple(x + y for x, y in zip(a, b))


def monomials(d, degree):
    """All exponent vectors of the given total degree, in a fixed order."""
    answer = []
    for chosen in itertools.combinations_with_replacement(range(d), degree):
        alpha = [0] * d
        for variable in chosen:
            alpha[variable] += 1
        answer.append(tuple(alpha))
    return answer


def zero_poly_matrix(m, d):
    zero = (0,) * d
    return [[{} for _ in range(m)] for _ in range(m)]


def constant_poly_matrix(entries, d):
    m = len(entries)
    zero = (0,) * d
    return [[({zero: entries[i][j]} if entries[i][j] else {})
             for j in range(m)] for i in range(m)]


def identity_poly_matrix(m, d, field):
    return constant_poly_matrix(
        [[1 if i == j else 0 for j in range(m)] for i in range(m)], d)


def linear_coordinate_matrix(m, d, field):
    """Generic matrix X, with F_p coordinates as polynomial variables."""
    r = field.r
    X = zero_poly_matrix(m, d)
    for i in range(m):
        for j in range(m):
            for h in range(r):
                variable = (i * m + j) * r + h
                alpha = [0] * d
                alpha[variable] = 1
                X[i][j][tuple(alpha)] = field.u_power(h)
    return X


def infer_dimension(*matrices):
    for matrix in matrices:
        for row in matrix:
            for entry in row:
                if entry:
                    return len(next(iter(entry)))
    raise ValueError("Cannot infer dimension from entirely zero matrices")


def poly_matrix_mul(A, B, field):
    m = len(A)
    d = infer_dimension(A, B)
    C = zero_poly_matrix(m, d)
    for i in range(m):
        for j in range(m):
            target = C[i][j]
            for k in range(m):
                for a, ca in A[i][k].items():
                    for b, cb in B[k][j].items():
                        gamma = exponent_add(a, b)
                        value = field.mul(ca, cb)
                        new_value = field.add(target.get(gamma, 0), value)
                        if new_value:
                            target[gamma] = new_value
                        elif gamma in target:
                            del target[gamma]
    return C


def poly_matrix_sub(A, B, field):
    m = len(A)
    d = infer_dimension(A, B)
    C = zero_poly_matrix(m, d)
    for i in range(m):
        for j in range(m):
            target = C[i][j]
            for source, sign in ((A[i][j], 1), (B[i][j], -1)):
                for alpha, coefficient in source.items():
                    value = coefficient if sign == 1 else field.neg(coefficient)
                    new_value = field.add(target.get(alpha, 0), value)
                    if new_value:
                        target[alpha] = new_value
                    elif alpha in target:
                        del target[alpha]
    return C


def poly_matrix_scale_shift(A, alpha, scalar, field):
    """Multiply by scalar*x^alpha."""
    m = len(A)
    d = len(alpha)
    C = zero_poly_matrix(m, d)
    for i in range(m):
        for j in range(m):
            for beta, coefficient in A[i][j].items():
                gamma = exponent_add(alpha, beta)
                C[i][j][gamma] = field.mul(scalar, coefficient)
    return C


def matrix_polynomial_powers(X, n, field):
    m = len(X)
    d = len(next(iter(X[0][0])))
    powers = [identity_poly_matrix(m, d, field)]
    for _ in range(n):
        powers.append(poly_matrix_mul(powers[-1], X, field))
    return powers


def polynomial_matrix_vector(P, monomial_index, output_dimension, field):
    """Convert an F_q-coefficient matrix polynomial to F_p coordinates."""
    m = len(P)
    r = field.r
    monomial_count = len(monomial_index)
    vector = np.zeros(output_dimension * monomial_count, dtype=np.int64)
    for i in range(m):
        for j in range(m):
            for alpha, coefficient in P[i][j].items():
                column_block = monomial_index[alpha]
                for h, value in enumerate(field.components(coefficient)):
                    output = (i * m + j) * r + h
                    vector[output * monomial_count + column_block] = value % field.p
    return vector


def build_standard_generators(m, n, field, powers, monomial_index):
    """Basis generators for all standard forms, over F_p."""
    d = m * m * field.r
    output_dimension = d
    generators = []
    labels = []
    zero = (0,) * d

    # lambda_0 X^n, with lambda_0 in F_q.
    for scalar in field.scalar_basis:
        P = poly_matrix_scale_shift(powers[n], zero, scalar, field)
        generators.append(polynomial_matrix_vector(
            P, monomial_index, output_dimension, field))
        labels.append(("lambda0", scalar))

    # lambda_i(X) X^(n-i), with lambda_i an arbitrary homogeneous
    # degree-i polynomial map into F_q over F_p.
    for i in range(1, n + 1):
        for alpha in monomials(d, i):
            for scalar in field.scalar_basis:
                P = poly_matrix_scale_shift(powers[n - i], alpha, scalar, field)
                generators.append(polynomial_matrix_vector(
                    P, monomial_index, output_dimension, field))
                labels.append(("lambda", i, alpha, scalar))
    return np.array(generators, dtype=np.int64), labels


def reduce_exponents(alpha, p):
    """Reduce a polynomial function on F_p^d by x_i^p=x_i."""
    reduced = list(alpha)
    for i, exponent in enumerate(reduced):
        while exponent >= p:
            exponent -= p - 1
        reduced[i] = exponent
    return tuple(reduced)


def build_commuting_constraints(m, n, field, X, monomials_n):
    """Exact function coefficients of [t(X),X] for every basis trace t."""
    d = m * m * field.r
    r = field.r
    monomial_count = len(monomials_n)
    variable_count = d * monomial_count
    rows = {}

    for output in range(d):
        entry_index, h = divmod(output, r)
        i, j = divmod(entry_index, m)
        E_entries = [[0 for _ in range(m)] for _ in range(m)]
        E_entries[i][j] = field.u_power(h)
        E = constant_poly_matrix(E_entries, d)
        EX = poly_matrix_mul(E, X, field)
        XE = poly_matrix_mul(X, E, field)
        commutator = poly_matrix_sub(EX, XE, field)

        for alpha_index, alpha in enumerate(monomials_n):
            column = output * monomial_count + alpha_index
            for a in range(m):
                for b in range(m):
                    for beta, coefficient in commutator[a][b].items():
                        gamma = reduce_exponents(exponent_add(alpha, beta), field.p)
                        for k, value in enumerate(field.components(coefficient)):
                            value %= field.p
                            if not value:
                                continue
                            row_output = (a * m + b) * r + k
                            key = (gamma, row_output)
                            row = rows.setdefault(key, {})
                            row[column] = (row.get(column, 0) + value) % field.p
                            if row[column] == 0:
                                del row[column]
    keys = sorted(rows)
    matrix = np.zeros((len(keys), variable_count), dtype=np.int64)
    for row_index, key in enumerate(keys):
        for column, value in rows[key].items():
            matrix[row_index, column] = value
    return matrix, keys


def rref(matrix, p):
    """Reduced row echelon form over F_p using exact integer arithmetic."""
    A = np.array(matrix, dtype=np.int64, copy=True) % p
    row_count, column_count = A.shape
    pivots = []
    rank = 0
    for column in range(column_count):
        candidates = np.flatnonzero(A[rank:, column])
        if candidates.size == 0:
            continue
        pivot = rank + int(candidates[0])
        if pivot != rank:
            A[[rank, pivot]] = A[[pivot, rank]]
        inverse = pow(int(A[rank, column]), p - 2, p)
        A[rank] = (A[rank] * inverse) % p
        affected = np.flatnonzero(A[:, column])
        affected = affected[affected != rank]
        if affected.size:
            factors = A[affected, column].copy()
            A[affected] = (A[affected] - factors[:, None] * A[rank]) % p
        pivots.append(column)
        rank += 1
        if rank == row_count:
            break
    return A[:rank], pivots


def nullspace_from_rref(R, pivots, column_count, p):
    pivot_set = set(pivots)
    free = [c for c in range(column_count) if c not in pivot_set]
    basis = np.zeros((len(free), column_count), dtype=np.int64)
    for k, column in enumerate(free):
        basis[k, column] = 1
    if free:
        for row, pivot in enumerate(pivots):
            basis[:, pivot] = (-(basis[:, free] @ R[row, free])) % p
    return basis, free


def reduce_by_row_space(vector, R, pivots, p):
    remainder = np.array(vector, dtype=np.int64, copy=True) % p
    for row, pivot in enumerate(pivots):
        factor = int(remainder[pivot])
        if factor:
            remainder = (remainder - factor * R[row]) % p
    return remainder


def monomial_string(alpha, d, m, r):
    names = []
    for variable, exponent in enumerate(alpha):
        if not exponent:
            continue
        entry, h = divmod(variable, r)
        i, j = divmod(entry, m)
        coordinate = f"x_{i + 1}{j + 1},{h}"
        names.append(coordinate if exponent == 1 else f"{coordinate}^{exponent}")
    return "*".join(names) if names else "1"


def run(m, p, r, n, output_dir):
    assert n >= 1 and p > n, "Traces of n-additive maps require p>n here"
    field = FiniteField(p, r)
    d = m * m * r
    monomials_n = monomials(d, n)
    monomial_index_n = {alpha: i for i, alpha in enumerate(monomials_n)}
    variable_count = d * len(monomials_n)
    print(f"Field {field.description()}, matrices M_{m}, n={n}")
    print(f"F_p coordinate dimension d={d}; ambient dimension={variable_count}")
    print(f"Degree-{n} monomials: {len(monomials_n)}")

    X = linear_coordinate_matrix(m, d, field)
    powers = matrix_polynomial_powers(X, n, field)
    standard, labels = build_standard_generators(
        m, n, field, powers, monomial_index_n)
    print(f"Standard generators: {len(standard)}")
    constraints, constraint_keys = build_commuting_constraints(
        m, n, field, X, monomials_n)
    print(f"Commuting constraint matrix: {constraints.shape}")

    constraint_rref, constraint_pivots = rref(constraints, p)
    rank_constraints = len(constraint_pivots)
    dimension_c = variable_count - rank_constraints
    print(f"rank constraints={rank_constraints}; dim C={dimension_c}")

    standard_rref, standard_pivots = rref(standard, p)
    dimension_s = len(standard_pivots)
    print(f"dim S={dimension_s}; dim C-dim S={dimension_c - dimension_s}")

    # Every standard form commutes, so S subset C is automatic.  Check it
    # computationally as well before interpreting any dimension gap.
    noncommuting_standard = 0
    for generator in standard:
        if np.any((constraints @ generator) % p):
            noncommuting_standard += 1
    print(f"Standard generators failing commuting equations: {noncommuting_standard}")
    assert noncommuting_standard == 0

    result = {
        "m": m, "p": p, "r": r, "q": field.q, "n": n,
        "field": field.description(), "rho": field.rho,
        "ambient_dimension": variable_count,
        "constraint_shape": list(constraints.shape),
        "rank_constraints": rank_constraints,
        "dim_C": dimension_c, "dim_S": dimension_s,
        "gap": dimension_c - dimension_s,
        "standard_generators": len(standard),
    }

    if dimension_c > dimension_s:
        commuting_basis, free = nullspace_from_rref(
            constraint_rref, constraint_pivots, variable_count, p)
        assert commuting_basis.shape[0] == dimension_c
        assert not np.any((constraints @ commuting_basis.T) % p)
        extra = None
        extra_index = None
        for index, vector in enumerate(commuting_basis):
            remainder = reduce_by_row_space(vector, standard_rref, standard_pivots, p)
            if np.any(remainder):
                extra = vector
                extra_index = index
                break
        assert extra is not None
        assert not np.any((constraints @ extra) % p)
        assert np.any(reduce_by_row_space(extra, standard_rref, standard_pivots, p))
        terms = []
        monomial_count = len(monomials_n)
        for output in range(d):
            for alpha_index, alpha in enumerate(monomials_n):
                value = int(extra[output * monomial_count + alpha_index])
                if value:
                    terms.append({
                        "output_coordinate": output,
                        "coefficient_mod_p": value,
                        "monomial": monomial_string(alpha, d, m, r),
                        "alpha": list(alpha),
                    })
        result["counterexample_basis_index"] = extra_index
        result["counterexample_term_count"] = len(terms)
        result["counterexample_terms"] = terms
        print(f"COUNTEREXAMPLE: C not subset S; extracted {len(terms)} terms")
    else:
        print("No dimension gap: all commuting traces in this exact space are standard")

    output_dir.mkdir(parents=True, exist_ok=True)
    stem = f"m{m}_p{p}_r{r}_n{n}"
    (output_dir / f"{stem}.json").write_text(json.dumps(result, indent=2) + "\n")
    np.savez_compressed(output_dir / f"{stem}_exact_matrices.npz",
                        constraints=constraints,
                        constraint_rref=constraint_rref,
                        constraint_pivots=np.array(constraint_pivots),
                        standard=standard,
                        standard_rref=standard_rref,
                        standard_pivots=np.array(standard_pivots))
    return result


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--m", type=int, default=2)
    parser.add_argument("--p", type=int, default=5)
    parser.add_argument("--r", type=int, default=2, choices=(1, 2))
    parser.add_argument("--n", type=int, default=3)
    parser.add_argument("--output-dir", default=".")
    args = parser.parse_args()
    run(args.m, args.p, args.r, args.n, Path(args.output_dir))


if __name__ == "__main__":
    main()
