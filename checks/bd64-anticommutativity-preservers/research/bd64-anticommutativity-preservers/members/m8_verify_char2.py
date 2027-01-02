#!/usr/bin/env python3
"""Exact certificates for characteristic-two central perturbations on M_n(F_2).

Matrices are bit vectors in row-major order. All arithmetic is integer/XOR/parity
arithmetic over F_2; no floating point or randomized tests are used.
"""

import argparse
import json


def parity(x):
    return x.bit_count() & 1


def identity(n):
    return sum(1 << (i * n + i) for i in range(n))


def unit(n, i, j):
    return 1 << (i * n + j)


def mul(a, b, n):
    """Product of two bit-packed matrices over F_2."""
    out = 0
    for i in range(n):
        for k in range(n):
            if (a >> (i * n + k)) & 1:
                for j in range(n):
                    if (b >> (k * n + j)) & 1:
                        out ^= 1 << (i * n + j)
    return out


def matrix_rows(a, n):
    return [[(a >> (i * n + j)) & 1 for j in range(n)] for i in range(n)]


def gf2_span(vectors, nbits):
    """Return a row-reduced basis and the full span of a set of bit vectors."""
    pivots = {}
    for v in vectors:
        w = v
        while w:
            p = w.bit_length() - 1
            if p in pivots:
                w ^= pivots[p]
            else:
                pivots[p] = w
                break
    basis = [pivots[p] for p in sorted(pivots, reverse=True)]
    reduced = list(basis)
    for i, v in enumerate(reduced):
        for j, w in enumerate(reduced):
            if i != j and (w >> (v.bit_length() - 1)) & 1:
                reduced[j] ^= v
    span = {0}
    for v in reduced:
        span |= {x ^ v for x in list(span)}
    assert len(span) == 1 << len(reduced)
    assert all(v < (1 << nbits) for v in span)
    return reduced, span


def check_dimension(n):
    size = 1 << (n * n)
    one = identity(n)
    diag = one
    e11 = unit(n, 0, 0)
    e12 = unit(n, 0, 1)
    example_f = e12

    products = [[0] * size for _ in range(size)]
    circ = [[0] * size for _ in range(size)]
    for a in range(size):
        for b in range(size):
            products[a][b] = mul(a, b, n)
    for a in range(size):
        for b in range(size):
            circ[a][b] = products[a][b] ^ products[b][a]

    def central_value(fmask, x):
        return one if parity(fmask & x) else 0

    def perturb(fmask, x):
        return x ^ central_value(fmask, x)

    # The advertised counterexample T(x)=x+x_12 I.
    t = [perturb(example_f, x) for x in range(size)]
    additivity_failures = 0
    jordan_identity_failures = 0
    involution_failures = 0
    for x in range(size):
        involution_failures += (t[t[x]] != x)
        for y in range(size):
            additivity_failures += (t[x ^ y] != (t[x] ^ t[y]))
            # Stronger than zero-Jordan preservation: T(x)oT(y)=xoy.
            jordan_identity_failures += (
                circ[t[x]][t[y]] != circ[x][y]
            )
    assert t[one] == one
    assert len(set(t)) == size

    # Explicit failure to be a Jordan homomorphism in Bresar's o-definition.
    lhs = t[circ[e11][e12]]
    rhs = circ[t[e11]][t[e12]]
    assert lhs != rhs
    assert circ[e11][e12] == e12
    assert lhs == (e12 ^ one)
    assert rhs == e12

    # Exhaustively identify the center; over F_2 it must be {0,I}.
    basis_units = [unit(n, i, j) for i in range(n) for j in range(n)]
    center = [
        z for z in range(size)
        if all(products[z][e] == products[e][z] for e in basis_units)
    ]
    assert center == [0, one]

    # Compute the commutator subspace exactly, using basis pairs, and confirm
    # that it is the trace-zero hyperplane.
    commutators = [circ[e][f] for e in basis_units for f in basis_units]
    comm_basis, comm_span = gf2_span(commutators, n * n)
    trace_zero = [x for x in range(size) if not parity(diag & x)]
    assert len(comm_span) == size // 2
    assert set(trace_zero) == comm_span
    assert all(parity(diag & z) == 0 for z in comm_span)

    # Classify every central functional f for this finite matrix algebra.
    total_functionals = size
    bijective = []
    jordan = []
    standard = []
    for fmask in range(total_functionals):
        image = [perturb(fmask, x) for x in range(size)]
        is_bijective = len(set(image)) == size
        is_jordan = all(
            image[circ[x][y]] == circ[image[x]][image[y]]
            for x in basis_units for y in basis_units
        )
        vanishes_on_comm = all(parity(fmask & z) == 0 for z in comm_basis)
        assert is_jordan == vanishes_on_comm
        assert vanishes_on_comm == (fmask in (0, diag))
        if is_bijective:
            bijective.append(fmask)
            assert parity(fmask & one) == 0
        else:
            assert parity(fmask & one) == 1
        if is_bijective and vanishes_on_comm:
            standard.append(fmask)
        if is_jordan:
            jordan.append(fmask)

    expected_bijective = size // 2
    expected_standard = 2 if n % 2 == 0 else 1
    assert len(bijective) == expected_bijective
    assert len(jordan) == 2
    assert len(standard) == expected_standard

    result = {
        "dimension_n": n,
        "field": "F_2",
        "matrix_count": size,
        "ordered_pairs_checked": size * size,
        "example": {
            "formula": "T(x)=x+x_12 I",
            "unital": True,
            "additive_failures": additivity_failures,
            "involution_failures": involution_failures,
            "bijective": True,
            "identity_Tx_o_Ty_equals_x_o_y_failures": jordan_identity_failures,
            "center_as_bit_packed_matrices": center,
            "jordan_failure_witness": {
                "x": matrix_rows(e11, n),
                "y": matrix_rows(e12, n),
                "x_o_y": matrix_rows(circ[e11][e12], n),
                "T(x_o_y)": matrix_rows(lhs, n),
                "T(x)_o_T(y)": matrix_rows(rhs, n),
            },
            "standard_lambda_sigma_possible": False,
            "reason_over_F_2": "lambda=0 is impossible since T is nonzero; lambda=1 would force T itself to preserve o, contradicted by the witness",
        },
        "commutator_subspace": {
            "dimension": len(comm_basis),
            "equals_trace_zero_hyperplane": True,
            "basis_bit_packed": comm_basis,
        },
        "all_central_perturbations": {
            "functional_count": total_functionals,
            "bijective_count": len(bijective),
            "jordan_count": len(jordan),
            "bijective_standard_count": len(standard),
            "bijective_nonstandard_count": len(bijective) - len(standard),
            "jordan_functionals_bit_packed": jordan,
            "bijective_standard_functionals_bit_packed": standard,
        },
    }
    assert additivity_failures == involution_failures == jordan_identity_failures == 0
    return result, t


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--dimensions", type=int, nargs="+", default=[2, 3])
    parser.add_argument("--map-table", help="optional TSV path for the 2x2 example")
    args = parser.parse_args()
    certificates = []
    map_t = None
    for n in args.dimensions:
        if n < 2 or n > 3:
            raise ValueError("this exhaustive script supports n=2 and n=3")
        certificate, t = check_dimension(n)
        certificates.append(certificate)
        if n == 2:
            map_t = t
    if args.map_table:
        if map_t is None:
            raise ValueError("include dimension 2 to request its map table")
        with open(args.map_table, "w", encoding="utf-8") as handle:
            handle.write("x_bit_packed\tx_matrix\tT(x)_bit_packed\tT(x)_matrix\n")
            for x, tx in enumerate(map_t):
                handle.write(
                    f"{x}\t{json.dumps(matrix_rows(x, 2), separators=(',', ':'))}\t"
                    f"{tx}\t{json.dumps(matrix_rows(tx, 2), separators=(',', ':'))}\n"
                )
    print(json.dumps({
        "arithmetic": "exact bit arithmetic over F_2; exhaustive ordered pairs",
        "certificates": certificates,
    }, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
