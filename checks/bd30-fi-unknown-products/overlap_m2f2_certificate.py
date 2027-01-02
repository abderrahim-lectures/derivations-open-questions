#!/usr/bin/env python3
"""Exact classification of additive f,g on M_2(F_2) with f(x)xg(x)=0.

A matrix is a four-bit integer with bits ordered (11,12,21,22).  An
F_2-linear map is a 16-bit integer whose bit 4*out+in is the coefficient
of input basis matrix `in` in output basis matrix `out`.

The certificate has one line for every f whose g-nullspace is nonzero:
    f_hex dimension g_basis_hex_comma_separated
Every unlisted f has only g=0.  For listed f, the solution set is exactly
the span of the listed g basis vectors.  The f=0 line is included.

Usage: python3 m2f2_certificate.py generate|verify
All arithmetic is integer arithmetic modulo 2; there is no randomness.
"""
from pathlib import Path
import hashlib
import sys

ROOT = Path(__file__).resolve().parent
CERTIFICATE = ROOT / "overlap_m2f2_certificate.txt"


def mat_mul(a, b):
    """Multiply two bit-encoded 2x2 matrices over F_2."""
    A = ((a & 1, (a >> 1) & 1), ((a >> 2) & 1, (a >> 3) & 1))
    B = ((b & 1, (b >> 1) & 1), ((b >> 2) & 1, (b >> 3) & 1))
    C = [[0, 0], [0, 0]]
    for i in range(2):
        for j in range(2):
            for k in range(2):
                C[i][j] ^= A[i][k] & B[k][j]
    return C[0][0] | (C[0][1] << 1) | (C[1][0] << 2) | (C[1][1] << 3)


def map_columns(code):
    """Return the four output matrices on the four input basis matrices."""
    columns = []
    for inn in range(4):
        out = 0
        for j in range(4):
            if (code >> (4 * j + inn)) & 1:
                out |= 1 << j
        columns.append(out)
    return columns


def map_values(code):
    """Evaluate a linear map on all 16 matrices, using subset XOR sums."""
    columns = map_columns(code)
    values = [0] * 16
    for x in range(1, 16):
        bit = x & -x
        inn = bit.bit_length() - 1
        values[x] = values[x ^ bit] ^ columns[inn]
    return values


def basis_map_value(coefficient, x):
    """Evaluate the map having only coefficient `coefficient` equal to 1."""
    out, inn = divmod(coefficient, 4)
    return (1 << out) if ((x >> inn) & 1) else 0


# BASIS_PRODUCTS[a][x][c] = a * g_c(x), where g_c is one coefficient basis map.
# This lets the equation builder use direct matrix products rather than a
# hand-simplified coefficient formula.
BASIS_PRODUCTS = [
    [[mat_mul(a, basis_map_value(c, x)) for c in range(16)] for x in range(16)]
    for a in range(16)
]


def equations_for_f(f, values=None):
    """Return all 64 scalar equations in the 16 coefficients of g."""
    if values is None:
        values = map_values(f)
    rows = []
    for x in range(16):
        a = mat_mul(values[x], x)
        for out in range(4):
            row = 0
            for c in range(16):
                if (BASIS_PRODUCTS[a][x][c] >> out) & 1:
                    row |= 1 << c
            rows.append(row)
    return rows


def rref(rows):
    """Reduced row-echelon form over F_2; return (rank, pivots, rows)."""
    rows = list(rows)
    pivots = []
    rank = 0
    for col in range(16):
        pivot = next((i for i in range(rank, len(rows))
                      if (rows[i] >> col) & 1), None)
        if pivot is None:
            continue
        rows[rank], rows[pivot] = rows[pivot], rows[rank]
        for i in range(len(rows)):
            if i != rank and ((rows[i] >> col) & 1):
                rows[i] ^= rows[rank]
        pivots.append(col)
        rank += 1
        if rank == len(rows):
            break
    return rank, pivots, rows


def nullspace_basis(rows):
    rank, pivots, reduced = rref(rows)
    pivot_set = set(pivots)
    free_columns = [c for c in range(16) if c not in pivot_set]
    basis = []
    for free in free_columns:
        vector = 1 << free
        for i, pivot in enumerate(pivots):
            if (reduced[i] >> free) & 1:
                vector |= 1 << pivot
        basis.append(vector)
    assert len(basis) == 16 - rank
    return basis


def direct_check(f, g, f_values=None):
    """Exhaustively check one pair on all 16 input matrices."""
    if f_values is None:
        f_values = map_values(f)
    g_values = map_values(g)
    return all(mat_mul(mat_mul(f_values[x], x), g_values[x]) == 0
               for x in range(16))


def compute_certificate(direct=False):
    """Compute every f and its g-nullspace basis, with exact counts."""
    entries = []
    dimension_histogram = [0] * 17
    total_pairs = 0
    both_nonzero = 0
    for f in range(1 << 16):
        values = map_values(f)
        rows = equations_for_f(f, values)
        rank, _, _ = rref(rows)
        dimension = 16 - rank
        dimension_histogram[dimension] += 1
        total_pairs += 1 << dimension
        if f:
            both_nonzero += (1 << dimension) - 1
        if dimension:
            basis = nullspace_basis(rows)
            assert len(basis) == dimension
            assert len(set(basis)) == dimension
            if direct:
                for g in basis:
                    assert direct_check(f, g, values), (f, g)
            entries.append((f, basis))
    assert total_pairs == 149323
    assert both_nonzero == 18252
    assert dimension_histogram == [62763, 0, 2556, 0, 99, 0, 108, 0, 9,
                                   0, 0, 0, 0, 0, 0, 0, 1]
    return entries, dimension_histogram, total_pairs, both_nonzero


def certificate_text(entries):
    lines = [
        "# M_2(F_2): additive f,g with f(x)xg(x)=0",
        "# matrix bits=(11,12,21,22); map bit 4*out+in",
        "# columns: f_hex dimension comma_separated_g_basis_hex",
        "# unlisted f have only g=0; listed g solutions are the F_2-span",
    ]
    for f, basis in entries:
        lines.append(f"{f:04x} {len(basis)} " + ",".join(f"{g:04x}" for g in basis))
    return "\n".join(lines) + "\n"


def parse_certificate(text):
    entries = []
    for line in text.splitlines():
        if not line or line.startswith("#"):
            continue
        f_hex, dimension, basis_hex = line.split()
        f = int(f_hex, 16)
        basis = [int(g, 16) for g in basis_hex.split(",")]
        assert len(basis) == int(dimension)
        entries.append((f, basis))
    return entries


def main():
    mode = sys.argv[1] if len(sys.argv) > 1 else "verify"
    if mode == "generate":
        entries, histogram, total, both = compute_certificate(direct=True)
        text = certificate_text(entries)
        CERTIFICATE.write_text(text)
        print(f"wrote {CERTIFICATE.name}: {len(entries)} lines, "
              f"{len(text.encode())} bytes")
    elif mode == "verify":
        text = CERTIFICATE.read_text()
        recorded = parse_certificate(text)
        entries, histogram, total, both = compute_certificate(direct=True)
        assert recorded == entries, "certificate differs from recomputation"
        assert text == certificate_text(entries), "noncanonical certificate"
        print(f"verified {len(entries)} certificate lines and every basis pair")
    else:
        raise SystemExit("usage: python3 m2f2_certificate.py generate|verify")
    print("nullity histogram:", histogram)
    print("total additive pairs:", total)
    print("pairs with both maps nonzero:", both)
    print("sha256:", hashlib.sha256(CERTIFICATE.read_bytes()).hexdigest())


if __name__ == "__main__":
    main()
