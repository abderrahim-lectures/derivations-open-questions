#!/usr/bin/env python3
"""Exact BD-96 checks for the two-point chain (upper-triangular 2x2 matrices).

Basis order is (e_11, e_12, e_22). No floating point or randomness is used.
The program enumerates every invertible linear map, checks the strong
commutativity condition on every pair of algebra elements, enumerates every
shift matrix and every unit, and either exhibits a normalizing shift/unit or
proves that none exists for a particular map.
"""
from itertools import product
import json
import sys

BASIS = ((0, 0), (0, 1), (1, 1))
NAMES = ("e1", "e12", "e2")
D = 3


def add(a, b, p):
    return tuple((x + y) % p for x, y in zip(a, b))


def sub(a, b, p):
    return tuple((x - y) % p for x, y in zip(a, b))


def scale(c, a, p):
    return tuple(c * x % p for x in a)


def mul(a, b, p):
    """Multiply in T_2, with coordinates (diagonal 1, radical, diagonal 2)."""
    x, u, y = a
    z, v, w = b
    return (x * z % p, (x * v + u * w) % p, y * w % p)


def comm(a, b, p):
    return sub(mul(a, b, p), mul(b, a, p), p)


def unit(p):
    return (1, 0, 1)


def inverse_unit(a, p):
    x, u, y = a
    if x % p == 0 or y % p == 0:
        raise ValueError("not a unit")
    xi = pow(x, -1, p)
    yi = pow(y, -1, p)
    return (xi, -xi * u * yi % p, yi)


def conjugate(u, a, p):
    return mul(mul(u, a, p), inverse_unit(u, p), p)


def apply(columns, a, p):
    """Apply a linear map whose columns are the images of the basis vectors."""
    out = (0, 0, 0)
    for c, b in zip(a, columns):
        if c % p:
            out = add(out, scale(c, b, p), p)
    return out


def rank(columns, p):
    rows = [[columns[c][r] % p for c in range(D)] for r in range(D)]
    r = 0
    for c in range(D):
        pivot = next((i for i in range(r, D) if rows[i][c] % p), None)
        if pivot is None:
            continue
        rows[r], rows[pivot] = rows[pivot], rows[r]
        z = pow(rows[r][c], -1, p)
        rows[r] = [x * z % p for x in rows[r]]
        for i in range(D):
            if i != r and rows[i][c] % p:
                z = rows[i][c]
                rows[i] = [(x - z * y) % p for x, y in zip(rows[i], rows[r])]
        r += 1
    return r


def elements(p):
    return list(product(range(p), repeat=D))


def is_strong(columns, p, elts=None):
    """Check [phi(a),phi(b)]=0 iff [a,b]=0 for all a,b, exhaustively."""
    if elts is None:
        elts = elements(p)
    images = [apply(columns, a, p) for a in elts]
    for i, a in enumerate(elts):
        for j, b in enumerate(elts):
            if (comm(a, b, p) == (0, 0, 0)) != (comm(images[i], images[j], p) == (0, 0, 0)):
                return False
    return True


def shift_columns(alpha, p):
    """Return columns of S_alpha; alpha has two rows (D coordinates) and 3 columns."""
    cols = []
    for j in range(D):
        b = [0, 0, 0]
        b[j] = 1
        b[0] = (b[0] + alpha[0][j]) % p
        b[2] = (b[2] + alpha[1][j]) % p
        cols.append(tuple(b))
    return tuple(cols)


def alpha_apply(alpha, a, p):
    return (sum(alpha[0][j] * a[j] for j in range(D)) % p,
            0,
            sum(alpha[1][j] * a[j] for j in range(D)) % p)


def source_equations(alpha, p):
    """Directly check Proposition 2.4 (5)-(9) for the one-cover two-chain."""
    # Only (7), (8), (9) are non-vacuous for T_2.
    e1, r, e2 = ((1, 0, 0), (0, 1, 0), (0, 0, 1))
    a1, ar, a2 = [alpha_apply(alpha, e, p) for e in (e1, r, e2)]
    if comm(a1, r, p) != comm(r, a2, p):  # (7)
        return False
    if comm(a1, r, p) == scale(-1, r, p):  # (8)
        return False
    adelta = add(a1, a2, p)
    if adelta == scale(-1, unit(p), p):  # (9)
        return False
    return True


def preserves_D(columns, p):
    # D is span(e1,e2), so both images must have zero e12 coordinate.
    return columns[0][1] % p == 0 and columns[2][1] % p == 0


def inner_columns(u, p):
    return tuple(conjugate(u, tuple(int(i == j) for i in range(D)), p) for j in range(D))


def matmul_columns(outer, inner, p):
    return tuple(apply(outer, b, p) for b in inner)


def fmt_vec(v):
    return "(" + ",".join(str(x) for x in v) + ")"


def fmt_map(columns):
    return "; ".join(f"{NAMES[j]} -> {fmt_vec(columns[j])}" for j in range(D))


def run(p):
    elts = elements(p)
    units = [a for a in elts if a[0] % p and a[2] % p]
    inners = [(u, inner_columns(u, p)) for u in units]

    alphas = []
    for flat in product(range(p), repeat=6):
        alpha = (flat[:3], flat[3:])
        if not source_equations(alpha, p):
            continue
        s = shift_columns(alpha, p)
        if rank(s, p) == D and is_strong(s, p, elts):
            alphas.append((alpha, s))
    # Put the identity shift first to make normalization searches short.
    alphas.sort(key=lambda item: any(item[0][i][j] % p for i in range(2) for j in range(3)))

    invertible = []
    strong = []
    for cols in product(elts, repeat=D):
        if rank(cols, p) != D:
            continue
        invertible.append(cols)
        if is_strong(cols, p, elts):
            strong.append(cols)

    failures = []
    witnesses = {}
    shift_trials = 0
    for index, phi in enumerate(strong):
        found = None
        for alpha, s in alphas:
            sphi = matmul_columns(s, phi, p)
            for u, inner in inners:
                shift_trials += 1
                candidate = matmul_columns(inner, sphi, p)
                if preserves_D(candidate, p):
                    found = (alpha, u, candidate)
                    break
            if found is not None:
                break
        if found is None:
            failures.append(phi)
        elif index < 5 or not preserves_D(phi, p):
            witnesses[index] = (phi, found)

    out = {
        "field": f"F_{p}",
        "dimension": D,
        "algebra_elements": len(elts),
        "invertible_linear_maps": len(invertible),
        "bijective_strong_commutativity_preservers": len(strong),
        "bijective_strong_shifts": len(alphas),
        "units": len(units),
        "inner_automorphisms": len(inners),
        "normalized_maps": len(strong) - len(failures),
        "counterexamples": len(failures),
        "shift_inner_pairs_tested_until_first_witness": shift_trials,
        "failure_maps": [fmt_map(phi) for phi in failures],
        "sample_witnesses": [
            {
                "phi": fmt_map(data[0]),
                "alpha_rows_D_then_columns_e1_e12_e2": data[1][0],
                "unit_coordinates_e1_e12_e2": data[1][1],
                "normalized_map": fmt_map(data[1][2]),
            }
            for data in witnesses.values()
        ],
    }
    return out


def main():
    p = int(sys.argv[1]) if len(sys.argv) > 1 else 2
    if p not in (2, 3):
        raise SystemExit("this exhaustive script supports p=2 or p=3")
    print(json.dumps(run(p), indent=2))


if __name__ == "__main__":
    main()
