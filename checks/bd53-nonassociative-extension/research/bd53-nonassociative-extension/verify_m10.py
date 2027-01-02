#!/usr/bin/env python3
"""Deterministic exact checks for BD-53 boundary formulas.

Only integer arithmetic modulo a prime is used. There is no randomness and no
floating point. Run with `python3 verify.py`.
"""
from itertools import product


def add(x, y, p):
    return tuple((a + b) % p for a, b in zip(x, y))


def neg(x, p):
    return tuple((-a) % p for a in x)


def sub(x, y, p):
    return add(x, neg(y, p), p)


def scale(c, x, p):
    return tuple((c * a) % p for a in x)


def mul(x, y, n, p):
    return tuple(
        sum(x[i * n + k] * y[k * n + j] for k in range(n)) % p
        for i in range(n) for j in range(n)
    )


def comm(x, y, n, p):
    return sub(mul(x, y, n, p), mul(y, x, n, p), p)


def transpose(x, n):
    return tuple(x[j * n + i] for i in range(n) for j in range(n))


def identity(n, p):
    return tuple(1 if i == j else 0 for i in range(n) for j in range(n))


def zero(n):
    return (0,) * (n * n)


def elements(n, p):
    return [tuple(v) for v in product(range(p), repeat=n * n)]


def matrix_units(n, p):
    return [tuple(1 if (i, j) == (r, s) else 0
                  for i in range(n) for j in range(n))
            for r in range(n) for s in range(n)]


def sl_basis(n, p):
    """Off-diagonal units, then E_ii-E_(n-1)(n-1), i<n-1."""
    out = []
    for i in range(n):
        for j in range(n):
            if i != j:
                out.append(tuple(1 if (r, s) == (i, j) else 0
                                 for r in range(n) for s in range(n)))
    for i in range(n - 1):
        out.append(tuple((1 if (r, s) == (i, i) else 0) -
                         (1 if (r, s) == (n - 1, n - 1) else 0)
                         for r in range(n) for s in range(n)))
    return [tuple(c % p for c in z) for z in out]


def sl_coords(z, n):
    """Coordinates in sl_basis; input must have trace zero."""
    out = []
    for i in range(n):
        for j in range(n):
            if i != j:
                out.append(z[i * n + j])
    out.extend(z[i * n + i] for i in range(n - 1))
    return out


def eval_functional(coeffs, z, n, p):
    return sum(c * zc for c, zc in zip(coeffs, sl_coords(z, n))) % p


def rank_mod(rows, p):
    """Exact Gaussian rank over F_p (forward elimination only)."""
    a = [list(row) for row in rows]
    if not a:
        return 0
    m, n = len(a), len(a[0])
    rank = 0
    for col in range(n):
        pivot = next((r for r in range(rank, m) if a[r][col] % p), None)
        if pivot is None:
            continue
        a[rank], a[pivot] = a[pivot], a[rank]
        inv = pow(a[rank][col], -1, p)
        a[rank] = [(v * inv) % p for v in a[rank]]
        prow = a[rank]
        for r in range(rank + 1, m):
            c = a[r][col] % p
            if c:
                row = a[r]
                for j in range(col, n):
                    row[j] = (row[j] - c * prow[j]) % p
        rank += 1
        if rank == m:
            break
    return rank


def check_nonvanishing(n, p):
    """Check U(z)=a*z+eta(z)*1 on sl_n against the proved scalar criterion."""
    basis = sl_basis(n, p)
    d = len(basis)
    assert d > 1
    eye = identity(n, p)
    central = (n % p == 0)
    tested = 0
    for a in range(p):
        for coeffs in product(range(p), repeat=d):
            cols = []
            for z in basis:
                eta_z = eval_functional(coeffs, z, n, p)
                cols.append(add(scale(a, z, p), scale(eta_z, eye, p), p))
            rows = [[cols[j][i] for j in range(d)] for i in range(n * n)]
            actual = (rank_mod(rows, p) == d)
            eta_one = eval_functional(coeffs, eye, n, p) if central else 0
            expected = (a != 0 and (not central or (a + eta_one) % p != 0))
            assert actual == expected, (n, p, a, coeffs, actual, expected)
            tested += 1
    return tested


def brace_transpose(x, y, n, p):
    return sub(mul(transpose(x, n), transpose(y, n), n, p),
               mul(transpose(y, n), transpose(x, n), n, p), p)


def check_transpose(p, full_pairs=True):
    n = 2
    xs = elements(n, p)
    units = matrix_units(n, p)
    eye = identity(n, p)
    pair_count = 0
    pairs = product(xs, repeat=2) if full_pairs else product(units, repeat=2)
    for x, y in pairs:
        assert (comm(x, y, n, p) == zero(n)) == (brace_transpose(x, y, n, p) == zero(n))
        pair_count += 1
    triple_count = 0
    # Jacobi is trilinear, so matrix-unit triples suffice in every case.
    for x, y, z in product(units, repeat=3):
        j = add(add(brace_transpose(brace_transpose(x, y, n, p), z, n, p),
                    brace_transpose(brace_transpose(z, x, n, p), y, n, p), p),
                brace_transpose(brace_transpose(y, z, n, p), x, n, p), p)
        assert j == zero(n), (p, x, y, z, j)
        triple_count += 1
    # Non-representability is a bilinear identity, hence matrix-unit pairs suffice.
    basis = sl_basis(n, p)
    d = len(basis)
    representations = 0
    for lam in range(p):
        for coeffs in product(range(p), repeat=d):
            good = True
            for x, y in product(units, repeat=2):
                c = comm(x, y, n, p)
                rhs = add(scale(lam, c, p),
                          scale(eval_functional(coeffs, c, n, p), eye, p), p)
                if brace_transpose(x, y, n, p) != rhs:
                    good = False
                    break
            if good:
                representations += 1
    assert representations == 0, (p, representations)
    return pair_count, triple_count, representations


def check_combined_product():
    """Corollary 9.20 converse with nonzero tau and sigma, over F_3."""
    n, p = 2, 3
    xs = elements(n, p)
    eye = identity(n, p)

    def tau(x):
        return (x[0] + 2 * x[3]) % p

    def sigma(x, y):
        return (x[1] * y[2] + x[2] * y[1]) % p

    def star(x, y):
        # alpha_1=1, alpha_2=0, delta=0.
        out = mul(x, y, n, p)
        out = add(out, scale(tau(x), y, p), p)
        out = add(out, scale(tau(y), x, p), p)
        return add(out, scale(sigma(x, y), eye, p), p)

    def brace(x, y):
        return sub(star(x, y), star(y, x), p)

    pairs = 0
    for x, y in product(xs, repeat=2):
        assert (comm(x, y, n, p) == zero(n)) == (brace(x, y) == zero(n))
        pairs += 1
    for x in xs:
        xx = star(x, x)
        assert star(xx, x) == star(x, xx)
    triples = 0
    # The Jacobi expression is trilinear, so matrix-unit triples suffice.
    for x, y, z in product(matrix_units(n, p), repeat=3):
        j = add(add(brace(brace(x, y), z), brace(brace(z, x), y), p),
                brace(brace(y, z), x), p)
        assert j == zero(n)
        triples += 1
    return pairs, len(xs), triples


def check_char2_product():
    """A represented Lie-admissible product in characteristic 2."""
    n, p = 2, 2
    xs = elements(n, p)
    units = matrix_units(n, p)
    eye = identity(n, p)

    def gamma(z):
        return z[1]  # gamma(I)=0; lambda+gamma(I)=1.

    def star(x, y):
        xy = mul(x, y, n, p)
        return add(xy, scale(gamma(xy), eye, p), p)

    def brace(x, y):
        return sub(star(x, y), star(y, x), p)

    for x, y in product(units, repeat=2):
        c = comm(x, y, n, p)
        assert brace(x, y) == add(c, scale(gamma(c), eye, p), p)
    pairs = 0
    for x, y in product(xs, repeat=2):
        assert (comm(x, y, n, p) == zero(n)) == (brace(x, y) == zero(n))
        pairs += 1
    triples = 0
    for x, y, z in product(xs, repeat=3):
        j = add(add(brace(brace(x, y), z), brace(brace(z, x), y), p),
                brace(brace(y, z), x), p)
        assert j == zero(n)
        triples += 1
    return pairs, triples


def main():
    total = 0
    for n, p in [(2, 2), (2, 3), (2, 5), (2, 7), (3, 2), (3, 3), (4, 2)]:
        count = check_nonvanishing(n, p)
        total += count
        print(f"nonvanishing M_{n}(F_{p}): {count} scalar/functional cases, rank criterion agrees")
    print(f"nonvanishing total: {total} cases")

    for p in [2, 3, 5, 7]:
        pairs, triples, representations = check_transpose(p, full_pairs=(p <= 5))
        print(f"transpose M_2(F_{p}): comm-iff {pairs} pairs, Jacobi {triples} unit triples, representations={representations}")

    pairs, squares, triples = check_combined_product()
    print(f"combined formula M_2(F_3): comm-iff {pairs} pairs, third-power {squares} elements, Jacobi {triples} triples")

    pairs, triples = check_char2_product()
    print(f"represented char-2 product M_2(F_2): comm-iff {pairs} pairs, Jacobi {triples} triples")
    print("ALL EXACT CHECKS PASSED")


if __name__ == "__main__":
    main()
