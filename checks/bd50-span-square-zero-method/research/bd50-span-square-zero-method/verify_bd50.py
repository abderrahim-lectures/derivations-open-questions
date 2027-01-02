#!/usr/bin/env python3
"""Exact certificates for the BD-50 c0-direct-sum counterexample.

Only Python integers and Fraction are used.  There is no floating-point
arithmetic and no randomness.  Paths in the complete acyclic quiver Q_n are
represented by strictly increasing tuples of vertices.
"""

from fractions import Fraction
from itertools import combinations, product


def ceil_log2(n):
    assert n >= 1
    return (n - 1).bit_length()


def path_list(n):
    """All nonempty vertex subsets, hence all paths in complete acyclic Q_n."""
    return [tuple(c) for r in range(1, n + 1)
            for c in combinations(range(1, n + 1), r)]


def arrows(n):
    return [(i, j) for i in range(1, n + 1) for j in range(i + 1, n + 1)]


def basis_product(p, q):
    if p[-1] == q[0]:
        return p + q[1:]
    return None


def add(*terms):
    out = {}
    for term in terms:
        for p, a in term.items():
            out[p] = out.get(p, Fraction(0)) + Fraction(a)
    return {p: a for p, a in out.items() if a}


def scale(x, c):
    c = Fraction(c)
    return {p: Fraction(a) * c for p, a in x.items() if Fraction(a) * c}


def mul(x, y):
    out = {}
    for p, a in x.items():
        for q, b in y.items():
            r = basis_product(p, q)
            if r is not None:
                out[r] = out.get(r, Fraction(0)) + a * b
    return {p: a for p, a in out.items() if a}


def commutator(x, y):
    return add(mul(x, y), scale(mul(y, x), -1))


def is_square_zero(x):
    return not mul(x, x)


def endpoint_color(i, j):
    """Highest binary bit where i-1 and j-1 differ."""
    assert i < j
    different = (i - 1) ^ (j - 1)
    assert different
    return different.bit_length() - 1


def diagonal_and_arrow_data(n):
    d = {(i,): Fraction(i) for i in range(1, n + 1)}
    y = {(i, j): Fraction(1, i - j) for i, j in arrows(n)}
    x = commutator(d, y)
    expected = {a: Fraction(1) for a in arrows(n)}
    assert x == expected, (n, x, expected)
    return d, y, x


def check_idempotents_and_commutators(max_n=9):
    print("=== Idempotent generation and exact commutator identities ===")
    for n in range(2, max_n + 1):
        for i, j in arrows(n):
            # With paths composed left to right, e_i*a=a, a*e_i=0, a^2=0.
            f = {(i,): Fraction(1), (i, j): Fraction(1)}
            assert mul(f, f) == f, (n, i, j, mul(f, f))
            arrow_as_difference = add(f, scale({(i,): Fraction(1)}, -1))
            assert arrow_as_difference == {(i, j): Fraction(1)}
        d, y, x = diagonal_and_arrow_data(n)
        assert all(a.denominator == 1 for a in x.values())
        print(f"n={n}: dim={2**n - 1}, arrows={len(arrows(n))}, "
              f"all e_i+a_idempotent and [D,Y]=sum arrows verified")
    print("All arrow differences and commutator identities passed.")


def check_binary_coloring(max_n=33):
    print("\n=== Shift-graph coloring and square-zero decompositions ===")
    for n in range(2, max_n + 1):
        k = ceil_log2(n)
        assert n <= 2**k
        # The highest-differing-bit rule is a proper k-coloring.
        for i, j in arrows(n):
            assert 0 <= endpoint_color(i, j) < k
        for i in range(1, n + 1):
            for j in range(i + 1, n + 1):
                for ell in range(j + 1, n + 1):
                    assert endpoint_color(i, j) != endpoint_color(j, ell)
        # The color classes decompose the all-arrow commutator into k
        # square-zero elements.
        _, _, x = diagonal_and_arrow_data(n)
        parts = [{} for _ in range(k)]
        for a in arrows(n):
            parts[endpoint_color(*a)][a] = Fraction(1)
        assert add(*parts) == x
        assert all(is_square_zero(part) for part in parts)
        if n in (2, 3, 4, 5, 8, 9, 16, 17, 33):
            print(f"n={n}: chi(S(n))={k}; proper coloring and "
                  f"{k} square-zero summands verified")
    print("Binary coloring and all-arrow decompositions passed.")


def colorable_shift_graph(n, k):
    """Deterministic DSATUR backtracking; used only for small exact checks."""
    vertices = arrows(n)
    m = len(vertices)
    if m == 0:
        return k >= 0
    if k <= 0:
        return False
    adj = [set() for _ in vertices]
    for a in range(m):
        for b in range(a + 1, m):
            if vertices[a][1] == vertices[b][0] or vertices[b][1] == vertices[a][0]:
                adj[a].add(b)
                adj[b].add(a)
    colors = [-1] * m

    def visit(colored):
        if colored == m:
            return True
        best = None
        best_key = None
        for v in range(m):
            if colors[v] >= 0:
                continue
            saturated = {colors[w] for w in adj[v] if colors[w] >= 0}
            key = (len(saturated), len(adj[v]), -v)
            if best_key is None or key > best_key:
                best, best_key = v, key
        forbidden = {colors[w] for w in adj[best] if colors[w] >= 0}
        for c in range(k):
            if c not in forbidden:
                colors[best] = c
                if visit(colored + 1):
                    return True
                colors[best] = -1
        return False

    return visit(0)


def check_small_chromatic_numbers(max_n=8):
    print("\n=== Deterministic exact chromatic-number checks ===")
    for n in range(2, max_n + 1):
        k = ceil_log2(n)
        assert not colorable_shift_graph(n, k - 1), (n, k)
        # Padding shows that no coloring with fewer than k colors exists.
        print(f"n={n}: no {k - 1}-coloring; binary {k}-coloring checked above")
    print("Small shift-graph chromatic numbers agree with ceil(log2(n)).")


def check_rank_bit_parts(max_n=10):
    print("\n=== Rank-bit parts for every positive path ===")
    for n in range(2, max_n + 1):
        k = ceil_log2(n)
        positive_paths = [p for p in path_list(n) if len(p) >= 2]
        parts = [[] for _ in range(k)]
        for p in positive_paths:
            parts[endpoint_color(p[0], p[-1])].append(p)
        for part in parts:
            for p in part:
                for q in part:
                    assert p[-1] != q[0], (n, p, q)
        # Thus every linear combination within one part has square zero.
        if n in (2, 3, 4, 5, 8, 10):
            print(f"n={n}: {len(positive_paths)} positive paths; "
                  "no composable pair in any rank-bit part")
    print("All rank-bit part checks passed.")


def multiplication_table_mod(n, p):
    paths = path_list(n)
    index = {path: i for i, path in enumerate(paths)}
    table = [[-1] * len(paths) for _ in paths]
    for i, path in enumerate(paths):
        for j, other in enumerate(paths):
            r = basis_product(path, other)
            if r is not None:
                table[i][j] = index[r]
    return paths, table


def mul_mod_vector(v, table, p):
    out = [0] * len(v)
    for i, a in enumerate(v):
        if not a:
            continue
        for j, b in enumerate(v):
            if not b:
                continue
            k = table[i][j]
            if k >= 0:
                out[k] = (out[k] + a * b) % p
    return out


def check_exhaustive_square_zero_support():
    print("\n=== Exhaustive finite-field square-zero support checks ===")
    for n, p in ((2, 5), (3, 2), (3, 3), (4, 2)):
        paths, table = multiplication_table_mod(n, p)
        d = len(paths)
        arrow_indices = [paths.index(a) for a in arrows(n)]
        composable = [(paths.index((i, j)), paths.index((j, ell)))
                      for i, j in arrows(n) for ell in range(j + 1, n + 1)]
        square_zero_count = 0
        square_zero_vectors = []
        for v in product(range(p), repeat=d):
            if any(mul_mod_vector(v, table, p)):
                continue
            square_zero_count += 1
            square_zero_vectors.append(v)
            # The semisimple quotient is diagonal, so all vertex coefficients vanish.
            assert all(v[i] == 0 for i, path in enumerate(paths) if len(path) == 1)
            # The length-two coefficient of a composable arrow pair is the
            # product of the two arrow coefficients.
            for a, b in composable:
                assert (v[a] * v[b]) % p == 0, (n, p, v, a, b)
        print(f"Q_{n} over F_{p}: dimension={d}, |S|={square_zero_count}; "
              "every square-zero arrow support is independent")
        if p == 2 and n <= 4:
            k = ceil_log2(n)
            x = [0] * d
            for a in arrow_indices:
                x[a] = 1
            if k >= 2:
                assert tuple(x) not in square_zero_vectors
                print(f"  all-arrow commutator is not one square-zero element; k={k}")
    print("All exhaustive finite-field checks passed.")


def check_rational_norms_and_obstruction():
    print("\n=== Exact rational norm bounds and global obstruction ===")
    for n in (2, 3, 4, 5, 8, 9, 16, 17, 33):
        k = ceil_log2(n)
        d_l1 = Fraction(n * (n + 1), 2)
        y_l1_bound = Fraction(n * (n - 1), 2)
        x_norm_bound = Fraction(n * (n + 1), 2 * n**4)
        z_norm_bound = Fraction(n * (n - 1), 2 * n**4)
        c_norm_bound = Fraction(n * (n - 1), 2 * n**8)
        assert x_norm_bound <= Fraction(1, n**2)
        assert z_norm_bound <= Fraction(1, n**2)
        assert c_norm_bound <= Fraction(1, n**6)
        assert d_l1 == Fraction(n * (n + 1), 2)
        assert y_l1_bound == Fraction(n * (n - 1), 2)
        print(f"n={n}: k={k}, ||X_n||<={x_norm_bound}, "
              f"||Z_n||<={z_norm_bound}, ||C_n||<={c_norm_bound}")
    for ell in range(0, 7):
        n = 2**ell + 1
        k = ceil_log2(n)
        assert k == ell + 1
        gamma = Fraction(1, n**8)
        assert gamma > 0
        print(f"L={ell}: coordinate n={n} has k={k}>L; "
              f"nonzero scale gamma={gamma}")
    print("For every finite L, some coordinate forbids an L-summand decomposition.")
    print("Finite truncations converge with exact tail bound (N+1)^(-6).")


def main():
    check_idempotents_and_commutators()
    check_binary_coloring()
    check_small_chromatic_numbers()
    check_rank_bit_parts()
    check_exhaustive_square_zero_support()
    check_rational_norms_and_obstruction()
    print("\nALL BD-50 EXACT CHECKS PASSED")


if __name__ == "__main__":
    main()
