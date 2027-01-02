#!/usr/bin/env python3
"""Exact exhaustive checks for the commutative three-term PS identity.

For A = F_p and a = b = 1, the identity is
    x F(y,z) + E(x) y G(z) + H(x,y) z = 0.
We enumerate every pair (E,G), solve the resulting affine linear system for
(F,H) by deterministic Gaussian elimination over F_p, and check every solution
against the normal form proved in commutative_domain.md.

No randomness or floating-point arithmetic is used.
"""

from collections import Counter
from itertools import product


def solve_affine(rows, n, p):
    """Return (particular, homogeneous basis), or None, over F_p."""
    a = [[v % p for v in row] for row in rows]
    pivot_cols = []
    r = 0
    for c in range(n):
        k = next((k for k in range(r, len(a)) if a[k][c]), None)
        if k is None:
            continue
        a[r], a[k] = a[k], a[r]
        inv = pow(a[r][c], -1, p)
        a[r] = [(v * inv) % p for v in a[r]]
        for k in range(len(a)):
            if k != r and a[k][c]:
                factor = a[k][c]
                a[k] = [(u - factor * v) % p for u, v in zip(a[k], a[r])]
        pivot_cols.append(c)
        r += 1
        if r == len(a):
            break
    for row in a:
        if not any(row[:n]) and row[n]:
            return None
    particular = [0] * n
    for i, c in enumerate(pivot_cols):
        particular[c] = a[i][n]
    free_cols = [c for c in range(n) if c not in pivot_cols]
    basis = []
    for free in free_cols:
        v = [0] * n
        v[free] = 1
        for i, c in enumerate(pivot_cols):
            v[c] = (-a[i][free]) % p
        basis.append(v)
    return particular, basis


def normal_form(F, E, G, H, p):
    """The exact normal-form predicate from the classification theorem."""
    star = range(1, p)
    d, e = E[1], G[1]
    h = H[p]  # H(1,0)
    # Boundary conditions, including all multiply-zero cases.
    for z in range(p):
        if E[0] * (G[z] - e * z) % p:
            return False
        if (F[z] + h * z) % p:  # a F(0,z) = -b h z
            return False
    for x in range(p):
        if G[0] * (E[x] - d * x) % p:
            return False
        if (H[x * p] - h * x) % p:
            return False
    for y in range(p):
        if (H[y] + E[0] * e * y) % p:  # b H(0,y) = -E(0)e y
            return False
        if (F[y * p] + d * G[0] * y) % p:  # a F(y,0) = -d G(0)y
            return False

    type_i = all(E[x] == d * x % p for x in star)
    if type_i:
        for x in star:
            for y in star:
                v = H[p + y]  # v(y) = H(1,y)
                if H[x * p + y] != x * v % p:
                    type_i = False
        for y in star:
            v = H[p + y]
            for z in star:
                if (F[y * p + z] + z * v + d * y * G[z]) % p:
                    type_i = False

    type_ii = all(G[z] == e * z % p for z in star)
    if type_ii:
        for y in star:
            w = F[y * p + 1]  # w(y) = F(y,1)
            for z in star:
                if F[y * p + z] != z * w % p:
                    type_ii = False
            for x in star:
                if (H[x * p + y] + x * w + e * y * E[x]) % p:
                    type_ii = False
    return type_i or type_ii


def identity_holds(F, E, G, H, p):
    return all(
        (x * F[y * p + z] + E[x] * y * G[z] + H[x * p + y] * z) % p == 0
        for x, y, z in product(range(p), repeat=3)
    )


def generated_normal_forms(E, G, p):
    """Generate precisely the (F,H) supplied by Theorem 3 for fixed E,G."""
    star = list(range(1, p))
    d, e = E[1], G[1]
    linear_e = all(E[x] == d * x % p for x in star)
    linear_g = all(G[z] == e * z % p for z in star)
    compatible = all(E[0] * (G[z] - e * z) % p == 0 for z in range(p))
    compatible &= all(G[0] * (E[x] - d * x) % p == 0 for x in range(p))
    if not compatible or not (linear_e or linear_g):
        return set()
    answer = set()
    for h in range(p):
        for parameters in product(range(p), repeat=p - 1):
            F, H = [0] * (p * p), [0] * (p * p)
            if linear_e:  # Type I; v(y) = parameters[y-1]
                for y in star:
                    v = parameters[y - 1]
                    for z in star:
                        F[y * p + z] = (-z * v - d * y * G[z]) % p
                    for x in star:
                        H[x * p + y] = x * v % p
            else:  # Type II; w(y) = parameters[y-1]
                for y in star:
                    w = parameters[y - 1]
                    for z in star:
                        F[y * p + z] = z * w % p
                    for x in star:
                        H[x * p + y] = (-x * w - e * y * E[x]) % p
            for y in range(p):
                H[y] = -E[0] * e * y % p
                F[y * p] = -d * G[0] * y % p
            for x in range(p):
                H[x * p] = h * x % p
            for z in range(p):
                F[z] = -h * z % p
            answer.add((tuple(F), tuple(H)))
    return answer


def check(p):
    n = 2 * p * p
    total = 0
    dimension_counts = Counter()
    consistent_pairs = 0
    checked_normal_forms = 0
    functions = list(product(range(p), repeat=p))
    for E in functions:
        for G in functions:
            rows = []
            for x, y, z in product(range(p), repeat=3):
                row = [0] * (n + 1)
                row[y * p + z] = x  # F(y,z)
                row[p * p + x * p + y] = z  # H(x,y)
                row[n] = -E[x] * y * G[z]
                rows.append(row)
            solved = solve_affine(rows, n, p)
            if solved is None:
                assert not generated_normal_forms(E, G, p)
                continue
            particular, basis = solved
            consistent_pairs += 1
            dimension_counts[len(basis)] += 1
            actual = set()
            for coefficients in product(range(p), repeat=len(basis)):
                values = particular[:]
                for coefficient, vector in zip(coefficients, basis):
                    if coefficient:
                        values = [(u + coefficient * v) % p for u, v in zip(values, vector)]
                F, H = values[:p * p], values[p * p:]
                assert identity_holds(F, E, G, H, p)
                assert normal_form(F, E, G, H, p), (p, F, E, G, H)
                actual.add((tuple(F), tuple(H)))
                checked_normal_forms += 1
            generated = generated_normal_forms(E, G, p)
            assert actual == generated, (p, E, G)
            assert len(actual) == p ** p
            total += p ** len(basis)
    return {
        "prime": p,
        "E_G_pairs": len(functions) ** 2,
        "consistent_E_G_pairs": consistent_pairs,
        "solution_count": total,
        "affine_dimensions_by_E_G_pair": dict(sorted(dimension_counts.items())),
        "solutions_explicitly_checked": checked_normal_forms,
    }


if __name__ == "__main__":
    for prime in (2, 3):
        print(check(prime))
