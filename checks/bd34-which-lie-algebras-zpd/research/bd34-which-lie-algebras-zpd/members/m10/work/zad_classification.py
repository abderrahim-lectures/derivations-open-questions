#!/usr/bin/env python3
"""Exact checks for two-dimensional modules over [h,e] = e.

All computations use integers modulo a prime p; there is no floating point and
no randomness.  The census enumerates every ordered pair (B,E) of 2 by 2
matrices over F_p satisfying BE-EB=E, computes ker(H tensor V -> V), and
computes the span of all decomposable zero-action tensors by exhaustive
enumeration.  It also checks explicit non-zpd alternating-form certificates.
"""

from collections import Counter
from itertools import product


def add(x, y, p):
    return (x + y) % p


def sub(x, y, p):
    return (x - y) % p


def mat_mul(A, B, p):
    return tuple(
        tuple(sum(A[i][k] * B[k][j] for k in range(2)) % p for j in range(2))
        for i in range(2)
    )


def mat_sub(A, B, p):
    return tuple(tuple((A[i][j] - B[i][j]) % p for j in range(2)) for i in range(2))


def mat_vec(A, v, p):
    return tuple(sum(A[i][j] * v[j] for j in range(2)) % p for i in range(2))


def mat_vec_sub(u, v, p):
    return tuple((u[i] - v[i]) % p for i in range(2))


def rank(rows, p):
    """Exact row rank over F_p."""
    A = [list(row) for row in rows if any(x % p for x in row)]
    if not A:
        return 0
    ncols = len(A[0])
    r = 0
    for c in range(ncols):
        pivot = next((i for i in range(r, len(A)) if A[i][c] % p), None)
        if pivot is None:
            continue
        A[r], A[pivot] = A[pivot], A[r]
        inv = pow(A[r][c] % p, -1, p)
        A[r] = [(x * inv) % p for x in A[r]]
        for i in range(len(A)):
            if i != r and A[i][c] % p:
                factor = A[i][c] % p
                A[i] = [(A[i][j] - factor * A[r][j]) % p for j in range(ncols)]
        r += 1
        if r == len(A):
            break
    return r


def matrices(p):
    return [
        ((a, b), (c, d))
        for a, b, c, d in product(range(p), repeat=4)
    ]


def action_matrix(B, E, alpha, beta, p):
    return tuple(
        tuple((alpha * B[i][j] + beta * E[i][j]) % p for j in range(2))
        for i in range(2)
    )


def action_map_matrix(B, E, p):
    """Columns are h*v1, h*v2, e*v1, e*v2 in V."""
    columns = [
        mat_vec(B, (1, 0), p),
        mat_vec(B, (0, 1), p),
        mat_vec(E, (1, 0), p),
        mat_vec(E, (0, 1), p),
    ]
    return tuple(tuple(columns[j][i] for j in range(4)) for i in range(2))


def module_dimensions(B, E, p):
    """Return (dim M_V, dim span K_V), by exhaustive exact enumeration."""
    T = action_map_matrix(B, E, p)
    dim_m = 4 - rank(T, p)
    decomposable_zero_action = []
    for alpha, beta, s, t in product(range(p), repeat=4):
        A = action_matrix(B, E, alpha, beta, p)
        if mat_vec(A, (s, t), p) == (0, 0):
            # Coordinates in h*v1, h*v2, e*v1, e*v2.
            decomposable_zero_action.append((alpha * s, alpha * t, beta * s, beta * t))
    dim_s = rank(decomposable_zero_action, p)
    assert dim_s <= dim_m
    return dim_m, dim_s


def scalar_on_vector(B, v, p):
    """Return a with Bv=av, or None if v is not an eigenvector."""
    Bv = mat_vec(B, v, p)
    for i in range(2):
        if v[i] % p:
            a = (Bv[i] * pow(v[i], -1, p)) % p
            if Bv == ((a * v[0]) % p, (a * v[1]) % p):
                return a
            return None
    raise ValueError("zero vector has no eigenvalue")


def classify_pair(B, E, p):
    """Return (category, parameter, predicted_zad), using the proved normal forms."""
    Z = ((0, 0), (0, 0))
    if E == Z:
        return "E=0", None, True
    E2 = mat_mul(E, E, p)
    if E2 == Z:
        kernel = [
            v for v in product(range(p), repeat=2)
            if v != (0, 0) and mat_vec(E, v, p) == (0, 0)
        ]
        assert kernel
        v1 = kernel[0]
        a = scalar_on_vector(B, v1, p)
        assert a is not None, "ker E is not B-invariant"
        return "nilpotent E", a, a in (0, 1)
    # The proof says this case occurs only in characteristic 2, with E^2=delta*I.
    assert p == 2, (p, B, E, E2)
    delta = E2[0][0]
    assert delta != 0 and E2 == ((delta, 0), (0, delta))
    assert (E[0][0] * E[1][1] - E[0][1] * E[1][0]) % p != 0
    return "invertible E (char 2)", delta, False


def census(p):
    counts = Counter()
    parameters = Counter()
    examples = {}
    total = 0
    for B in matrices(p):
        for E in matrices(p):
            if mat_sub(mat_mul(B, E, p), mat_mul(E, B, p), p) != E:
                continue
            total += 1
            category, parameter, predicted = classify_pair(B, E, p)
            dim_m, dim_s = module_dimensions(B, E, p)
            actual = dim_m == dim_s
            assert actual == predicted, (p, B, E, category, parameter, dim_m, dim_s, predicted)
            counts[(category, actual)] += 1
            parameters[(category, parameter, actual)] += 1
            examples.setdefault((category, parameter, actual), (B, E, dim_m, dim_s))
    return total, counts, parameters, examples


# Lie-algebra certificate utilities.  Basis order is h,e,v1,v2.
def basis_vector(i):
    x = [0, 0, 0, 0]
    x[i] = 1
    return tuple(x)


def lie_bracket(x, y, B, E, p):
    alpha, beta = x[0], x[1]
    gamma, delta = y[0], y[1]
    u = x[2:4]
    w = y[2:4]
    X = action_matrix(B, E, alpha, beta, p)
    Y = action_matrix(B, E, gamma, delta, p)
    v = mat_vec_sub(mat_vec(X, w, p), mat_vec(Y, u, p), p)
    return (0, (alpha * delta - beta * gamma) % p, v[0], v[1])


def alternating_value(phi, x, y, p):
    value = 0
    for (i, j), coefficient in phi.items():
        value += coefficient * (x[i] * y[j] - x[j] * y[i])
    return value % p


def wedge_bracket(wedge, B, E, p):
    result = [0, 0, 0, 0]
    for (i, j), coefficient in wedge.items():
        bracket = lie_bracket(basis_vector(i), basis_vector(j), B, E, p)
        for k in range(4):
            result[k] = (result[k] + coefficient * bracket[k]) % p
    return tuple(result)


def wedge_value(phi, wedge, p):
    return sum(coefficient * phi.get(pair, 0) for pair, coefficient in wedge.items()) % p


def check_certificate(B, E, p, phi, wedge):
    """Exhaustively verify phi on all commuting pairs and on the M' witness."""
    elements = list(product(range(p), repeat=4))
    commuting_pairs = 0
    for x in elements:
        for y in elements:
            if lie_bracket(x, y, B, E, p) == (0, 0, 0, 0):
                commuting_pairs += 1
                assert alternating_value(phi, x, y, p) == 0, (p, x, y)
    assert wedge_bracket(wedge, B, E, p) == (0, 0, 0, 0)
    assert wedge_value(phi, wedge, p) != 0
    return commuting_pairs


def certificate_checks():
    results = {}
    # Nilpotent non-zad normal form with a=2 over F3 (also a=1/2 mod 3).
    p = 3
    a = 2
    B = ((a, 0), (0, (a - 1) % p))
    E = ((0, 1), (0, 0))
    phi = {(0, 2): 1}  # h^* wedge v1^*
    wedge = {(0, 2): 1, (1, 3): (-a) % p}
    results["nilpotent_a2_F3"] = check_certificate(B, E, p, phi, wedge)

    # Characteristic-2 invertible-E normal form with a=0, delta=1 over F2.
    p = 2
    B = ((0, 0), (0, 1))
    E = ((0, 1), (1, 0))
    phi = {(0, 3): 1}  # h^* wedge v2^*
    wedge = {(0, 3): 1, (1, 2): 1}
    results["invertible_F2"] = check_certificate(B, E, p, phi, wedge)
    return results


def main():
    for p in (2, 3):
        total, counts, parameters, examples = census(p)
        print(f"F_{p}: {total} ordered matrix pairs satisfying [B,E]=E")
        for key in sorted(counts, key=str):
            print(f"  {key}: {counts[key]}")
        print("  parameters (category, parameter, zad): count")
        for key in sorted(parameters, key=str):
            print(f"    {key}: {parameters[key]}")
        print("  examples (B,E,dim M,dim span K):")
        for key in sorted(examples, key=str):
            print(f"    {key}: {examples[key]}")
    certificates = certificate_checks()
    for name, count in certificates.items():
        print(f"certificate {name}: verified on {count} commuting ordered pairs; M' witness nonzero")
    print("ALL EXACT CHECKS PASSED")


if __name__ == "__main__":
    main()
