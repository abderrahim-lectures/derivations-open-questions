#!/usr/bin/env python3
"""Independent exact recomputation for the zad classification.

This script deliberately does not import the production script and does not use
row reduction.  Over a prime field it constructs M_V as a finite set and builds
span K_V by closure under scalar multiplication and addition.  It also checks
the alternating certificates directly from coordinate bracket formulas.
"""

from itertools import product
from collections import Counter


def addv(u, v, p):
    return tuple((x + y) % p for x, y in zip(u, v))


def mulv(c, v, p):
    return tuple((c * x) % p for x in v)


def mv(A, v, p):
    return tuple(sum(A[i][j] * v[j] for j in range(2)) % p for i in range(2))


def mm(A, B, p):
    return tuple(tuple(sum(A[i][k] * B[k][j] for k in range(2)) % p for j in range(2)) for i in range(2))


def all_matrices(p):
    return [((a, b), (c, d)) for a, b, c, d in product(range(p), repeat=4)]


def action(B, E, x, v, p):
    alpha, beta = x
    return addv(mulv(alpha, mv(B, v, p), p), mulv(beta, mv(E, v, p), p), p)


def action_on_tensor_coordinates(B, E, z, p):
    p0, q0, r0, s0 = z
    return addv(mv(B, (p0, q0), p), mv(E, (r0, s0), p), p)


def tensor_coordinates(x, v):
    alpha, beta = x
    return (alpha * v[0], alpha * v[1], beta * v[0], beta * v[1])


def linear_span(generators, p):
    """Finite-set linear span, without matrices or rank computations."""
    span = {(0, 0, 0, 0)}
    for g in generators:
        g = tuple(x % p for x in g)
        span = {addv(z, mulv(c, g, p), p) for z in span for c in range(p)}
    return span


def module_answer_by_membership(B, E, p):
    domain = list(product(range(p), repeat=4))
    M = {z for z in domain if action_on_tensor_coordinates(B, E, z, p) == (0, 0)}
    generators = []
    for alpha, beta, s, t in product(range(p), repeat=4):
        if action(B, E, (alpha, beta), (s, t), p) == (0, 0):
            generators.append(tensor_coordinates((alpha, beta), (s, t)))
    S = linear_span(generators, p)
    assert S <= M
    return M <= S, len(M), len(S)


def category_and_parameter(B, E, p):
    Z = ((0, 0), (0, 0))
    if E == Z:
        return "E=0", None, True
    E2 = mm(E, E, p)
    if E2 == Z:
        for v in product(range(p), repeat=2):
            if v != (0, 0) and mv(E, v, p) == (0, 0):
                Bv = mv(B, v, p)
                for a in range(p):
                    if Bv == mulv(a, v, p):
                        return "nilpotent", a, a in (0, 1)
                raise AssertionError("kernel vector is not a B-eigenvector")
        raise AssertionError("nonzero nilpotent matrix has no kernel vector")
    assert p == 2
    delta = E2[0][0]
    assert delta and E2 == ((delta, 0), (0, delta))
    return "invertible", delta, False


def bracket(x, y, B, E, p, h_bracket_scale=1):
    """Direct coordinates in h,e,v1,v2; h_bracket_scale is 1 or 2."""
    alpha, beta, s, t = x
    gamma, delta, u, v = y
    first = action(B, E, (alpha, beta), (u, v), p)
    second = action(B, E, (gamma, delta), (s, t), p)
    return (
        0,
        (h_bracket_scale * (alpha * delta - beta * gamma)) % p,
        (first[0] - second[0]) % p,
        (first[1] - second[1]) % p,
    )


def check_form(B, E, p, form_pair, witness, h_bracket_scale=1):
    """form_pair=(i,j,c) gives c*(x_i*y_j-x_j*y_i)."""
    i, j, coefficient = form_pair
    elements = list(product(range(p), repeat=4))
    commuting = 0
    for x in elements:
        for y in elements:
            if bracket(x, y, B, E, p, h_bracket_scale) == (0, 0, 0, 0):
                commuting += 1
                value = coefficient * (x[i] * y[j] - x[j] * y[i])
                assert value % p == 0, (p, x, y)
    value = 0
    bracket_sum = [0, 0, 0, 0]
    for a, b, c in witness:
        x = tuple(1 if k == a else 0 for k in range(4))
        y = tuple(1 if k == b else 0 for k in range(4))
        value += c * coefficient * (x[i] * y[j] - x[j] * y[i])
        z = bracket(x, y, B, E, p, h_bracket_scale)
        bracket_sum = [bracket_sum[k] + c * z[k] for k in range(4)]
    assert all(z % p == 0 for z in bracket_sum)
    assert value % p != 0
    return commuting


def exact_log_dimension(size, p):
    """Return d with size=p**d, using integer arithmetic only."""
    d = 0
    power = 1
    while power < size:
        power *= p
        d += 1
    assert power == size
    return d


def main():
    expected = {
        2: {
            "total": 40,
            "counts": Counter({("E=0", None, True): 16, ("nilpotent", 0, True): 6,
                               ("nilpotent", 1, True): 6, ("invertible", 1, False): 12}),
        },
        3: {
            "total": 153,
            "counts": Counter({("E=0", None, True): 81, ("nilpotent", 0, True): 24,
                               ("nilpotent", 1, True): 24, ("nilpotent", 2, False): 24}),
        },
    }
    for p in (2, 3):
        total = 0
        counts = Counter()
        for B in all_matrices(p):
            for E in all_matrices(p):
                commutator = tuple(tuple((mm(B, E, p)[i][j] - mm(E, B, p)[i][j]) % p
                                         for j in range(2)) for i in range(2))
                if commutator != E:
                    continue
                total += 1
                category, parameter, predicted = category_and_parameter(B, E, p)
                actual, size_m, size_s = module_answer_by_membership(B, E, p)
                assert actual == predicted, (p, B, E, category, parameter, size_m, size_s)
                assert size_m == p ** exact_log_dimension(size_m, p)
                assert size_s == p ** exact_log_dimension(size_s, p)
                counts[(category, parameter, actual)] += 1
        assert total == expected[p]["total"], (p, total)
        assert counts == expected[p]["counts"], (p, counts)
        print(f"F_{p}: independent membership recomputation passed for {total} pairs; counts match")

    # Normalized nilpotent non-zad form a=2 over F3.
    count = check_form(((2, 0), (0, 1)), ((0, 1), (0, 0)), 3,
                       (0, 2, 1), [(0, 2, 1), (1, 3, -2)])
    assert count == 513
    print(f"F_3 nilpotent certificate: {count} commuting ordered pairs passed")

    # Original age(1) coordinates over F3, with [H,E]=2E.
    count = check_form(((1, 0), (0, -1)), ((0, 1), (0, 0)), 3,
                       (0, 2, 1), [(0, 2, 1), (1, 3, -1)], h_bracket_scale=2)
    assert count == 513
    print(f"F_3 original age(1) certificate: {count} commuting ordered pairs passed")

    # Invertible characteristic-two example over F2.
    count = check_form(((0, 0), (0, 1)), ((0, 1), (1, 0)), 2,
                       (0, 3, 1), [(0, 3, 1), (1, 2, 1)])
    assert count == 64
    print(f"F_2 invertible certificate: {count} commuting ordered pairs passed")
    print("INDEPENDENT EXACT RECOMPUTATION PASSED")


if __name__ == "__main__":
    main()
