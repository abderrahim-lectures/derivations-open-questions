#!/usr/bin/env python3
"""Exact certificates for the normalized three-term product-separated FI.

No floating point, randomness, or external packages are used.
"""
from itertools import product


def check_f2_classification():
    """Exhaustively prove the classification over the prime field F_2."""
    R = (0, 1)
    one_maps = list(product(R, repeat=2))       # index: x
    two_maps = list(product(R, repeat=4))       # index: 2*x+y

    def sub(a, b):
        return (a - b) % 2

    def identity(F, G, H, K, x, y, z):
        return (x * F[2*y+z] + G[x] * y * H[z] + K[2*x+y] * z) % 2 == 0

    def nondegenerate_formula(U, H, q):
        c = H[1]
        D = tuple(sub(H[z], c * z) for z in R)
        assert any(D)
        G = tuple(x * q for x in R)
        F = tuple(sub(U[y] * z, q * y * D[z]) for y in R for z in R)
        K = tuple(sub(-x * U[y], x * q * y * c) for x in R for y in R)
        return F, G, H, K

    def degenerate_formula(U, c, G):
        H = tuple(c * z for z in R)
        F = tuple(U[y] * z for y in R for z in R)
        K = tuple(sub(-x * U[y], G[x] * y * c) for x in R for y in R)
        return F, G, H, K

    solutions = set()
    degenerate_count = 0
    nondegenerate_count = 0
    for F in two_maps:
        for G in one_maps:
            for H in one_maps:
                for K in two_maps:
                    if not all(identity(F, G, H, K, x, y, z)
                               for x in R for y in R for z in R):
                        continue
                    solutions.add((F, G, H, K))
                    U = (F[1], F[3])
                    c = H[1]
                    D = tuple(sub(H[z], c * z) for z in R)
                    if any(D):
                        nondegenerate_count += 1
                        expected = nondegenerate_formula(U, H, G[1])
                    else:
                        degenerate_count += 1
                        expected = degenerate_formula(U, c, G)
                    assert (F, G, H, K) == expected, ((F, G, H, K), expected)

    formulas = set()
    for U in one_maps:
        for H in one_maps:
            for q in R:
                c = H[1]
                D = tuple(sub(H[z], c * z) for z in R)
                if any(D):
                    item = nondegenerate_formula(U, H, q)
                    formulas.add(item)
                    F, G, H0, K = item
                    assert all(identity(F, G, H0, K, x, y, z)
                               for x in R for y in R for z in R)
        for c in R:
            for G in one_maps:
                item = degenerate_formula(U, c, G)
                formulas.add(item)
                F, G0, H, K = item
                assert all(identity(F, G0, H, K, x, y, z)
                           for x in R for y in R for z in R)

    assert solutions == formulas
    print("F_2: 4096 function tuples and 8 assignments per tuple checked")
    print("F_2: solutions =", len(solutions),
          "; degenerate =", degenerate_count,
          "; nondegenerate =", nondegenerate_count)
    print("F_2: formula set has", len(formulas),
          "elements and equals the exhaustive solution set")


def check_product_ring_counterexample():
    """Check the explicit example over F_2 x F_2 at all 64 assignments."""
    R = list(product((0, 1), repeat=2))
    zero = (0, 0)
    one = (1, 1)
    e1 = (1, 0)
    e2 = (0, 1)

    def add(a, b):
        return (a[0] ^ b[0], a[1] ^ b[1])

    def mul(a, b):
        return (a[0] & b[0], a[1] & b[1])

    F = lambda y, z: zero
    G = lambda x: e2
    H = lambda z: e1 if z == zero else zero
    K = lambda x, y: zero

    evaluations = 0
    for x in R:
        for y in R:
            for z in R:
                lhs = add(add(mul(x, F(y, z)), mul(mul(G(x), y), H(z))),
                          mul(K(x, y), z))
                assert lhs == zero, (x, y, z, lhs)
                evaluations += 1
    assert evaluations == 64

    c = H(one)
    assert c == zero
    D = lambda z: add(H(z), mul(c, z))  # subtraction is addition in characteristic 2
    assert D(zero) == e1 and D(one) == zero
    q = G(one)
    nondegenerate_conclusion = all(G(x) == mul(x, q) for x in R)
    degenerate_alternative = all(D(z) == zero for z in R)
    assert not nondegenerate_conclusion       # fails already at x=0
    assert not degenerate_alternative         # D(0)=e1
    assert mul(e2, e1) == zero
    print("F_2 x F_2: all 64 assignments satisfy the identity")
    print("F_2 x F_2: D(0)=(1,0), but G(0)=(0,1) != 0*q; both prime-ring alternatives fail")
    print("CERTIFICATES PASSED")


if __name__ == "__main__":
    check_f2_classification()
    check_product_ring_counterexample()
