#!/usr/bin/env python3
"""Exact checks for the commutative m=3 product-separated classification.

Only integer arithmetic modulo q is used.  There is no randomness or floating
point.  Run with: python3 checker.py
"""

from itertools import product


def inv(a, q):
    assert 1 <= a < q
    for b in range(1, q):
        if a * b % q == 1:
            return b
    raise ValueError("not invertible")


def full_holds(flat, q, a, b):
    """Check a x F1(y,z) + E2(x) y F2(z) + E3(x,y) z b = 0."""
    q2 = q * q
    off_e2 = q2
    off_f2 = off_e2 + q
    off_e3 = off_f2 + q
    for x in range(q):
        e2 = flat[off_e2 + x]
        for y in range(q):
            e3 = flat[off_e3 + x * q + y]
            for z in range(q):
                f1 = flat[y * q + z]
                f2 = flat[off_f2 + z]
                if (a * x * f1 + e2 * y * f2 + e3 * z * b) % q:
                    return False
    return True


def full_family_a(q, a, b, d, e0, c0, ell, C, alpha):
    """Full Family A; C and alpha are tuples indexed by nonzero field elements."""
    u = range(1, q)
    if e0 * c0 % q:
        return None
    nvals = {e0 * C[z - 1] % q for z in u}
    if len(nvals) != 1:
        return None
    n = nvals.pop()
    k = d * c0 % q
    ia, ib = inv(a, q), inv(b, q)

    f1 = []
    for y in range(q):
        for z in range(q):
            if y and z:
                value = y * z * (alpha[y - 1] - d * ia * C[z - 1])
            elif y:
                value = -k * ia * y
            elif z:
                value = ell * ia * z
            else:
                value = 0
            f1.append(value % q)
    e2 = [(e0 if x == 0 else d * x) % q for x in range(q)]
    f2 = [(c0 if z == 0 else z * C[z - 1]) % q for z in range(q)]
    e3 = []
    for x in range(q):
        for y in range(q):
            if x and y:
                value = -a * ib * x * y * alpha[y - 1]
            elif x:
                value = -ell * ib * x
            elif y:
                value = -n * ib * y
            else:
                value = 0
            e3.append(value % q)
    return tuple(f1 + e2 + f2 + e3)


def full_family_b(q, a, b, c, e0, c0, ell, B, alpha):
    """Full Family B; B and alpha are tuples indexed by nonzero field elements."""
    u = range(1, q)
    if e0 * c0 % q:
        return None
    kvals = {B[x - 1] * c0 % q for x in u}
    if len(kvals) != 1:
        return None
    k = kvals.pop()
    n = e0 * c % q
    ia, ib = inv(a, q), inv(b, q)

    f1 = []
    for y in range(q):
        for z in range(q):
            if y and z:
                value = y * z * alpha[y - 1]
            elif y:
                value = -k * ia * y
            elif z:
                value = ell * ia * z
            else:
                value = 0
            f1.append(value % q)
    e2 = [(e0 if x == 0 else x * B[x - 1]) % q for x in range(q)]
    f2 = [(c0 if z == 0 else c * z) % q for z in range(q)]
    e3 = []
    for x in range(q):
        for y in range(q):
            if x and y:
                value = (-a * ib * x * y * alpha[y - 1]
                         - c * ib * x * y * B[x - 1])
            elif x:
                value = -ell * ib * x
            elif y:
                value = -n * ib * y
            else:
                value = 0
            e3.append(value % q)
    return tuple(f1 + e2 + f2 + e3)


def generate_full_families(q, a, b):
    u = list(range(1, q))
    functions = list(product(range(q), repeat=len(u)))
    family_a, family_b = set(), set()
    for d, e0, c0, ell in product(range(q), repeat=4):
        for C in functions:
            for alpha in functions:
                value = full_family_a(q, a, b, d, e0, c0, ell, C, alpha)
                if value is not None:
                    family_a.add(value)
    for c, e0, c0, ell in product(range(q), repeat=4):
        for B in functions:
            for alpha in functions:
                value = full_family_b(q, a, b, c, e0, c0, ell, B, alpha)
                if value is not None:
                    family_b.add(value)
    return family_a, family_b


def torus_holds(flat, q, a, b):
    """Check the normalized equation on (F^*)^3.

    Flat layout: A on (F^*)^2, B on F^*, C on F^*, D on (F^*)^2.
    """
    u = list(range(1, q))
    r = q - 1
    off_b = r * r
    off_c = off_b + r
    off_d = off_c + r
    for x in u:
        for y in u:
            for z in u:
                A = flat[(y - 1) * r + (z - 1)]
                B = flat[off_b + x - 1]
                C = flat[off_c + z - 1]
                D = flat[off_d + (x - 1) * r + (y - 1)]
                if (a * A + B * C + b * D) % q:
                    return False
    return True


def torus_family_a(q, a, b, d, C, alpha):
    u = list(range(1, q))
    r = q - 1
    ia, ib = inv(a, q), inv(b, q)
    A = tuple((alpha[y - 1] - d * ia * C[z - 1]) % q
              for y in u for z in u)
    B = (d % q,) * r
    C = tuple(C)
    D = tuple((-a * ib * alpha[y - 1]) % q for x in u for y in u)
    return A + B + C + D


def torus_family_b(q, a, b, c, B, alpha):
    u = list(range(1, q))
    r = q - 1
    ia, ib = inv(a, q), inv(b, q)
    A = tuple(alpha[y - 1] % q for y in u for z in u)
    B = tuple(B)
    C = (c % q,) * r
    D = tuple((-a * ib * alpha[y - 1] - c * ib * B[x - 1]) % q
              for x in u for y in u)
    return A + B + C + D


def generate_torus_families(q, a, b):
    functions = list(product(range(q), repeat=q - 1))
    family_a, family_b = set(), set()
    for d in range(q):
        for C in functions:
            for alpha in functions:
                family_a.add(torus_family_a(q, a, b, d, C, alpha))
    for c in range(q):
        for B in functions:
            for alpha in functions:
                family_b.add(torus_family_b(q, a, b, c, B, alpha))
    return family_a, family_b


def check_torus(q):
    """Exhaust all zero-preserving solutions; this is feasible for q=2,3."""
    r = q - 1
    size = 2 * r * r + 2 * r
    all_flat = list(product(range(q), repeat=size))
    print(f"F_{q}: {len(all_flat)} normalized assignments per endpoint pair")
    for a in range(1, q):
        for b in range(1, q):
            solutions = {flat for flat in all_flat if torus_holds(flat, q, a, b)}
            family_a, family_b = generate_torus_families(q, a, b)
            assert all(torus_holds(flat, q, a, b) for flat in family_a | family_b)
            assert solutions == family_a | family_b, (
                q, a, b, len(solutions), len(family_a), len(family_b),
                len(solutions - family_a - family_b),
                len((family_a | family_b) - solutions))
            print(f"  a={a}, b={b}: solutions={len(solutions)}, "
                  f"A={len(family_a)}, B={len(family_b)}, "
                  f"intersection={len(family_a & family_b)}; exact match")


def check_full(q, exhaustive):
    for a in range(1, q):
        for b in range(1, q):
            family_a, family_b = generate_full_families(q, a, b)
            families = family_a | family_b
            assert all(full_holds(flat, q, a, b) for flat in families)
            print(f"F_{q}, a={a}, b={b}: full family members checked: "
                  f"A={len(family_a)}, B={len(family_b)}, union={len(families)}")
            if exhaustive:
                size = 2 * q * q + 2 * q
                solutions = {flat for flat in product(range(q), repeat=size)
                             if full_holds(flat, q, a, b)}
                assert solutions == families, (
                    q, a, b, len(solutions), len(families),
                    len(solutions - families), len(families - solutions))
                print(f"  exhaustive arbitrary-map solutions={len(solutions)}; exact match")


def main():
    for q in (2, 3):
        check_torus(q)
    # All 2^12 arbitrary-map assignments for F_2; generated-family converse
    # checks for F_3 (full exhaustive enumeration there is intentionally not claimed).
    check_full(2, exhaustive=True)
    check_full(3, exhaustive=False)
    print("ALL EXACT CHECKS PASSED")


if __name__ == "__main__":
    main()
