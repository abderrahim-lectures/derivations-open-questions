#!/usr/bin/env python3
"""Exact exhaustive certificates for the maps in arbitrary_maps.md.

Only integer/tuple arithmetic is used. There is no random sampling and no
floating-point arithmetic. Run with: python3 verify_scalar_twists.py
"""
from itertools import product


class PrimeField:
    def __init__(self, p):
        self.p = p
        self.elements = tuple(range(p))
        self.zero = 0
        self.one = 1 % p

    def add(self, a, b):
        return (a + b) % self.p

    def mul(self, a, b):
        return (a * b) % self.p

    def name(self):
        return f"F_{self.p}"


class F4:
    """F_2[w]/(w^2+w+1), encoded as 0,1,w=2,w+1=3."""
    elements = (0, 1, 2, 3)
    zero = 0
    one = 1

    def add(self, a, b):
        return a ^ b

    def mul(self, a, b):
        table = (
            (0, 0, 0, 0),
            (0, 1, 2, 3),
            (0, 2, 3, 1),
            (0, 3, 1, 2),
        )
        return table[a][b]

    def name(self):
        return "F_4"


def matrix_zero(field, n):
    return (field.zero,) * (n * n)


def matrix_one(field, n):
    return tuple(field.one if i == j else field.zero
                 for i in range(n) for j in range(n))


def matrix_add(field, n, x, y):
    return tuple(field.add(a, b) for a, b in zip(x, y))


def mat_mul(field, n, x, y):
    # Repeated field addition also works for the non-prime field F4.
    entries = []
    for i in range(n):
        for j in range(n):
            value = field.zero
            for k in range(n):
                value = field.add(value, field.mul(x[i*n+k], y[k*n+j]))
            entries.append(value)
    return tuple(entries)


def jordan(field, n, x, y):
    return matrix_add(field, n, mat_mul(field, n, x, y),
                      mat_mul(field, n, y, x))


def is_scalar(field, n, x):
    a = x[0]
    for i in range(n):
        for j in range(n):
            expected = a if i == j else field.zero
            if x[i*n+j] != expected:
                return False
    return True


def scalar(field, n, a):
    return tuple(a if i == j else field.zero
                 for i in range(n) for j in range(n))


def scalar_twist(field, n, f, x):
    if is_scalar(field, n, x):
        return scalar(field, n, f[x[0]])
    return x


def e_matrix(field, n, i, j):
    x = [field.zero] * (n*n)
    x[i*n+j] = field.one
    return tuple(x)


def pretty(x, n):
    return "[" + "; ".join(str(x[i*n:(i+1)*n]) for i in range(n)) + "]"


def verify_twist(field, n, f, moved, label):
    elements = list(product(field.elements, repeat=n*n))
    zero = matrix_zero(field, n)
    one = matrix_one(field, n)
    assert len(f) == len(field.elements)
    assert sorted(f) == sorted(field.elements)
    images = [scalar_twist(field, n, f, x) for x in elements]
    assert len(set(images)) == len(elements), "not bijective"

    zero_pairs = 0
    additive_failures = 0
    first_additive_witness = None
    reflection_failures = 0
    for ix, x in enumerate(elements):
        ax = images[ix]
        for iy, y in enumerate(elements):
            ay = images[iy]
            xy_zero = jordan(field, n, x, y) == zero
            axy_zero = jordan(field, n, ax, ay) == zero
            if xy_zero:
                zero_pairs += 1
                assert axy_zero, (label, "preservation failure", x, y, ax, ay)
            if axy_zero and not xy_zero:
                reflection_failures += 1
            if matrix_add(field, n, ax, ay) != scalar_twist(
                    field, n, f, matrix_add(field, n, x, y)):
                additive_failures += 1
                if first_additive_witness is None:
                    first_additive_witness = (x, y)
    assert reflection_failures == 0, (label, "not a relation automorphism")
    assert additive_failures > 0, (label, "map unexpectedly additive")

    # Independent displayed nonadditivity witness: aI and E_12.
    a = moved
    x = scalar(field, n, a)
    y = e_matrix(field, n, 0, 1)
    lhs = scalar_twist(field, n, f, matrix_add(field, n, x, y))
    rhs = matrix_add(field, n, scalar_twist(field, n, f, x),
                     scalar_twist(field, n, f, y))
    assert lhs != rhs

    print(f"{label}: |A|={len(elements)}; ordered pairs={len(elements)**2}")
    print(f"  bijective; zero-Jordan pairs checked={zero_pairs}; failures=0")
    print(f"  reflected-pair failures=0; additive ordered-pair failures={additive_failures}")
    print(f"  alpha(0)={pretty(images[elements.index(zero)], n)}; "
          f"alpha(1)={pretty(images[elements.index(one)], n)}")
    print(f"  displayed witness a={a}: alpha(aI+E12)={pretty(lhs,n)}")
    print(f"       alpha(aI)+alpha(E12)={pretty(rhs,n)}")
    assert first_additive_witness is not None


def verify_trace_map(field, n):
    elements = list(product(field.elements, repeat=n*n))
    zero = matrix_zero(field, n)
    N = e_matrix(field, n, 0, 1)

    def trace(x):
        value = field.zero
        for i in range(n):
            value = field.add(value, x[i*n+i])
        return value

    def alpha(x):
        t = trace(x)
        return tuple(field.mul(t, a) for a in N)

    images = [alpha(x) for x in elements]
    zero_pairs = 0
    additive_failures = 0
    for x in elements:
        for y in elements:
            if jordan(field, n, x, y) == zero:
                zero_pairs += 1
                assert jordan(field, n, alpha(x), alpha(y)) == zero
            if matrix_add(field, n, alpha(x), alpha(y)) != alpha(
                    matrix_add(field, n, x, y)):
                additive_failures += 1
    assert additive_failures == 0
    assert len(set(images)) == len(field.elements)
    assert len(set(images)) < len(elements)
    assert alpha(e_matrix(field, n, 0, 0)) == N
    print(f"trace map on M_{n}({field.name()}): |A|={len(elements)}; "
          f"ordered pairs={len(elements)**2}")
    print(f"  additive failures=0; zero-Jordan pairs checked={zero_pairs}; failures=0")
    print(f"  image size={len(set(images))} < {len(elements)}; alpha(E11)=E12")


def main():
    # f swaps 1 and -1=2. This is the general unit-transposition example.
    verify_twist(PrimeField(3), 2, (0, 2, 1), 1, "M_2(F_3), swap scalar 1,2")
    # f swaps the units 2 and 3, and fixes 0,1,4.
    verify_twist(PrimeField(5), 2, (0, 1, 3, 2, 4), 2,
                 "M_2(F_5), swap scalar 2,3")
    # f swaps 0 and 1 in characteristic 2; alpha(0) need not be zero.
    verify_twist(PrimeField(2), 2, (1, 0), 1,
                 "M_2(F_2), swap scalar 0,1")
    verify_twist(PrimeField(2), 3, (1, 0), 1,
                 "M_3(F_2), swap scalar 0,1")
    # f is Frobenius on F4: 0,1 fixed and w=2, w^2=3 swapped.
    verify_twist(F4(), 2, (0, 1, 3, 2), 2,
                 "M_2(F_4), Frobenius on scalars")
    verify_trace_map(PrimeField(5), 2)
    print("ALL EXACT EXHAUSTIVE CHECKS PASSED")


if __name__ == "__main__":
    main()
