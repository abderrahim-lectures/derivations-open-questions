#!/usr/bin/env python3
"""Exact rational rank checks for the augmentation-ideal square span.

Exploratory only: these finite-group computations are not used in the proof of
BD-37 partial results. For a finite group G, U=ker(augmentation) has basis
{g-e: g != e}. We compare rank span{u^2: u in U} with rank U^2 using
Fraction arithmetic and an exact row-reduction routine.
"""
from fractions import Fraction
import itertools


def rank(rows):
    a = [list(map(Fraction, row)) for row in rows]
    if not a:
        return 0
    m, n = len(a), len(a[0])
    r = 0
    for c in range(n):
        p = next((i for i in range(r, m) if a[i][c]), None)
        if p is None:
            continue
        a[r], a[p] = a[p], a[r]
        q = a[r][c]
        a[r] = [x / q for x in a[r]]
        for i in range(m):
            if i != r and a[i][c]:
                q = a[i][c]
                a[i] = [x - q * y for x, y in zip(a[i], a[r])]
        r += 1
        if r == m:
            break
    return r


def add(u, v):
    return [x + y for x, y in zip(u, v)]


def scale(s, u):
    return [s * x for x in u]


def product(u, v, elems, idx, mul):
    w = [Fraction(0)] * len(elems)
    for i, x in enumerate(u):
        if x:
            for j, y in enumerate(v):
                if y:
                    w[idx[mul(elems[i], elems[j])]] += x * y
    return w


def check(name, elems, mul, identity):
    n = len(elems)
    idx = {g: i for i, g in enumerate(elems)}
    basis = []
    for g in elems:
        if g == identity:
            continue
        u = [Fraction(0)] * n
        u[idx[g]] = 1
        u[idx[identity]] = -1
        basis.append(u)

    squares = []
    products = []
    for u in basis:
        uu = product(u, u, elems, idx, mul)
        squares.append(uu)
        for v in basis:
            products.append(product(u, v, elems, idx, mul))
    for i, u in enumerate(basis):
        for v in basis[i + 1:]:
            uv_plus_vu = add(
                product(add(u, v), add(u, v), elems, idx, mul),
                scale(-1, add(
                    product(u, u, elems, idx, mul),
                    product(v, v, elems, idx, mul),
                )),
            )
            squares.append(uv_plus_vu)

    rank_squares = rank(squares)
    rank_products = rank(products)
    rank_total = rank(squares + products)
    print(f"{name}: dim U={len(basis)}, rank squares={rank_squares}, "
          f"rank U^2={rank_products}, rank total={rank_total}")
    assert rank_squares == rank_products == rank_total == len(basis)


def main():
    s3 = list(itertools.permutations(range(3)))
    def pmul(a, b):
        return tuple(a[b[i]] for i in range(3))
    check("S3", s3, pmul, (0, 1, 2))

    d4 = [(r, s) for r in range(4) for s in range(2)]
    def dmul(a, b):
        r, s = a
        t, u = b
        return ((r + (-1)**s * t) % 4, (s + u) % 2)
    check("D4", d4, dmul, (0, 0))

    def qmul(a, b):
        r, s = a
        t, u = b
        rr = r + (-1)**s * t
        ss = s + u
        if ss >= 2:
            rr += 2
            ss -= 2
        return (rr % 4, ss)
    check("Q8", d4, qmul, (0, 0))

    v4 = [(r, s) for r in range(2) for s in range(2)]
    def vmult(a, b):
        return ((a[0] + b[0]) % 2, (a[1] + b[1]) % 2)
    check("C2xC2", v4, vmult, (0, 0))


if __name__ == "__main__":
    main()
