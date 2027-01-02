#!/usr/bin/env python3
"""Exact-arithmetic sanity checks for zero-Jordan preservers on Hamilton quaternions.

Represent a quaternion a + b i + c j + d k by the integer/Fraction 4-tuple
(a,b,c,d).  All computations are exact.
"""
from fractions import Fraction
from itertools import product


def qadd(x, y):
    return tuple(u + v for u, v in zip(x, y))


def qneg(x):
    return tuple(-u for u in x)


def qmul(x, y):
    a, b, c, d = x
    e, f, g, h = y
    return (
        a * e - b * f - c * g - d * h,
        a * f + b * e + c * h - d * g,
        a * g + c * e + d * f - b * h,
        a * h + d * e + b * g - c * f,
    )


def jordan(x, y):
    return qadd(qmul(x, y), qmul(y, x))


def is_pure(x):
    return x[0] == 0 and any(x[1:])


def pure_dot(x, y):
    assert x[0] == 0 and y[0] == 0
    return sum(xi * yi for xi, yi in zip(x[1:], y[1:]))


def zero(x):
    return all(v == 0 for v in x)


ZERO = (0, 0, 0, 0)


def check_pair_lemma(points):
    """For every pair in a finite exact grid, verify
       x∘y=0 and x,y nonzero  <=>  x,y are nonzero pure and dot=0.
    """
    checked = 0
    for x in points:
        for y in points:
            lhs = zero(jordan(x, y))
            if zero(x) or zero(y):
                rhs = lhs  # every zero pair does satisfy x∘y=0
            else:
                rhs = is_pure(x) and is_pure(y) and pure_dot(x, y) == 0
            if lhs != rhs:
                raise AssertionError(("pair lemma", x, y, lhs, rhs))
            checked += 1
    return checked


def preserves_on_grid(alpha, points):
    checked = 0
    for x in points:
        for y in points:
            if zero(jordan(x, y)):
                ax, ay = alpha(x), alpha(y)
                if not zero(jordan(ax, ay)):
                    raise AssertionError(("not preserved", x, y, ax, ay))
                checked += 1
    return checked


def t0(x):
    """Q-linear surjective preserver T0(a+bi+cj+dk)=(a, a+b, c, d)."""
    a, b, c, d = x
    return (a, a + b, c, d)


def t0_inv(y):
    A, B, C, D = y
    return (A, B - A, C, D)


def wild_pure_killed(x):
    """arbitrary nonlinear map: all pure elements to 0, arbitrary elsewhere."""
    if zero(x):
        return ZERO
    if x[0] == 0:  # nonzero pure
        return ZERO
    a, b, c, d = x
    return (a * a, a * b, b * b + c, d * d * d - a)


def line_supported_map(x):
    """On pure V, only the line Q*i can have a nonzero image (1+j)."""
    if x[0] != 0:
        return ZERO
    if zero(x):
        return ZERO
    a, b, c, d = x
    if c == 0 and d == 0 and b != 0:
        return (1, 0, 1, 0)  # nonpure value 1+j, allowed on a line
    return ZERO


def additive_similarity_map(x):
    """T(a+u)=a*j + 2*O(u) with O=diag(-1,1,-1), c=j, mu=2."""
    a, b, c, d = x
    # a*c = (0,0,a,0), plus 2*(-b, c, -d) in pure coords
    return (0, -2 * b, a + 2 * c, -2 * d)


def main():
    # integer grid, ample for exact finite sanity checks
    R = range(-2, 3)
    points = list(product(R, repeat=4))
    pcount = len(points)

    n = check_pair_lemma(points)
    print(f"pair lemma exact grid checks: {n}")

    n = preserves_on_grid(t0, points)
    print(f"T0 preserves on all grid zero pairs: {n} source zero pairs checked")

    # T0 is a bijection with exact inverse
    for x in points:
        assert t0_inv(t0(x)) == x
        assert t0(t0_inv(x)) == x
    # determinant 1, explicit column matrix action
    cols = [t0((1, 0, 0, 0)), t0((0, 1, 0, 0)), t0((0, 0, 1, 0)), t0((0, 0, 0, 1))]
    print("T0 columns (images of 1,i,j,k):", cols)

    n = preserves_on_grid(wild_pure_killed, points)
    print(f"wild pure-killed nonlinear map preserves on grid: {n} source zero pairs")

    n = preserves_on_grid(line_supported_map, points)
    print(f"line-supported pure map preserves on grid: {n} source zero pairs")

    n = preserves_on_grid(additive_similarity_map, points)
    print(f"additive similarity map with c=j, mu=2, O=diag(-1,1,-1): {n} source zero pairs")

    assert t0((1, 0, 0, 0)) == (1, 1, 0, 0)
    assert not zero((0, 1, 0, 0))  # T0(1) is not scalar: standard form obstruction
    print("T0(1) = 1+i is non-scalar; T0 not lambda*sigma (sigma unital Jordan hom).")
    print("ALL EXACT CHECKS PASSED")


if __name__ == "__main__":
    main()
