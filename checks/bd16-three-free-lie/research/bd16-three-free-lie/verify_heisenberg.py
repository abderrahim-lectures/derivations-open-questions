#!/usr/bin/env python3
"""Exact certificate that the 3-dimensional Heisenberg Lie algebra is not 3-free in U(H).

All coefficients are Fractions.  PBW monomials are tuples (a,b,c) representing
x^a y^b z^c, where [x,y]=z and z is central.  No randomness or floating point is used.
"""
from fractions import Fraction
from functools import lru_cache
from math import comb, factorial
from itertools import product

Q = Fraction
ZERO = {}
ONE = {(0, 0, 0): Q(1)}
X = {(1, 0, 0): Q(1)}
Y = {(0, 1, 0): Q(1)}
Z = {(0, 0, 1): Q(1)}


def clean(a):
    return {m: c for m, c in a.items() if c}


def add(a, b):
    out = dict(a)
    for m, c in b.items():
        out[m] = out.get(m, Q(0)) + c
    return clean(out)


def neg(a):
    return {m: -c for m, c in a.items()}


def sub(a, b):
    return add(a, neg(b))


def scale(a, s):
    return clean({m: c * s for m, c in a.items()})


def mul_monomial(m, n):
    """Closed-form PBW product, using y^b x^d = sum_k (-1)^k k! C(b,k)C(d,k)
    x^(d-k) y^(b-k) z^k."""
    a, b, c = m
    d, e, f = n
    out = {}
    for k in range(min(b, d) + 1):
        coeff = Q((-1) ** k * factorial(k) * comb(b, k) * comb(d, k))
        mon = (a + d - k, b + e - k, c + f + k)
        out[mon] = out.get(mon, Q(0)) + coeff
    return clean(out)


def mul(a, b):
    out = {}
    for m, c in a.items():
        for n, d in b.items():
            term = scale(mul_monomial(m, n), c * d)
            out = add(out, term)
    return out


def comm(a, b):
    return sub(mul(a, b), mul(b, a))


def show(a):
    names = ("x", "y", "z")
    if not a:
        return "0"
    pieces = []
    for (i, j, k), c in sorted(a.items()):
        mon = "*".join(names[t] + ("^" + str(e) if e != 1 else "")
                       for t, e in enumerate((i, j, k)) if e) or "1"
        pieces.append(f"({c})*{mon}")
    return " + ".join(pieces)


# Independent implementation: normalize arbitrary words by adjacent rewrites
# yx -> xy-z, zx -> xz, zy -> yz.  Words use 0=x, 1=y, 2=z.
@lru_cache(maxsize=None)
def normalize_word(word):
    word = tuple(word)
    for i in range(len(word) - 1):
        left, right = word[i], word[i + 1]
        if left <= right:
            continue
        prefix, suffix = word[:i], word[i + 2:]
        if (left, right) == (1, 0):       # yx = xy - z
            return add(normalize_word(prefix + (0, 1) + suffix),
                       neg(normalize_word(prefix + (2,) + suffix)))
        if (left, right) == (2, 0):       # zx = xz
            return normalize_word(prefix + (0, 2) + suffix)
        if (left, right) == (2, 1):       # zy = yz
            return normalize_word(prefix + (1, 2) + suffix)
        raise AssertionError("unknown inversion")
    out = [0, 0, 0]
    for variable in word:
        out[variable] += 1
    return {tuple(out): Q(1)}


def word_mul(a, b):
    out = {}
    for m, c in a.items():
        wm = (0,) * m[0] + (1,) * m[1] + (2,) * m[2]
        for n, d in b.items():
            wn = (0,) * n[0] + (1,) * n[1] + (2,) * n[2]
            out = add(out, scale(normalize_word(wm + wn), c * d))
    return out


def monomials_through_degree(d):
    return [(a, b, c) for a in range(d + 1) for b in range(d + 1)
            for c in range(d + 1) if a + b + c <= d]


def assert_equal(a, b, message):
    if a != b:
        raise AssertionError(f"{message}:\n{show(a)}\n!=\n{show(b)}")


def main():
    # Hand-computed relations and associativity checks validate the arithmetic core.
    assert_equal(comm(X, Y), Z, "[x,y]")
    assert_equal(comm(Y, X), neg(Z), "[y,x]")
    assert_equal(comm(X, Z), ZERO, "[x,z]")
    assert_equal(comm(Y, Z), ZERO, "[y,z]")
    assert_equal(mul(Y, X), sub(mul(X, Y), Z), "yx=xy-z")

    test_polys = [ONE, X, Y, Z]
    test_polys += [{m: Q(1)} for m in monomials_through_degree(2) if sum(m) == 2]
    for a, b, c in product(test_polys, repeat=3):
        assert_equal(mul(mul(a, b), c), mul(a, mul(b, c)), "associativity")

    small = [{m: Q(1)} for m in monomials_through_degree(3)]
    for a, b in product(small, repeat=2):
        assert_equal(mul(a, b), word_mul(a, b), "independent word normalization")

    # The theorem's maps for y0=x and phi=the x-coordinate functional.
    basis = (("x", X, Q(1)), ("y", Y, Q(0)), ("z", Z, Q(0)))
    witness = None
    central_pairs = 0
    for (un, u, _), (vn, v, phiv) in product(basis, repeat=2):
        E = scale(X, -phiv)
        F = scale(X, phiv)
        lhs = add(mul(E, u), mul(u, F))
        expected = scale(comm(u, X), phiv)
        assert_equal(lhs, expected, f"FI formula at ({un},{vn})")
        # Every value is a scalar multiple of z, hence central.  Check this
        # directly rather than relying on a computation of the full center.
        assert all(m[0] == 0 and m[1] == 0 for m in lhs), (un, vn, show(lhs))
        assert_equal(comm(lhs, X), ZERO, f"centrality vs x at ({un},{vn})")
        assert_equal(comm(lhs, Y), ZERO, f"centrality vs y at ({un},{vn})")
        assert_equal(comm(lhs, Z), ZERO, f"centrality vs z at ({un},{vn})")
        central_pairs += 1
        if un == "y" and vn == "x":
            witness = lhs

    assert_equal(witness, neg(Z), "nonzero witness at (y,x)")
    # For m=2, I=J={1}, standard form forces E_1(v) into C.  But E_1(x)=-x.
    E_at_x = neg(X)
    assert_equal(comm(E_at_x, Y), neg(Z), "E_1(x) is noncentral")
    assert central_pairs == 9

    print("PBW relation: [x,y] = z; independent word-normalization cross-check passed")
    print("Associativity triples checked:", len(test_polys) ** 3)
    print("Independent product pairs checked:", len(small) ** 2)
    print("Central FI basis pairs checked:", central_pairs)
    print("Nonzero witness B(y,x) =", show(witness))
    print("E_1(x) =", show(E_at_x), "; [E_1(x),y] =", show(comm(E_at_x, Y)))
    print("PASS: exact Heisenberg non-3-freeness certificate verified")


if __name__ == "__main__":
    main()
