#!/usr/bin/env python3
"""Exact algebraic check of the double-coset identity used for free groups.

In the free group F_2 = <x,y>, let H = <x>.  For finite sequences
a=(a_m), u=(u_p), v=(v_q) supported in Z, set
    A = sum_m a_m delta_{x^m},
    B = sum_{p,q} u_p v_q delta_{x^p y x^q}.
Then every coefficient of A*B + B*A at the group element x^r y x^s is
    (a*u)_r v_s + u_r (a*v)_s,
where * denotes convolution of sequences on Z.  In particular, if
a*u = lambda u and a*v = -lambda v, then A circ B = 0 and
(A*B)(x^r y x^s) = lambda u_r v_s.

This script verifies the convolution identity with exact Fraction arithmetic
for deterministic finite-support test sequences, and checks that the target
commutator delta_{xy} - delta_{yx} has coordinates (1,0) and (0,1) in the
double coset H y H, hence equal coordinate sums r+s=1.  It is an algebraic
check of the identity; the analytic existence of the eigen-sequences u,v and
of a is proved in the report by Fourier analysis on the circle.
"""
from fractions import Fraction


def inv_letter(w):
    return -w


def reduce_word(seq):
    out = []
    for c in seq:
        if out and out[-1] == -c:
            out.pop()
        else:
            out.append(c)
    return tuple(out)


def mul_words(u, v):
    return reduce_word(u + v)


def pow_x(p):
    if p >= 0:
        return reduce_word((1,) * p)
    return reduce_word((-1,) * (-p))


Y = (2,)


def double_coset_word(p, q):
    """Word x^p y x^q in F_2, with generator x=1, y=2."""
    return reduce_word(pow_x(p) + Y + pow_x(q))


def mul_group_ring(f, g):
    out = {}
    for w, c in f.items():
        if not c:
            continue
        for z, d in g.items():
            if not d:
                continue
            ww = mul_words(w, z)
            out[ww] = out.get(ww, Fraction(0)) + c * d
    return {w: c for w, c in out.items() if c}


def seq_conv(a, u):
    out = {}
    for m, am in a.items():
        if not am:
            continue
        for n, un in u.items():
            if not un:
                continue
            out[m + n] = out.get(m + n, Fraction(0)) + am * un
    return {k: v for k, v in out.items() if v}


def main():
    print("BD-13 exact double-coset convolution identity check in Z[F_2]")
    # Deterministic finite-support test sequences.
    tests = [
        ({-1: Fraction(2), 0: Fraction(-1), 1: Fraction(3)},
         {-1: Fraction(1), 0: Fraction(2), 1: Fraction(-1)},
         {0: Fraction(3), 1: Fraction(-2)}),
        ({0: Fraction(1), 2: Fraction(-2)},
         {-2: Fraction(1), 0: Fraction(1), 1: Fraction(2)},
         {-1: Fraction(4), 1: Fraction(-1)}),
    ]
    for ti, (a, u, v) in enumerate(tests, 1):
        A = {pow_x(m): c for m, c in a.items() if c}
        B = {}
        for p, up in u.items():
            for q, vq in v.items():
                if up and vq:
                    w = double_coset_word(p, q)
                    B[w] = B.get(w, Fraction(0)) + up * vq
        B = {w: c for w, c in B.items() if c}
        AB = mul_group_ring(A, B)
        BA = mul_group_ring(B, A)
        total = {}
        for w in set(AB) | set(BA):
            total[w] = AB.get(w, Fraction(0)) + BA.get(w, Fraction(0))
        total = {w: c for w, c in total.items() if c}
        au = seq_conv(a, u)
        av = seq_conv(a, v)
        expected = {}
        r_values = set(au) | set(u)
        s_values = set(v) | set(av)
        for r in r_values:
            for s in s_values:
                coeff = au.get(r, Fraction(0)) * v.get(s, Fraction(0)) \
                    + u.get(r, Fraction(0)) * av.get(s, Fraction(0))
                if coeff:
                    w = double_coset_word(r, s)
                    expected[w] = expected.get(w, Fraction(0)) + coeff
        expected = {w: c for w, c in expected.items() if c}
        if total != expected:
            raise AssertionError(f"test {ti}: convolution identity failed")
        print(f"  test {ti}: {len(total)} nonzero coefficients; "
              "coeff_(x^r y x^s)(A*B+B*A) = (a*u)_r v_s + u_r (a*v)_s verified")
    # Target commutator coordinates.
    xy = mul_words((1,), (2,))
    yx = mul_words((2,), (1,))
    if xy != double_coset_word(1, 0) or yx != double_coset_word(0, 1):
        raise AssertionError("commutator not in the expected double coset")
    if 1 + 0 != 0 + 1:
        raise AssertionError("coordinate sums differ")
    print("  commutator delta_xy - delta_yx has double-coset coordinates (1,0) and (0,1), sums 1 and 1")
    print("ALL DOUBLE-COSET IDENTITY CHECKS PASSED")


if __name__ == "__main__":
    main()
