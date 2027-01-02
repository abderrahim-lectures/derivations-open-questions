#!/usr/bin/env python3
"""Exact certificates for the BD-56 polarization counterexamples.

Only integer arithmetic modulo 2 is used.  No randomness or floating point.
Run from this directory: python3 checker.py
"""

from itertools import permutations, product


# ---------- M_k(F_2), matrices stored as row-major bit masks ----------

def m_add(x, y):
    return x ^ y


def m_mul(x, y, k):
    out = 0
    for i in range(k):
        for j in range(k):
            bit = 0
            for r in range(k):
                bit ^= ((x >> (k * i + r)) & 1) & ((y >> (k * r + j)) & 1)
            out |= bit << (k * i + j)
    return out


def m_trace(x, k):
    return sum((x >> (k * i + i)) & 1 for i in range(k)) & 1


def m_unit(i, j, k):
    return 1 << (k * i + j)


def make_matrix_alpha(k):
    n = m_unit(0, 1, k)

    def alpha(x):
        return n if m_trace(x, k) else 0

    return alpha, n


def check_matrix(k, exhaustive_pairs):
    alpha, n = make_matrix_alpha(k)
    basis = [m_unit(i, j, k) for i in range(k) for j in range(k)]
    elements = list(range(1 << (k * k))) if exhaustive_pairs else basis
    pairs = 0
    for x in elements:
        for y in elements:
            xy_yx = m_add(m_mul(x, y, k), m_mul(y, x, k))
            lhs = alpha(xy_yx)
            ax, ay = alpha(x), alpha(y)
            rhs = m_add(m_mul(ax, ay, k), m_mul(ay, ax, k))
            assert lhs == rhs, (k, x, y, lhs, rhs)
            pairs += 1

    # Additivity is checked independently on the same exact domain.
    for x in elements:
        for y in elements:
            assert alpha(m_add(x, y)) == m_add(alpha(x), alpha(y))

    e11 = m_unit(0, 0, k)
    lhs = alpha(m_mul(e11, e11, k))
    rhs = m_mul(alpha(e11), alpha(e11), k)
    assert lhs == n and rhs == 0 and lhs != rhs

    # In characteristic 2, tr(x^2)=tr(x).  Check this quadratic identity
    # exhaustively for k=2 and k=4; it is also proved in proof.md.
    square_domain = list(range(1 << (k * k))) if k <= 4 else elements
    for x in square_domain:
        assert m_trace(m_mul(x, x, k), k) == m_trace(x, k)

    scope = "all element pairs" if exhaustive_pairs else "all basis pairs (bilinear certificate)"
    print(f"PASS M_{k}(F_2): polarized square identity on {pairs} {scope}; "
          f"square identity fails at e_11 ({lhs} != {rhs}); "
          f"trace-square identity checked on {len(square_domain)} elements")


def check_matrix_derivation():
    # delta([[a,b],[c,d]])=b*e_21; bit 2 is e_12 and bit 4 is e_21.
    def delta(x):
        return 4 if x & 2 else 0

    elements = list(range(16))
    for x in elements:
        for y in elements:
            assert delta(m_add(x, y)) == m_add(delta(x), delta(y))
            lhs = delta(m_add(m_mul(x, y, 2), m_mul(y, x, 2)))
            dx, dy = delta(x), delta(y)
            rhs = m_add(m_add(m_mul(dx, y, 2), m_mul(y, dx, 2)),
                        m_add(m_mul(x, dy, 2), m_mul(dy, x, 2)))
            assert lhs == rhs, (x, y, lhs, rhs)

    e12 = 2
    lhs = delta(m_mul(e12, e12, 2))
    de = delta(e12)
    rhs = m_add(m_mul(de, e12, 2), m_mul(e12, de, 2))
    assert lhs == 0 and rhs == 9 and lhs != rhs  # rhs=e_11+e_22=I
    print("PASS M_2(F_2) derivation: polarized J_2 on all 256 pairs; "
          "original square-derivation identity fails at e_12 (0 != 9)")


# ---------- T_2(F_2), bits (a,b,d) represent [[a,b],[0,d]] ----------

T_ELS = list(range(8))
T_BASIS = (1, 2, 4)
T_IDENTITY = 5


def t_add(x, y):
    return x ^ y


def t_mul(x, y):
    a, b, d = x & 1, (x >> 1) & 1, (x >> 2) & 1
    e, f, h = y & 1, (y >> 1) & 1, (y >> 2) & 1
    return ((a * e) & 1) | (((a * f + b * h) & 1) << 1) | (((d * h) & 1) << 2)


def t_pow(x, n):
    out = T_IDENTITY
    for _ in range(n):
        out = t_mul(out, x)
    return out


def t_alpha(x):
    # alpha(a,b,d)=(d,a,0)
    return (2 if x & 1 else 0) | (1 if x & 4 else 0)


def t_polarized(k, args):
    out = 0
    for sigma in permutations(range(k)):
        word = T_IDENTITY
        for index in sigma:
            word = t_mul(word, args[index])
        out ^= word
    return out


def check_triangular():
    for x in T_ELS:
        for y in T_ELS:
            assert t_alpha(t_add(x, y)) == t_add(t_alpha(x), t_alpha(y))

    # Original identity for f=X^3+X^2, exhaustively.
    for x in T_ELS:
        fx = t_add(t_pow(x, 2), t_pow(x, 3))
        ax = t_alpha(x)
        assert t_alpha(fx) == t_add(t_pow(ax, 2), t_pow(ax, 3)), x

    # Top polarized identity H_3, exhaustively on all 512 triples.
    for args in product(T_ELS, repeat=3):
        lhs = t_alpha(t_polarized(3, args))
        rhs = t_polarized(3, tuple(t_alpha(x) for x in args))
        assert lhs == rhs, (args, lhs, rhs)

    # Lower identity H_2 fails at (e_11,e_22)=(1,4).
    args = (1, 4)
    lhs = t_alpha(t_polarized(2, args))
    rhs = t_polarized(2, tuple(t_alpha(x) for x in args))
    assert t_polarized(2, args) == 0
    assert lhs == 0 and rhs == 2 and lhs != rhs

    # The degree-2 and degree-3 defects are equal, nonzero at e_11, and cancel.
    for x in T_ELS:
        ax = t_alpha(x)
        e2 = t_add(t_alpha(t_pow(x, 2)), t_pow(ax, 2))
        e3 = t_add(t_alpha(t_pow(x, 3)), t_pow(ax, 3))
        a, d = x & 1, (x >> 2) & 1
        expected = 2 if a & (1 ^ d) else 0
        assert e2 == e3 == expected, (x, e2, e3, expected)
        assert t_add(e2, e3) == 0

    print("PASS T_2(F_2): original mixed identity on all 8 elements; "
          "top H_3 on all 512 triples; lower H_2 fails at (e_11,e_22) "
          "(0 != 2); nonzero cancelling defects checked on all elements")


# ---------- F_2[u]/(u^2), elements stored as pairs (a,b) = a+b*u ----------

D_ELS = list(product(range(2), repeat=2))
D_ZERO = (0, 0)
D_ONE = (1, 0)
D_U = (0, 1)


def d_add(x, y):
    return ((x[0] + y[0]) & 1, (x[1] + y[1]) & 1)


def d_mul(x, y):
    a, b = x
    c, d = y
    return ((a * c) & 1, (a * d + b * c) & 1)


def d_pow(x, n):
    out = D_ONE
    for _ in range(n):
        out = d_mul(out, x)
    return out


def d_alpha(x):
    # alpha(a+b*u)=a*u
    return (0, x[0])


def d_polarized(k, args):
    # c_k=1; sum of all permutation words.
    out = D_ZERO
    for sigma in permutations(range(k)):
        word = D_ONE
        for index in sigma:
            word = d_mul(word, args[index])
        out = d_add(out, word)
    return out


def check_dual_numbers():
    for x in D_ELS:
        assert d_alpha(d_add(x, D_ONE)) == d_add(d_alpha(x), d_alpha(D_ONE))

    # Original identity for f=X^3+X^2.
    for x in D_ELS:
        fx = d_add(d_pow(x, 3), d_pow(x, 2))
        ax = d_alpha(x)
        f_ax = d_add(d_pow(ax, 3), d_pow(ax, 2))
        assert d_alpha(fx) == f_ax, (x, fx, ax)

    # Both polarized identities, exhaustively.
    for k in (2, 3):
        for args in product(D_ELS, repeat=k):
            lhs = d_alpha(d_polarized(k, args))
            rhs = d_polarized(k, tuple(d_alpha(x) for x in args))
            assert lhs == rhs == D_ZERO, (k, args, lhs, rhs)
            assert d_polarized(k, args) == D_ZERO

    # Homogeneous defects E_2 and E_3 are nonzero but cancel.
    for x in D_ELS:
        ax = d_alpha(x)
        e2 = d_add(d_alpha(d_pow(x, 2)), d_pow(ax, 2))  # subtraction = addition
        e3 = d_add(d_alpha(d_pow(x, 3)), d_pow(ax, 3))
        expected = D_U if x[0] else D_ZERO
        assert e2 == e3 == expected, (x, e2, e3, expected)
        assert d_add(e2, e3) == D_ZERO

    e2_at_one = d_add(d_alpha(d_pow(D_ONE, 2)), d_pow(d_alpha(D_ONE), 2))
    e3_at_one = d_add(d_alpha(d_pow(D_ONE, 3)), d_pow(d_alpha(D_ONE), 3))
    assert e2_at_one == e3_at_one == D_U
    print("PASS F_2[u]/(u^2): f=X^3+X^2 identity on all 4 elements; "
          "P_2 and P_3 identities on all 16 pairs and 64 triples; "
          "E_2(1)=E_3(1)=u != 0 and E_2+E_3=0 on all elements")


def main():
    check_matrix(2, exhaustive_pairs=True)
    check_matrix(4, exhaustive_pairs=False)
    check_matrix_derivation()
    check_triangular()
    check_dual_numbers()
    print("ALL EXACT CHECKS PASSED")


if __name__ == "__main__":
    main()
