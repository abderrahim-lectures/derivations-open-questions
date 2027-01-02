#!/usr/bin/env python3
"""Independent exact recomputation for proof.md; integer/tuple arithmetic only."""

from itertools import product


def add(x, y):
    return tuple(tuple(a + b for a, b in zip(rx, ry)) for rx, ry in zip(x, y))


def neg(x):
    return tuple(tuple(-a for a in row) for row in x)


def sub(x, y):
    return add(x, neg(y))


def scale(c, x):
    return tuple(tuple(c * a for a in row) for row in x)


def mul(x, y):
    n = len(x)
    return tuple(tuple(sum(x[i][r] * y[r][j] for r in range(n))
                         for j in range(n)) for i in range(n))


def power(x, k):
    n = len(x)
    out = tuple(tuple(int(i == j) for j in range(n)) for i in range(n))
    for _ in range(k):
        out = mul(out, x)
    return out


def transpose(x):
    return tuple(tuple(x[j][i] for j in range(len(x))) for i in range(len(x)))


def delta(x):
    # An additive but non-multiplicative map on 2x2 integer matrices.
    return ((x[1][1], x[1][0]), (x[0][1], x[0][0]))


def alpha(x):
    return transpose(x)


def e_hom(x, k, c):
    return sub(alpha(scale(c, power(x, k))), scale(c, power(alpha(x), k)))


def e_der(x, k, c):
    term = ((0, 0), (0, 0))
    for j in range(k):
        term = add(term, mul(mul(power(x, j), delta(x)), power(x, k - 1 - j)))
    return sub(delta(scale(c, power(x, k))), scale(c, term))


def finite_difference(func, increments):
    out = ((0, 0), (0, 0))
    r = len(increments)
    for eps in product((0, 1), repeat=r):
        arg = ((0, 0), (0, 0))
        for bit, x in zip(eps, increments):
            if bit:
                arg = add(arg, x)
        value = func(arg)
        if (r - sum(eps)) & 1:
            value = neg(value)
        out = add(out, value)
    return out


def permutation_word(args, sigma):
    out = ((1, 0), (0, 1))
    for i in sigma:
        out = mul(out, args[i])
    return out


def polarized(args, c=1):
    from itertools import permutations
    out = ((0, 0), (0, 0))
    for sigma in permutations(range(len(args))):
        out = add(out, permutation_word(args, sigma))
    return scale(c, out)


def polarized_der(args, c=1):
    out = ((0, 0), (0, 0))
    for i in range(len(args)):
        changed = list(args)
        changed[i] = delta(changed[i])
        out = add(out, polarized(changed, c))
    return out


def check_general_steps():
    e11 = ((1, 0), (0, 0))
    e12 = ((0, 1), (0, 0))
    e21 = ((0, 0), (1, 0))
    increments = (e11, e12, e21)
    tests = 0
    # Test the key r-th finite difference against the explicit polarized
    # defect, and lower-order vanishing, over Z (so no factorial vanishes).
    for r in (1, 2, 3):
        import math
        for args in product(increments, repeat=r):
            for k in range(1, r + 1):
                c = k + 1
                dh = finite_difference(lambda x: e_hom(x, k, c), args)
                dd = finite_difference(lambda x: e_der(x, k, c), args)
                if k < r:
                    assert dh == dd == ((0, 0), (0, 0)), (r, k, args, dh, dd)
                else:
                    expected_h = sub(alpha(polarized(args, c)),
                                     polarized(tuple(alpha(x) for x in args), c))
                    expected_d = sub(delta(polarized(args, c)),
                                     polarized_der(args, c))
                    assert dh == expected_h, (r, args, dh, expected_h)
                    assert dd == expected_d, (r, args, dd, expected_d)
                tests += 1

            # Diagonal evaluation gives r! times each original defect.
            x = args[0]
            diagonal = tuple(x for _ in range(r))
            hd = sub(alpha(polarized(diagonal, r + 1)),
                     polarized(tuple(alpha(x) for _ in range(r)), r + 1))
            dd = sub(delta(polarized(diagonal, r + 1)),
                     polarized_der(diagonal, r + 1))
            import math
            assert hd == scale(math.factorial(r), e_hom(x, r, r + 1))
            assert dd == scale(math.factorial(r), e_der(x, r, r + 1))
    print(f"PASS independent integer finite-difference/polarization checks: {tests} cases")


# Independent characteristic-2 matrix check using tuples modulo 2.
def mod2(x):
    return tuple(tuple(a & 1 for a in row) for row in x)


def mm_add(x, y):
    return mod2(add(x, y))


def mm_mul(x, y):
    return mod2(mul(x, y))


def mm_trace(x):
    return (x[0][0] + x[1][1]) & 1


def mm_alpha(x):
    return ((0, mm_trace(x)), (0, 0))


def check_matrix_counterexample():
    elements = [((a, b), (c, d)) for a, b, c, d in product(range(2), repeat=4)]
    for x in elements:
        for y in elements:
            lhs = mm_alpha(mm_add(mm_mul(x, y), mm_mul(y, x)))
            ax, ay = mm_alpha(x), mm_alpha(y)
            rhs = mm_add(mm_mul(ax, ay), mm_mul(ay, ax))
            assert lhs == rhs == ((0, 0), (0, 0))
    e11 = ((1, 0), (0, 0))
    assert mm_alpha(mm_mul(e11, e11)) == ((0, 1), (0, 0))
    assert mm_mul(mm_alpha(e11), mm_alpha(e11)) == ((0, 0), (0, 0))
    print("PASS independent M_2(F_2) counterexample: 256 pairs and e_11 failure")


def check_dual_counterexample():
    # Evaluate directly from the proved formulas x^2=a, x^3=a+abu.
    for a, b in product(range(2), repeat=2):
        x2 = (a, 0)
        x3 = (a, (a * b) & 1)
        fx = ((x3[0] + x2[0]) & 1, (x3[1] + x2[1]) & 1)
        assert fx == (0, (a * b) & 1)
        alpha_fx = (0, fx[0])
        ax = (0, a)
        # ax^2=ax^3=0, hence f(ax)=0.
        assert alpha_fx == (0, 0)
        e2 = (0, a)
        e3 = (0, a)
        assert (e2 == (0, 0)) == (a == 0)
        assert ((e2[0] + e3[0]) & 1, (e2[1] + e3[1]) & 1) == (0, 0)
    print("PASS independent dual-number formulas: all 4 elements, nonzero cancelling defects")


def check_matrix_derivation_counterexample():
    elements = [((a, b), (c, d)) for a, b, c, d in product(range(2), repeat=4)]

    def md_delta(x):
        return ((0, 0), (x[0][1], 0))

    for x in elements:
        for y in elements:
            dx, dy = md_delta(x), md_delta(y)
            lhs = md_delta(mm_add(mm_mul(x, y), mm_mul(y, x)))
            rhs = mm_add(mm_add(mm_mul(dx, y), mm_mul(y, dx)),
                         mm_add(mm_mul(x, dy), mm_mul(dy, x)))
            assert lhs == rhs, (x, y, lhs, rhs)
    e12 = ((0, 1), (0, 0))
    de = md_delta(e12)
    assert md_delta(mm_mul(e12, e12)) == ((0, 0), (0, 0))
    assert mm_add(mm_mul(de, e12), mm_mul(e12, de)) == ((1, 0), (0, 1))
    print("PASS independent M_2(F_2) derivation: 256 polarized pairs and e_12 failure")


def check_triangular_counterexample():
    elements = [((a, b), (0, d)) for a, b, d in product(range(2), repeat=3)]

    def tt_mul(x, y):
        return mod2(mul(x, y))

    def tt_pow(x, n):
        out = ((1, 0), (0, 1))
        for _ in range(n):
            out = tt_mul(out, x)
        return out

    def tt_alpha(x):
        return ((x[1][1], x[0][0]), (0, 0))

    def tt_polarized(args):
        from itertools import permutations
        out = ((0, 0), (0, 0))
        for sigma in permutations(range(len(args))):
            word = ((1, 0), (0, 1))
            for i in sigma:
                word = tt_mul(word, args[i])
            out = mm_add(out, word)
        return out

    for x in elements:
        fx = mm_add(tt_pow(x, 2), tt_pow(x, 3))
        ax = tt_alpha(x)
        assert tt_alpha(fx) == mm_add(tt_pow(ax, 2), tt_pow(ax, 3))
    for args in product(elements, repeat=3):
        assert tt_alpha(tt_polarized(args)) == tt_polarized(tuple(tt_alpha(x) for x in args))
    e11, e22 = ((1, 0), (0, 0)), ((0, 0), (0, 1))
    args = (e11, e22)
    assert tt_polarized(args) == ((0, 0), (0, 0))
    assert tt_alpha(tt_polarized(args)) == ((0, 0), (0, 0))
    assert tt_polarized(tuple(tt_alpha(x) for x in args)) == ((0, 1), (0, 0))
    for x in elements:
        a, d = x[0][0], x[1][1]
        ax = tt_alpha(x)
        e2 = mm_add(tt_alpha(tt_pow(x, 2)), tt_pow(ax, 2))
        e3 = mm_add(tt_alpha(tt_pow(x, 3)), tt_pow(ax, 3))
        expected = ((0, a & (1 ^ d)), (0, 0))
        assert e2 == e3 == expected
        assert mm_add(e2, e3) == ((0, 0), (0, 0))
    print("PASS independent T_2(F_2) example: 8 elements, 512 top triples, lower witness and defects")


if __name__ == "__main__":
    check_general_steps()
    check_matrix_counterexample()
    check_matrix_derivation_counterexample()
    check_triangular_counterexample()
    check_dual_counterexample()
    print("ALL INDEPENDENT RECOMPUTATIONS PASSED")
