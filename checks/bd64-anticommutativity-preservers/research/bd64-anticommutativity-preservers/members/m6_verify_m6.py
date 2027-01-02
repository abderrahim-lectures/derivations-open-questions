#!/usr/bin/env python3
"""Exact finite sanity checks for the constructions in BD-64 m6 notes.

All arithmetic is integer arithmetic modulo p or 4.  The symbolic proofs in
notes.md cover every n >= 4; these exhaustive small checks are sanity checks
only (M_2(F_3), M_3(F_2), M_2(Z/4)).
"""

from itertools import product


def mat_mul(a, b, mod):
    n = len(a)
    return tuple(
        tuple(sum(a[i][k] * b[k][j] for k in range(n)) % mod for j in range(n))
        for i in range(n)
    )


def jordan_zero(a, b, mod):
    ab = mat_mul(a, b, mod)
    ba = mat_mul(b, a, mod)
    n = len(a)
    return all((ab[i][j] + ba[i][j]) % mod == 0 for i in range(n) for j in range(n))


def all_mats(n, mod):
    return [tuple(tuple(v[i * n + j] for j in range(n)) for i in range(n))
            for v in product(range(mod), repeat=n * n)]


def check_map(n, mod, alpha, label, expect_bijective=True):
    mats = all_mats(n, mod)
    pairs = 0
    bad = None
    for x in mats:
        for y in mats:
            if jordan_zero(x, y, mod):
                pairs += 1
                ax, ay = alpha(x), alpha(y)
                if not jordan_zero(ax, ay, mod):
                    bad = (x, y, ax, ay)
                    break
        if bad:
            break
    imgs = {alpha(x) for x in mats}
    bijective = (len(imgs) == len(mats))
    print(f"{label}: |M|={len(mats)}, zero-Jordan pairs checked={pairs}, "
          f"preserves={'NO' if bad else 'YES'}, bijective={bijective}")
    if bad:
        print("  BAD WITNESS", bad)
    return bad is None and (bijective == expect_bijective)


def main():
    # 1. Characteristic 2: alpha(x)=x+x_12 I on M_n(F_2).
    def alpha_f2(x):
        n = len(x)
        c = x[0][1]
        return tuple(tuple((x[i][j] + (c if i == j else 0)) % 2
                           for j in range(n)) for i in range(n))

    # Exhaustive n=3 (512 matrices); n=4 has 65536, symbolic proof handles all n.
    assert check_map(3, 2, alpha_f2, "char2 alpha=x+x12 I on M_3(F2)")

    # 2. Additive non-surjective alpha(x)=x_11 E_12 on M_2(F_3) (sanity; proof all n).
    def alpha_rank1_f3(x):
        c = x[0][0] % 3
        return ((0, c), (0, 0))

    assert check_map(2, 3, alpha_rank1_f3,
                     "rank-one alpha=x11 E12 on M_2(F3)", expect_bijective=False)

    # 3. Scalar permutation preserver on M_2(F_3): swap scalar 1 and 2,
    #    fix all nonscalar matrices.  Symbolic proof works for every n >= 2 and
    #    every field of characteristic not 2.
    def scalar_swap_f3(x):
        n = len(x)
        # scalar iff x = c I
        diag = x[0][0]
        if all(x[i][j] == (diag if i == j else 0) for i in range(n) for j in range(n)):
            if diag == 1:
                c = 2
            elif diag == 2:
                c = 1
            else:
                c = diag
            return tuple(tuple(c if i == j else 0 for j in range(n))
                         for i in range(n))
        return x

    assert check_map(2, 3, scalar_swap_f3,
                     "scalar-swap nonlinear bijection on M_2(F3)")

    # 4. Z/4 example: alpha(x)=x+2 x_12 I on M_2(Z/4Z).
    def alpha_z4(x):
        n = len(x)
        c = (2 * x[0][1]) % 4
        return tuple(tuple((x[i][j] + (c if i == j else 0)) % 4
                           for j in range(n)) for i in range(n))

    assert check_map(2, 4, alpha_z4, "Z/4 alpha=x+2x12 I on M_2(Z/4)")

    # 5. Explicit non-Jordanness witnesses from the notes.
    # char 2 witness: alpha(e11 o e12) != alpha(e11) o alpha(e12) in M_3(F_2).
    e11 = ((1, 0, 0), (0, 0, 0), (0, 0, 0))
    e12 = ((0, 1, 0), (0, 0, 0), (0, 0, 0))

    def jordan(a, b, mod):
        ab = mat_mul(a, b, mod)
        ba = mat_mul(b, a, mod)
        n = len(a)
        return tuple(tuple((ab[i][j] + ba[i][j]) % mod for j in range(n))
                     for i in range(n))

    lhs = alpha_f2(jordan(e11, e12, 2))
    rhs = jordan(alpha_f2(e11), alpha_f2(e12), 2)
    print("char2 non-Jordan witness: lhs=", lhs, "rhs=", rhs, "equal=", lhs == rhs)
    assert lhs != rhs

    # Z/4 non-standard contradiction witnesses are checked symbolically in notes;
    # here verify alpha(E11)=E11 and alpha(E12)=E12+2I.
    E11 = ((1, 0), (0, 0))
    E12 = ((0, 1), (0, 0))
    assert alpha_z4(E11) == E11
    assert alpha_z4(E12) == ((2, 1), (0, 2))
    print("Z/4 alpha(E11)=E11 and alpha(E12)=E12+2I: YES")

    # 6. Exact identities for the noncommutative totally Jordan-isotropic
    #    subspace span{u,v} in M_4 (symbolically valid over every field):
    #    u=E12+E34, v=E13-E24, u^2=v^2=uv+vu=0, uv=-vu=-E14.
    def zero4():
        return ((0, 0, 0, 0),) * 4

    def basis4(i, j, c=1):
        m = [list(row) for row in zero4()]
        m[i][j] = c
        return tuple(tuple(row) for row in m)

    def add4(a, b):
        return tuple(tuple(a[i][j] + b[i][j] for j in range(4)) for i in range(4))

    u = add4(basis4(0, 1), basis4(2, 3))
    v = add4(basis4(0, 2), basis4(1, 3, -1))

    def mul_exact(a, b):
        n = len(a)
        return tuple(tuple(sum(a[i][k] * b[k][j] for k in range(n))
                           for j in range(n)) for i in range(n))

    def jprod_exact(a, b):
        ab = mul_exact(a, b)
        ba = mul_exact(b, a)
        return tuple(tuple(ab[i][j] + ba[i][j] for j in range(4)) for i in range(4))

    z4 = zero4()
    uv = mul_exact(u, v)
    vu = mul_exact(v, u)
    assert jprod_exact(u, u) == z4
    assert jprod_exact(v, v) == z4
    assert jprod_exact(u, v) == z4
    assert uv == tuple(tuple(-x for x in row) for row in vu)
    assert uv != vu
    print("M_4 total-Jordan-isotropic noncommutative block {u,v}: identities YES")
    print("ALL EXACT FINITE CHECKS PASSED")


if __name__ == "__main__":
    main()
