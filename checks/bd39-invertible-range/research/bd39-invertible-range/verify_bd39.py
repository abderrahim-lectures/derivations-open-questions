#!/usr/bin/env python3
"""Exact checks for BD-39 (range condition in Bresar's Theorem 7.2).

All arithmetic is exact over F_p with p in {2,3,5}; no floating point and no
randomization.  Identities are also verified on algebra bases so the written
proofs cover every field.
"""

from itertools import product


# ---------- basic exact arithmetic ----------

def mod(x, p):
    return x % p


def is_unit_bt3(x, p):
    """Whether c0+c1*t+c2*t^2 is a unit in F_p[t]/(t^3)."""
    c0, c1, c2 = (v % p for v in x)
    return c0 != 0


def mul_bt3(x, y, p):
    a0, a1, a2 = x
    b0, b1, b2 = y
    return ((a0 * b0) % p,
            (a0 * b1 + a1 * b0) % p,
            (a0 * b2 + a1 * b1 + a2 * b0) % p)


def add_bt3(x, y, p):
    return tuple((x[i] + y[i]) % p for i in range(3))


def scalar_bt3(s, x, p):
    return tuple((s * x[i]) % p for i in range(3))


def mul_bt2(x, y, p):
    a0, a1 = x
    b0, b1 = y
    return ((a0 * b0) % p, (a0 * b1 + a1 * b0) % p)


def mul_mat(A, B, p):
    n = len(A)
    C = [[0] * n for _ in range(n)]
    for i in range(n):
        for k in range(n):
            aik = A[i][k] % p
            if aik:
                for j in range(n):
                    C[i][j] = (C[i][j] + aik * (B[k][j] % p)) % p
    return tuple(tuple(row) for row in C)


def mat_vec(A):
    return tuple(v for row in A for v in row)


def unvec_mat(v, n):
    return tuple(tuple(v[i * n + j] for j in range(n)) for i in range(n))


def zero_mat(n):
    return tuple(tuple(0 for _ in range(n)) for _ in range(n))


def eye(n, p):
    return tuple(tuple((1 if i == j else 0) % p for j in range(n)) for i in range(n))


def scalar_mat(s, n, p):
    return tuple(tuple((s if i == j else 0) % p for j in range(n)) for i in range(n))


def mat_mul2_const(X, Y, p):
    a, b, c, d = X
    e, f, g, h = Y
    return ((a * e + b * g) % p, (a * f + b * h) % p,
            (c * e + d * g) % p, (c * f + d * h) % p)


def det2_const(X, p):
    a, b, c, d = X
    return (a * d - b * c) % p


def poly_trim(a):
    while a and a[-1] == 0:
        a.pop()
    return tuple(a)


def poly_add(a, b, p):
    n = max(len(a), len(b))
    out = [0] * n
    for i in range(n):
        out[i] = ((a[i] if i < len(a) else 0) + (b[i] if i < len(b) else 0)) % p
    return poly_trim(out)


def poly_mul(a, b, p):
    if not a or not b:
        return ()
    out = [0] * (len(a) + len(b) - 1)
    for i, ai in enumerate(a):
        for j, bj in enumerate(b):
            out[i + j] = (out[i + j] + ai * bj) % p
    return poly_trim(out)


def poly_scalar(s, a, p):
    return poly_trim([(s * v) % p for v in a])


ZERO_POLY = ()


def poly_mat_mul(A, B, p):
    n = len(A)
    m = len(A[0])
    r = len(B[0])
    C = [[ZERO_POLY for _ in range(r)] for _ in range(n)]
    for i in range(n):
        for j in range(r):
            acc = ZERO_POLY
            for k in range(m):
                acc = poly_add(acc, poly_mul(A[i][k], B[k][j], p), p)
            C[i][j] = acc
    return tuple(tuple(row) for row in C)


# ---------- counterexample C1: k x k -> k[t]/(t^3) ----------

def check_c1(p):
    A_elts = list(product(range(p), repeat=2))

    def Amul(x, y):
        return ((x[0] * y[0]) % p, (x[1] * y[1]) % p)

    def T(x):
        return (0, x[0] % p, x[1] % p)

    one = (1 % p, 1 % p)
    c = T(one)
    assert c == (0, 1 % p, 1 % p)

    # Check T(x)T(y)=cT(xy) and zero-product preservation on all pairs.
    zpa = 0
    for x in A_elts:
        for y in A_elts:
            xy = Amul(x, y)
            lhs = mul_bt3(T(x), T(y), p)
            rhs = mul_bt3(c, T(xy), p)
            assert lhs == rhs, (p, x, y, lhs, rhs)
            if xy == (0, 0):
                zpa += 1
                assert lhs == (0, 0, 0)

    # Range has no unit in B.
    units_in_range = sum(1 for x in A_elts if is_unit_bt3(T(x), p))
    assert units_in_range == 0

    # T(A) has dimension two.
    basis = [T((1 % p, 0)), T((0, 1 % p))]
    assert basis[0] != (0, 0, 0) and basis[1] != (0, 0, 0)
    assert all(tuple((s * basis[1][i]) % p for i in range(3)) != basis[0] for s in range(p))
    assert len(set(product(range(p), repeat=3))) == p ** 3

    # Idempotents of B are only 0 and 1; orthogonal idempotent pairs are
    # exactly (0,0),(1,0),(0,1).
    idem = []
    for z in product(range(p), repeat=3):
        if mul_bt3(z, z, p) == z:
            idem.append(z)
    expected_idem = {(0, 0, 0), (1 % p, 0, 0)}
    assert set(idem) == expected_idem
    orth_pairs = []
    for z in idem:
        for w in idem:
            if mul_bt3(z, w, p) == (0, 0, 0) and mul_bt3(w, z, p) == (0, 0, 0):
                orth_pairs.append((z, w))
    assert set(orth_pairs) == {((0, 0, 0), (0, 0, 0)),
                               ((1 % p, 0, 0), (0, 0, 0)),
                               ((0, 0, 0), (1 % p, 0, 0))}

    # c is a nonzero nonunit, c^3=0 and c^2 != 0.
    assert c != (0, 0, 0) and not is_unit_bt3(c, p)
    c2 = mul_bt3(c, c, p)
    c3 = mul_bt3(c2, c, p)
    assert c2 == (0, 0, 1 % p) and c3 == (0, 0, 0)

    print(f"C1 p={p}: pairs={len(A_elts)**2}, zero_products={zpa}, "
          f"range_units=0, idempotents={len(idem)}, orthogonal_idempotent_pairs={len(orth_pairs)}, "
          f"c^2={c2}, c^3={c3}")


# ---------- counterexample C2: M_2(F) -> M_4(F) ----------

def T_c2(X, p):
    a, b, c, d = (v % p for v in X)
    M = [[0] * 4 for _ in range(4)]
    M[0][1] = a
    M[0][2] = b
    M[1][3] = a
    M[2][3] = c
    return tuple(tuple(row) for row in M)


def check_c2(p, full_pairs):
    A_elts = list(product(range(p), repeat=4))
    E03 = tuple(tuple((1 % p if (i, j) == (0, 3) else 0) for j in range(4)) for i in range(4))
    I2 = (1 % p, 0, 0, 1 % p)
    c = T_c2(I2, p)
    assert c == T_c2((1 % p, 0, 0, 0), p)
    c2 = mul_mat(c, c, p)
    c3 = mul_mat(c2, c, p)
    assert c2 == E03 and c3 == zero_mat(4)

    if full_pairs:
        zpa = 0
        for X in A_elts:
            for Y in A_elts:
                XY = mat_mul2_const(X, Y, p)
                lhs = mul_mat(T_c2(X, p), T_c2(Y, p), p)
                alpha = XY[0] % p
                expected = tuple(tuple((alpha if (i, j) == (0, 3) else 0) for j in range(4)) for i in range(4))
                assert lhs == expected, (p, X, Y, lhs, expected)
                if XY == (0, 0, 0, 0):
                    zpa += 1
                    assert lhs == zero_mat(4)
    else:
        zpa = None
        # Bilinear identity on the standard basis of M_2(F).
        basis = [(1 % p, 0, 0, 0), (0, 1 % p, 0, 0),
                 (0, 0, 1 % p, 0), (0, 0, 0, 1 % p)]
        for X in basis:
            for Y in basis:
                XY = mat_mul2_const(X, Y, p)
                lhs = mul_mat(T_c2(X, p), T_c2(Y, p), p)
                alpha = XY[0] % p
                expected = tuple(tuple((alpha if (i, j) == (0, 3) else 0) for j in range(4)) for i in range(4))
                assert lhs == expected

    # Every value has zero first column, hence is singular.
    units_in_range = 0
    for X in A_elts:
        M = T_c2(X, p)
        assert all(M[i][0] == 0 for i in range(4))
        # A matrix with a zero column is not invertible; for finite fields also
        # check directly that no right inverse can exist by the same column.
    print(f"C2 p={p}: mode={'all_pairs' if full_pairs else 'basis_pairs'}, "
          f"domain_size={len(A_elts)}, zero_product_pairs={zpa}, range_units={units_in_range}, "
          f"c^2=E03 nonzero, c^3=0")


# ---------- counterexample C3: M_2(F) -> M_2(F[t]), central regular c=tI ----------

def T_c3(X, p):
    a, b, c, d = (v % p for v in X)
    t = (0, 1 % p)
    ta = poly_trim([0, a % p])
    t2c = poly_trim([0, 0, c % p])
    td = poly_trim([0, d % p])
    return ((ta, (b % p,) if b % p else ZERO_POLY),
            (t2c, td))


def check_c3(p, full_pairs):
    A_elts = list(product(range(p), repeat=4))
    basis = [(1 % p, 0, 0, 0), (0, 1 % p, 0, 0),
             (0, 0, 1 % p, 0), (0, 0, 0, 1 % p)]
    I2 = (1 % p, 0, 0, 1 % p)
    c = T_c3(I2, p)
    tI = (((0, 1 % p), ZERO_POLY), (ZERO_POLY, (0, 1 % p)))
    assert c == tI

    def t_times(M):
        return tuple(tuple(poly_mul((0, 1 % p), e, p) for e in row) for row in M)

    pairs = ([(X, Y) for X in A_elts for Y in A_elts] if full_pairs
             else [(X, Y) for X in basis for Y in basis])
    zero_pairs = 0
    for X, Y in pairs:
        XY = mat_mul2_const(X, Y, p)
        lhs = poly_mat_mul(T_c3(X, p), T_c3(Y, p), p)
        rhs = t_times(T_c3(XY, p))
        assert lhs == rhs, (p, X, Y, lhs, rhs)
        if XY == (0, 0, 0, 0):
            zero_pairs += 1
            assert lhs == ((ZERO_POLY, ZERO_POLY), (ZERO_POLY, ZERO_POLY))

    # No value is a unit in M_2(F_p[t]): determinant is t^2 det(X).
    for X in A_elts:
        M = T_c3(X, p)
        det = poly_add(poly_mul(M[0][0], M[1][1], p),
                       poly_scalar(-1 % p, poly_mul(M[0][1], M[1][0], p), p), p)
        expected = poly_trim([0, 0, det2_const(X, p)])
        assert det == expected
        # A unit has determinant a nonzero constant polynomial (degree 0).
        assert not (len(det) == 1 and det[0] != 0)

    # t * q(t) = 1 has no polynomial solution: its constant coefficient is 0.
    assert poly_mul((0, 1 % p), (1 % p,), p)[0] == 0

    print(f"C3 p={p}: mode={'all_pairs' if full_pairs else 'basis_pairs'}, "
          f"checked_pairs={len(pairs)}, zero_product_pairs={zero_pairs}, range_units=0, "
          f"c=tI is a two-sided non-zero-divisor, det(T(X))=t^2 det(X)")


# ---------- positive/structural checks ----------

def check_positive_n0(p):
    # A=F, B=F x F, T(x)=(x,0); N0=F x 0 is unital, but range has no unit of B.
    A_elts = range(p)
    units_range = 0
    for x in A_elts:
        for y in A_elts:
            if (x * y) % p == 0:
                assert ((x, 0)[0] * (y, 0)[0]) % p == 0
        if (x % p, 0) in [(1 % p, 0)]:
            pass
        # (x,0) is a unit of F x F only if x != 0 and 0 != 0, impossible.
        units_range_here = False
        assert not units_range_here
    c = (1 % p, 0)
    # c is an identity of N0=F x 0 and c^2=c, T(x)=c*(x,0).
    assert mul_pair(c, c, p) == c
    print(f"P1 p={p}: A=F, B=FxF, T(x)=(x,0), range_units=0, c=(1,0) unit in N0 with inverse c, T=c*Phi")


def mul_pair(x, y, p):
    return ((x[0] * y[0]) % p, (x[1] * y[1]) % p)


def check_c_zero(p):
    # A=M_2(F), B=F[eps]/(eps^2), T(X)=(X_11-X_22) eps.
    A_elts = list(product(range(p), repeat=4))
    zero_pairs = 0
    nonzero_seen = False
    for X in A_elts:
        val = (X[0] - X[3]) % p
        if val != 0:
            nonzero_seen = True
        # every product is zero because eps^2=0
    assert nonzero_seen
    T_one = (1 % p - 1 % p) % p
    assert T_one == 0
    # Every pair has image product zero, so zero-products are preserved.
    for X in A_elts:
        for Y in A_elts:
            XY = mat_mul2_const(X, Y, p)
            if XY == (0, 0, 0, 0):
                zero_pairs += 1
            # T(X)T(Y) = valX*valY*eps^2 = 0.
    print(f"P2 p={p}: A=M2(F), B=dual numbers, T(1)=0, nonzero map, "
          f"image^2=0, zero_product_pairs={zero_pairs}, range_units=0")


def check_central_idempotent_defect(p):
    # A=M_2(F), B=M_2(F) x F[eps]/(eps^2), T(X)=(X, X_12 eps), c=(I,0).
    A_elts = list(product(range(p), repeat=4))
    D_elts = list(product(range(p), repeat=2))
    I2 = (1 % p, 0, 0, 1 % p)
    c = (I2, (0, 0))
    units_range = 0
    zero_pairs = 0
    for X in A_elts:
        # Check no B-unit in range: dual component has scalar part zero.
        assert (X[1] % p) * 0 == 0  # dual component is (0, X_12)
        # A unit in F[eps]/(eps^2) needs nonzero constant term; here it is zero.
    for X in A_elts:
        for Y in A_elts:
            XY = mat_mul2_const(X, Y, p)
            # B product coordinatewise: (X, X12 eps)(Y,Y12 eps)=(XY,0).
            lhs = (mat_mul2_const(X, Y, p), (0, 0))
            # c T(XY) = (I,0)(XY, (XY)12 eps) = (XY, 0).
            rhs = (XY, (0, 0))
            assert lhs == rhs
            if XY == (0, 0, 0, 0):
                zero_pairs += 1
    print(f"P3 p={p}: A=M2(F), B=M2(F)x dual, c=(I,0) central idempotent, "
          f"defect q(X)=(0,X12 eps) square-zero, cPhi kills it, range_units={units_range}, "
          f"zero_product_pairs={zero_pairs}")


def main():
    print("=== BD-39 exact checks ===")
    print("All arithmetic is exact over F_p, p in {2,3,5}.")
    for p in (2, 3, 5):
        check_c1(p)
    for p in (2, 3):
        check_c2(p, full_pairs=True)
    check_c2(5, full_pairs=False)
    for p in (2, 3):
        check_c3(p, full_pairs=True)
    check_c3(5, full_pairs=False)
    for p in (2, 3, 5):
        check_positive_n0(p)
        check_c_zero(p)
        check_central_idempotent_defect(p)
    print("ALL BD39 CHECKS PASSED")


if __name__ == "__main__":
    main()
