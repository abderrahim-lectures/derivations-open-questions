#!/usr/bin/env python3
"""Exact certificates for the sharpness of the f-Jordan reduction.

Part 1 (field Q, M_4(Q)): for f(X,Y)=XY-YX we have u(f(x,x))=0
identically, so every additive u is f-Jordan.  The unital additive map
u(x)=x+[E12,x] is neither a homomorphism nor an antihomomorphism: on E21
square preservation fails.  Rational arithmetic only (integers here).

Part 2 (F_3[eps,delta]/(eps,delta)^3): m=3, f(X1,X2,X3)=X1X2X3+X2X1X3
has coefficient sum c=2 (a unit), and sigma fixes F_3 and applies the
F_3-linear T on the maximal ideal J with T(eps)=eps, T(delta)=eps and
T(J^2)=0.  Every cube in this ring lies in F_3 because J^3=0 and
3=0, so sigma preserves cubes and hence is f-Jordan.  It is not a
Jordan homomorphism.  Here m!/2=3=0 in F_3, which is exactly the
regularity hypothesis that failed.  Exhaustive arithmetic in all
3^6=729 ring elements.
"""

import itertools

# ---------------------------------------------------------------- Part 1


def mmul(A, B):
    n = len(A)
    return [
        [sum(A[i][k] * B[k][j] for k in range(n)) for j in range(n)]
        for i in range(n)
    ]


def madd(A, B):
    return [[A[i][j] + B[i][j] for j in range(len(A))] for i in range(len(A))]


def msub(A, B):
    return [[A[i][j] - B[i][j] for j in range(len(A))] for i in range(len(A))]


def zero_mat(n):
    return [[0] * n for _ in range(n)]


def E_mat(n, i, j):
    A = zero_mat(n)
    A[i][j] = 1
    return A


def part1():
    n = 4
    A = E_mat(n, 0, 1)  # E12 in a 4x4 matrix ring
    I = [[1 if i == j else 0 for j in range(n)] for i in range(n)]

    def sigma(X):
        # sigma(X) = X + [E12, X]
        return madd(X, msub(mmul(A, X), mmul(X, A)))

    assert sigma(I) == I
    X = E_mat(n, 1, 0)  # E21
    X2 = mmul(X, X)
    assert X2 == zero_mat(n)
    lhs = sigma(X2)
    rhs = mmul(sigma(X), sigma(X))
    assert lhs == zero_mat(n)
    assert rhs != zero_mat(n)
    # Explicitly rhs is E11+E22.
    expected = madd(E_mat(n, 0, 0), E_mat(n, 1, 1))
    assert rhs == expected
    print("Part 1: sigma(1)=1; sigma(E21^2)=0 but sigma(E21)^2=E11+E22.")
    print("Part 1: sigma is neither a homomorphism nor an antihomomorphism.")


# ---------------------------------------------------------------- Part 2
# Basis order: 1, eps, delta, eps^2, eps*delta, delta^2.
P = 3
MONOM = [
    (0, 0),  # 1
    (1, 0),  # eps
    (0, 1),  # delta
    (2, 0),  # eps^2
    (1, 1),  # eps*delta
    (0, 2),  # delta^2
]
MON_INDEX = {m: i for i, m in enumerate(MONOM)}


def radd(x, y):
    return tuple((x[i] + y[i]) % P for i in range(6))


def rmul(x, y):
    out = [0] * 6
    for i, (a, b) in enumerate(MONOM):
        if x[i] == 0:
            continue
        for j, (c, d) in enumerate(MONOM):
            if y[j] == 0:
                continue
            deg = (a + b) + (c + d)
            if deg >= 3:
                continue  # (eps,delta)^3 = 0
            key = (a + c, b + d)
            out[MON_INDEX[key]] = (
                out[MON_INDEX[key]] + x[i] * y[j]
            ) % P
    return tuple(out)


def rscalar(k, x):
    return tuple((k * v) % P for v in x)


def rpow(x, e):
    out = (1, 0, 0, 0, 0, 0)
    base = x
    while e:
        if e & 1:
            out = rmul(out, base)
        base = rmul(base, base)
        e >>= 1
    return out


def sigma(x):
    # Fix coefficient of 1; T(e1)=eps, T(e2)=eps, T(J^2)=0.
    c0, c1, c2, c3, c4, c5 = x
    return (c0, (c1 + c2) % P, 0, 0, 0, 0)


def part2():
    all_elements = list(itertools.product(range(P), repeat=6))
    assert len(all_elements) == 729
    for x in all_elements:
        lhs = sigma(rpow(x, 3))
        rhs = rpow(sigma(x), 3)
        assert lhs == rhs
        # Diagonal f-value is 2*x^3 for f=X1X2X3+X2X1X3.
        lhs_f = sigma(rscalar(2, rpow(x, 3)))
        rhs_f = rscalar(2, rpow(sigma(x), 3))
        assert lhs_f == rhs_f
    print("Part 2: sigma(x^3)=sigma(x)^3 verified on all 729 elements of A.")
    print("Part 2: hence f(x,x,x)=2x^3 is preserved for f=X1X2X3+X2X1X3.")

    eps = (0, 1, 0, 0, 0, 0)
    delta = (0, 0, 1, 0, 0, 0)
    # Jordan product eps o delta = eps*delta + delta*eps.
    jordan = radd(rmul(eps, delta), rmul(delta, eps))
    image_jordan = sigma(jordan)
    rhs_jordan = radd(rmul(sigma(eps), sigma(delta)), rmul(sigma(delta), sigma(eps)))
    assert image_jordan == (0, 0, 0, 0, 0, 0)
    assert rhs_jordan == (0, 0, 0, 2, 0, 0)
    assert rhs_jordan != image_jordan
    print(f"Part 2: sigma(eps o delta)={image_jordan}, "
          f"sigma(eps)sigma(delta)+sigma(delta)sigma(eps)={rhs_jordan}.")
    print("Part 2: sigma is not a Jordan homomorphism; m!/2=3=0 in F_3.")


if __name__ == "__main__":
    part1()
    part2()
