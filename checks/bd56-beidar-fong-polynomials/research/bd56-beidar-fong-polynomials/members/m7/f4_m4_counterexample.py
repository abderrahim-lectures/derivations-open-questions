#!/usr/bin/env python3
"""Exact certificate for the F_4/M_4 polarization counterexamples.

No randomness and no floating point.  Basis checks suffice because every
identity checked on bases is F_4-linear or F_4-bilinear by its displayed
formula; the two failed identities have explicit nonzero witnesses.
"""

N = 4
# F_4 = F_2[w]/(w^2+w+1), encoded as 0,1,w,1+w by 0,1,2,3.
MUL = (
    (0, 0, 0, 0),
    (0, 1, 2, 3),
    (0, 2, 3, 1),
    (0, 3, 1, 2),
)


def fa(a, b):
    return a ^ b


def fm(a, b):
    return MUL[a][b]


def ma(a, b):
    return tuple(fa(x, y) for x, y in zip(a, b))


def mm(a, b):
    out = []
    for i in range(N):
        for j in range(N):
            z = 0
            for k in range(N):
                z = fa(z, fm(a[N*i+k], b[N*k+j]))
            out.append(z)
    return tuple(out)


def sm(s, a):
    return tuple(fm(s, x) for x in a)


def tr(a):
    z = 0
    for i in range(N):
        z = fa(z, a[N*i+i])
    return z


ZERO = (0,) * (N*N)
IDENT = tuple(1 if i == j else 0 for i in range(N) for j in range(N))


def scalar(s):
    return sm(s, IDENT)


def delta(a):
    # Central-valued additive map delta(a)=w*tr(a)*I.
    return scalar(fm(2, tr(a)))


def alpha(a):
    # alpha(a)=a+delta(a); lambda=1, sigma=id, mu=delta.
    return ma(a, delta(a))


def polar(a, b):
    # P(X^2)(a,b)=ab+ba, equal to [a,b] in characteristic two.
    return ma(mm(a, b), mm(b, a))


def square_derivative(a):
    # D(X^2)_a(delta(a))=delta(a)*a+a*delta(a).
    da = delta(a)
    return ma(mm(da, a), mm(a, da))


def unit(i, j):
    a = [0] * (N*N)
    a[N*i+j] = 1
    return tuple(a)


def show(a):
    return [[a[N*i+j] for j in range(N)] for i in range(N)]


def main():
    basis = [unit(i, j) for i in range(N) for j in range(N)]

    # alpha is bijective: alpha^2=id.  F_4-linearity makes basis checks enough.
    for a in basis:
        assert alpha(alpha(a)) == a

    # The complete polarization identity for alpha, on all 256 basis pairs.
    for a in basis:
        for b in basis:
            assert alpha(polar(a, b)) == polar(alpha(a), alpha(b))

    # The complete polarization identity for the f-derivation delta.
    for a in basis:
        for b in basis:
            assert delta(polar(a, b)) == ma(
                polar(delta(a), b), polar(a, delta(b)))

    x = unit(0, 0)
    # alpha(x^2) != alpha(x)^2; their sum (difference in char 2) is I.
    hom_gap = ma(alpha(mm(x, x)), mm(alpha(x), alpha(x)))
    assert hom_gap == IDENT

    # delta(x^2) != delta(x)x+x delta(x); the gap is w*I.
    der_gap = ma(delta(mm(x, x)), square_derivative(x))
    assert der_gap == scalar(2)

    print("PASS: alpha^2=id on all 16 matrix-unit basis elements")
    print("PASS: alpha is a P(X^2)-homomorphism on all 256 basis pairs")
    print("PASS: delta is a P(X^2)-derivation on all 256 basis pairs")
    print("WITNESS x=E_11: alpha(x^2)+alpha(x)^2 = I_4 (nonzero)")
    print("WITNESS x=E_11: delta(x^2)+delta(x)x+x delta(x) = w*I_4 (nonzero)")
    print("alpha(x) =", show(alpha(x)))
    print("alpha(x)^2 =", show(mm(alpha(x), alpha(x))))


if __name__ == "__main__":
    main()
