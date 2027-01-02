#!/usr/bin/env python3
"""Exact F4 check of the general characteristic-two certificate.

F4 = F2[w]/(w^2+w+1), with elements 0,1,w,w+1 encoded as 0,1,2,3.
Addition is XOR and multiplication is given by a fixed exact table.  The chosen
normal-form parameters are a=w, delta=1, t=1, so both a and t are nonzero.
"""

from itertools import product

MUL = (
    (0, 0, 0, 0),
    (0, 1, 2, 3),
    (0, 2, 3, 1),
    (0, 3, 1, 2),
)
INV = (None, 1, 3, 2)


def add(x, y):
    return x ^ y


def mul(x, y):
    return MUL[x][y]


def neg(x):
    return x


def sub(x, y):
    return add(x, neg(y))


def mv(A, v):
    return tuple(add(mul(A[i][0], v[0]), mul(A[i][1], v[1])) for i in range(2))


def mm(A, B):
    return tuple(tuple(add(mul(A[i][0], B[0][j]), mul(A[i][1], B[1][j])) for j in range(2)) for i in range(2))


def action(B, E, x, v):
    return tuple(add(mul(x[0], mv(B, v)[i]), mul(x[1], mv(E, v)[i])) for i in range(2))


def bracket(x, y, B, E):
    alpha, beta, s, t = x
    gamma, delta, u, v = y
    first = action(B, E, (alpha, beta), (u, v))
    second = action(B, E, (gamma, delta), (s, t))
    return (0, sub(mul(alpha, delta), mul(beta, gamma)), sub(first[0], second[0]), sub(first[1], second[1]))


def main():
    a, delta, t = 2, 1, 1  # a=w, delta=1, t=1
    B = ((a, 0), (0, add(a, 1)))
    E = ((0, delta), (1, 0))
    commutator = tuple(tuple(sub(mm(B, E)[i][j], mm(E, B)[i][j]) for j in range(2)) for i in range(2))
    assert commutator == E
    assert sub(mul(delta, mul(t, t)), mul(a, add(a, 1))) == 0

    # Check the module functional f on every zero-action pair.
    def f(x, v):
        # f(h,v1)=a, f(h,v2)=t*delta, and f(e,.)=0.
        return add(mul(x[0], mul(a, v[0])), mul(x[0], mul(mul(t, delta), v[1])))

    zero_action_pairs = 0
    for x in product(range(4), repeat=2):
        for v in product(range(4), repeat=2):
            if action(B, E, x, v) == (0, 0):
                zero_action_pairs += 1
                assert f(x, v) == 0, (x, v)

    # phi=h^* wedge (a*v1^*+t*delta*v2^*).
    def phi(x, y):
        ell_x = add(mul(a, x[2]), mul(mul(t, delta), x[3]))
        ell_y = add(mul(a, y[2]), mul(mul(t, delta), y[3]))
        return sub(mul(x[0], ell_y), mul(y[0], ell_x))

    elements = list(product(range(4), repeat=4))
    commuting = 0
    for x in elements:
        for y in elements:
            if bracket(x, y, B, E) == (0, 0, 0, 0):
                commuting += 1
                assert phi(x, y) == 0, (x, y)

    # omega=delta*h wedge v1+a*e wedge v2.
    h = (1, 0, 0, 0)
    e = (0, 1, 0, 0)
    v1 = (0, 0, 1, 0)
    v2 = (0, 0, 0, 1)
    b1 = bracket(h, v1, B, E)
    b2 = bracket(e, v2, B, E)
    bracket_omega = tuple(add(mul(delta, b1[i]), mul(a, b2[i])) for i in range(4))
    assert bracket_omega == (0, 0, 0, 0)
    value_omega = add(mul(delta, phi(h, v1)), mul(a, phi(e, v2)))
    assert value_omega == mul(a, delta) != 0
    print(f"F4 a=w,delta=1,t=1: [B,E]=E and determinant identity passed")
    print(f"module f vanished on all {zero_action_pairs} zero-action ordered pairs")
    print(f"alternating phi vanished on all {commuting} commuting ordered pairs")
    print(f"M' witness bracket=0 and phi(omega)={value_omega} (nonzero)")
    print("F4 EXACT CERTIFICATE CHECK PASSED")


if __name__ == "__main__":
    main()
