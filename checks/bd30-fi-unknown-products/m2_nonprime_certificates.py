#!/usr/bin/env python3
"""Independent exhaustive exact checks for the non-prime counterexamples.

Each check loops over every pair (x,y) in the finite ring over F_2 or F_3.
No random sampling, no floating point.
"""
from itertools import product


def t2_mul(x, y, p):
    # element (alpha, u, beta) represents [[alpha,u],[0,beta]]
    a, u, b = x
    c, v, d = y
    return ((a * c) % p, (a * v + u * d) % p, (b * d) % p)


def dual_mul(x, y, p):
    # element (a,b) = a + b*eps, eps^2=0
    a, b = x
    c, d = y
    return ((a * c) % p, (a * d + b * c) % p)


def prod_mul(x, y, p):
    return ((x[0] * y[0]) % p, (x[1] * y[1]) % p)


def check_product(p):
    elems = list(product(range(p), repeat=2))
    a = (1, 0)
    b = (0, 1)
    # F(y)=(0,y_1), G(x)=(x_2,0)
    bad = []
    for x in elems:
        for y in elems:
            Gx = (x[1], 0)
            Fy = (0, y[0])
            term1 = prod_mul(prod_mul(a, x, p), Fy, p)
            term2 = prod_mul(prod_mul(Gx, y, p), b, p)
            if any((term1[i] + term2[i]) % p for i in range(2)):
                bad.append((x, y, term1, term2))
    # Nonstandard witness: y=(1,0) has y*b=0 but F(y)!=0
    y0 = (1, 0)
    nonstandard = (prod_mul(y0, b, p) == (0, 0)
                   and (0, y0[0]) != (0, 0))
    print(f"F_{p} x F_{p}: pairs={len(elems)**2}, failures={len(bad)}, "
          f"nonstandard_witness(y=(1,0))={nonstandard}")
    assert not bad and nonstandard


def check_t2(p):
    # basis tuple is (alpha,u,beta) = alpha*E11 + u*E12 + beta*E22
    elems = list(product(range(p), repeat=3))
    E12 = (0, 1, 0)
    a = b = E12
    # F(y)=y_11 E11, G(x)=x_22 E22
    bad = []
    for x in elems:
        for y in elems:
            Fy = (y[0], 0, 0)
            Gx = (0, 0, x[2])
            term1 = t2_mul(t2_mul(a, x, p), Fy, p)
            term2 = t2_mul(t2_mul(Gx, y, p), b, p)
            if any((term1[i] + term2[i]) % p for i in range(3)):
                bad.append((x, y, term1, term2))
    # Nonstandard witness y=E11: F(E11)=E11.
    y0 = (1, 0, 0)
    Fy0 = (y0[0], 0, 0)
    # Every standard F(y)=q*y*b is a scalar multiple of E12; E11 is not.
    nonstandard = (Fy0 != (0, 0, 0) and Fy0[0] == 1
                   and Fy0[1] == 0 and Fy0[2] == 0)
    print(f"T2(F_{p}): pairs={len(elems)**2}, failures={len(bad)}, "
          f"nonstandard_witness(F(E11)=E11)={nonstandard}")
    assert not bad and nonstandard


def check_dual(p):
    elems = list(product(range(p), repeat=2))
    eps = (0, 1)
    a = b = eps
    # F(y)=y_1*eps, G(x)=x_1*eps (both nonzero additive maps)
    bad = []
    for x in elems:
        for y in elems:
            Fy = (0, y[1])
            Gx = (0, x[1])
            term1 = dual_mul(dual_mul(a, x, p), Fy, p)
            term2 = dual_mul(dual_mul(Gx, y, p), b, p)
            if any((term1[i] + term2[i]) % p for i in range(2)):
                bad.append((x, y, term1, term2))
    # Witness y=eps: y*b=eps^2=0, but F(y)=eps !=0.
    y0 = eps
    Fy0 = (0, y0[1])
    nonstandard = (dual_mul(y0, b, p) == (0, 0) and Fy0 == eps)
    print(f"F_{p}[eps]/eps^2: pairs={len(elems)**2}, failures={len(bad)}, "
          f"nonstandard_witness(y=eps)={nonstandard}")
    assert not bad and nonstandard


def main():
    for p in (2, 3):
        check_product(p)
        check_t2(p)
        check_dual(p)


if __name__ == "__main__":
    main()
