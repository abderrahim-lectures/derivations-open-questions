#!/usr/bin/env python3
"""Exact deterministic checks for one-dimensional split extensions.

For every field F, every nonzero abelian Lie algebra V, and every T in End_F(V),
L = F e + V (direct sum) with [e,v]=T(v), [V,V]=0.  The map

    Delta(a e + v) = 0    if a = 0,
                   = v    if a != 0

is checked below to be a 2-local derivation that is not a derivation.

All arithmetic is exact: integers modulo a prime, or fractions.Fraction.
No floating point and no randomness are used.  The finite-field runs are
exhaustive over every pair of elements of the finite truncated space
V = F_p[t]/(t^n); they are certificates for those finite checks only.  The
proof in the accompanying report covers arbitrary fields and arbitrary V,T.
"""

from fractions import Fraction
from itertools import product


# ---------------------------------------------------------------------------
# Finite fields F_p, V = F_p[t] / (t^n), T = multiplication by t.
# An element of L is a tuple (a0, v_0, ..., v_{n-1}) representing
# a0*e + sum_{i=0}^{n-1} v_i t^i.  T shifts (v_0,...,v_{n-1}) to
# (0,v_0,...,v_{n-2}).
# ---------------------------------------------------------------------------

def verify_mod(p, n):
    assert p >= 2 and n >= 1
    dimL = n + 1
    zero = (0,) * dimL

    def vadd(u, v):
        return tuple((u[i] + v[i]) % p for i in range(n))

    def vscale(a, u):
        return tuple((a * u[i]) % p for i in range(n))

    def T(v):
        return (0,) + v[:-1]

    def bracket(x, y):
        # [a e+u, b e+w] = a T(w) - b T(u)
        a, u = x[0], x[1:]
        b, v = y[0], y[1:]
        tw, tu = T(v), T(u)
        return (0,) + tuple((a * tw[i] - b * tu[i]) % p for i in range(n))

    def addL(x, y):
        return tuple((x[i] + y[i]) % p for i in range(dimL))

    # Basis of L: e=(1,0,..), then t^0,...,t^{n-1}.
    basis = [tuple(1 if j == i else 0 for j in range(dimL))
             for i in range(dimL)]

    # Lie algebra: alternating on basis, Jacobi on basis triples.
    for x in basis:
        assert bracket(x, x) == zero
    for i in range(dimL):
        for j in range(dimL):
            assert addL(bracket(basis[i], basis[j]),
                        bracket(basis[j], basis[i])) == zero
    for i in range(dimL):
        for j in range(dimL):
            for k in range(dimL):
                lhs = bracket(basis[i], bracket(basis[j], basis[k]))
                mid = bracket(basis[j], bracket(basis[k], basis[i]))
                rhs = bracket(basis[k], bracket(basis[i], basis[j]))
                assert addL(addL(lhs, mid), rhs) == zero

    # A derivation with D(e)=u0 (u0 in V) and D|_V = d (d linear given by a
    # callable on V coordinates).  Since a=0 in D(e)=a e+u0, its image lies in V.
    def make_derivation(u0, d):
        def D(x):
            a0, v = x[0], x[1:]
            dv = d(v)
            # D(a0 e + v) = a0 u0 + d(v)
            return (0,) + tuple((a0 * u0[i] + dv[i]) % p for i in range(n))
        return D

    d_zero = lambda v: (0,) * n
    d_id = lambda v: tuple(v)

    # Check the derivation identity on basis brackets for all derivations used.
    derivations = []
    derivations.append(("zero", make_derivation((0,) * n, d_zero)))
    derivations.append(("id_V", make_derivation((0,) * n, d_id)))
    for u0 in product(range(p), repeat=n):
        derivations.append(("shift_u=" + str(u0), make_derivation(u0, d_zero)))

    for name, D in derivations:
        for x in basis:
            for y in basis:
                lhs = D(bracket(x, y))
                rhs = addL(bracket(D(x), y), bracket(x, D(y)))
                assert lhs == rhs, (p, n, name, x, y, lhs, rhs)

    by_name = {name: D for name, D in derivations}
    D_zero = by_name["zero"]
    D_id = by_name["id_V"]

    def Delta(x):
        # Universal split-extension map.
        if x[0] % p == 0:
            return zero
        return (0,) + x[1:]

    def inv(a):
        a %= p
        assert a != 0
        return pow(a, p - 2, p)

    elements = list(product(range(p), repeat=dimL))

    # Exhaustive 2-local verification over every ordered pair (x,y).
    for x in elements:
        dx = Delta(x)
        for y in elements:
            if x[0] % p != 0 and y[0] % p != 0:
                D = D_id
            elif x[0] % p != 0:
                # D(e)=Delta(x)/x[0], D|_V=0.
                u = vscale(inv(x[0]), x[1:])
                D = ("__constructed__", u)
            elif y[0] % p != 0:
                u = vscale(inv(y[0]), y[1:])
                D = ("__constructed__", u)
            else:
                D = ("__zero__", None)

            if isinstance(D, tuple):
                tag, u = D
                if tag == "__zero__":
                    F = D_zero
                else:
                    # Build directly; it was checked in the derivation list
                    # under the name "shift_u=...".
                    F = make_derivation(u, d_zero)
            else:
                F = D

            assert F(x) == dx
            assert F(y) == Delta(y)

    # Explicit non-additivity witness: Delta(e + 1) = 1, while
    # Delta(e) + Delta(1) = 0.  Here 1 is t^0 = basis vector 1.
    one_poly = (0,) + (1,) + (0,) * (n - 1)
    e = basis[0]
    e_plus_one = addL(e, one_poly)
    assert Delta(e_plus_one) == one_poly
    assert Delta(e_plus_one) != addL(Delta(e), Delta(one_poly))
    assert one_poly != zero

    return {
        "p": p,
        "n": n,
        "dim_L": dimL,
        "num_elements": len(elements),
        "num_checked_pairs": len(elements) ** 2,
        "num_derivations_prechecked": len(derivations),
    }


# ---------------------------------------------------------------------------
# Exact Q checks on V = Q[t]/(t^n), using fractions.Fraction.
# (Not exhaustive: Q[t]/(t^n) is infinite.  These are exact identity checks
# complementing the symbolic proof in the report.)
# ---------------------------------------------------------------------------

def verify_Q(n):
    dimL = n + 1
    Z = Fraction(0)
    O = Fraction(1)
    zero = (Z,) * dimL

    def vscale(a, u):
        return tuple(Fraction(a) * u[i] for i in range(n))

    def vadd(u, v):
        return tuple(u[i] + v[i] for i in range(n))

    def scaleL(a, x):
        return tuple(Fraction(a) * x[i] for i in range(dimL))

    def T(v):
        return (Z,) + v[:-1]

    def bracket(x, y):
        a, u = x[0], x[1:]
        b, v = y[0], y[1:]
        tw, tu = T(v), T(u)
        return (Z,) + tuple(a * tw[i] - b * tu[i] for i in range(n))

    def addL(x, y):
        return tuple(x[i] + y[i] for i in range(dimL))

    basis = [tuple(O if j == i else Z for j in range(dimL))
             for i in range(dimL)]

    for x in basis:
        assert bracket(x, x) == zero
    for i in range(dimL):
        for j in range(dimL):
            for k in range(dimL):
                lhs = bracket(basis[i], bracket(basis[j], basis[k]))
                mid = bracket(basis[j], bracket(basis[k], basis[i]))
                rhs = bracket(basis[k], bracket(basis[i], basis[j]))
                assert addL(addL(lhs, mid), rhs) == zero

    def deriv(u0, d):
        def D(x):
            a0, v = x[0], x[1:]
            dv = d(v)
            return (Z,) + tuple(a0 * u0[i] + dv[i] for i in range(n))
        return D

    D_zero = deriv((Z,) * n, lambda v: (Z,) * n)
    D_id = deriv((Z,) * n, lambda v: tuple(v))
    sample_u = vscale(Fraction(2, 3), tuple(Fraction(i + 1) for i in range(n)))
    D_shift = deriv(sample_u, lambda v: (Z,) * n)

    for D in (D_zero, D_id, D_shift):
        for x in basis:
            for y in basis:
                assert D(bracket(x, y)) == addL(bracket(D(x), y), bracket(x, D(y)))

    def Delta(x):
        if x[0] == 0:
            return zero
        return (Z,) + x[1:]

    # Sample 2-local pair checks covering all cases with exact rational scalars.
    one_poly = (Z,) + (O,) + (Z,) * (n - 1)
    one_v = (O,) + (Z,) * (n - 1)
    e = basis[0]
    x1 = addL(scaleL(Fraction(3, 5), e), one_poly)
    x2 = addL(scaleL(Fraction(-2, 7), e), scaleL(Fraction(5, 3), one_poly))
    # both e-coefficients nonzero: D_id matches
    assert D_id(x1) == Delta(x1) and D_id(x2) == Delta(x2)
    # x1 has e-coeff nonzero, one_poly has zero: D(e)=Delta(x1)/(3/5), D|V=0
    u = vscale(Fraction(5, 3), one_v)  # since Delta(x1)=one_poly
    D_match = deriv(u, lambda v: (Z,) * n)
    assert D_match(x1) == Delta(x1) and D_match(one_poly) == Delta(one_poly)
    # both in V: zero derivation
    assert D_zero(one_poly) == Delta(one_poly)
    assert Delta(addL(e, one_poly)) == one_poly
    assert Delta(addL(e, one_poly)) != addL(Delta(e), Delta(one_poly))

    return n


def main():
    print("Exact finite-field checks (F_p[t]/(t^n), exhaustive over L x L):")
    configs = [(2, 4), (2, 3), (3, 3), (5, 2), (7, 2)]
    for p, n in configs:
        info = verify_mod(p, n)
        print(
            "  p={p:2d}, n={n}: dim L={dim_L}, |L|={num_elements}, "
            "pairs={num_checked_pairs}, derivations prechecked={num_derivations_prechecked}".format(**info)
        )
    print("All finite-field assertions passed.")

    print("Exact rational checks in Q[t]/(t^n):")
    for n in (1, 2, 3, 4):
        verify_Q(n)
        print(f"  n={n}: passed exact Fraction checks (sampled identities, not exhaustive)")

    print("Done.")


if __name__ == "__main__":
    main()
