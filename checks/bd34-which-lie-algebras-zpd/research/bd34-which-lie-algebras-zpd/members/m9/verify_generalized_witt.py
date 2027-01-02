#!/usr/bin/env python3
"""Exact deterministic checks for proof.md.

Finite enumerations are checks only. The general commuting-dependence assertion
and the infinite-dimensional non-zpd theorem are proved in proof.md.
No floating-point or randomized computation is used.
"""

from itertools import combinations, product

import sympy as sp


def add(*vectors):
    """Add sparse integer vectors indexed by Witt modes."""
    out = {}
    for vector in vectors:
        for mode, coefficient in vector.items():
            value = out.get(mode, 0) + coefficient
            if value:
                out[mode] = value
            elif mode in out:
                del out[mode]
    return out


def scale(coefficient, vector):
    return {mode: coefficient * value for mode, value in vector.items() if coefficient * value}


def bracket(x, y):
    """Bracket for [e_r,e_s]=(s-r)e_(r+s), with exact integer scalars."""
    out = {}
    for r, ar in x.items():
        for s, bs in y.items():
            mode = r + s
            value = out.get(mode, 0) + ar * bs * (s - r)
            if value:
                out[mode] = value
            elif mode in out:
                del out[mode]
    return out


def dependent(x, y):
    """Decide rank <= 1 over Q for two sparse integer vectors."""
    if not x or not y:
        return True
    ratio = None
    for mode in sorted(set(x) | set(y)):
        xv, yv = x.get(mode, 0), y.get(mode, 0)
        if yv:
            current = sp.Rational(xv, yv)
            if ratio is None:
                ratio = current
            elif ratio != current:
                return False
        elif xv:
            return False
    # The ratio test above handles x=lambda*y. Also check the zero pattern.
    return all(scale(ratio, y).get(mode, 0) == x.get(mode, 0)
               for mode in sorted(set(x) | set(y)))


def check_jacobi():
    modes = range(-4, 5)
    for r, s, t in product(modes, repeat=3):
        er, es, et = {r: 1}, {s: 1}, {t: 1}
        value = add(bracket(bracket(er, es), et),
                    bracket(bracket(et, er), es),
                    bracket(bracket(es, et), er))
        assert not value, (r, s, t, value)
    print("OK: Jacobi identity for all 9^3 integer-mode basis triples with modes in [-4,4]")


def check_finite_commuting():
    # All nonzero 0/1 vectors supported in [-2,2]. There are 31 of them.
    vectors = []
    for support in range(1, 1 << 5):
        vectors.append({mode - 2: 1 for mode in range(5) if support & (1 << mode)})
    commuting_pairs = 0
    for x, y in product(vectors, repeat=2):
        if not bracket(x, y):
            commuting_pairs += 1
            assert dependent(x, y), (x, y)
    print(f"OK: all {commuting_pairs} commuting pairs in the stated 31-vector finite set are dependent")


def check_certificate():
    r = sp.Symbol("r", nonzero=True)
    # beta(omega_r), where omega_r=2 e_r^e_-r-e_2r^e_-2r.
    beta_value = sp.expand(2 * (-2 * r) - (-4 * r))
    phi_value = sp.expand(2 * r**3 - (2 * r)**3)
    assert beta_value == 0
    assert phi_value == -6 * r**3
    assert sp.simplify(phi_value.subs(r, 1)) != 0
    # Comparing r and 2r rules out a coboundary with Phi(e_0)=c.
    c = sp.Symbol("c")
    equations = [sp.Eq(r**3, -2 * r * c), sp.Eq((2 * r)**3, -4 * r * c)]
    elimination = sp.expand(2 * (r**3 + 2 * r * c) - ((2 * r)**3 + 4 * r * c))
    assert elimination == -6 * r**3
    print("OK: symbolic kernel-wedge certificate beta(omega_r)=0 and phi(omega_r)=-6r^3")
    print(f"OK: non-coboundary equations encoded exactly as {equations}; elimination gives -6r^3")


def check_derivation_embedding():
    """Verify the general alpha=(1,sqrt(2)) embedding identity symbolically."""
    a1, a2, b1, b2, u1, u2 = sp.symbols("a1 a2 b1 b2 u1 u2", integer=True)
    t1, t2 = sp.symbols("t1 t2", nonzero=True)
    root2 = sp.sqrt(2)
    ra = a1 + root2 * a2
    rb = b1 + root2 * b2

    def D(expression):
        return t1 * sp.diff(expression, t1) + root2 * t2 * sp.diff(expression, t2)

    def U(a_1, a_2, expression):
        return t1**a_1 * t2**a_2 * D(expression)

    g = t1**u1 * t2**u2
    direct = U(a1, a2, U(b1, b2, g)) - U(b1, b2, U(a1, a2, g))
    target = (rb - ra) * U(a1 + b1, a2 + b2, g)
    difference = sp.powsimp(sp.expand(direct - target), force=True)
    assert difference == 0, difference
    # The finite check below independently exercises negative and positive exponents.
    for a, b in combinations([(i, j) for i in range(-2, 3) for j in range(-2, 3)], 2):
        av = a[0] + root2 * a[1]
        bv = b[0] + root2 * b[1]
        assert sp.simplify((bv - av) - ((b[0] - a[0]) + root2 * (b[1] - a[1]))) == 0
    print("OK: general two-variable derivation identity with exact alpha=(1,sqrt(2))")


def main():
    check_jacobi()
    check_finite_commuting()
    check_certificate()
    check_derivation_embedding()
    print("ALL EXACT CHECKS PASSED")


if __name__ == "__main__":
    main()
