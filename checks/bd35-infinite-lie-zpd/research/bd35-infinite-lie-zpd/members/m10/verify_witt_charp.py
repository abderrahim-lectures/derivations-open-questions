#!/usr/bin/env python3
"""Exact integer-only checks for witt_charp_zpd.md.

Run from this directory:
    python3 verify_witt_charp.py

No floating point, randomness, or third-party packages are used.  The finite
enumerations are certificate checks/evidence; the infinite-dimensional claims
are proved in witt_charp_zpd.md.
"""

from itertools import combinations, product
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
ZERO = (0,)


def norm(c, p):
    """Canonical coefficient tuple, low degree first, over GF(p)."""
    a = [int(x) % p for x in c]
    if not a:
        return ZERO
    while len(a) > 1 and a[-1] == 0:
        a.pop()
    return tuple(a)


def add(a, b, p):
    n = max(len(a), len(b))
    return norm(
        [(a[i] if i < len(a) else 0) + (b[i] if i < len(b) else 0)
         for i in range(n)], p
    )


def neg(a, p):
    return norm([-x for x in a], p)


def sub(a, b, p):
    return add(a, neg(b, p), p)


def scale(a, c, p):
    return norm([c * x for x in a], p)


def mul(a, b, p):
    if a == ZERO or b == ZERO:
        return ZERO
    c = [0] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            c[i + j] = (c[i + j] + x * y) % p
    return norm(c, p)


def derivative(a, p):
    if len(a) <= 1:
        return ZERO
    return norm([i * a[i] for i in range(1, len(a))], p)


def bracket(f, g, p):
    """Coefficient polynomial of [f d/dt, g d/dt]."""
    return sub(mul(f, derivative(g, p), p),
               mul(derivative(f, p), g, p), p)


def coeff(a, i):
    return a[i] if i < len(a) else 0


def monomial(n):
    return tuple([0] * n + [1])


def phi(f, g, p):
    """Equation (3.2), the full-W certificate for p >= 5."""
    return (coeff(f, p) * coeff(g, 1)
            - coeff(f, 1) * coeff(g, p)
            + coeff(f, 0) * coeff(g, p + 1)
            - coeff(f, p + 1) * coeff(g, 0)) % p


def phi_plus(f, g, p):
    """Restriction of phi to W_+."""
    return (coeff(f, p) * coeff(g, 1)
            - coeff(f, 1) * coeff(g, p)) % p


def basis_phi(m, n, p):
    """Equation (3.1), independently of the coefficient formula above."""
    a, r = divmod(m, p)
    b, s = divmod(n, p)
    if a + b == 1 and (r, s) == (0, 1):
        return 1 % p
    if a + b == 1 and (r, s) == (1, 0):
        return -1 % p
    return 0


def wedge_bracket(terms, p):
    """Bracket of sum coefficient * e_m wedge e_n."""
    out = ZERO
    for c, m, n in terms:
        out = add(out, scale(bracket(monomial(m), monomial(n), p), c, p), p)
    return out


def wedge_phi(terms, p, positive=False):
    out = 0
    form = phi_plus if positive else phi
    for c, m, n in terms:
        out = (out + c * form(monomial(m), monomial(n), p)) % p
    return out


def polynomial_in_T(a, p):
    """Turn sum a_i T^i into sum a_i t^(pi)."""
    if a == ZERO:
        return ZERO
    out = [0] * ((len(a) - 1) * p + 1)
    for i, x in enumerate(a):
        out[i * p] = x % p
    return norm(out, p)


def check_certificates():
    data = json.loads((HERE / "certificates.json").read_text())
    for record in data["certificates"]:
        p = record["p"]
        assert p >= 5
        terms = [(x["coefficient"] % p, x["m"], x["n"])
                 for x in record["omega_terms"]]
        assert wedge_bracket(terms, p) == ZERO
        value = wedge_phi(terms, p)
        plus_value = wedge_phi(terms, p, positive=True)
        assert value == record["phi_omega"] % p == 3 % p
        assert plus_value == record["phi_plus_omega"] % p == 3 % p

        # Check the recorded ordered basis values against equation (3.1), and
        # check that the list is complete in the boxed range 0 <= m,n <= p+1.
        expected = []
        for m in range(p + 2):
            for n in range(p + 2):
                value = basis_phi(m, n, p)
                if value:
                    expected.append({"m": m, "n": n, "value": value})
        assert record["full_nonzero_ordered_basis_values"] == expected
        for item in expected:
            assert phi(monomial(item["m"]), monomial(item["n"]), p) == item["value"]

        expected_plus = [x for x in expected if x["m"] >= 1 and x["n"] >= 1]
        assert record["positive_nonzero_ordered_basis_values"] == expected_plus
        for item in expected_plus:
            assert phi_plus(monomial(item["m"]), monomial(item["n"]), p) == item["value"]

        # Equivalence of (3.1) and (3.2) on a larger deterministic wedge box.
        for m in range(2 * p + 3):
            for n in range(2 * p + 3):
                assert phi(monomial(m), monomial(n), p) == basis_phi(m, n, p)
        print(f"p={p}: JSON certificate, kernel wedge, and basis formulas OK")


def check_exhaustive_box(p, degree):
    """Exhaust all ordered coefficient boxes; no sampling is involved."""
    polys = [norm(c, p) for c in product(range(p), repeat=degree + 1)]
    derivatives = {f: derivative(f, p) for f in polys}
    pairs = commuting = positive_commuting = 0
    for f in polys:
        df = derivatives[f]
        for g in polys:
            pairs += 1
            b = sub(mul(f, derivatives[g], p), mul(df, g, p), p)
            if b != ZERO:
                continue
            commuting += 1
            assert phi(f, g, p) == 0, ("full", p, f, g)
            if f[0] == 0 and g[0] == 0:
                positive_commuting += 1
                assert phi_plus(f, g, p) == 0, ("positive", p, f, g)
    print(f"p={p}, degree<={degree}: {pairs} ordered pairs, "
          f"{commuting} commuting; {positive_commuting} positive commuting; OK")


def check_rational_K_dependence(p):
    """Check y=(u/v)x with u,v in F[T], including non-polynomial ratios."""
    ratios = [
        ((1, 1), (1, -1)),
        ((1, 2, 1), (1, 1)),
        ((0, 1), (1, 1)),
        ((1, 0, 1), (1, -1, 1)),
    ]
    bases = [
        norm([(i * i + 2 * i + 1) for i in range(2 * p + 2)], p),
        monomial(1),
        add(monomial(0), monomial(1), p),
        norm([0] + [(i + 1) for i in range(1, 2 * p + 1)], p),
    ]
    count = 0
    for u, v in ratios:
        u = norm(u, p)
        v = norm(v, p)
        assert v != ZERO
        ut = polynomial_in_T(u, p)
        vt = polynomial_in_T(v, p)
        for z in bases:
            x = mul(vt, z, p)
            y = mul(ut, z, p)
            assert bracket(x, y, p) == ZERO
            assert phi(x, y, p) == 0, ("rational full", p, u, v, z)
            if x[0] == 0 and y[0] == 0:
                assert phi_plus(x, y, p) == 0, ("rational positive", p, u, v, z)
            count += 1
    print(f"p={p}: {count} rational K-dependent commuting pairs OK")


def decompose_R(f, p, positive=False):
    """Decompose f d/dt in the free R-basis used in the proof.

    Returns R-coefficient tuples (polynomials in T), one per basis element.
    """
    out = [[0] for _ in range(p)]
    for n, c in enumerate(f):
        if c % p == 0:
            continue
        a, r = divmod(n, p)
        if positive:
            assert n >= 1
            if r == 0:
                assert a >= 1
                a -= 1
        component = out[r]
        if len(component) <= a:
            component.extend([0] * (a + 1 - len(component)))
        component[a] = (component[a] + c) % p
    return [norm(c, p) for c in out]


def check_small_prime_bracket_images(p, positive=False):
    """Verify the monomial, distinct-component images implying injectivity."""
    exponents = ([p] + list(range(1, p))) if positive else list(range(p))
    images = []
    readable = []
    for i, j in combinations(range(p), 2):
        b = bracket(monomial(exponents[i]), monomial(exponents[j]), p)
        decomposition = decompose_R(b, p, positive=positive)
        nonzero = [r for r, c in enumerate(decomposition) if c != ZERO]
        assert len(nonzero) == 1, (p, positive, i, j, decomposition)
        images.append(nonzero[0])
        readable.append((i, j, decomposition))
    # A wedge basis maps to distinct target components with nonzero R
    # coefficients, so the R-bracket map is injective.
    assert len(set(images)) == len(images)
    label = "W_+" if positive else "W"
    print(f"p={p} {label}: distinct-component bracket images OK: {readable}")


def main():
    check_certificates()
    for p, degree in [(5, 3), (7, 2), (11, 1)]:
        check_exhaustive_box(p, degree)
    for p in (5, 7, 11):
        check_rational_K_dependence(p)
    for p in (2, 3):
        check_small_prime_bracket_images(p, positive=False)
        check_small_prime_bracket_images(p, positive=True)
    print("ALL EXACT CHECKS PASSED")


if __name__ == "__main__":
    main()
