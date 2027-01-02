#!/usr/bin/env python3
"""Exact cyclotomic verification of the finite-order idempotents.

For a group element g of order m >= 2 and omega = exp(2*pi*i/m), the elements
    p_k = (1/m) * sum_{j=0}^{m-1} omega^(-k*j) delta_{g^j},  0 <= k < m,
are orthogonal idempotents in C[C_m], and delta_g = sum_k omega^k p_k.

This script verifies the identities in the group algebra of C_m over the exact
cyclotomic field Q(zeta_m). Polynomials are represented modulo the monic
cyclotomic polynomial Phi_m with Fraction coefficients. No floating point is
used.
"""
from fractions import Fraction

# Monic cyclotomic polynomials Phi_m, coefficients low to high, for 2 <= m <= 10.
PHI = {
    2: [1, 1],
    3: [1, 1, 1],
    4: [1, 0, 1],
    5: [1, 1, 1, 1, 1],
    6: [1, -1, 1],
    7: [1, 1, 1, 1, 1, 1, 1],
    8: [1, 0, 0, 0, 1],
    9: [1, 0, 0, 1, 0, 0, 1],
    10: [1, -1, 1, -1, 1],
}


def trim(p):
    p = list(p)
    while p and p[-1] == 0:
        p.pop()
    return p


def poly_add(a, b):
    n = max(len(a), len(b))
    out = [Fraction(0)] * n
    for i in range(n):
        if i < len(a):
            out[i] += a[i]
        if i < len(b):
            out[i] += b[i]
    return trim(out)


def poly_mul(a, b):
    if not a or not b:
        return []
    out = [Fraction(0)] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            out[i + j] += x * y
    return trim(out)


def poly_mod_monic(a, phi):
    """Remainder of a modulo a monic polynomial phi."""
    a = list(a)
    deg = len(phi) - 1
    while len(a) - 1 >= deg and a:
        lead = a[-1]
        shift = len(a) - 1 - deg
        if lead != 0:
            for i in range(deg + 1):
                a[shift + i] -= lead * phi[i]
        a.pop()
    return trim(a)


def make_field(m):
    phi = [Fraction(c) for c in PHI[m]]

    def reduce(p):
        return poly_mod_monic(trim(p), phi)

    def add(a, b):
        return reduce(poly_add(a, b))

    def mul(a, b):
        return reduce(poly_mul(a, b))

    def scalar(c, a):
        return reduce([Fraction(c) * x for x in a])

    one = [Fraction(1)]
    zero = []
    zeta = reduce([Fraction(0), Fraction(1)])
    return reduce, add, mul, scalar, zero, one, zeta


def gf_mul(elem, other, m, add, mul):
    """Multiply two elements of the group algebra K[C_m], coefficient lists length m."""
    out = [[] for _ in range(m)]
    for i in range(m):
        if not elem[i]:
            continue
        for j in range(m):
            if not other[j]:
                continue
            prod = mul(elem[i], other[j])
            out[(i + j) % m] = add(out[(i + j) % m], prod)
    return out


def gf_add(a, b, m, add):
    return [add(a[i], b[i]) for i in range(m)]


def zeta_powers(m, reduce, mul):
    """zeta^e for e in Z/mZ in Q(zeta_m)."""
    one = [Fraction(1)]
    z = reduce([Fraction(0), Fraction(1)])
    powers = [one]
    for _ in range(1, m):
        powers.append(mul(powers[-1], z))
    return powers


def run_m(m):
    reduce, add, mul, scalar, zero, one, zeta = make_field(m)
    zp = zeta_powers(m, reduce, mul)
    # p_k coefficients: at group basis exponent j, (1/m) * zeta^(-k*j mod m)
    ps = []
    for k in range(m):
        elem = []
        for j in range(m):
            e = (-k * j) % m
            elem.append(scalar(Fraction(1, m), zp[e]))
        ps.append(elem)
    # Orthogonality: p_k p_l = delta_{kl} p_k and p_k^2 = p_k.
    for k in range(m):
        for l in range(m):
            prod = gf_mul(ps[k], ps[l], m, add, mul)
            expected = ps[k] if k == l else [zero] * m
            if prod != expected:
                raise AssertionError(f"idempotent orthogonality failed for m={m}, k={k}, l={l}")
    # Reconstruction: delta_g (coefficient 1 at exponent 1) = sum_k zeta^k p_k.
    recon = [zero] * m
    for k in range(m):
        scaled = [mul(zp[k], coeff) for coeff in ps[k]]
        recon = gf_add(recon, scaled, m, add)
    target = [zero] * m
    target[1] = one
    if recon != target:
        raise AssertionError(f"reconstruction failed for m={m}")
    # Also verify sum_k p_k = delta_e.
    esum = [zero] * m
    for p in ps:
        esum = gf_add(esum, p, m, add)
    identity_basis = [zero] * m
    identity_basis[0] = one
    if esum != identity_basis:
        raise AssertionError(f"partition of unity failed for m={m}")
    return m, len(ps)


def main():
    print("BD-13 exact cyclotomic idempotent checks over Q(zeta_m)")
    total = 0
    for m in range(2, 11):
        m_checked, count = run_m(m)
        total += count
        print(f"  m={m_checked:2d}: {count:2d} orthogonal idempotents; "
              f"p_k*p_l=delta_kl*p_k and delta_g=sum_k zeta^k p_k verified exactly")
    print(f"ALL {total} CYCLOTOMIC IDEMPOTENT IDENTITIES PASSED")


if __name__ == "__main__":
    main()
