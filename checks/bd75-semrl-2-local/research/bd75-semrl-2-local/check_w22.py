#!/usr/bin/env python3
"""Deterministic exact-arithmetic checks for Tang's W(2,2) brackets.

The infinite-dimensional statements are proved in report.md.  This program only
checks the displayed algebraic identities on finite deterministic samples; it
does not truncate W(2,2) to a Lie algebra and does not prove a classification.

Scalar fields: p=0 means Q (fractions.Fraction), and p in {2,3,5,7} means F_p.
No floating point, randomness, or third-party package is used.
"""

from fractions import Fraction
from itertools import product
import json


def scalar(p, x):
    if p == 0:
        return Fraction(x)
    if isinstance(x, Fraction):
        if x.denominator % p == 0:
            raise ZeroDivisionError("denominator is zero in F_p")
        return (x.numerator % p) * pow(x.denominator, -1, p) % p
    return int(x) % p


def add(p, a, b):
    return a + b if p == 0 else (a + b) % p


def neg(p, a):
    return -a if p == 0 else (-a) % p


def sub(p, a, b):
    return add(p, a, neg(p, b))


def mul(p, a, b):
    return a * b if p == 0 else (a * b) % p


def scale_int(p, n, a):
    return mul(p, scalar(p, n), a)


def is_zero(p, a):
    return a == 0


def clean(p, v):
    return {key: value for key, value in v.items() if not is_zero(p, value)}


def vadd(p, *vectors):
    out = {}
    for v in vectors:
        for key, value in v.items():
            out[key] = add(p, out.get(key, scalar(p, 0)), value)
    return clean(p, out)


def vscale(p, c, v):
    return clean(p, {key: mul(p, c, value) for key, value in v.items()})


def vneg(p, v):
    return vscale(p, scalar(p, -1), v)


def vsub(p, x, y):
    return vadd(p, x, vneg(p, y))


def basis(p, kind, index):
    assert kind in ("L", "I")
    return {(kind, index): scalar(p, 1)}


def bracket(p, x, y):
    """Tang's brackets: [L_m,L_n]=(m-n)L_{m+n},
    [L_m,I_n]=(m-n)I_{m+n}, [I_m,I_n]=0."""
    out = {}
    for (kx, m), a in x.items():
        for (ky, n), b in y.items():
            if kx == "I" and ky == "I":
                continue
            kind = "L" if kx == ky == "L" else "I"
            # This also covers [I_m,L_n]=-(n-m)I_{m+n}=(m-n)I_{m+n}.
            c = mul(p, mul(p, a, b), scalar(p, m - n))
            key = (kind, m + n)
            out[key] = add(p, out.get(key, scalar(p, 0)), c)
    return clean(p, out)


def ad(p, a, x):
    return bracket(p, a, x)


def D0(p, x):
    """The outer derivation in characteristic zero: L_m -> 0, I_m -> I_m."""
    return clean(p, {key: value for key, value in x.items() if key[0] == "I"})


def normal_derivation(p, a, lam, x):
    return vadd(p, ad(p, a, x), vscale(p, scalar(p, lam), D0(p, x)))


def char2_swap(p, x):
    """T(L_m)=0, T(I_m)=L_m; this is a derivation only in characteristic 2."""
    return clean(p, {("L", key[1]): value for key, value in x.items()
                     if key[0] == "I"})


def derivation_residual(p, D, x, y):
    return vsub(p, D(p, bracket(p, x, y)),
                vadd(p, bracket(p, D(p, x), y), bracket(p, x, D(p, y))))


def basis_vectors(p, radius):
    return [basis(p, kind, i) for kind in ("L", "I")
            for i in range(-radius, radius + 1)]


def vector_text(p, v):
    return [{"basis": key[0] + "_" + str(key[1]), "coefficient": str(value)}
            for key, value in sorted(v.items())]


def restricted_L_formula(p, i, A, B, lam, x):
    """Formula (3.4) in report.md for ad(A L_i+B I_i)+lam D0."""
    A, B, lam = scalar(p, A), scalar(p, B), scalar(p, lam)
    out = {}
    v_part = {}
    for (kind, t), c in x.items():
        if kind == "I":
            v_part[(kind, t)] = c
        coefficient = mul(p, scalar(p, i - t), c)
        if kind == "L":
            key = ("L", i + t)
            out[key] = add(p, out.get(key, scalar(p, 0)), mul(p, A, coefficient))
            key = ("I", i + t)
            out[key] = add(p, out.get(key, scalar(p, 0)), mul(p, B, coefficient))
        else:
            key = ("I", i + t)
            out[key] = add(p, out.get(key, scalar(p, 0)), mul(p, A, coefficient))
    return vadd(p, clean(p, out), vscale(p, lam, v_part))


def special_xp_formula(p, r, a0, b_coefficients):
    """E(L_r+I_{2r}) when E=ad(a0 L_0+sum b_k I_k)."""
    a0 = scalar(p, a0)
    out = {}
    key = ("L", r)
    out[key] = add(p, out.get(key, scalar(p, 0)),
                   scale_int(p, -r, a0))
    key = ("I", 2 * r)
    out[key] = add(p, out.get(key, scalar(p, 0)),
                   scale_int(p, -2 * r, a0))
    for k, value in b_coefficients.items():
        key = ("I", k + r)
        c = mul(p, scalar(p, k - r), scalar(p, value))
        out[key] = add(p, out.get(key, scalar(p, 0)), c)
    return clean(p, out)


def restricted_xp_formula(p, r, xi, eta, x):
    """Formula (3.8) for ad(xi L_r+eta I_r+xi I_{2r})(x)."""
    xi, eta = scalar(p, xi), scalar(p, eta)
    out = {}
    for (kind, t), c in x.items():
        if kind == "L":
            key = ("L", r + t)
            value = mul(p, mul(p, scalar(p, r - t), xi), c)
            out[key] = add(p, out.get(key, scalar(p, 0)), value)
            key = ("I", r + t)
            value = mul(p, mul(p, scalar(p, r - t), eta), c)
            out[key] = add(p, out.get(key, scalar(p, 0)), value)
            key = ("I", 2 * r + t)
            value = mul(p, mul(p, scalar(p, 2 * r - t), xi), c)
            out[key] = add(p, out.get(key, scalar(p, 0)), value)
        else:
            key = ("I", r + t)
            value = mul(p, mul(p, scalar(p, r - t), xi), c)
            out[key] = add(p, out.get(key, scalar(p, 0)), value)
    return clean(p, out)


def sample_vector(p):
    return vadd(p,
                vscale(p, scalar(p, 2), basis(p, "L", -2)),
                vneg(p, basis(p, "L", 0)),
                vscale(p, scalar(p, 3), basis(p, "L", 1)),
                basis(p, "I", -1),
                vscale(p, scalar(p, 2), basis(p, "I", 0)),
                vneg(p, basis(p, "I", 3)))


def sample_a(p):
    return vadd(p,
                vscale(p, scalar(p, 2), basis(p, "L", -2)),
                vneg(p, basis(p, "L", 0)),
                vscale(p, scalar(p, 3), basis(p, "L", 1)),
                basis(p, "I", -1),
                vscale(p, scalar(p, 2), basis(p, "I", 2)))


def check_field(p, radius=3):
    vectors = basis_vectors(p, radius)
    alternating = 0
    jacobi = 0
    for x in vectors:
        assert not bracket(p, x, x)
        alternating += 1
    for x, y, z in product(vectors, repeat=3):
        residual = vadd(p, bracket(p, x, bracket(p, y, z)),
                        bracket(p, y, bracket(p, z, x)),
                        bracket(p, z, bracket(p, x, y)))
        assert not residual, (p, "Jacobi", vector_text(p, residual))
        jacobi += 1

    a = sample_a(p)
    maps = [
        ("inner", lambda q, x, a=a: ad(q, a, x)),
        ("inner_plus_D0", lambda q, x, a=a: normal_derivation(q, a, 2, x)),
        ("D0", lambda q, x: D0(q, x)),
    ]
    derivation_identities = 0
    for name, D in maps:
        for x, y in product(vectors, repeat=2):
            residual = derivation_residual(p, D, x, y)
            assert not residual, (p, name, vector_text(p, residual))
            derivation_identities += 1

    swap_witness = None
    swap_identities = 0
    for x, y in product(vectors, repeat=2):
        residual = derivation_residual(p, char2_swap, x, y)
        if residual:
            if swap_witness is None:
                swap_witness = {
                    "x": vector_text(p, x), "y": vector_text(p, y),
                    "residual": vector_text(p, residual),
                }
        else:
            swap_identities += 1
    if p == 2:
        assert swap_witness is None
        assert swap_identities == len(vectors) ** 2
    else:
        assert swap_witness is not None

    # Every map ad(a)+lam D0 sends I_0 into span{I_n}; char2_swap(I_0)=L_0.
    normal_I0 = normal_derivation(p, a, 2, basis(p, "I", 0))
    assert all(kind == "I" for kind, _ in normal_I0)
    assert char2_swap(p, basis(p, "I", 0)) == basis(p, "L", 0)

    return {
        "field": "Q" if p == 0 else "F_" + str(p),
        "basis_size": len(vectors),
        "alternating_checks": alternating,
        "jacobi_checks": jacobi,
        "derivation_identity_checks": derivation_identities,
        "char2_swap_passing_pair_identities": swap_identities,
        "char2_swap_first_failure": swap_witness,
    }


def check_coordinate_formulas(p):
    count = 0
    x = sample_vector(p)
    a = sample_a(p)
    for i in (-3, 0, 2, 5):
        for A, B, lam in ((1, 2, 3), (-2, 1, 0), (0, -1, 2)):
            direct = normal_derivation(
                p, vadd(p, vscale(p, scalar(p, A), basis(p, "L", i)),
                        vscale(p, scalar(p, B), basis(p, "I", i))), lam, x)
            formula = restricted_L_formula(p, i, A, B, lam, x)
            assert direct == formula, (p, "restricted_L", i, A, B, lam)
            count += 1
    for r in (-3, -1, 1, 2, 4):
        b = {-2: 2, 0: -1, r: 3, 2 * r: 2}
        direct = ad(p, vadd(p, vscale(p, scalar(p, 2), basis(p, "L", 0)),
                            *(vscale(p, scalar(p, value), basis(p, "I", k))
                              for k, value in b.items())),
                    vadd(p, basis(p, "L", r), basis(p, "I", 2 * r)))
        formula = special_xp_formula(p, r, 2, b)
        assert direct == formula, (p, "special_xp", r)
        count += 1
        for xi, eta in ((1, 2), (-2, 1), (0, 3)):
            direct = ad(p, vadd(p,
                                vscale(p, scalar(p, xi), basis(p, "L", r)),
                                vscale(p, scalar(p, eta), basis(p, "I", r)),
                                vscale(p, scalar(p, xi), basis(p, "I", 2 * r))), x)
            formula = restricted_xp_formula(p, r, xi, eta, x)
            assert direct == formula, (p, "restricted_xp", r, xi, eta)
            count += 1
    return count


def check_witt_normalization():
    """Check Lemma 2.1's coefficient identity and normalization on an example.

    This is an exact example check, not a proof that every derivation is inner.
    It specifically detects a sign error in the correcting inner derivation.
    """
    p = 0
    u = vadd(p,
             vscale(p, scalar(p, 2), basis(p, "L", -2)),
             vneg(p, basis(p, "L", 0)),
             vscale(p, scalar(p, 3), basis(p, "L", 1)),
             vscale(p, scalar(p, -2), basis(p, "L", 4)))

    def delta(x):
        return ad(p, u, x)

    b = delta(basis(p, "L", 0))
    assert b.get(("L", 0), scalar(p, 0)) == 0
    equation_checks = 0
    for n in range(-4, 5):
        dn = delta(basis(p, "L", n))
        for s in range(-6, 7):
            d = dn.get(("L", s), scalar(p, 0))
            b_value = b.get(("L", s - n), scalar(p, 0))
            lhs = scale_int(p, s - n, d)
            rhs = scale_int(p, s - 2 * n, b_value)
            assert lhs == rhs, (n, s, lhs, rhs)
            equation_checks += 1

    correction = {}
    for (kind, k), value in b.items():
        assert kind == "L"
        if k != 0:
            correction[("L", k)] = value / Fraction(k)
    correction = clean(p, correction)

    def delta_prime(x):
        return vsub(p, delta(x), ad(p, correction, x))

    assert not delta_prime(basis(p, "L", 0))
    diagonal = {}
    for n in range(-4, 5):
        value = delta_prime(basis(p, "L", n))
        assert all(kind == "L" and index == n for kind, index in value)
        diagonal[n] = value.get(("L", n), scalar(p, 0))
    c = diagonal[1]
    for n, value in diagonal.items():
        assert value == scale_int(p, n, c)

    reconstructed = vadd(p, correction,
                         vscale(p, scalar(p, -1), vscale(p, c, basis(p, "L", 0))))
    reconstruction_checks = 0
    for n in range(-4, 5):
        x = basis(p, "L", n)
        assert delta(x) == ad(p, reconstructed, x)
        reconstruction_checks += 1
    return {
        "coefficient_identity_checks": equation_checks,
        "diagonal_indices_checked": len(diagonal),
        "reconstruction_checks": reconstruction_checks,
        "correcting_element": vector_text(p, correction),
        "reconstructed_element": vector_text(p, reconstructed),
        "scope": "one deterministic inner-derivation example over Q",
    }


def main():
    fields = (0, 2, 3, 5, 7)
    results = [check_field(p) for p in fields]
    formula_counts = {("Q" if p == 0 else "F_" + str(p)): check_coordinate_formulas(p)
                      for p in fields}
    report = {
        "status": "all exact checks passed",
        "scope": "finite deterministic identity checks only; not a truncation proof",
        "fields": results,
        "coordinate_formula_checks": formula_counts,
        "witt_normalization": check_witt_normalization(),
        "arithmetic": "Fraction over Q and integer residue arithmetic modulo p",
        "randomness": False,
        "floating_point": False,
    }
    print(json.dumps(report, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
