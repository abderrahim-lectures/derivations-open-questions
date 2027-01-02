#!/usr/bin/env python3
"""Exact certificates for proof.md. Integer arithmetic only; exhaustive, not random."""
from itertools import product, permutations


def add(x, y, p):
    return ((x[0] + y[0]) % p, (x[1] + y[1]) % p)


def mul(x, y, p):
    return (x[0] * y[0] % p, x[1] * y[1] % p)


def power4(x, p):
    return (pow(x[0], 4, p), pow(x[1], 4, p))


def omega(x, y, p):
    return (x[0] * y[1] + x[1] * y[0]) % p


def phi22_book(xs, p):
    x1, x2, x3, x4 = xs
    return (omega(mul(x1, x2, p), mul(x3, x4, p), p)
            + omega(mul(x1, x3, p), mul(x2, x4, p), p)
            + omega(mul(x2, x3, p), mul(x1, x4, p), p)) % p


def phi22(xs, p):
    """The six displayed monomials a_i a_j b_k b_l."""
    ans = 0
    for i, j, k, ell in ((0, 1, 2, 3), (0, 2, 1, 3), (0, 3, 1, 2),
                         (1, 2, 0, 3), (1, 3, 0, 2), (2, 3, 0, 1)):
        ans += xs[i][0] * xs[j][0] * xs[k][1] * xs[ell][1]
    return ans % p


def phi31(xs, p):
    """sum_r b_r prod_{s != r} a_s."""
    ans = 0
    for r in range(4):
        term = xs[r][1]
        for s in range(4):
            if s != r:
                term *= xs[s][0]
        ans += term
    return ans % p


def alternating_97(xs, p, phi):
    """Book's (9.7): sum over I subset {1,2,3} of (-1)^|I| phi_I."""
    one = (1, 1)
    total = 0
    for mask in range(8):
        chosen = [i for i in range(3) if mask & (1 << i)]
        if not chosen:
            term = phi(xs, p)
        else:
            hats = [one if i in chosen else xs[i] for i in range(3)]
            last = xs[3]
            for i in chosen:
                last = mul(last, xs[i], p)
            term = phi((*hats, last), p)
        total += (-1 if len(chosen) % 2 else 1) * term
    return total % p


def check_tau_exhaustive(phi, p):
    """Return a counterexample to each tau, or None if some tau works."""
    points = list(product(range(p), repeat=2))
    values = {x: phi((x, x, x, x), p) for x in points}
    for alpha in range(p):
        for beta in range(p):
            witness = None
            for x in points:
                x4 = power4(x, p)
                rhs = (alpha * x4[0] + beta * x4[1]) % p
                if values[x] != rhs:
                    witness = (x, values[x], rhs)
                    break
            if witness is None:
                return None
            # Record only the first functional and its witness as a compact check.
            if (alpha, beta) == (0, 0):
                first = ((alpha, beta), witness)
    return first


def main():
    # Symmetry on the idempotent basis suffices by multilinearity.
    for p in (3, 5):
        basis = [(1, 0), (0, 1)]
        for xs in product(basis, repeat=4):
            original = phi22(xs, p)
            assert all(phi22(tuple(xs[i] for i in sigma), p) == original
                       for sigma in permutations(range(4)))
            original31 = phi31(xs, p)
            assert all(phi31(tuple(xs[i] for i in sigma), p) == original31
                       for sigma in permutations(range(4)))
    print("PASS: phi22 and phi31 are symmetric on the idempotent basis (mod 3 and 5)")

    # Exhaust every tuple over F_5: formula, (9.6), and the full (9.7).
    p = 5
    points = list(product(range(p), repeat=2))
    admissible_96 = 0
    for xs in product(points, repeat=4):
        assert phi22(xs, p) == phi22_book(xs, p)
        if all(mul(xs[i], xs[3], p) == (0, 0) for i in range(3)):
            admissible_96 += 1
            assert phi22(xs, p) == 0
        assert alternating_97(xs, p, phi22) == 0
    print(f"PASS F_5: phi22=book pairing formula on all {p**8} tuples")
    print(f"PASS F_5: (9.6) on all {admissible_96} admissible tuples; (9.7) on all {p**8} tuples")

    e, f = (1, 0), (0, 1)
    assert phi22((e, e, f, f), 5) == 1
    print("PASS F_5: fixed-k=2 fails at (e,e,f,f), with value 1")
    print("F_5 diagonal values: P(e)=", phi22((e, e, e, e), 5),
          "P(f)=", phi22((f, f, f, f), 5),
          "P(e+f)=", phi22(((1, 1), (1, 1), (1, 1), (1, 1)), 5))
    result = check_tau_exhaustive(phi22, 5)
    assert result is not None
    print("PASS F_5: none of the 25 linear functionals tau represents P; first witness:", result)

    # In characteristic 3 the same diagonal is identically zero.
    p = 3
    points3 = list(product(range(p), repeat=2))
    assert all(phi22((x, x, x, x), p) == 0 for x in points3)
    print("PASS F_3: phi22 diagonal is identically zero (hence tau=0 works)")

    # The fixed-k=2 example over F_3: exhaust all 3^8 tuples.
    admissible_k2 = 0
    for xs in product(points3, repeat=4):
        cross_zero = all(mul(xs[i], xs[j], p) == (0, 0)
                         for i in range(2) for j in range(2, 4))
        if cross_zero:
            admissible_k2 += 1
            assert phi31(xs, p) == 0
    print(f"PASS F_3: phi31 satisfies fixed-k=2 on all {admissible_k2} admissible tuples")
    assert phi31((e, e, e, f), p) == 1
    print("PASS F_3: phi31 fails (9.6) at (e,e,e,f), with value 1")
    print("F_3 diagonal values: P31(e)=", phi31((e, e, e, e), p),
          "P31(f)=", phi31((f, f, f, f), p),
          "P31(e+f)=", phi31(((1, 1), (1, 1), (1, 1), (1, 1)), p))
    result31 = check_tau_exhaustive(phi31, 3)
    assert result31 is not None
    print("PASS F_3: none of the 9 linear functionals tau represents P31; first witness:", result31)


if __name__ == "__main__":
    main()
