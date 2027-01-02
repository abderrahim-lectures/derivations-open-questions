#!/usr/bin/env python3
"""Exact, deterministic checks for the BD-64 small-ring counterexamples.

Run: python3 verify.py
No random numbers, floating point, or external packages are used.
"""
from itertools import product
from pathlib import Path

ROOT = Path(__file__).resolve().parent

# ---------- Generic exact matrix arithmetic modulo q ----------

def add(x, y, q):
    return tuple(tuple((a+b) % q for a, b in zip(rx, ry))
                 for rx, ry in zip(x, y))


def mul(x, y, q):
    n = len(x)
    return tuple(tuple(sum(x[i][k]*y[k][j] for k in range(n)) % q
                         for j in range(n)) for i in range(n))


def jordan(x, y, q):
    return add(mul(x, y, q), mul(y, x, q), q)


def scale(c, x, q):
    return tuple(tuple(c*a % q for a in row) for row in x)


def identity(n, q, multiplier=1):
    return tuple(tuple(multiplier*int(i == j) % q for j in range(n))
                 for i in range(n))


def elements(n, q):
    return [tuple(tuple(a[n*i+j] for j in range(n)) for i in range(n))
            for a in product(range(q), repeat=n*n)]


def unit(n, i, j, q):
    return tuple(tuple(int((r, c) == (i, j)) % q for c in range(n))
                 for r in range(n))


def show(x):
    return "[" + "; ".join(",".join(map(str, row)) for row in x) + "]"


def verify_displayed(n, q):
    """Verify alpha=x+x_12 I (q=2) or x+2x_11 I (q=4) exhaustively."""
    assert (n, q) in {(2, 2), (3, 2), (2, 4)}
    xs = elements(n, q)
    I = identity(n, q)
    zero = identity(n, q, 0)

    def alpha(x):
        c = x[0][1] if q == 2 else 2*x[0][0]
        return add(x, scale(c, I, q), q)

    assert len({alpha(x) for x in xs}) == len(xs)
    assert all(alpha(alpha(x)) == x for x in xs)
    zero_pairs = 0
    for x in xs:
        for y in xs:
            assert alpha(add(x, y, q)) == add(alpha(x), alpha(y), q)
            z = jordan(x, y, q)
            # Stronger than the required one-way zero-product preservation.
            assert jordan(alpha(x), alpha(y), q) == z
            zero_pairs += (z == zero)
    print(f"M_{n}(Z/{q}Z): |A|={len(xs)}, ordered zero-Jordan pairs={zero_pairs}")
    print("  displayed alpha: additive, bijective, involutive, alpha(x).o.alpha(y)=x.o.y: PASS")

    if q == 2:
        # Surjectivity forces lambda=1 in the central scalar field F_2,
        # hence sigma=alpha in any alleged standard form.
        x, y = unit(n, 0, 0, q), unit(n, 0, 1, q)
        lhs = alpha(jordan(x, y, q))
        rhs = jordan(alpha(x), alpha(y), q)
        assert lhs != rhs
        print("  lambda=1 forced sigma=alpha; E11,E12 witness:")
        print("   ", show(lhs), "!=", show(rhs))
    else:
        # Even lambda cannot be surjective. The units 1,3 are self-inverse,
        # so sigma=lambda*alpha is forced in each remaining case.
        witnesses = {1: (unit(n, 0, 1, q), unit(n, 1, 0, q)),
                     3: (unit(n, 0, 0, q), unit(n, 0, 1, q))}
        for lam, (x, y) in witnesses.items():
            def sigma(z, lam=lam):
                return scale(lam, alpha(z), q)
            lhs = sigma(jordan(x, y, q))
            rhs = jordan(sigma(x), sigma(y), q)
            assert lhs != rhs
            print(f"  lambda={lam}, forced sigma witness {show(x)},{show(y)}:")
            print("   ", show(lhs), "!=", show(rhs))


def verify_transposition(n, q, central):
    """Swap 0 and a nonzero central 2-torsion element; fix everything else."""
    xs = elements(n, q)
    zero = identity(n, q, 0)
    assert central != zero and add(central, central, q) == zero

    def tau(x):
        if x == zero:
            return central
        if x == central:
            return zero
        return x

    assert len({tau(x) for x in xs}) == len(xs)
    assert all(tau(tau(x)) == x for x in xs)
    assert tau(zero) != zero  # in particular, nonadditive
    for x in xs:
        for y in xs:
            if jordan(x, y, q) == zero:
                assert jordan(tau(x), tau(y), q) == zero
    print(f"M_{n}(Z/{q}Z): central-2-torsion transposition is a nonadditive bijective preserver: PASS")

# ---------- M_2(F_2): one consistent bit encoding for all tables ----------
# Bits 0,1,2,3 are respectively the entries E11,E12,E21,E22.

def from_bits(x):
    return tuple((x >> k) & 1 for k in range(4))


def to_bits(x):
    return sum(v << k for k, v in enumerate(x))


def mul_bits(x, y):
    a, b, c, d = from_bits(x)
    e, f, g, h = from_bits(y)
    return to_bits(((a*e+b*g) & 1, (a*f+b*h) & 1,
                    (c*e+d*g) & 1, (c*f+d*h) & 1))


def map_values(ims):
    values = [0]*16
    for x in range(16):
        for k in range(4):
            if (x >> k) & 1:
                values[x] ^= ims[k]
    return values


def code_from_images(ims):
    return sum(ims[k] << (4*k) for k in range(4))


def enumerate_m2_f2():
    M = [[mul_bits(x, y) for y in range(16)] for x in range(16)]
    J = [[M[x][y] ^ M[y][x] for y in range(16)] for x in range(16)]
    zero_pairs = [(x, y) for x in range(16) for y in range(16) if J[x][y] == 0]
    I = to_bits((1, 0, 0, 1))
    assert I == 9

    # Commuting-graph structure used in the proof.
    universal = [x for x in range(16) if all(J[x][y] == 0 for y in range(16))]
    assert universal == [0, I]
    for x in range(16):
        centralizer = {y for y in range(16) if J[x][y] == 0}
        if x not in (0, I):
            assert centralizer == {0, I, x, x ^ I}
    print("M_2(F_2) graph: universal vertices={0,I}; seven noncentral matching edges: PASS")
    print("  predicted arbitrary surjective preserver count: 2*2^7*7! =", 2*(2**7)*5040)

    total = preservers = 0
    surjective = {}
    jordan_maps = {}
    fixing_bijections = {}
    for code in range(1 << 16):
        ims = [(code >> (4*k)) & 15 for k in range(4)]
        values = map_values(ims)
        total += 1
        bijective = len(set(values)) == 16
        if bijective and values[I] == I:
            fixing_bijections[code] = tuple(values)
        if any(J[values[x]][values[y]] != 0 for x, y in zero_pairs):
            continue
        preservers += 1
        if not bijective:
            continue
        surjective[code] = tuple(values)
        if all(values[J[x][y]] == J[values[x]][values[y]]
               for x in range(16) for y in range(16)):
            jordan_maps[code] = tuple(values)

    # Theorem: surjective additive preservers are exactly additive
    # bijections fixing I. This comparison is independent of the graph proof.
    assert set(surjective) == set(fixing_bijections)
    assert (total, preservers, len(surjective), len(jordan_maps)) == (65536, 9088, 1344, 48)
    print(f"  exhaustive additive maps={total}; preservers={preservers}")
    print(f"  surjective additive preservers={len(surjective)} (all exactly the I-fixing bijections)")
    print(f"  surjective Jordan homomorphisms={len(jordan_maps)}; nonstandard additive={len(surjective)-len(jordan_maps)}")

    # Parametrize all 48 Lie (=Jordan, in characteristic 2) automorphisms.
    # Basis a=E11,b=E12,c=E21,i=I; brackets [a,b]=b, [a,c]=c, [b,c]=i.
    parametric = {}
    for u, m, n, r, s, t, v in product(range(2), repeat=7):
        if (r*v+t*s) % 2 != 1:
            continue
        p = (m*t+n*r) % 2
        q = (m*v+n*s) % 2
        ia = 1 ^ (I if u else 0) ^ (2 if m else 0) ^ (4 if n else 0)
        ib = (I if p else 0) ^ (2 if r else 0) ^ (4 if t else 0)
        ic = (I if q else 0) ^ (2 if s else 0) ^ (4 if v else 0)
        ii = I
        values = []
        for x in range(16):
            x11, x12, x21, x22 = from_bits(x)
            A = x11 ^ x22  # coefficient of a=E11 in basis (a,b,c,i)
            B, C, D = x12, x21, x22
            values.append((ia if A else 0) ^ (ib if B else 0) ^
                          (ic if C else 0) ^ (ii if D else 0))
        values = tuple(values)
        assert len(set(values)) == 16
        assert all(values[J[x][y]] == J[values[x]][values[y]]
                   for x in range(16) for y in range(16))
        ims = [ia, ib, ic, ia ^ ii]  # E22=E11+I
        code = code_from_images(ims)
        parametric[code] = values
    assert len(parametric) == 48
    assert parametric == jordan_maps
    print("  explicit 48-parameter Jordan classification equals exhaustive set: PASS")
    print("  nonstandard arbitrary surjective preservers:", 2*(2**7)*5040-len(jordan_maps))

    (ROOT / "m2f2_surjective_additive_codes.txt").write_text(
        "".join(f"{code}\n" for code in sorted(surjective)))
    (ROOT / "m2f2_jordan_codes.txt").write_text(
        "".join(f"{code}\n" for code in sorted(jordan_maps)))


if __name__ == "__main__":
    verify_displayed(2, 2)
    verify_displayed(3, 2)
    verify_displayed(2, 4)
    verify_transposition(2, 2, identity(2, 2))
    verify_transposition(3, 2, identity(3, 2))
    verify_transposition(2, 4, identity(2, 4, 2))
    enumerate_m2_f2()
    print("ALL EXACT CHECKS PASSED")
