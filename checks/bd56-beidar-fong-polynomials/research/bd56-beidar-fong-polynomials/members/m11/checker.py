#!/usr/bin/env python3
"""Exact BD-56 certificates over F_2.  No floating point or randomness.

Run from this directory:
    python3 checker.py

A matrix [[a,b],[c,d]] over F_2 is the integer a + 2*b + 4*c + 8*d.
An additive map is encoded by its four basis images, hence by 16 bits.
"""
from itertools import permutations, product

SIZE = 16
ZERO = 0
E11, E12, E21, E22 = 1, 2, 4, 8
IDENTITY = E11 | E22
BASIS = (E11, E12, E21, E22)


def entries(x):
    return tuple((x >> i) & 1 for i in range(4))


def pack(a, b, c, d):
    return a | (b << 1) | (c << 2) | (d << 3)


def mul(x, y):
    a, b, c, d = entries(x)
    e, f, g, h = entries(y)
    return pack((a * e + b * g) & 1,
                (a * f + b * h) & 1,
                (c * e + d * g) & 1,
                (c * f + d * h) & 1)


MUL = tuple(tuple(mul(x, y) for y in range(SIZE)) for x in range(SIZE))


def xor_all(xs):
    ans = ZERO
    for x in xs:
        ans ^= x
    return ans


def f(x, y):
    """The multilinear polynomial X1*X2 + X2*X1 over F_2."""
    return MUL[x][y] ^ MUL[y][x]


def values_from_code(code):
    images = tuple((code >> (4 * i)) & 15 for i in range(4))
    return tuple(xor_all(images[i] for i in range(4) if (x >> i) & 1)
                 for x in range(SIZE))


def code_from_values(values):
    return sum(values[b] << (4 * i) for i, b in enumerate(BASIS))


def alpha_value(x):
    """alpha([[a,b],[c,d]]) = [[d,b+c],[b,a]] over F_2."""
    a, b, c, d = entries(x)
    return pack(d, b ^ c, b, a)


def alpha_inverse_value(y):
    a, b, c, d = entries(y)
    return pack(d, c, b ^ c, a)


ALPHA = code_from_values(tuple(alpha_value(x) for x in range(SIZE)))


def is_hom(values, anti=False):
    return all(values[MUL[x][y]] ==
               (MUL[values[y]][values[x]] if anti
                else MUL[values[x]][values[y]])
               for x in range(SIZE) for y in range(SIZE))


def is_f_hom(values):
    return all(values[f(x, y)] == f(values[x], values[y])
               for x in range(SIZE) for y in range(SIZE))


def is_left_centralizer(values):
    return all(values[MUL[x][y]] == MUL[values[x]][y]
               for x in range(SIZE) for y in range(SIZE))


def is_left_f_centralizer(values):
    """Benkovic--Eremita equation (2), not f(phi(x),y)."""
    return all(values[f(x, y)] == (MUL[values[x]][y] ^ MUL[values[y]][x])
               for x in range(SIZE) for y in range(SIZE))


def s3(x, y, z):
    """Standard polynomial s_3; signs are 1 in characteristic 2."""
    return xor_all(MUL[MUL[u][v]][w]
                   for u, v, w in permutations((x, y, z)))


def s4_direct(xs):
    total = ZERO
    for p in permutations(range(4)):
        value = xs[p[0]]
        for i in p[1:]:
            value = MUL[value][xs[i]]
        total ^= value
    return total


def s4_grouped_by_last_factor(xs):
    total = ZERO
    for i in range(4):
        others = xs[:i] + xs[i + 1:]
        total ^= MUL[s3(*others)][xs[i]]
    return total


def check_secondary_centralizer_example():
    """A = F_2 e + F_2 n, e^2=e, en=ne=n^2=0; phi(e)=n, phi(n)=0."""
    e, n = 1, 2

    def amul(x, y):
        # Only e*e=e is nonzero.
        return e if (x & e) and (y & e) else 0

    def af(x, y):
        return amul(x, y) ^ amul(y, x)

    def phi(x):
        return n if (x & e) else 0

    for x in range(4):
        for y in range(4):
            # The actual permutation-sum equation (2) in the primary paper.
            assert phi(af(x, y)) == (amul(phi(x), y) ^ amul(phi(y), x))
            # Also check the alternative reading f(phi(x),y) in the prompt.
            assert phi(af(x, y)) == af(phi(x), y)
    assert phi(amul(e, e)) != amul(phi(e), e)
    # n is a nonzero left annihilator of A, so even the d=1 one-sided
    # freeness condition fails: F*x=0 for all x in A but F=n != 0.
    assert all(amul(n, x) == 0 for x in range(4))


def main():
    all_values = tuple(values_from_code(code) for code in range(1 << 16))
    homs = []
    antihoms = []
    f_homs = []
    central = []
    left_centralizers = []
    left_f_centralizers = []

    for code, values in enumerate(all_values):
        if is_hom(values):
            homs.append(code)
        if is_hom(values, anti=True):
            antihoms.append(code)
        if is_f_hom(values):
            f_homs.append(code)
        if all(values[x] in (ZERO, IDENTITY) for x in range(SIZE)):
            central.append(code)
        if is_left_centralizer(values):
            left_centralizers.append(code)
        if is_left_f_centralizer(values):
            left_f_centralizers.append(code)

    # lambda in Center(M_2(F_2)) = F_2*I is either 0 or 1.  Thus the
    # standard forms are precisely central maps and sigma+mu, with sigma
    # a homomorphism or antihomomorphism and mu additive central.
    standard = set(central)
    for sigma_code in homs + antihoms:
        sigma = all_values[sigma_code]
        for mu_code in central:
            mu = all_values[mu_code]
            standard.add(code_from_values(tuple(sigma[x] ^ mu[x]
                                                for x in range(SIZE))))

    alpha = all_values[ALPHA]
    assert is_f_hom(alpha)
    assert len(set(alpha)) == SIZE
    assert all(alpha_inverse_value(alpha_value(x)) == x for x in range(SIZE))
    assert alpha[IDENTITY] == IDENTITY
    assert ALPHA not in standard

    bijective_f_homs = [c for c in f_homs if len(set(all_values[c])) == SIZE]
    nonstandard = [c for c in f_homs if c not in standard]
    nonstandard_bijective = [c for c in bijective_f_homs if c not in standard]
    assert ALPHA in nonstandard_bijective

    # Expected counts are assertions, so any change in the enumeration or
    # in the definition of a standard form stops the certificate loudly.
    assert len(homs) == 7 and len(antihoms) == 7
    assert sum(all_values[c][IDENTITY] == IDENTITY for c in homs) == 6
    assert sum(all_values[c][IDENTITY] == IDENTITY for c in antihoms) == 6
    assert len(central) == 16
    assert len(standard) == 112
    assert len(f_homs) == 136
    assert len(nonstandard) == 122
    assert len(f_homs) - len(nonstandard) == 14
    assert len(bijective_f_homs) == 48
    assert len(nonstandard_bijective) == 36
    assert len(bijective_f_homs) - len(nonstandard_bijective) == 12
    assert len(left_centralizers) == 16
    assert len(left_f_centralizers) == 16
    assert set(left_f_centralizers) == set(left_centralizers)

    # Explicit failure of the one-sided d=4 freeness condition on the
    # image alpha(M_2(F_2)) = M_2(F_2): F_i=s_3 of the other variables.
    assert s3(E11, E12, E21) == E22
    for xs in product(range(SIZE), repeat=4):
        grouped = s4_grouped_by_last_factor(xs)
        assert grouped == 0
        assert grouped == s4_direct(xs)

    check_secondary_centralizer_example()

    print("PASS: all certificates use exact integer arithmetic over F_2")
    print("alpha code:", hex(ALPHA))
    print("additive maps:", len(all_values))
    print("homomorphisms / antihomomorphisms:", len(homs), len(antihoms))
    print("unital homomorphisms / antihomomorphisms:",
          sum(all_values[c][IDENTITY] == IDENTITY for c in homs),
          sum(all_values[c][IDENTITY] == IDENTITY for c in antihoms))
    print("additive central maps:", len(central))
    print("standard-form maps:", len(standard))
    print("f-homomorphisms:", len(f_homs))
    print("nonstandard f-homomorphisms:", len(nonstandard))
    print("bijective f-homomorphisms:", len(bijective_f_homs))
    print("bijective nonstandard f-homomorphisms:", len(nonstandard_bijective))
    print("left f-centralizers on unital M_2(F_2):", len(left_f_centralizers),
          "(all are ordinary left centralizers)")
    print("s_3(E11,E12,E21) =", hex(s3(E11, E12, E21)),
          "and grouped s_4 vanishes on all", SIZE ** 4, "tuples")
    print("secondary nonunital centralizer certificate: PASS")


if __name__ == "__main__":
    main()
