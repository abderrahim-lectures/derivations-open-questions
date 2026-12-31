#!/usr/bin/env python3
"""Independent exact characteristic audit for the BD-41 part-2 examples.

No randomness or floating point is used.  The square-zero equations are
constructed over Z, solved by exact substitution (valid over every field),
and independently enumerated over F_2 and F_3.  A unimodular minor and
Smith normal form certify that the named commutator is independent of the
square-zero span over every field.
"""
from itertools import product

import sympy as sp
from sympy.matrices.normalforms import smith_normal_form
from sympy.polys.domains import ZZ

W10 = ("1", "x", "y", "xx", "xy", "yx", "yy", "xyx", "yxy", "xyxy")
W9 = W10[1:]
V_WORDS = ("xx", "yx", "yy", "xyx", "yxy", "xyxy")


def multiplication(words):
    """Return the 0/1 integer structure constants of a monomial algebra."""
    index = {w: i for i, w in enumerate(words)}
    mult = {}
    for i, u in enumerate(words):
        for j, v in enumerate(words):
            if u == "1":
                w = v
            elif v == "1":
                w = u
            else:
                w = u + v
            if w in index:
                mult[i, j] = (index[w], 1)
    return mult


def mul_vec(a, b, words, mult, modulus=None):
    out = [0] * len(words)
    for i, ai in enumerate(a):
        if not ai:
            continue
        for j, bj in enumerate(b):
            if not bj or (i, j) not in mult:
                continue
            k, c = mult[i, j]
            out[k] += ai * bj * c
            if modulus is not None:
                out[k] %= modulus
    if modulus is not None:
        out = [x % modulus for x in out]
    return out


def basis_vector(words, word):
    ans = [0] * len(words)
    ans[words.index(word)] = 1
    return ans


def check_associativity_and_unit(words):
    mult = multiplication(words)
    d = len(words)
    e = [basis_vector(words, w) for w in words]
    for i in range(d):
        for j in range(d):
            for k in range(d):
                left = mul_vec(mul_vec(e[i], e[j], words, mult), e[k], words, mult)
                right = mul_vec(e[i], mul_vec(e[j], e[k], words, mult), words, mult)
                assert left == right, (words, i, j, k, left, right)
    if "1" in words:
        one = basis_vector(words, "1")
        for i in range(d):
            assert mul_vec(one, e[i], words, mult) == e[i]
            assert mul_vec(e[i], one, words, mult) == e[i]
    return mult


def check_nilpotent_nonunit(words, power=5):
    """Check A^power=0 on basis tuples; a nonzero such algebra has no unit."""
    assert "1" not in words
    mult = multiplication(words)
    e = [basis_vector(words, w) for w in words]
    tuples = 0
    for indices in product(range(len(words)), repeat=power):
        value = e[indices[0]]
        for i in indices[1:]:
            value = mul_vec(value, e[i], words, mult)
        assert not any(value), (indices, value)
        tuples += 1
    # If u were a unit, u^power=u, while A^power=0 gives u^power=0.
    # Thus u=0, forcing every a=u*a to be zero, contrary to dim A>0.
    return tuples


def square_polynomials(words):
    """The coordinates of z^2 as exact polynomials over Z."""
    mult = multiplication(words)
    t = sp.symbols("t0:%d" % len(words))
    polys = [sp.Integer(0) for _ in words]
    for (i, j), (k, c) in mult.items():
        polys[k] += c * t[i] * t[j]
    return t, [sp.expand(p) for p in polys]


def symbolic_square_zero_elimination(words):
    """Solve z^2=0 over an arbitrary field by exact triangular substitution.

    At each stage a displayed equation is u^2=0.  Since the coefficient
    ring is a field, u=0.  No inversion of 2 (or of any other integer)
    occurs.  The final assertion says that all remaining equations vanish.
    """
    t, p = square_polynomials(words)
    index = {w: i for i, w in enumerate(words)}
    stages = []
    if "1" in words:
        assert p[index["1"]] == t[index["1"]] ** 2
        stages.append("%s^2 = 0" % t[index["1"]])
        zero = {t[index["1"]]: 0}
        p = [sp.expand(q.subs(zero)) for q in p]
        x, y = t[index["x"]], t[index["y"]]
    else:
        x, y = t[index["x"]], t[index["y"]]
    assert p[index["xx"]] == x**2, p[index["xx"]]
    assert p[index["yy"]] == y**2, p[index["yy"]]
    stages.append("%s^2 = 0 and %s^2 = 0" % (x, y))
    p = [sp.expand(q.subs({x: 0, y: 0})) for q in p]
    xy = t[index["xy"]]
    assert p[index["xyxy"]] == xy**2, p[index["xyxy"]]
    stages.append("%s^2 = 0" % xy)
    p = [sp.expand(q.subs({xy: 0})) for q in p]
    assert all(q == 0 for q in p), p
    forbidden = {"x", "y", "xy"} | ({"1"} if "1" in words else set())
    free = [w for w in words if w not in forbidden]
    assert tuple(free) == V_WORDS
    return stages


def rank_mod(rows, p, ncols):
    """Exact row rank over F_p by Gaussian elimination."""
    a = [[int(v) % p for v in row] for row in rows]
    rank = 0
    for col in range(ncols):
        pivot = next((r for r in range(rank, len(a)) if a[r][col]), None)
        if pivot is None:
            continue
        a[rank], a[pivot] = a[pivot], a[rank]
        inv = pow(a[rank][col], -1, p)
        a[rank] = [(v * inv) % p for v in a[rank]]
        for r in range(len(a)):
            if r != rank and a[r][col]:
                factor = a[r][col]
                a[r] = [(a[r][c] - factor * a[rank][c]) % p for c in range(ncols)]
        rank += 1
        if rank == len(a):
            break
    return rank


def finite_field_check(words, p):
    """Exhaustively enumerate all p^dim elements and compute span(S)."""
    mult = multiplication(words)
    d = len(words)
    index = {w: i for i, w in enumerate(words)}
    forbidden = [index[w] for w in ("x", "y", "xy")]
    if "1" in words:
        forbidden.append(index["1"])
    free = [index[w] for w in V_WORDS]
    square_zero = []
    for coords in product(range(p), repeat=d):
        sq = mul_vec(coords, coords, words, mult, modulus=p)
        if not any(sq):
            assert all(coords[i] == 0 for i in forbidden), (p, coords, sq)
            square_zero.append(coords)
    assert len(square_zero) == p ** 6, (p, len(square_zero))
    # Independently check the reverse inclusion V subset S directly.
    for values in product(range(p), repeat=6):
        z = [0] * d
        for i, value in zip(free, values):
            z[i] = value
        assert not any(mul_vec(z, z, words, mult, modulus=p))
    assert rank_mod(square_zero, p, d) == 6

    x = basis_vector(words, "x")
    y = basis_vector(words, "y")
    xy = mul_vec(x, y, words, mult, modulus=p)
    yx = mul_vec(y, x, words, mult, modulus=p)
    c = [(a - b) % p for a, b in zip(xy, yx)]
    phi = lambda z: z[index["xy"]] % p
    assert phi(c) == 1 % p
    assert all(phi(s) == 0 for s in square_zero)

    commutator_rows = []
    e = [basis_vector(words, w) for w in words]
    for i in range(d):
        for j in range(d):
            ij = mul_vec(e[i], e[j], words, mult, modulus=p)
            ji = mul_vec(e[j], e[i], words, mult, modulus=p)
            commutator_rows.append([(a - b) % p for a, b in zip(ij, ji)])
    dim_commutator_span = rank_mod(commutator_rows, p, d)
    return {
        "p": p,
        "dim": d,
        "enumerated": p ** d,
        "card_S": len(square_zero),
        "dim_span_S": 6,
        "dim_commutator_span": dim_commutator_span,
        "phi_c": phi(c),
    }


def integer_certificate_matrix(words):
    """Columns: six basis vectors for V, then c=[x,y]=xy-yx."""
    index = {w: i for i, w in enumerate(words)}
    columns = [basis_vector(words, w) for w in V_WORDS]
    c = [0] * len(words)
    c[index["xy"]] = 1
    c[index["yx"]] = -1
    columns.append(c)
    return sp.Matrix([[col[r] for col in columns] for r in range(len(words))])


def integer_certificate_check(words):
    m = integer_certificate_matrix(words)
    index = {w: i for i, w in enumerate(words)}
    v = m[:, :6]
    assert v.rank() == 6
    assert m.rank() == 7
    # This selected minor has determinant 1, not merely nonzero over Q.
    rows = [index[w] for w in V_WORDS] + [index["xy"]]
    minor = m.extract(rows, list(range(7)))
    determinant = int(minor.det())
    assert abs(determinant) == 1, determinant
    snf = smith_normal_form(m, domain=ZZ)
    diagonal = [int(snf[i, i]) for i in range(min(snf.rows, snf.cols))]
    assert diagonal == [1] * 7, diagonal
    modular_ranks = {}
    for p in (2, 3, 5, 7, 11, 13, 17, 19):
        rows_v = [[int(v[r, c]) % p for c in range(6)] for r in range(v.rows)]
        rows_m = [[int(m[r, c]) % p for c in range(7)] for r in range(m.rows)]
        modular_ranks[p] = (rank_mod(rows_v, p, 6), rank_mod(rows_m, p, 7))
        assert modular_ranks[p] == (6, 7)
    return determinant, diagonal, modular_ranks, snf


def main():
    for words in (W10, W9):
        label = "unital A10" if len(words) == 10 else "nonunital augmentation ideal A9"
        print("=== %s ===" % label)
        print("basis:", ", ".join(words))
        check_associativity_and_unit(words)
        if len(words) == 10:
            print("associativity over Z: PASS (all basis triples); unit check: PASS")
        else:
            tuples = check_nilpotent_nonunit(words, power=5)
            print("associativity over Z: PASS (all basis triples)")
            print("nonunit check: A^5=0 on all %d basis 5-tuples, and A != 0; hence no unit" % tuples)
        stages = symbolic_square_zero_elimination(words)
        print("exact square-zero elimination over every field:")
        for stage in stages:
            print("  " + stage + "  =>  corresponding coordinate(s) = 0")
        print("  all remaining coordinates of z^2 vanish identically")
        print("  S = span{xx,yx,yy,xyx,yxy,xyxy}; dim span(S) = 6")
        for p in (2, 3):
            result = finite_field_check(words, p)
            print("exhaustive F_%d check: %s" % (p, result))
        determinant, diagonal, modular_ranks, snf = integer_certificate_check(words)
        print("integer matrix [V,c]: rank_Q(V)=6, rank_Q([V,c])=7")
        print("selected 7x7 minor determinant:", determinant)
        print("Smith normal form diagonal:", diagonal)
        print("ranks (rank V, rank [V,c]) modulo primes:", modular_ranks)
        print("Smith normal form matrix:")
        print(snf)
        print("CERTIFICATE: phi=coefficient of xy; phi(S)=0 and phi([x,y])=1 over every field")
        print()


if __name__ == "__main__":
    main()
