#!/usr/bin/env python3
"""Exact class-3 check of the Z_2 obstruction in a free-nilpotent envelope.

L is the rank-2, class-3 free nilpotent Lie algebra with basis
  x, y, h=[x,y], a=[x,h], b=[y,h].
Thus a,b are central, h is in Z_2(L) but not Z_1(L), and dim L=5.
The script uses only Fraction arithmetic and PBW word normalization.
"""
from fractions import Fraction
from functools import lru_cache
from itertools import product

Q = Fraction
N = 5
NAMES = ("x", "y", "h", "a", "b")
ZERO_MON = (0,) * N


def vec_add(u, v):
    return {i: u.get(i, Q(0)) + v.get(i, Q(0)) for i in set(u) | set(v)
            if u.get(i, Q(0)) + v.get(i, Q(0))}


def vec_scale(u, s):
    return {i: c * s for i, c in u.items() if c * s}


def bracket_vec(i, j):
    """Structure constants in the basis x,y,h,a,b."""
    if (i, j) == (0, 1):
        return {2: Q(1)}
    if (i, j) == (1, 0):
        return {2: Q(-1)}
    if (i, j) == (0, 2):
        return {3: Q(1)}
    if (i, j) == (2, 0):
        return {3: Q(-1)}
    if (i, j) == (1, 2):
        return {4: Q(1)}
    if (i, j) == (2, 1):
        return {4: Q(-1)}
    return {}


def lie_bracket(u, v):
    out = {}
    for i, c in u.items():
        for j, d in v.items():
            out = vec_add(out, vec_scale(bracket_vec(i, j), c * d))
    return out


def clean(p):
    return {m: c for m, c in p.items() if c}


def add(p, q):
    out = dict(p)
    for m, c in q.items():
        out[m] = out.get(m, Q(0)) + c
    return clean(out)


def scale(p, s):
    return clean({m: c * s for m, c in p.items()})


def neg(p):
    return scale(p, Q(-1))


def sub(p, q):
    return add(p, neg(q))


def basis_poly(i):
    m = [0] * N
    m[i] = 1
    return {tuple(m): Q(1)}


def monomial_word(m):
    return tuple(i for i in range(N) for _ in range(m[i]))


@lru_cache(maxsize=None)
def normalize_word(word):
    """Normalize e_i words to sorted PBW monomials using
    e_j e_i = e_i e_j + [e_j,e_i] for j>i."""
    word = tuple(word)
    for pos in range(len(word) - 1):
        left, right = word[pos], word[pos + 1]
        if left <= right:
            continue
        prefix, suffix = word[:pos], word[pos + 2:]
        out = normalize_word(prefix + (right, left) + suffix)
        for k, coeff in bracket_vec(left, right).items():
            out = add(out, scale(normalize_word(prefix + (k,) + suffix), coeff))
        return out
    counts = [0] * N
    for i in word:
        counts[i] += 1
    return {tuple(counts): Q(1)}


def mul(p, q):
    out = {}
    for m, c in p.items():
        for n, d in q.items():
            out = add(out, scale(normalize_word(monomial_word(m) + monomial_word(n)), c * d))
    return out


def comm(p, q):
    return sub(mul(p, q), mul(q, p))


def show(p):
    if not p:
        return "0"
    parts = []
    for m, c in sorted(p.items()):
        mon = "*".join(NAMES[i] + (f"^{e}" if e != 1 else "")
                       for i, e in enumerate(m) if e) or "1"
        parts.append(f"({c})*{mon}")
    return " + ".join(parts)


def assert_equal(p, q, message):
    if p != q:
        raise AssertionError(f"{message}:\n{show(p)}\n!=\n{show(q)}")


def main():
    # Verify the displayed structure constants really define a Lie algebra.
    vectors = [{i: Q(1)} for i in range(N)]
    jacobi_tests = 0
    for i, j, k in product(range(N), repeat=3):
        u, v, w = vectors[i], vectors[j], vectors[k]
        jac = vec_add(lie_bracket(u, lie_bracket(v, w)),
                      vec_add(lie_bracket(v, lie_bracket(w, u)),
                              lie_bracket(w, lie_bracket(u, v))))
        if jac:
            raise AssertionError(f"Jacobi failure at {(NAMES[i], NAMES[j], NAMES[k])}: {jac}")
        jacobi_tests += 1

    polys = [basis_poly(i) for i in range(N)]
    for p, q, r in product(polys, repeat=3):
        assert_equal(mul(mul(p, q), r), mul(p, mul(q, r)), "PBW associativity")

    # Upper-central data: Z_1=span(a,b), h in Z_2\Z_1.
    x, y, h, a, b = polys
    assert_equal(comm(x, y), h, "[x,y]=h")
    assert_equal(comm(x, h), a, "[x,h]=a")
    assert_equal(comm(y, h), b, "[y,h]=b")
    for central in (a, b):
        for generator in polys:
            assert_equal(comm(central, generator), {}, "a,b central")
    assert comm(h, x) and comm(h, y), "h must be noncentral"

    # Theorem 1 with y0=h and phi=the h-coordinate functional.
    central_pairs = 0
    witness = None
    for u_index, v_index in product(range(N), repeat=2):
        u, v = polys[u_index], polys[v_index]
        phi_v = Q(1) if v_index == 2 else Q(0)
        E = scale(h, -phi_v)
        F = scale(h, phi_v)
        lhs = add(mul(E, u), mul(u, F))
        assert_equal(lhs, scale(comm(u, h), phi_v), "FI formula")
        for generator in polys:
            assert_equal(comm(lhs, generator), {},
                         f"central value at {(NAMES[u_index], NAMES[v_index])}")
        central_pairs += 1
        if (u_index, v_index) == (0, 2):
            witness = lhs

    assert_equal(witness, a, "nonzero witness at (x,h)")
    # Standard form for m=2,I=J={1} would force E_1(h) into the center.
    E_at_h = neg(h)
    assert_equal(comm(E_at_h, x), a, "E_1(h) noncentral")
    assert central_pairs == 25

    print("Lie-algebra Jacobi triples checked:", jacobi_tests)
    print("PBW associativity basis triples checked:", N ** 3)
    print("Central FI basis pairs checked:", central_pairs)
    print("Class: 3; Z_1=span(a,b); y0=h lies in Z_2\\Z_1")
    print("Nonzero witness B(x,h) =", show(witness))
    print("E_1(h) =", show(E_at_h), "; [E_1(h),x] =", show(comm(E_at_h, x)))
    print("PASS: exact class-3 free-nilpotent non-3-freeness certificate verified")


if __name__ == "__main__":
    main()
