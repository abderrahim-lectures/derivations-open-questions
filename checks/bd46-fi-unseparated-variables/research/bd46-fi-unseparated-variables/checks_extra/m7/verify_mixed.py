#!/usr/bin/env python3
"""Exhaustive exact check of the unit-value mixed classification on M_2(F_2).

Candidates are all linear f with f(1)=a and all units a,b. The identities at
1 force g(y)=a^{-1}f(y)b and k(t)=f(t)b. Each candidate is tested directly
against f(x)g(y)=k(xy). The resulting set is compared with every formula
  f(x)=u*x*c, g(y)=c^{-1}*y*c*b, k(t)=u*t*c*b
for u,c,b in GL_2(F_2). Integer arithmetic only.
"""
from itertools import product
from pathlib import Path
import hashlib

BASIS = (0b0001, 0b0010, 0b0100, 0b1000)
IDENTITY = 0b1001
ZERO = 0


def mul(x, y):
    a, b, c, d = [(x >> i) & 1 for i in range(4)]
    e, f, g, h = [(y >> i) & 1 for i in range(4)]
    entries = ((a*e+b*g) & 1, (a*f+b*h) & 1,
               (c*e+d*g) & 1, (c*f+d*h) & 1)
    return sum(v << i for i, v in enumerate(entries))


def evaluate(images, x):
    out = 0
    for i, basis_element in enumerate(BASIS):
        if x & basis_element:
            out ^= images[i]
    return out


def image_set(images):
    return {evaluate(images, x) for x in range(16)}


def is_surjective(images):
    return len(image_set(images)) == 16


UNITS = [x for x in range(16) if any(mul(x, y) == IDENTITY and mul(y, x) == IDENTITY
                                     for y in range(16))]
INVERSE = {x: next(y for y in range(16)
                   if mul(x, y) == IDENTITY and mul(y, x) == IDENTITY)
           for x in UNITS}
assert len(UNITS) == 6


def apply_formula(images, a, b):
    """images -> (x -> a*images(x)*b), on the domain basis."""
    return tuple(mul(mul(a, value), b) for value in images)


solutions = set()
solutions_per_ab = {}
for a, b in product(UNITS, repeat=2):
    ai = INVERSE[a]
    count = 0
    # The first three images are arbitrary. The fourth is determined by f(1)=a.
    for f0, f1, f2 in product(range(16), repeat=3):
        f3 = a ^ f0
        f = (f0, f1, f2, f3)
        assert evaluate(f, IDENTITY) == a
        # For x=1, a*g(y)=f(y)*b. For y=1, k(t)=f(t)*b.
        g = apply_formula(f, ai, b)
        k = apply_formula(f, IDENTITY, b)
        assert evaluate(g, IDENTITY) == b
        # Bilinearity means checking all 16 pairs of domain basis matrices suffices.
        good = True
        for x, y in product(BASIS, repeat=2):
            lhs = mul(evaluate(f, x), evaluate(g, y))
            rhs = evaluate(k, mul(x, y))
            if lhs != rhs:
                good = False
                break
        if good:
            # Recheck every solution on all 256 input pairs.
            assert all(mul(evaluate(f, x), evaluate(g, y)) == evaluate(k, mul(x, y))
                       for x, y in product(range(16), repeat=2))
            solutions.add((f, g, k))
            count += 1
    solutions_per_ab[a, b] = count
    assert count == 6

assert len(solutions) == 216
assert all(is_surjective(f) and is_surjective(g) and is_surjective(k)
           for f, g, k in solutions)

standard = set()
for u, c, b in product(UNITS, repeat=3):
    ci = INVERSE[c]
    f = tuple(mul(mul(u, x), c) for x in BASIS)
    g = tuple(mul(mul(ci, y), mul(c, b)) for y in BASIS)
    k = tuple(mul(mul(u, t), mul(c, b)) for t in BASIS)
    standard.add((f, g, k))
assert len(standard) == 216
assert solutions == standard

# The special identity f(x)g(y)=xy is k=id; it has one solution per unit a.
identity_map = BASIS
special = [(f, g) for f, g, k in solutions if k == identity_map]
assert len(special) == 6
for a in UNITS:
    f = tuple(mul(x, a) for x in BASIS)
    g = tuple(mul(INVERSE[a], y) for y in BASIS)
    assert (f, g) in special

print("PASS: all 36*4096 unit-value candidates checked on basis pairs;")
print("PASS: every solution rechecked on all 256 input pairs.")
print("unit-value solutions:", len(solutions))
print("solutions for each ordered pair (a,b):", sorted(set(solutions_per_ab.values())))
print("all solutions surjective in f,g,k: yes")
print("inner-automorphism formula triples:", len(standard))
print("solution set equals formula set: yes")
print("special f(x)g(y)=xy solutions:", len(special))
print("verify_mixed.py sha256:", hashlib.sha256(Path(__file__).read_bytes()).hexdigest())
