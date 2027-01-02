#!/usr/bin/env python3
"""Exact census for f(x)g(y)h(z)=0 on M_2(F_2).

Only integer/bit operations are used. A matrix is a four-bit integer with bits
(a,b,c,d). A subspace of the four-dimensional F_2-vector space M_2(F_2) is a
16-bit mask of its elements. The program enumerates all 2^16 masks, retains
exactly those containing zero and closed under xor, and checks all 67^3
subspace triples. Onto-map weights then count linear-map triples exactly.
"""
from collections import Counter
from itertools import product
import hashlib
import json


def mat_mul(x, y):
    a, b, c, d = ((x >> i) & 1 for i in range(4))
    e, f, g, h = ((y >> i) & 1 for i in range(4))
    out = ((a * e + b * g) & 1)
    out |= ((a * f + b * h) & 1) << 1
    out |= ((c * e + d * g) & 1) << 2
    out |= ((c * f + d * h) & 1) << 3
    return out


MUL = [[mat_mul(x, y) for y in range(16)] for x in range(16)]
IDENTITY = 0b1001  # a=d=1, b=c=0
assert all(MUL[IDENTITY][x] == x and MUL[x][IDENTITY] == x for x in range(16))
# Exhaustively verify associativity and distributivity of the bit model.
for x, y, z in product(range(16), repeat=3):
    assert MUL[MUL[x][y]][z] == MUL[x][MUL[y][z]]
    assert MUL[x ^ y][z] == (MUL[x][z] ^ MUL[y][z])
    assert MUL[x][y ^ z] == (MUL[x][y] ^ MUL[x][z])


def elements(mask):
    return [x for x in range(16) if (mask >> x) & 1]


def span_mask(generators):
    """Span in F_2^4, returned as an element mask."""
    mask = 1  # zero vector
    changed = True
    while changed:
        changed = False
        old = elements(mask)
        for x in old:
            for g in generators:
                y = x ^ g
                if not ((mask >> y) & 1):
                    mask |= 1 << y
                    changed = True
    return mask


def basis_and_dim(mask):
    basis = []
    span = 1
    for x in elements(mask):
        if not ((span >> x) & 1):
            basis.append(x)
            span = span_mask(basis)
    assert span == mask
    return basis, len(basis)


def is_subspace(mask):
    if not (mask & 1):
        return False
    xs = elements(mask)
    for x in xs:
        for y in xs:
            if not ((mask >> (x ^ y)) & 1):
                return False
    return True


SUBSPACES = [m for m in range(1 << 16) if is_subspace(m)]
BASES = {}
DIMS = {}
for s in SUBSPACES:
    BASES[s], DIMS[s] = basis_and_dim(s)
assert Counter(DIMS.values()) == Counter({0: 1, 1: 15, 2: 35, 3: 15, 4: 1})

# Number of onto linear maps F_2^4 -> A for any fixed d-dimensional A.
# In a basis of A these are d by 4 matrices of rank d.
ONTO = []
for d in range(5):
    value = 1
    for j in range(d):
        value *= 16 - (1 << j)
    ONTO.append(value)
assert ONTO == [1, 15, 210, 2520, 20160]
assert sum(ONTO[DIMS[s]] for s in SUBSPACES) == 1 << 16


def annihilates(a, b, c):
    """Whether every product of elements of subspaces a,b,c is zero."""
    return all(MUL[MUL[x][y]][z] == 0
               for x, y, z in product(BASES[a], BASES[b], BASES[c]))


# Independent formulation using column spaces W=C(F^2), V=BW, and AV=0.
def vec_mul(x, v):
    """Matrix x times column vector v (two bits)."""
    a, b, c, d = ((x >> i) & 1 for i in range(4))
    v0, v1 = v & 1, (v >> 1) & 1
    return ((a * v0 + b * v1) & 1) | (((c * v0 + d * v1) & 1) << 1)


def small_span(generators):
    mask = 1  # subspaces of F_2^2 as masks on four vectors
    for g in generators:
        mask |= 1 << g
    changed = True
    while changed:
        changed = False
        for x in range(4):
            if (mask >> x) & 1:
                for y in range(4):
                    if (mask >> y) & 1 and not ((mask >> (x ^ y)) & 1):
                        mask |= 1 << (x ^ y)
                        changed = True
    return mask


def small_elements(mask):
    return [v for v in range(4) if (mask >> v) & 1]


def column_space(c):
    return small_span(vec_mul(x, v) for x in BASES[c] for v in (1, 2))


def image_of_space(b, w):
    return small_span(vec_mul(x, v) for x in BASES[b] for v in small_elements(w))


def kills(a, v):
    return all(vec_mul(x, w) == 0
               for x in BASES[a] for w in small_elements(v))


subspace_solutions = 0
nonzero_subspace_solutions = 0
map_solutions = 0
nonzero_map_solutions = 0
by_dimensions = Counter()
nonzero_by_dimensions = Counter()
subspace_by_dimensions = Counter()

for a, b, c in product(SUBSPACES, repeat=3):
    w = column_space(c)
    v = image_of_space(b, w)
    zero = annihilates(a, b, c)
    # This is the independent annihilator-data criterion for every triple.
    assert zero == kills(a, v)
    if not zero:
        continue
    dims = (DIMS[a], DIMS[b], DIMS[c])
    weight = ONTO[dims[0]] * ONTO[dims[1]] * ONTO[dims[2]]
    subspace_solutions += 1
    subspace_by_dimensions[dims] += 1
    map_solutions += weight
    by_dimensions[dims] += weight
    if all(dims):
        nonzero_subspace_solutions += 1
        nonzero_map_solutions += weight
        nonzero_by_dimensions[dims] += weight

# Independent inclusion-exclusion check of the solutions having a zero map.
N = 1 << 16
assert map_solutions - nonzero_map_solutions == 3 * N * N - 3 * N + 1

# The all-three-nonzero identity example E_12 E_21 E_22 = 0.
E11, E12, E21, E22 = 0b0001, 0b0010, 0b0100, 0b1000
assert MUL[MUL[E12][E21]][E22] == 0
assert MUL[E12][E21] == E11
assert MUL[E11][E22] == 0
# The noninvertible-value mixed example f(x)=E_11*x, g(y)=y,
# k(t)=E_11*t satisfies f(x)g(y)=k(xy), again exhaustively.
for x, y in product(range(16), repeat=2):
    assert MUL[MUL[E11][x]][y] == MUL[E11][MUL[x][y]]

# Fixed nonstandard maps f(x)=x_11 E_12, g(y)=y_21 E_21,
# h(z)=z_22 E_22. Exhaust over all 16^3 inputs, not merely a basis.
def coeff(x, i):
    return (x >> i) & 1

for x, y, z in product(range(16), repeat=3):
    fx = E12 if coeff(x, 0) else 0
    gy = E21 if coeff(y, 2) else 0
    hz = E22 if coeff(z, 3) else 0
    assert MUL[MUL[fx][gy]][hz] == 0
# Each map is nonzero, indeed each has a one-dimensional image.
assert DIMS[span_mask([E12])] == DIMS[span_mask([E21])] == DIMS[span_mask([E22])] == 1

result = {
    "ring": "M_2(F_2)",
    "maps": "all F_2-linear maps (equivalently all additive maps)",
    "number_of_linear_maps": 1 << 16,
    "number_of_subspaces": len(SUBSPACES),
    "subspace_dimensions": {str(d): Counter(DIMS.values())[d] for d in range(5)},
    "onto_weights_by_image_dimension": ONTO,
    "annihilating_subspace_triples": subspace_solutions,
    "annihilating_subspace_triples_all_nonzero": nonzero_subspace_solutions,
    "solution_map_triples": map_solutions,
    "solution_map_triples_all_maps_nonzero": nonzero_map_solutions,
    "solution_map_triples_with_a_zero_map": map_solutions - nonzero_map_solutions,
    "zero_map_inclusion_exclusion_check": 3 * N * N - 3 * N + 1,
    "all_possible_map_triples": N ** 3,
    "by_image_dimensions": {"|".join(map(str, k)): by_dimensions[k]
                             for k in sorted(by_dimensions)},
    "all_nonzero_by_image_dimensions": {"|".join(map(str, k)): nonzero_by_dimensions[k]
                                        for k in sorted(nonzero_by_dimensions)},
    "subspace_triples_by_image_dimensions": {"|".join(map(str, k)): subspace_by_dimensions[k]
                                              for k in sorted(subspace_by_dimensions)},
}
text = json.dumps(result, indent=2, sort_keys=True) + "\n"
print(text, end="")
print("census.py sha256: " + hashlib.sha256(open(__file__, "rb").read()).hexdigest())
print("PASS: 16^3 associativity/distributivity checks; all 67^3 canonical-data checks;")
print("PASS: 16^3 evaluations of the explicit nonstandard triple; 16^2 mixed-example checks;")
print("PASS: zero-map inclusion-exclusion cross-check; all census arithmetic integral.")
