#!/usr/bin/env python3
"""Additional exact checks: all right ideals of M2(F2), conjugacy, and annihilators."""
import itertools
from independent_bd76 import gf2, Mats

F = gf2(1)
M = Mats(2, F)
elems = list(M.elements([0, 1]))
index = {a: i for i, a in enumerate(elems)}
N = len(elems)
assert N == 16
# In itertools.product order, addition of matrices is XOR of their indices.
for a in range(N):
    for b in range(N):
        assert index[M.add(elems[a], elems[b])] == (a ^ b)
mul = [[index[M.mul(elems[a], elems[b])] for b in range(N)] for a in range(N)]

def bits(mask):
    while mask:
        b = mask & -mask
        yield b.bit_length()-1
        mask ^= b

def span_mask(generators):
    # Gaussian basis in the four-dimensional F_2-vector space of matrix indices.
    basis = {}
    for v in bits(generators):
        x = v
        while x:
            p = x.bit_length()-1
            if p in basis:
                x ^= basis[p]
            else:
                basis[p] = x
                break
    out = 0
    # Enumerate the span of the reduced basis.
    vs = list(basis.values())
    for coeff in range(1 << len(vs)):
        x = 0
        for i, v in enumerate(vs):
            if (coeff >> i) & 1:
                x ^= v
        out |= 1 << x
    return out

subgroups = {span_mask(g) for g in range(1 << N)}
print(f"additive subgroups of M2(F2): {len(subgroups)}")
right = []
for mask in subgroups:
    if all((1 << mul[a][r]) & mask for a in bits(mask) for r in range(N)):
        right.append(mask)
print("right ideals (mask, cardinality, F2-dimension):")
for mask in sorted(right, key=lambda m: (m.bit_count(), m)):
    print(f"  {mask:04x} size={mask.bit_count()} dim={mask.bit_count().bit_length()-1}")
assert len(right) == 5  # zero, three minimal, full
minimal = [m for m in right if m.bit_count() == 4]
assert len(minimal) == 3
full = (1 << N)-1
assert full in right

# All invertible matrices and inverses, by exact enumeration.
gl = []
for a in range(N):
    for b in range(N):
        if mul[a][b] == index[M.I] and mul[b][a] == index[M.I]:
            gl.append((a, b))
assert len(gl) == 6

def conjugate(mask, a, ainv):
    out = 0
    for x in bits(mask):
        y = mul[mul[a][x]][ainv]
        out |= 1 << y
    return out

base = next(m for m in minimal if all((1 << index[M.unit(0,j)]) & m for j in range(2)))
print(f"base row ideal mask={base:04x}")
for rho in minimal:
    partners = [(a, ainv) for a, ainv in gl if conjugate(rho, a, ainv) == base]
    print(f"minimal mask={rho:04x} conjugate_to_row={bool(partners)} "
          f"triple_product_zero={all(mul[index[M.comm(elems[x],elems[y])]][z] == 0 for x in bits(rho) for y in bits(rho) for z in bits(rho))}")
    assert partners

# Explicit nonzero left annihilator of the row ideal E11R.
rho_row = [elems[i] for i in bits(base)]
E22 = M.unit(1,1)
print("E22*E11R == 0:", all(M.mul(E22, x) == M.z for x in rho_row),
      "E22 nonzero:", E22 != M.z)
assert all(M.mul(E22, x) == M.z for x in rho_row)

# Exhaust all additive maps on each minimal right ideal, including the
# non-coordinate equal-rows ideal.  This does not use the rank implementation.
def basis_of(mask):
    basis = []
    reduced = {}
    for v in bits(mask):
        x = v
        for b in basis:
            x = min(x, x ^ b)  # not used for coordinate extraction; see below
        # Build an independent list by rank of the span.
        if span_mask(sum(1 << b for b in basis) | (1 << v)).bit_count() > span_mask(sum(1 << b for b in basis)).bit_count():
            basis.append(v)
    return basis

def coordinates(v, basis):
    # Solve by enumerating coefficients; dimension is only two here.
    for coeff in range(1 << len(basis)):
        x = 0
        for i, b in enumerate(basis):
            if (coeff >> i) & 1:
                x ^= b
        if x == v:
            return [(coeff >> i) & 1 for i in range(len(basis))]
    raise ValueError("not in span")

for rho in minimal:
    basis = basis_of(rho)
    assert len(basis) == 2
    rho_elems = list(bits(rho))
    coords = {x: coordinates(x, basis) for x in rho_elems}
    standard_codes = set()
    admissible = {n: 0 for n in range(1,5)}
    nonstandard = {n: 0 for n in range(1,5)}
    # code has eight bits: two input basis images, each a four-bit matrix index.
    for code in range(256):
        images = [(code & 15), ((code >> 4) & 15)]
        def f(x):
            out = 0
            for coefficient, image in zip(coords[x], images):
                if coefficient:
                    out ^= image
            return out
        # Generate whether this code is standard by direct comparison with
        # lambda*x+mu(x)I, lambda in F2 and mu additive on the two basis vectors.
        is_standard = False
        for lam in range(2):
            for mu0 in range(2):
                for mu1 in range(2):
                    ok = True
                    for x in rho_elems:
                        mu = (coords[x][0]*mu0) ^ (coords[x][1]*mu1)
                        expected = index[M.scale(lam, elems[x])] ^ (index[M.I] if mu else 0)
                        if f(x) != expected:
                            ok = False; break
                    if ok:
                        is_standard = True; break
                if is_standard: break
            if is_standard: break
        if is_standard:
            standard_codes.add(code)
        for n in admissible:
            good = True
            for x in rho_elems:
                y = f(x)
                for _ in range(n):
                    y = index[M.comm(elems[y], elems[x])]
                if y != 0:
                    good = False; break
            if good:
                admissible[n] += 1
                if not is_standard:
                    nonstandard[n] += 1
    print(f"map census mask={rho:04x} standard={len(standard_codes)} " +
          ", ".join(f"n={n}:S={admissible[n]},nonstd={nonstandard[n]}" for n in admissible))
    assert len(standard_codes) == 8
    assert [admissible[n] for n in range(1,5)] == [8,16,16,16]
    assert [nonstandard[n] for n in range(1,5)] == [0,8,8,8]
print("ALL ADDITIONAL EXACT CHECKS PASSED")
