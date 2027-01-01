#!/usr/bin/env python3
"""Independent exact arithmetic audit for BD-14.

Run from .ultramath/smycchcac/m10/:
    python3 research/bd14/verify_bd14.py

The symbolic and integer checks prove the stated all-field facts when combined
with the proof in results/bd14-preprint-audit.md.  The F2 enumerations are
finite supporting certificates only.  No floating point or randomness is used.
The 17 pair templates are data from Adrabi's public preprint repository, commit
6abac467add1f98202b9ed915f780d40aa32932e; every evaluation is rebuilt here.
"""
import csv
import itertools
import math
from fractions import Fraction
from pathlib import Path

import sympy as sp

HERE = Path(__file__).resolve().parent
PERMS3 = list(itertools.permutations(range(3)))
PERMS4 = list(itertools.permutations(range(4)))
PID3 = {p: i for i, p in enumerate(PERMS3)}
PID4 = {p: i for i, p in enumerate(PERMS4)}
ID3 = (0, 1, 2)
ID4 = (0, 1, 2, 3)


def inv(p):
    out = [0] * len(p)
    for i, x in enumerate(p):
        out[x] = i
    return tuple(out)


def comp(p, q):
    """One-line notation for p composed with q."""
    return tuple(p[q[i]] for i in range(len(p)))


def relabel_mats(base, rho):
    ir = inv(rho)
    return [base[ir[i]] for i in range(len(base))]


def unit(n, i, j):
    M = sp.zeros(n)
    M[i, j] = 1
    return M


def sym_eval(mats, coeffs, perms, n):
    out = sp.zeros(n)
    for perm in perms:
        M = sp.eye(n)
        for k in perm:
            M = M * mats[k]
        out += coeffs[perm] * M
    return out.applyfunc(sp.expand)


def assert_sym_zero(M, label):
    assert all(sp.expand(x) == 0 for x in M), (label, M)


def unit_int(n, i, j):
    v = [0] * (n * n)
    v[n * i + j] = 1
    return tuple(v)


def ident_int(n):
    return tuple(1 if i == j else 0 for i in range(n) for j in range(n))


def matmul_int(A, B, n):
    return tuple(
        sum(A[n * i + k] * B[n * k + j] for k in range(n))
        for i in range(n) for j in range(n)
    )


def word_values_int(mats, perms, n, var_pos=None, var_mat=None):
    out = []
    for perm in perms:
        M = None
        for q in perm:
            A = var_mat if var_pos is not None and q == var_pos else mats[q]
            M = A if M is None else matmul_int(M, A, n)
        out.append(M)
    return out


def coeff_eval_int(mats, coeffs, perms, n):
    vals = word_values_int(mats, perms, n)
    out = [0] * (n * n)
    for p, c in coeffs.items():
        if c:
            v = vals[PID4[p] if n == 3 else PERMS4.index(p)]
            for k in range(n * n):
                out[k] += c * v[k]
    return tuple(out)


def sign4(p):
    inversions = sum(p[i] > p[j] for i in range(4) for j in range(i + 1, 4))
    return -1 if inversions % 2 else 1


print("== A. M2, degree 3: all support, cycle and distance-two templates ==")
E00, E01, E10, E11 = [unit(2, i, j) for i in range(2) for j in range(2)]
I2 = sp.eye(2)
alpha = {p: sp.Symbol("a" + "".join(map(str, p))) for p in PERMS3}

# The base tuple isolates the identity word.  All six relabelled tuples are
# checked directly, rather than relying on the paper's relabelling notation.
base_iso = (E00, E01, E11)
for pi in PERMS3:
    vals = [sym_eval(relabel_mats(base_iso, pi), {p: int(p == w) for p in PERMS3}, PERMS3, 2)
            for w in PERMS3]
    for w, val in zip(PERMS3, vals):
        if w == pi:
            assert val == E01, (pi, w, val)
        else:
            assert_sym_zero(val, ("support isolation", pi, w))
print("support isolation: all 6 relabelled tuples OK")

cycle = [(0, 1, 2), (0, 2, 1), (2, 0, 1),
         (2, 1, 0), (1, 2, 0), (1, 0, 2)]
u, v, pp, qq = sp.symbols("u v pp qq")
edge_bases = [
    ((E00 + E01, v * E00 + u * E01, E11),
     (ID3, (1, 0, 2)), (u, v), E01),
    ((E00, E01 + v * E11, E01 + u * E11),
     (ID3, (0, 2, 1)), (u, v), E01),
]
edge_sets = []
for base, words, params, target in edge_bases:
    images = set()
    unordered = set()
    for rho in PERMS3:
        img = tuple(comp(rho, w) for w in words)
        images.add(img)
        unordered.add(frozenset(img))
        got = sym_eval(relabel_mats(base, rho), alpha, PERMS3, 2)
        expected = (params[0] * alpha[img[0]] + params[1] * alpha[img[1]]) * target
        assert_sym_zero(got - expected, ("cycle edge", rho, img))
    assert len(images) == 6
    edge_sets.append(unordered)
expected_edges = {frozenset((cycle[i], cycle[(i + 1) % 6])) for i in range(6)}
assert len(edge_sets[0]) == len(edge_sets[1]) == 3
assert edge_sets[0].isdisjoint(edge_sets[1])
assert edge_sets[0] | edge_sets[1] == expected_edges
print("cycle edges: both templates and all 6 edges OK")

triple_bases = [
    ((E00, E01, pp * E00 + qq * E11),
     (ID3, (0, 2, 1), (2, 0, 1)), E01),
    ((pp * E00 + qq * E11, E00, E10),
     ((0, 2, 1), (2, 0, 1), (2, 1, 0)), E10),
]
triple_images = set()
for base, words, target in triple_bases:
    for rho in PERMS3:
        img = tuple(comp(rho, w) for w in words)
        triple_images.add(img)
        got = sym_eval(relabel_mats(base, rho), alpha, PERMS3, 2)
        scalar = qq * alpha[img[0]] + pp * (alpha[img[1]] + alpha[img[2]])
        assert_sym_zero(got - scalar * target, ("distance two", rho, img))
expected_triples = set()
for i in range(6):
    tri = (cycle[i], cycle[(i + 1) % 6], cycle[(i + 2) % 6])
    expected_triples.add(tri)
    expected_triples.add(tuple(reversed(tri)))
assert triple_images == expected_triples
assert len(triple_images) == 12
print("distance-two templates: all 12 oriented triples OK")

# Opposite-pair computation in the generic case q != 0.
pa, qa, ra, sa = sp.symbols("pa qa ra sa")
rev3 = (2, 1, 0)
def pair3(a, b):
    return {p: (a if p == ID3 else b if p == rev3 else 0) for p in PERMS3}
opp_mats = (sp.diag(1, -pa / qa), E01, I2)
assert_sym_zero(sym_eval(opp_mats, pair3(pa, qa), PERMS3, 2), "opposite f")
opp_g = sym_eval(opp_mats, pair3(ra, sa), PERMS3, 2)
assert_sym_zero(opp_g - ((ra * qa - sa * pa) / qa) * E01, "opposite g")
# The two one-sided cases use (E22,E12,E11) and (E11,E12,E22) in 1-based notation.
assert_sym_zero(sym_eval((E11, E01, E00), pair3(pa, 0), PERMS3, 2), "opposite one-sided f")
one_sided_g = sym_eval((E11, E01, E00), pair3(ra, sa), PERMS3, 2)
assert_sym_zero(one_sided_g - sa * E01, "opposite one-sided g")
print("opposite-pair witnesses: generic and one-sided cases OK")

print("\n== B. M2, degrees 2 and 4; PI_{2,4}=F s4 over every field ==")
aa, bb, cc, dd = sp.symbols("aa bb cc dd")
D2 = sp.diag(aa, -bb)
# Degree two has its own two-word coefficient space.
p2 = list(itertools.permutations(range(2)))
f2coeff = {p: (aa if p == (0, 1) else bb) for p in p2}
g2coeff = {p: (cc if p == (0, 1) else dd) for p in p2}
assert_sym_zero(sym_eval((E01, D2), f2coeff, p2, 2), "degree two f")
g2val = sym_eval((E01, D2), g2coeff, p2, 2)
assert_sym_zero(g2val - (aa * dd - bb * cc) * E01, "degree two g")
print("degree-two separating evaluation OK")

# Generic traceless 2x2 matrices, over Z[a,b,c,d,e,f].
a, b, c, d, e, f = sp.symbols("a b c d e f")
U = sp.Matrix([[a, b], [c, -a]])
V = sp.Matrix([[d, e], [f, -d]])
traceless_identity = U * V + V * U - sp.trace(U * V) * I2
assert_sym_zero(traceless_identity, "traceless UV+VU identity")
print("generic traceless identity UV+VU=tr(UV)I OK")

f4 = {(0, 1, 2, 3): 1, (0, 1, 3, 2): -1,
      (1, 0, 2, 3): -1, (1, 0, 3, 2): 1}
g4 = {(2, 3, 0, 1): 1, (2, 3, 1, 0): -1,
      (3, 2, 0, 1): -1, (3, 2, 1, 0): 1}
s4 = {p: sign4(p) for p in PERMS4}
witness2 = (unit_int(2, 0, 0), unit_int(2, 0, 1),
            unit_int(2, 1, 1), tuple(-x for x in unit_int(2, 1, 0)))
assert coeff_eval_int(witness2, f4, PERMS4, 2) == tuple(-x for x in unit_int(2, 0, 0))
assert coeff_eval_int(witness2, g4, PERMS4, 2) == tuple(-x for x in unit_int(2, 1, 1))
assert coeff_eval_int(witness2, s4, PERMS4, 2) == (0, 0, 0, 0)
print("degree-four witness: f4=-E00, g4=-E11, s4=0 OK")

# Rebuild every matrix-unit evaluation row for the 24 word coefficients.
units2 = [unit_int(2, i, j) for i in range(2) for j in range(2)]
rows = []
for inds in itertools.product(range(4), repeat=4):
    vals = word_values_int([units2[i] for i in inds], PERMS4, 2)
    for entry in range(4):
        row = [val[entry] for val in vals]
        if any(row):
            rows.append(row)

# Exact rational row elimination selects 23 independent rows and columns.
basis = []
selected = []
for idx, row in enumerate(rows):
    vec = [Fraction(x) for x in row]
    for pc, old in basis:
        if vec[pc]:
            factor = vec[pc] / old[pc]
            vec = [vec[j] - factor * old[j] for j in range(24)]
    pc = next((j for j, x in enumerate(vec) if x), None)
    if pc is not None:
        basis.append((pc, vec))
        selected.append(idx)
        if len(selected) == 23:
            break
assert len(selected) == 23
pivcols = sorted(pc for pc, _ in basis)
minor = [[rows[i][j] for j in pivcols] for i in selected]
det = int(sp.Matrix(minor).det())
assert abs(det) == 1, det
s4vec = [sign4(p) for p in PERMS4]
assert all(sum(row[j] * s4vec[j] for j in range(24)) == 0 for row in rows)
print(f"PI_{{2,4}}: {len(rows)} nonzero rows, rank 23, unit minor det={det}; s4 kernel OK")

print("\n== C. Exact F2 finite certificates (supporting, not all-field proofs) ==")
def bits2(x):
    return tuple((x >> i) & 1 for i in range(4))


def mul2_encoded(x, y):
    X, Y = bits2(x), bits2(y)
    out = ((X[0] & Y[0]) ^ (X[1] & Y[2]),
           (X[0] & Y[1]) ^ (X[1] & Y[3]),
           (X[2] & Y[0]) ^ (X[3] & Y[2]),
           (X[2] & Y[1]) ^ (X[3] & Y[3]))
    return sum(out[i] << i for i in range(4))


mul2 = [[mul2_encoded(x, y) for y in range(16)] for x in range(16)]
eval_rows_f2 = []
for trip in itertools.product(range(16), repeat=3):
    words = []
    for perm in PERMS3:
        M = trip[perm[0]]
        M = mul2[M][trip[perm[1]]]
        M = mul2[M][trip[perm[2]]]
        words.append(M)
    row_masks = []
    for entry in range(4):
        mask = 0
        for j, word in enumerate(words):
            if (word >> entry) & 1:
                mask |= 1 << j
        row_masks.append(mask)
    eval_rows_f2.append(tuple(row_masks))
assert len(eval_rows_f2) == 4096


def rank_f2(row_masks):
    basis = {}
    for row in row_masks:
        value = row
        while value:
            pivot = value.bit_length() - 1
            if pivot in basis:
                value ^= basis[pivot]
            else:
                basis[pivot] = value
                break
    return len(basis)


for avec in range(1, 64):
    constraints = []
    for row_masks in eval_rows_f2:
        if all(((row & avec).bit_count() & 1) == 0 for row in row_masks):
            constraints.extend(row_masks)
    assert rank_f2(constraints) == 5, (avec, rank_f2(constraints))
print("F2 degree 3: all 63 nonzero coefficient vectors, all 4096 triples, constraint rank 5 OK")

comm2 = [[mul2[a][b] ^ mul2[b][a] for b in range(16)] for a in range(16)]
zero_quadruples = 0
for a0, b0, c0, d0 in itertools.product(range(16), repeat=4):
    U0, V0 = comm2[a0][b0], comm2[c0][d0]
    fv, gv = mul2[U0][V0], mul2[V0][U0]
    assert (fv == 0) == (gv == 0), (a0, b0, c0, d0, fv, gv)
    zero_quadruples += int(fv == 0)
print(f"F2 degree 4: all 65536 quadruples satisfy Z(f4)=Z(g4); common zero count={zero_quadruples} OK")

print("\n== D. M3, degree 4: isolation, 17 pair templates and graph census ==")
A_strings = {"0132", "0213", "0231", "0312", "0321", "1023", "1032", "1203",
             "1230", "1302", "2013", "2031", "2103", "2310", "3012", "3201", "3210"}
A = {tuple(map(int, s)) for s in A_strings}
M_strings = {"1320", "2130", "2301", "3021", "3102", "3120"}
M = {tuple(map(int, s)) for s in M_strings}
assert len(A) == 17 and len(M) == 6
assert A.isdisjoint(M) and ID4 not in A and A | M | {ID4} == set(PERMS4)

base3 = (unit_int(3, 0, 0), unit_int(3, 0, 1),
         unit_int(3, 1, 1), unit_int(3, 1, 2))
E02 = unit_int(3, 0, 2)
for pi in PERMS4:
    vals = word_values_int(relabel_mats(base3, pi), PERMS4, 3)
    for w, val in zip(PERMS4, vals):
        if w == pi:
            assert val == E02, (pi, w, val)
        else:
            assert not any(val), (pi, w, val)
print("M3 isolating tuple: all 24 words at all 24 relabelled tuples OK")

def parse_vec(text):
    return tuple(int(x) for x in text.split(",")) if text else None

found = set()
with (HERE / "templates.tsv").open(newline="") as handle:
    templates = list(csv.DictReader(handle, delimiter="\t"))
assert len(templates) == 17
for T in templates:
    tau = tuple(int(c) for c in T["tau"])
    ti = PID4[tau]
    pos = int(T["p"])
    C = [parse_vec(T[f"C{q}"]) for q in range(4)]
    assert C[pos] is None
    C[pos] = ident_int(3)
    Q, P, Vsep = parse_vec(T["Q"]), parse_vec(T["P"]), parse_vec(T["V"])
    assert any(Vsep)
    # gcd 1 implies that for every prime p some entry is nonzero modulo p.
    assert math.gcd(*Vsep) == 1, (T["tau"], Vsep)
    vals_q = word_values_int(C, PERMS4, 3, pos, Q)
    vals_p = word_values_int(C, PERMS4, 3, pos, P)
    for w in range(24):
        if w != PID4[ID4]:
            assert not any(vals_q[w]), (T["tau"], "Q", PERMS4[w])
        if w != ti:
            assert not any(vals_p[w]), (T["tau"], "P", PERMS4[w])
    assert vals_q[PID4[ID4]] == Vsep
    assert vals_p[ti] == tuple(-x for x in Vsep)
    found.add(T["tau"])
assert found == A_strings
print("all 17 integer pair templates OK; every separating V has entry gcd 1 (all characteristics)")

assert all(inv(p) in A for p in A)
adj = [0] * 24
for i, s in enumerate(PERMS4):
    for j, t in enumerate(PERMS4):
        if i != j and comp(inv(s), t) in A:
            adj[i] |= 1 << j
assert all(row.bit_count() == 17 for row in adj)
assert all(((adj[i] >> j) & 1) == ((adj[j] >> i) & 1)
           for i in range(24) for j in range(24))
id_index = PID4[ID4]
nonneighbours = {PERMS4[i] for i in range(24)
                 if i != id_index and not ((adj[id_index] >> i) & 1)}
assert nonneighbours == M
print("support graph: inverse-closed A, symmetric 17-regular, six nonneighbours M OK")


def disconnected(mask):
    if mask & (mask - 1) == 0:
        return False
    seed = (mask & -mask).bit_length() - 1
    seen = 1 << seed
    frontier = seen
    while frontier:
        new_frontier = 0
        f = frontier
        while f:
            bit = f & -f
            vertex = bit.bit_length() - 1
            f ^= bit
            new_frontier |= adj[vertex] & mask & ~seen
        if not new_frontier:
            break
        seen |= new_frontier
        frontier = new_frontier
    return seen != mask


disc = set()
for mask in range(1, 1 << 24):
    if disconnected(mask):
        disc.add(mask)
assert len(disc) == 1324, len(disc)
assert max(mask.bit_count() for mask in disc) == 7
# Direct inclusion-maximality among the complete disconnected-support set.
maximal = []
for mask in sorted(disc, key=lambda x: x.bit_count(), reverse=True):
    if not any(mask != old and (mask | old) == old for old in maximal):
        maximal.append(mask)
assert len(maximal) == 48, len(maximal)
assert sorted({mask.bit_count() for mask in maximal}) == [4, 7]

rhos = list(itertools.permutations(range(4)))
def act_mask(mask, rho):
    out = 0
    for i, p in enumerate(PERMS4):
        if (mask >> i) & 1:
            out |= 1 << PID4[comp(rho, p)]
    return out


def canon(mask):
    return min(act_mask(mask, rho) for rho in rhos)


def mask_of_strings(strings):
    return sum(1 << PID4[tuple(map(int, s))] for s in strings)

M1 = ["0123", "0132", "2130", "3120"]
M2 = ["0123", "0321", "1320", "3120"]
M3 = ["0123", "0132", "0231", "1032", "2130", "3021", "3102"]
reps = [mask_of_strings(x) for x in (M1, M2, M3)]
assert len({canon(mask) for mask in reps}) == 3
assert {canon(mask) for mask in maximal} == {canon(mask) for mask in reps}
orbit_sizes = [sum(canon(mask) == canon(rep) for mask in maximal) for rep in reps]
assert orbit_sizes == [12, 12, 24], orbit_sizes
print(f"full 2^24 census: 1324 disconnected, max size 7, 48 maximal; orbit sizes {orbit_sizes} OK")

# Contraction patterns used in the three exceptional-support lemmas.
M1t = [tuple(map(int, s)) for s in M1]
M2t = [tuple(map(int, s)) for s in M2]
M3t = [tuple(map(int, s)) for s in M3]
def delete_std(w, j):
    rem = [x for x in w if x != j]
    order = sorted(rem)
    rank = {value: i for i, value in enumerate(order)}
    return tuple(rank[x] for x in rem)

assert len({delete_std(w, 0) for w in M1t}) == 4
assert len({delete_std(w, 0) for w in M2t}) == 4
d2 = [delete_std(w, 2) for w in M3t]
d0 = [delete_std(w, 0) for w in M3t]
assert d2[0] == d2[1] and len(set(d2)) == 6
assert len(set(d2[2:])) == 5 and d2[0] not in set(d2[2:])
assert d0[1] == d0[3] and len(set(d0)) == 6
single0 = [d0[i] for i in (0, 2, 4, 5, 6)]
assert len(set(single0)) == 5 and d0[1] not in set(single0)
residual = [M3t[0], M3t[1], M3t[3]]
for a0, b0 in itertools.combinations(residual, 2):
    assert comp(inv(a0), b0) in A
print("exceptional-support contractions and residual three-word connectivity OK")
print("D2 standardized deletions:", ["".join(map(str, w)) for w in d2])
print("D0 standardized deletions:", ["".join(map(str, w)) for w in d0])

# The M2 degree-four pair does not lift to M3.
nonlift = (unit_int(3, 0, 0), unit_int(3, 0, 1),
           unit_int(3, 0, 2), unit_int(3, 2, 0))
assert coeff_eval_int(nonlift, f4, PERMS4, 3) == (0,) * 9
assert coeff_eval_int(nonlift, g4, PERMS4, 3) == unit_int(3, 0, 1)
# Direct expansion gives s4(E12,E23,E31,E22)=E11-E33 in 1-based
# notation.  Equation (6.1) of the M2 v3 preprint misprints the second
# matrix unit as E22; its published Python checker expects E11-E33 but
# also mislabels its output as E11-E22.  The corrected value is nonzero
# in every characteristic, so the PI_{3,4}=0 conclusion is unaffected.
s4_witness3 = (unit_int(3, 0, 1), unit_int(3, 1, 2),
               unit_int(3, 2, 0), unit_int(3, 1, 1))
expected_s4 = tuple(x - y for x, y in zip(unit_int(3, 0, 0), unit_int(3, 2, 2)))
assert coeff_eval_int(s4_witness3, s4, PERMS4, 3) == expected_s4
assert any(x % 2 for x in expected_s4) and any(x % 3 for x in expected_s4)
print("M3 non-lifting witness OK; actual s4=E11-E33 (v3 eq.6.1 misprints E11-E22), nonzero in every field")

print("\n== E. M3, degree 5: verified support wall, not the full Nullstellensatz ==")
PERMS5 = list(itertools.permutations(range(5)))
base5 = (unit_int(3, 0, 0), unit_int(3, 0, 1), unit_int(3, 1, 1),
         unit_int(3, 1, 2), unit_int(3, 2, 2))
for pi in PERMS5:
    vals = word_values_int(relabel_mats(base5, pi), PERMS5, 3)
    for w, val in zip(PERMS5, vals):
        if w == pi:
            assert val == E02, (pi, w, val)
        else:
            assert not any(val), (pi, w, val)
print("M3 degree 5: all 120 words at all 120 relabelled isolating tuples OK")
print("Consequence checked: support inclusion and PI_{3,5}=0; two-word supports remain the first unhandled support size")

print("\nALL BD14 INDEPENDENT CHECKS VERIFIED")
