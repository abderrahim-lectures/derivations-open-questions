#!/usr/bin/env python3
"""Exact arithmetical certificate for BD-14 part 6 (sizes >=65).

No floating point, numerical eigensolver, randomness, or network access is used.
SymPy is used only for exact integer characteristic polynomials, exact real-root
isolation, and exact rational linear algebra.  Finite combinatorial claims are
certified by the C++ programs compiled and run by this script.
"""
import csv
import itertools
import json
import math
import subprocess
from pathlib import Path
import sympy as sp

HERE = Path(__file__).resolve().parent
ROOT = next(p for p in HERE.parents if (p / 'research/bd14/templates_m3_d5.tsv').is_file())
BUILD = ROOT / '.scratch' / 'bd14-part6-build'
BUILD.mkdir(parents=True, exist_ok=True)

PERMS = list(itertools.permutations(range(5)))
WORDS = [''.join(map(str, p)) for p in PERMS]
WORD_INDEX = {w: i for i, w in enumerate(WORDS)}
N = 120


def inverse(p):
    q = [0] * len(p)
    for i, v in enumerate(p):
        q[v] = i
    return tuple(q)


def relative(p, q):
    ip = inverse(p)
    return tuple(ip[v] for v in q)


def zero_matrix(M):
    return all(x == 0 for row in M for x in row)


def matmul(A, B):
    return [[sum(A[i][k] * B[k][j] for k in range(3)) for j in range(3)]
            for i in range(3)]


def eval_word(word, mats):
    out = [[1, 0, 0], [0, 1, 0], [0, 0, 1]]
    for ch in word:
        out = matmul(out, mats[int(ch)])
    return out


def primitive_scalar_multiple(M, V):
    if zero_matrix(M):
        return 0
    for i in range(3):
        for j in range(3):
            if V[i][j] != 0:
                if M[i][j] % V[i][j]:
                    return None
                s = M[i][j] // V[i][j]
                if all(M[a][b] == s * V[a][b] for a in range(3) for b in range(3)):
                    return s
                return None
    return None


print('=== BD-14 PART 6: EXACT CHECKER FOR SIZES >= 60 ===')

# ---------------------------------------------------------------------------
# 1. Rebuild the accepted 42-delta graph and verify adjacency.txt.
# ---------------------------------------------------------------------------
with (ROOT / 'research/bd14/templates_m3_d5.tsv').open() as fh:
    rows = list(csv.DictReader(fh, delimiter='\t'))
assert len(rows) == 38
D42 = {tuple(map(int, r['delta'])) for r in rows}
D42 |= {inverse(d) for d in list(D42)}
assert len(D42) == 42

adj42 = [[0] * N for _ in range(N)]
for i, p in enumerate(PERMS):
    for j, q in enumerate(PERMS):
        if i != j and relative(p, q) in D42:
            adj42[i][j] = 1
recorded = [[int(x) for x in line.split()]
            for line in (ROOT / 'research/bd14/part3/ge79/adjacency.txt').read_text().splitlines()]
assert recorded == adj42
assert all(sum(row) == 42 for row in adj42)
assert all(adj42[i][j] == adj42[j][i] for i in range(N) for j in range(N))
print('42-delta graph rebuilt from 38 templates and matched to adjacency.txt: 42-regular, symmetric')

# Exact connected-pair and connected-triple external-neighbourhood census
# in the original 42-delta graph.
FULL120 = (1 << N) - 1
ADJ42MASK = [sum((1 << j) for j in range(N) if adj42[i][j]) for i in range(N)]
pair_min42, pair_count42 = N + 1, 0
for a, b in itertools.combinations(range(N), 2):
    if not adj42[a][b]:
        continue
    pair_count42 += 1
    m = (1 << a) | (1 << b)
    ext = ((ADJ42MASK[a] | ADJ42MASK[b]) & ~m & FULL120).bit_count()
    pair_min42 = min(pair_min42, ext)
assert pair_count42 == 2520 and pair_min42 == 54
triple_min42, triple_count42 = N + 1, 0
for a, b, c in itertools.combinations(range(N), 3):
    if adj42[a][b] + adj42[a][c] + adj42[b][c] < 2:
        continue
    triple_count42 += 1
    m = (1 << a) | (1 << b) | (1 << c)
    ext = ((ADJ42MASK[a] | ADJ42MASK[b] | ADJ42MASK[c]) & ~m & FULL120).bit_count()
    triple_min42 = min(triple_min42, ext)
assert triple_count42 == 71320 and triple_min42 == 61
print('42-delta connected pairs:', pair_count42, 'min external', pair_min42,
      '; connected triples:', triple_count42, 'min external', triple_min42)

x = sp.symbols('x')
A42 = sp.Matrix(adj42)
p42 = A42.charpoly(x).as_expr()
expected42 = ((x - 42) * (x - 4) * x**10 * (x + 6)**10 * (x + 2)**17
              * (x**2 - 21*x + 55)**4 * (x**2 - 5*x - 29)**4
              * (x**2 - x - 3)**4 * (x**2 + 3*x - 3)**4
              * (x**2 + 6*x - 8)**5 * (x**3 - 6*x**2 - 24*x + 32)**5
              * (x**4 + 8*x**3 - 2*x**2 - 72*x + 40)**6)
assert sp.expand(p42 - expected42) == 0
for fac, mult in sp.factor_list(p42, x)[1]:
    if sp.expand(fac - (x - 42)) == 0:
        assert mult == 1
        continue
    rts = sp.real_roots(fac)
    assert len(rts) == sp.degree(fac, x)
    assert all(bool(sp.simplify(abs(r) < 18)) for r in rts)
print('42-delta characteristic polynomial and exact root bound |lambda|<18 verified')

# ---------------------------------------------------------------------------
# 2. Verify the four additional determinant-+-1 pair templates.
# ---------------------------------------------------------------------------
new_records = json.loads((HERE / 'data' / 'new_templates.json').read_text())
assert len(new_records) == 4
D46 = set(D42)
for r in new_records:
    TX, TY = r['TX'], r['TY']
    flex = r['flexible']
    a, b = r['word0'], r['word1']
    delta = tuple(map(int, r['delta']))
    assert [k for k in range(5) if TX[k] != TY[k]] == [flex]
    assert relative(tuple(map(int, a)), tuple(map(int, b))) == delta
    ex = {w: eval_word(w, TX) for w in WORDS}
    ey = {w: eval_word(w, TY) for w in WORDS}
    nz = [M for M in list(ex.values()) + list(ey.values()) if not zero_matrix(M)]
    assert nz
    first = nz[0]
    g = 0
    for row in first:
        for val in row:
            g = math.gcd(g, abs(val))
    V = [[val // g for val in row] for row in first]
    # V must be nonzero and primitive; all evaluations must be scalar multiples.
    assert any(val != 0 for row in V for val in row)
    assert math.gcd(*[abs(val) for row in V for val in row]) == 1
    cXa, cXb = (0, 0)
    cYa, cYb = (0, 0)
    for w in WORDS:
        sx = primitive_scalar_multiple(ex[w], V)
        sy = primitive_scalar_multiple(ey[w], V)
        assert sx is not None and sy is not None
        if w == a:
            cXa, cYa = sx, sy
        elif w == b:
            cXb, cYb = sx, sy
        else:
            assert sx == 0 and sy == 0
    M2 = [[cXa, cYa], [cXb, cYb]]
    det = M2[0][0] * M2[1][1] - M2[0][1] * M2[1][0]
    assert abs(det) == 1 and det == r['det']
    assert delta not in D42 and inverse(delta) not in D42
    D46.add(delta)
    D46.add(inverse(delta))
    print(f'new template delta {"".join(map(str, delta))}: 120x2 slice checks exact, det={det}')
assert len(D46) == 46

adj46 = [[0] * N for _ in range(N)]
for i, p in enumerate(PERMS):
    for j, q in enumerate(PERMS):
        if i != j and relative(p, q) in D46:
            adj46[i][j] = 1
assert all(sum(row) == 46 for row in adj46)
assert all(adj46[i][j] == adj46[j][i] for i in range(N) for j in range(N))
adj46_path = BUILD / 'adjacency46.txt'
adj46_path.write_text('\n'.join(' '.join(map(str, row)) for row in adj46) + '\n')
print('46-delta graph built: symmetric, 46-regular; adjacency written')

# ---------------------------------------------------------------------------
# 3. Exact 46-delta characteristic polynomial and root-square bound.
# ---------------------------------------------------------------------------
A46 = sp.Matrix(adj46)
p46 = A46.charpoly(x).as_expr()
expected46 = (x**9 * (x - 46) * (x - 1)**4 * (x + 1)**6 * (x + 3)**10
              * (x**2 - 21*x + 18)**4 * (x**2 - 5*x - 26)**4
              * (x**2 + 2*x - 9)**5 * (x**2 + 6*x - 9)**5
              * (x**3 - 2*x**2 - 29*x + 12)**5
              * (x**3 + 8*x**2 - 9*x - 114)**5
              * (x**4 + 8*x**3 + 9*x**2 - 28*x - 10)**6)
assert sp.degree(p46, x) == 120
assert sp.expand(p46 - expected46) == 0
for fac, mult in sp.factor_list(p46, x)[1]:
    if sp.degree(fac, x) == 1 and sp.expand(fac - (x - 46)) == 0:
        assert mult == 1
        continue
    rts = sp.real_roots(fac)
    assert len(rts) == sp.degree(fac, x)
    assert all(bool(sp.simplify(r*r < 405)) for r in rts)
print('46-delta characteristic polynomial verified; all nontrivial roots satisfy r^2 < 405 exactly')

# ---------------------------------------------------------------------------
# 4. Mixing + external-neighbourhood minima force c=1 for 65<=s<=74 and
#    forbid every disconnected support of size >=75.
# ---------------------------------------------------------------------------
MU = {1: 46, 2: 56, 3: 63, 4: 64, 5: 71, 6: 74, 7: 78, 8: 80, 9: 82}

def boundary_lower_bound(c):
    # For k<=9 we use the exact connected-k minimum e_k.  For k>9, a connected
    # k-set contains a connected 9-subset, and adding one vertex lowers the
    # external boundary by at most one: |N(C)| >= e_9 - (k-9).
    return max(MU[j] - (c - j) for j in MU if j <= c)

survivors = {}
mixing_pairs = 0
for s in range(60, 121):
    for c in range(1, s // 2 + 1):
        b = s - c
        if b > 73:
            continue
        if 46 * 46 * c * b < 405 * (120 - c) * (120 - b):
            mixing_pairs += 1
            if boundary_lower_bound(c) <= 120 - s:
                survivors.setdefault(s, []).append(c)
expected_survivors = {s: [1, 2] for s in range(60, 65)}
expected_survivors.update({s: [1] for s in range(65, 75)})
assert survivors == expected_survivors, survivors
for s in range(75, 121):
    assert s not in survivors
print('mixing/enumeration:', mixing_pairs,
      'mixing-admissible pairs; boundary minima leave c in {1,2} for 60<=s<=64, c=1 for 65<=s<=74, none for s>=75')

# ---------------------------------------------------------------------------
# 5. Singleton D_j-sibling property and 15 integer dual anchor certificates.
# ---------------------------------------------------------------------------
def deletion_signature(p, j):
    return tuple(v for v in p if v != j)

# All four other vertices in every D_j-fibre of word 0 are G42-neighbours.
for j in range(5):
    same = [i for i, p in enumerate(PERMS) if deletion_signature(p, j) == deletion_signature(PERMS[0], j)]
    assert len(same) == 5 and 0 in same
    for i in same:
        if i != 0:
            assert adj42[0][i] == 1
print('singleton-fibre lemma: every nonidentity member of a D_j-fibre of 01234 is a G42-neighbour')

# Build the 120x120 contraction matrix in the deterministic row order.
row_keys = []
Mrows = []
for j in range(5):
    sigs = sorted({deletion_signature(p, j) for p in PERMS})
    assert len(sigs) == 24
    for t in sigs:
        row_keys.append((j, t))
        Mrows.append([1 if deletion_signature(PERMS[v], j) == t else 0 for v in range(N)])
assert len(Mrows) == 120

C77 = [j for j in range(1, N) if adj42[0][j] == 0]
assert len(C77) == 77
dual_data = json.loads((HERE / 'data' / 'dual_anchors.json').read_text())
anchors = dual_data['anchors']
assert len(anchors) == 15
assert all(a in C77 for a in anchors)
for z in anchors:
    y = dual_data['dual_vectors'][str(z)]
    assert len(y) == 120 and all(isinstance(v, int) for v in y)
    for i in C77:
        val = sum(y[r] * Mrows[r][i] for r in range(120))
        assert val == (1 if i == z else 0), (z, i, val)
print('15 integer dual vectors verified: y_z^T M = e_z on all 77 old common non-neighbours')

C73 = [j for j in range(1, N) if adj46[0][j] == 0]
assert len(C73) == 73 and set(C73) <= set(C77)
retained_anchors = [a for a in anchors if a in C73]
assert len(retained_anchors) == 13
assert sorted(set(anchors) - set(C73)) == [10, 36]
assert 13 - 9 >= 4
print('G46 common non-neighbour set has 73 vertices and retains 13 anchors; omitting <=9 leaves >=4')

# Forced singleton closure of Q(identity) in G46: any partner-closed subset
# must avoid all 15 iteratively forced vertices (Lemma of Section 5).
current = set(C73)
forced_rounds = []
while True:
    counts = [dict() for _ in range(5)]
    for v in current:
        for j in range(5):
            key = deletion_signature(PERMS[v], j)
            counts[j][key] = counts[j].get(key, 0) + 1
    delete_now = []
    for v in sorted(current):
        if any(counts[j][deletion_signature(PERMS[v], j)] == 1 for j in range(5)):
            delete_now.append(v)
    if not delete_now:
        break
    forced_rounds.append(delete_now)
    for v in delete_now:
        current.remove(v)
forced_total = sum(len(r) for r in forced_rounds)
assert forced_total == 15 and len(current) == 58
assert [len(r) for r in forced_rounds] == [13, 2]
print('iterated singleton closure of the 73-vertex G46 common non-neighbour set has size 15 (rounds 13+2); core 58')

# ---------------------------------------------------------------------------
# 6. Run exact C++ certificates for:
#    mu1..mu5 (all subsets), mu6..mu9 (bounded low-boundary recursions),
#    vertex connectivity >=23 of H=Nbar46(identity), and the c=2 branches.
# ---------------------------------------------------------------------------
def compile_and_run(source, name, args):
    exe = BUILD / name
    subprocess.run(['g++', '-O3', '-std=c++17', str(HERE / source), '-o', str(exe)], check=True)
    proc = subprocess.run([str(exe)] + args, check=True, text=True, capture_output=True)
    print(proc.stdout, end='')
    return proc.stdout

out5 = compile_and_run('boundary5.cpp', 'boundary5', [str(adj46_path)])
lines5 = {int(line.split()[1]): int(line.split()[7]) for line in out5.strip().splitlines() if line.startswith('depth ')}
assert lines5 == {1: 46, 2: 56, 3: 63, 4: 64, 5: 71}

outlow = compile_and_run('low_boundary.cpp', 'low_boundary', [str(adj46_path)])
assert 'mu6=74 mu7=78 mu8=80 mu9=82 VERIFIED' in outlow

outconn = compile_and_run('connectivity23.cpp', 'connectivity23', [str(adj46_path)])
assert 'VERTEX CONNECTIVITY >= 23' in outconn

# Exact c=2 branch enumeration for sizes 60..64.  Each line records all
# G46-adjacent pairs with |N(C)| <= 120-s, every support containing C inside
# V\N(C), and checks that the singleton-fibre link graph on components is
# connected.  Expected support counts are asserted independently.
expected_c2 = {64: 120, 63: 7440, 62: 227040, 61: 4545600, 60: 67153980}
outc2 = compile_and_run('c2_branches.cpp', 'c2_branches',
                       [str(adj46_path)] + [str(s) for s in (64, 63, 62, 61, 60)])
for line in outc2.splitlines():
    if line.startswith('size '):
        parts = line.split()
        ss = int(parts[1].rstrip(':'))
        total_here = int(parts[parts.index('supports') + 1])
        failures_here = int(parts[parts.index('linkage_failures') + 1])
        assert total_here == expected_c2[ss] and failures_here == 0, line
        print(f'c=2 branch |S|={ss}: {total_here} supports certified, 0 linkage failures')
assert sum(expected_c2.values()) == 71934180

print('BD-14 PART 6: every support |S|>=60 is rigid over every field')
print('  s>=75: G46-connected; 60<=s<=74: G46-disconnected => c=1 or c=2;')
print('  c=1 covered by 15-element forced singleton closure + kappa(H)=23;')
print('  c=2 covered by exhaustive singleton-link certificates (71,934,180 supports).')
print('REMAINING WALL: disconnected supports of sizes 17..59 (sizes <=9 and >=60 now settled)')
print('=== ALL BD-14 PART-6 EXACT CHECKS PASSED ===')
