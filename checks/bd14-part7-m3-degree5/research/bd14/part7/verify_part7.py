#!/usr/bin/env python3
"""Exact checker for BD-14 part 7 (all supports |S| >= 56 are rigid).

No floating point, randomness, or finite-field sampling is used.  Finite
claims are certified by exact integer matrix/bitmask arithmetic or exact
rational/integer polynomial computation.
"""
from __future__ import annotations
import csv, itertools, json, math, subprocess
from collections import Counter, defaultdict
from pathlib import Path
import numpy as np
import sympy as sp

HERE = Path(__file__).resolve().parent
ROOT = next(p for p in HERE.parents if (p / 'research/bd14/templates_m3_d5.tsv').is_file())
BUILD = ROOT / '.scratch' / 'bd14-part7-build'
BUILD.mkdir(parents=True, exist_ok=True)

PERMS = list(itertools.permutations(range(5)))
WORDS = [''.join(map(str, p)) for p in PERMS]
WORD_INDEX = {w: i for i, w in enumerate(WORDS)}
N = 120
FULL = (1 << N) - 1


def inverse(p):
    q = [0] * len(p)
    for i, v in enumerate(p):
        q[v] = i
    return tuple(q)


def relative(p, q):
    ip = inverse(p)
    return tuple(ip[v] for v in q)


def eval_word_unit(word, mats):
    """Evaluate a word on a tuple of unit indices 0..8, or 'I' for identity.
    Returns unit index or None for zero."""
    cur = 'I'
    for ch in word:
        x = mats[int(ch)]
        if cur == 'I':
            cur = x
        elif x == 'I':
            pass
        elif cur is None or x is None:
            return None
        else:
            r, c = divmod(cur, 3)
            s, t = divmod(x, 3)
            if c != s:
                return None
            cur = r * 3 + t
    return cur


def eval_word_matrix(word, mats):
    out = np.eye(3, dtype=object)
    for ch in word:
        out = out @ mats[int(ch)]
    return out


def unit_matrix(idx):
    M = np.zeros((3, 3), dtype=object)
    r, c = divmod(idx, 3)
    M[r, c] = 1
    return M


def unit_mats(u):
    return [unit_matrix(x) for x in u]


def compile_and_run(source, name, args):
    exe = BUILD / name
    subprocess.run(['g++', '-O3', '-std=c++17', str(HERE / source), '-o', str(exe)], check=True)
    proc = subprocess.run([str(exe)] + args, check=True, text=True, capture_output=True)
    return proc.stdout


print('=== BD-14 PART 7: EXACT CHECKER FOR |S| >= 56 ===')

# ---------------------------------------------------------------------------
# 1. Rebuild D42, D46 and G46 from the determinant-+-1 strong pair templates.
# ---------------------------------------------------------------------------
def primitive_scalar_multiple(M, V):
    if all(v == 0 for row in M for v in row):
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


def matmul_int(A, B):
    return [[sum(A[i][k] * B[k][j] for k in range(3)) for j in range(3)] for i in range(3)]


def eval_word_int(word, mats):
    out = [[1, 0, 0], [0, 1, 0], [0, 0, 1]]
    for ch in word:
        out = matmul_int(out, mats[int(ch)])
    return out


with (ROOT / 'research/bd14/templates_m3_d5.tsv').open() as fh:
    rows = list(csv.DictReader(fh, delimiter='\t'))
assert len(rows) == 38
D42 = {tuple(map(int, r['delta'])) for r in rows}
D42 |= {inverse(d) for d in list(D42)}
assert len(D42) == 42
D46 = set(D42)
new_records = json.loads((ROOT / 'research/bd14/part6/data/new_templates.json').read_text())
assert len(new_records) == 4
for r in new_records:
    TX, TY = r['TX'], r['TY']
    flex = r['flexible']
    a, b = r['word0'], r['word1']
    delta = tuple(map(int, r['delta']))
    assert [k for k in range(5) if TX[k] != TY[k]] == [flex]
    assert relative(tuple(map(int, a)), tuple(map(int, b))) == delta
    ex = {w: eval_word_int(w, TX) for w in WORDS}
    ey = {w: eval_word_int(w, TY) for w in WORDS}
    nz = [M for M in list(ex.values()) + list(ey.values()) if any(v for row in M for v in row)]
    first = nz[0]
    g = 0
    for row in first:
        for val in row:
            g = math.gcd(g, abs(val))
    V = [[val // g for val in row] for row in first]
    assert any(val for row in V for val in row)
    assert math.gcd(*[abs(val) for row in V for val in row]) == 1
    cXa, cXb, cYa, cYb = 0, 0, 0, 0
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
    det = cXa * cYb - cYa * cXb
    assert abs(det) == 1 and det == r['det']
    assert delta not in D42 and inverse(delta) not in D42
    D46.add(delta); D46.add(inverse(delta))
assert len(D46) == 46

A46 = [[0] * N for _ in range(N)]
for i, p in enumerate(PERMS):
    for j, q in enumerate(PERMS):
        if i != j and relative(p, q) in D46:
            A46[i][j] = 1
assert all(sum(row) == 46 for row in A46)
assert all(A46[i][j] == A46[j][i] for i in range(N) for j in range(N))
adj_path = BUILD / 'adjacency46.txt'
adj_path.write_text('\n'.join(' '.join(map(str, row)) for row in A46) + '\n')
print('G46 rebuilt from 38 old + 4 new determinant-+-1 templates: symmetric 46-regular')

# Exact characteristic polynomial and root-square bound.
x = sp.symbols('x')
p46 = sp.Matrix(A46).charpoly(x).as_expr()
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
    assert all(bool(sp.simplify(r * r < 405)) for r in rts)
print('chi_G46 exact; all nontrivial roots satisfy r^2 < 405')

# ---------------------------------------------------------------------------
# 2. Boundary bounds: part-6 e1..e9 plus new 9/10-level census.
# ---------------------------------------------------------------------------
out5 = compile_and_run('boundary5.cpp', 'boundary5', [str(adj_path)])
lines5 = {int(line.split()[1]): int(line.split()[7])
          for line in out5.strip().splitlines() if line.startswith('depth ')}
assert lines5 == {1: 46, 2: 56, 3: 63, 4: 64, 5: 71}

outlow = compile_and_run('low_boundary.cpp', 'low_boundary', [str(adj_path)])
assert 'mu6=74 mu7=78 mu8=80 mu9=82 VERIFIED' in outlow

outlev = compile_and_run('boundary_levels.cpp', 'boundary_levels', [str(adj_path)])
assert 'connected6_containing0 84753910 min6 74' in outlev
assert 'S6_le86 19294 S7_le85 7021 S8_le84 1580 S9_le83 108 S10_le82 10' in outlev
assert 'S9_boundary82 90 boundary83 18 S10_boundary82 10' in outlev
assert 'max_sstar_boundary82_9sets 0 max_sstar_boundary82_10sets 0 max_reachable_after_delta0_10sets 0' in outlev
assert 'BOUNDARY LEVELS 9 (e9=82) AND 10 (e10=82) CERTIFIED' in outlev
print('boundary minima e1..e10 and S*=0 singleton-boundary census verified')

outconn = compile_and_run('connectivity23.cpp', 'connectivity23', [str(adj_path)])
assert 'VERTEX CONNECTIVITY >= 23' in outconn
print('Q (73-vertex common non-neighbour graph) vertex connectivity >= 23 verified')

# ---------------------------------------------------------------------------
# 3. Cores, singleton closure, and dual-anchor audit.
# ---------------------------------------------------------------------------
def deletion_signature(p, j):
    return tuple(v for v in p if v != j)


sigtab = [[0] * N for _ in range(5)]
for j in range(5):
    sigs = sorted({deletion_signature(PERMS[i], j) for i in range(N)})
    mp = {s: k for k, s in enumerate(sigs)}
    for i in range(N):
        sigtab[j][i] = mp[deletion_signature(PERMS[i], j)]


def partners_closure(verts):
    cur = set(verts)
    rounds = []
    while True:
        counts = [defaultdict(int) for _ in range(5)]
        for v in cur:
            for j in range(5):
                counts[j][sigtab[j][v]] += 1
        rem = [v for v in sorted(cur)
               if any(counts[j][sigtab[j][v]] == 1 for j in range(5))]
        if not rem:
            break
        rounds.append(rem)
        cur -= set(rem)
    return cur, rounds


cores = {}
for v in range(N):
    Q = {j for j in range(N) if j != v and A46[v][j] == 0}
    assert len(Q) == 73
    core, rounds = partners_closure(Q)
    assert len(core) == 58 and [len(r) for r in rounds] == [13, 2]
    cores[v] = core
    assert all(sum(1 for w in core if sigtab[j][w] == sigtab[j][u]) >= 2
               for u in core for j in range(5))
supports59 = {tuple(sorted((v,) + tuple(cores[v]))) for v in range(N)}
assert len(supports59) == 120


def act_word(g, idx):
    p = PERMS[idx]
    return WORD_INDEX[''.join(str(g[x]) for x in p)]


core0 = sorted(cores[0])
for v in range(N):
    g = PERMS[v]
    assert act_word(g, 0) == v
    assert set(cores[v]) == {act_word(g, w) for w in core0}
print('120 cores rebuilt: rounds 13+2, size 58, partner-closed, left S5 translates')

# Global sibling lemma.
sib_checks = 0
for j in range(5):
    for i in range(N):
        for k in range(i + 1, N):
            if deletion_signature(PERMS[i], j) == deletion_signature(PERMS[k], j):
                sib_checks += 1
                assert A46[i][k] == 1
assert sib_checks == 1200

# Dual-anchor audit.
rows_contract = []
for j in range(5):
    sigs = sorted({deletion_signature(PERMS[i], j) for i in range(N)})
    for s in sigs:
        rows_contract.append([1 if deletion_signature(PERMS[i], j) == s else 0 for i in range(N)])
Mcontr = sp.Matrix(rows_contract)
MT = Mcontr[:, core0]
assert MT.rank() == 46 and 58 - 46 == 12
dual_data = json.loads((ROOT / 'research/bd14/part6/data/dual_anchors.json').read_text())
anchors = dual_data['anchors']
# use D42 adjacency explicitly for old 77-set
A42 = [[0] * N for _ in range(N)]
for i, p in enumerate(PERMS):
    for j, q in enumerate(PERMS):
        if i != j and relative(p, q) in D42:
            A42[i][j] = 1
C77 = [j for j in range(1, N) if A42[0][j] == 0]
assert len(C77) == 77 and len(anchors) == 15
for z in anchors:
    y = dual_data['dual_vectors'][str(z)]
    assert len(y) == 120 and all(isinstance(v, int) for v in y)
    for i in C77:
        assert sum(y[r] * rows_contract[r][i] for r in range(120)) == (1 if i == z else 0)
assert sum(1 for a in anchors if a in cores[0]) == 0
assert sum(1 for a in anchors if a in set(j for j in range(N) if j != 0 and A46[0][j] == 0)) == 13
print('contraction rank on base core = 46 (nullity 12); 15 dual anchors verified, none in any core')

# ---------------------------------------------------------------------------
# 4. Explicit bridge records and their exact matrix-unit verification.
# ---------------------------------------------------------------------------
bridges = json.loads((HERE / 'data' / 'bridges.json').read_text())


def verify_line_bridge(u, v, j, support_words, Eidx, anchor_word='01234'):
    """Common matrix-line bridge.  Returns the unique coefficient word w
    such that d = +-alpha_w."""
    assert [k for k in range(5) if u[k] != v[k]] == [j]
    assert anchor_word in support_words
    vu = eval_word_unit(anchor_word, list(u))
    vv = eval_word_unit(anchor_word, list(v))
    assert (vu is not None) ^ (vv is not None)
    W0 = 1 if vu is not None else 0
    W1 = 1 if vv is not None else 0
    if vu is not None:
        assert vu == Eidx
    if vv is not None:
        assert vv == Eidx
    d = {}
    for w in support_words:
        if w == anchor_word:
            continue
        eu = eval_word_unit(w, list(u))
        ev = eval_word_unit(w, list(v))
        for val in (eu, ev):
            if val is not None:
                assert val == Eidx
        h0 = 1 if eu is not None else 0
        h1 = 1 if ev is not None else 0
        c = h0 * W1 - h1 * W0
        if c:
            d[w] = c
    assert len(d) == 1 and next(iter(d.values())) in (1, -1), d
    return d


def verify_simple_cross(u, v, j, compA, compB, word_u, word_v, Eidx):
    assert [k for k in range(5) if u[k] != v[k]] == [j]
    assert (word_u in compA and word_v in compB) or (word_u in compB and word_v in compA)
    support = list(compA | compB)
    for w in support:
        eu = eval_word_unit(w, list(u))
        ev = eval_word_unit(w, list(v))
        if w == word_u:
            assert eu == Eidx and ev is None, (w, eu, ev)
        elif w == word_v:
            assert ev == Eidx and eu is None, (w, eu, ev)
        else:
            assert eu is None and ev is None, ('extra nonzero', w, eu, ev)


S0_words = [WORDS[i] for i in [0] + core0]
for key, rec in bridges['core_w3'].items():
    d = verify_line_bridge(rec['u'], rec['v'], rec['j'], S0_words, rec['E'])
    assert WORDS[int(key)] in d
    # transport and direct endpoint check for every vertex v
    for vtx in range(N):
        g = PERMS[vtx]
        ug = [None] * 5; vg = [None] * 5
        for k in range(5):
            ug[g[k]] = rec['u'][k]
            vg[g[k]] = rec['v'][k]
        supp_v = [WORDS[vtx]] + [WORDS[w] for w in cores[vtx]]
        verify_line_bridge(ug, vg, g[rec['j']], supp_v, rec['E'], WORDS[vtx])
print('three core-wide line bridges verified on full supports for all 120 vertices')

rec = bridges['k3_res']
Wdel = {WORD_INDEX['14203'], WORD_INDEX['14302'], WORD_INDEX['24103']}
Tstar = [0] + [w for w in core0 if w not in Wdel]
verify_line_bridge(rec['u'], rec['v'], rec['j'], [WORDS[w] for w in Tstar], rec['E'])
for vtx in range(N):
    g = PERMS[vtx]
    ug = [None] * 5; vg = [None] * 5
    for k in range(5):
        ug[g[k]] = rec['u'][k]; vg[g[k]] = rec['v'][k]
    Tv = [vtx] + [w for w in cores[vtx] if w not in {act_word(g, x) for x in Wdel}]
    verify_line_bridge(ug, vg, g[rec['j']], [WORDS[w] for w in Tv], rec['E'], WORDS[vtx])
print('3-deletion residual bridge verified on T*_v for all 120 vertices')

# Partner-closed deletion census and W3 coverage.
fibres = []
for j in range(5):
    d = defaultdict(list)
    for idx, v in enumerate(core0):
        d[sigtab[j][v]].append(idx)
    for sig, vs in d.items():
        fibres.append(sum(1 << idx for idx in vs))
i_idx = core0.index(WORD_INDEX['14203'])
Widx = {WORD_INDEX['14203'], WORD_INDEX['14302'], WORD_INDEX['24103']}
Widx_pos = {core0.index(w) for w in Widx}
pc_counts = {1: 30, 2: 421, 3: 3653}
uncovered = {}
for k in (1, 2, 3):
    total = 0
    unc = []
    for R in itertools.combinations(range(58), k):
        rm = 0
        for z in R:
            rm |= 1 << z
        if any((fibres[j] & ~rm).bit_count() == 1 for j in range(len(fibres))):
            continue
        total += 1
        # connectivity of core0 \ R in G46
        Tmask = ((1 << 58) - 1) ^ rm
        # bitset BFS on vertex indices
        seed = next(i for i in range(58) if (Tmask >> i) & 1)
        reached = 1 << seed
        frontier = reached
        while frontier:
            nb = 0
            f = frontier
            while f:
                b = f & -f; idx = b.bit_length() - 1; f ^= b
                v = core0[idx]
                nb |= sum((1 << i) for i in range(58) if A46[v][core0[i]])
            nxt = (nb & Tmask) & ~reached
            reached |= nxt; frontier = nxt
        assert reached == Tmask
        if not any(pos not in R for pos in Widx_pos):
            unc.append(R)
    assert total == pc_counts[k], (k, total)
    uncovered[k] = unc
assert len(uncovered[1]) == 0 and len(uncovered[2]) == 0
assert len(uncovered[3]) == 1
R3 = uncovered[3][0]
assert {core0[x] for x in R3} == Widx
print('partner-closed deletions k=1,2,3: 30,421,3653; all bridge-covered except the single W deletion')

# Size-56 c=4 residual bridge and its 30-element orbit.
rec = bridges['s56_c4']
C4 = rec['C']; U4 = rec['U']
verify_simple_cross(rec['u'], rec['v'], rec['j'],
                    {WORDS[x] for x in C4}, {WORDS[x] for x in U4},
                    WORDS[rec['word_u']], WORDS[rec['word_v']], rec['E'])
adjmask = [sum(1 << j for j in range(N) if A46[i][j]) for i in range(N)]

def connected_vertices(vertices):
    S = 0
    for v in vertices:
        S |= 1 << v
    if not S:
        return False
    seed = S & -S
    reached = seed
    frontier = seed
    while frontier:
        nb = 0
        f = frontier
        while f:
            bit = f & -f
            idx = bit.bit_length() - 1
            f ^= bit
            nb |= adjmask[idx]
        nxt = nb & S & ~reached
        reached |= nxt
        frontier = nxt
    return reached == S

# Count connected quads containing 0 with boundary <= 64 (must be exactly 1).
adjmask = [sum(1 << j for j in range(N) if A46[i][j]) for i in range(N)]
quads0 = []
for a in range(1, N):
    for b in range(a + 1, N):
        for c in range(b + 1, N):
            S = (0, a, b, c)
            # connected check via bitset
            inS = sum(1 << x for x in S)
            reached = 1 << 0
            frontier = reached
            while frontier:
                nb = 0; f = frontier
                while f:
                    bit = f & -f; idx = bit.bit_length() - 1; f ^= bit
                    nb |= adjmask[idx]
                nxt = nb & inS & ~reached
                reached |= nxt; frontier = nxt
            if reached != inS:
                continue
            nb = 0
            for x in S:
                nb |= adjmask[x]
            ext = (nb & ~inS & FULL).bit_count()
            if ext <= 64:
                quads0.append((S, ext))
assert quads0 == [((0, 1, 24, 25), 64)]
assert len({tuple(sorted((act_word(g, 0), act_word(g, 1), act_word(g, 24), act_word(g, 25))))
            for g in PERMS}) == 30
assert connected_vertices(U4)
print('unique connected quad orbit (30 supports, boundary 64) bridge verified')

# Size-56 c=2 residual edge bridges (two S5 edge orbits, 120 residual supports).
for name, rec in bridges['s56_c2'].items():
    C = rec['C']; core = rec['core']
    verify_simple_cross(rec['u'], rec['v'], rec['j'],
                        {WORDS[x] for x in C}, {WORDS[x] for x in core},
                        WORDS[rec['word_u']], WORDS[rec['word_v']], rec['E'])
print('two size-56 c=2 residual edge-orbit bridges verified')

# Base core / T* connectivity.
assert connected_vertices(core0)
assert connected_vertices([w for w in core0 if w not in Wdel])

# Connected triples containing 0 with external boundary <= 64.
triples = []
for a in range(1, N):
    for b in range(a + 1, N):
        S = (0, a, b)
        if not connected_vertices(S):
            continue
        inS = sum(1 << x for x in S)
        nb = adjmask[0] | adjmask[a] | adjmask[b]
        ext = (nb & ~inS & FULL).bit_count()
        if ext <= 64:
            triples.append((S, ext))
assert Counter(e for _, e in triples) == Counter({63: 3, 64: 3})
for S, ext in triples:
    assert ext in (63, 64)
    inS = sum(1 << x for x in S)
    nb = 0
    for x in S:
        nb |= adjmask[x]
    U_mask = FULL & ~(nb | inS)
    U = [i for i in range(N) if (U_mask >> i) & 1]
    assert len(U) == 117 - ext
    assert connected_vertices(U)
    J = []
    for j in range(5):
        counts = defaultdict(int)
        for c in S:
            counts[sigtab[j][c]] += 1
        if any(counts[sigtab[j][c]] == 1 for c in S):
            J.append(j)
    cur = set(U)
    while True:
        rem = [v for v in cur if any(
            sum(1 for w in cur if sigtab[j][w] == sigtab[j][v]) == 1 for j in J)]
        if not rem:
            break
        cur -= set(rem)
    core_size = len(cur)
    # s=56 c=3: T size 53; ext=63 omits one vertex of U, ext=64 uses U.
    assert core_size < 53, (S, ext, core_size)
    if ext == 63:
        assert len(U) == 54
        for w in U:
            assert connected_vertices([x for x in U if x != w])
    # s=57 c=3: only ext=63, T=U size 54; singleton exists since core < 54.
    if ext == 63:
        assert core_size < 54
print('connected triples ext<=64: 3 of ext 63 and 3 of ext 64; all size-56/57 c=3 branches closed')

# ---------------------------------------------------------------------------
# 5. Edge cores and size-56/57/58 c=2 singleton-link closure certificates.
# ---------------------------------------------------------------------------
outedge = compile_and_run('edge_cores.cpp', 'edge_cores', [str(adj_path)])
edge_orbits = []
for line in outedge.splitlines():
    if line.startswith('ORBIT '):
        parts = line.split()
        a, b = int(parts[1]), int(parts[2])
        ext = int(parts[parts.index('ext') + 1])
        mult = int(parts[parts.index('mult') + 1])
        U = int(parts[parts.index('U') + 1])
        Jidx = parts.index('J')
        core_idx = parts.index('core')
        J = [int(x) for x in parts[Jidx + 1:core_idx]]
        core_size = int(parts[core_idx + 1])
        kappa_lb = int(parts[parts.index('kappa_lb') + 1])
        edge_orbits.append(dict(a=a, b=b, ext=ext, mult=mult, U=U, J=J,
                                core=core_size, kappa_lb=kappa_lb))
assert 'EDGE_ORBITS 31 EDGES 2760 SIBLING_CHECKS 1200 ELIGIBLE_EXT_LE_64 840' in outedge
assert sum(o['mult'] for o in edge_orbits) == 840
by_ext = Counter()
for o in edge_orbits:
    by_ext[o['ext']] += o['mult']
assert by_ext == Counter({56: 120, 58: 120, 60: 180, 61: 120, 62: 60, 64: 240})
res54 = [o for o in edge_orbits if o['core'] == 54]
assert len(res54) == 2 and {(o['a'], o['b'], o['ext'], o['mult']) for o in res54} == {(0, 2, 56, 60), (0, 6, 56, 60)}
for o in edge_orbits:
    if o['ext'] <= 62:
        assert o['core'] < 56
        assert o['kappa_lb'] > 62 - o['ext']
    if o['ext'] <= 63:
        assert o['core'] < 55
        assert o['kappa_lb'] > 63 - o['ext']
    if o['core'] < 54:
        assert o['kappa_lb'] > 64 - o['ext']
    else:
        assert o['core'] == 54 and o['kappa_lb'] > 64 - o['ext']
# Transport the two residual bridges to all 120 residual edges and verify them.
targets = {}
for o in res54:
    baseC = {o['a'], o['b']}
    for g in PERMS:
        tgt = tuple(sorted((act_word(g, o['a']), act_word(g, o['b']))))
        # only one g per target needed; store first
        targets.setdefault((o['a'], o['b']), {})[tgt] = g
    assert len(targets[(o['a'], o['b'])]) == 60
# Reconstruct target cores via closure for every residual edge and check the transported bridge.
for name, key in [('edge_01324', (0, 2)), ('edge_02134', (0, 6))]:
    rec = bridges['s56_c2'][name]
    for tgt, g in targets[key].items():
        C = set(tgt)
        Q = {j for j in range(N) if j not in C and all(A46[c][j] == 0 for c in C)}
        # closure at J of C
        J = []
        for j in range(5):
            counts = defaultdict(int)
            for c in C:
                counts[sigtab[j][c]] += 1
            if any(counts[sigtab[j][c]] == 1 for c in C):
                J.append(j)
        cur = set(Q)
        while True:
            rem = [v for v in cur if any(
                sum(1 for w in cur if sigtab[j][w] == sigtab[j][v]) == 1 for j in J)]
            if not rem:
                break
            cur -= set(rem)
        assert len(cur) == 54
        ug = [None] * 5; vg = [None] * 5
        for k in range(5):
            ug[g[k]] = rec['u'][k]; vg[g[k]] = rec['v'][k]
        verify_simple_cross(ug, vg, g[rec['j']],
                            {WORDS[x] for x in C}, {WORDS[x] for x in cur},
                            WORDS[act_word(g, rec['word_u'])],
                            WORDS[act_word(g, rec['word_v'])], rec['E'])
print('edge cores/capped connectivity verified for ext<=64; 120 residual edge bridges transported and checked')

# ---------------------------------------------------------------------------
# 6. Size-59 c=2 exhaustive S5-orbit enumeration (compact exact certificate).
# ---------------------------------------------------------------------------
outc2 = compile_and_run('c2_size59.cpp', 'c2_size59', [str(adj_path)])
assert 'SIZE59_C2 orbits 8 eligible_edges 540 direct_reps_supports 13010619 transported_supports 780637200 component_failures 0 linkage_failures 0' in outc2
assert 'ALL SIZE-59 C=2 SUPPORTS CERTIFIED (EXACT S5 TRANSPORT)' in outc2
print('size-59 c=2: 540 eligible edges, 8 orbits, 13,010,619 rep supports, 780,637,200 total, 0 failures')

# ---------------------------------------------------------------------------
# 7. Exact wall table for sizes 17..59 with the sharpened boundary bound.
# ---------------------------------------------------------------------------
MU = {1: 46, 2: 56, 3: 63, 4: 64, 5: 71, 6: 74, 7: 78, 8: 80, 9: 82, 10: 82}
def lower_bound(c):
    if c <= 10:
        return MU[c]
    return 93 - c

def survivors(s):
    out = []
    for c in range(1, s // 2 + 1):
        b = s - c
        if b > 73:
            continue
        if not (46 * 46 * c * b < 405 * (120 - c) * (120 - b)):
            continue
        if lower_bound(c) <= 120 - s:
            out.append(c)
    return out

assert survivors(56) == [1, 2, 3, 4]
assert survivors(57) == [1, 2, 3]
assert survivors(58) == [1, 2]
assert survivors(59) == [1, 2]
for s in range(60, 65):
    assert survivors(s) == [1, 2]
for s in range(65, 75):
    assert survivors(s) == [1]
for s in range(75, 79):
    assert survivors(s) == []
wall_rows = [(s, survivors(s)) for s in range(17, 56)]
print('sharpened survivor branches: s=56 [1,2,3,4]; s=57 [1,2,3]; s=58 [1,2]; s=59 [1,2]')
print('wall sizes 17..55 computed:', len(wall_rows), 'rows; s=55 survivors', survivors(55))

print('BD-14 PART 7: all supports |S| >= 56 are rigid over every field')
print('  s=56: c=1,2,3,4 closed by bridges/closure; s=57,58,59 likewise;')
print('  s>=60: part 6 theorem; s<=9 and C_9,16/E_10,16: parts 1-4.')
print('=== ALL BD-14 PART-7 EXACT CHECKS PASSED ===')
