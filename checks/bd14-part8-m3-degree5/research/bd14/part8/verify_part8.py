#!/usr/bin/env python3
"""Exact BD-14 part-8 checker for sizes 45..55 (all smallest components).

Exact integer/rational arithmetic only.  The only non-stdlib dependencies
are sympy (exact integer charpoly/root isolation) and python-sat (exact
Boolean SAT UNSAT certificates for the isolated-vertex component bound).
No floating point, randomness, network access or finite-field sampling is used.
"""
from __future__ import annotations
import csv, itertools, json, math, subprocess
from collections import Counter, defaultdict
from pathlib import Path
import sympy as sp
from pysat.card import CardEnc, EncType
from pysat.solvers import Solver

HERE = Path(__file__).resolve().parent
ROOT = next(p for p in HERE.parents if (p / 'research/bd14/templates_m3_d5.tsv').is_file())
BUILD = ROOT / '.scratch' / 'bd14-part8-build'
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


def matmul_int(A, B):
    return [[sum(A[i][k] * B[k][j] for k in range(3)) for j in range(3)] for i in range(3)]


def identity3():
    return [[1, 0, 0], [0, 1, 0], [0, 0, 1]]


def unit_matrix(idx):
    M = [[0] * 3 for _ in range(3)]
    r, c = divmod(idx, 3)
    M[r][c] = 1
    return M


def eval_word_int(word, mats):
    out = identity3()
    for ch in word:
        out = matmul_int(out, mats[int(ch)])
    return out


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


def mat_scalar(M, V):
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


def compile_and_run(source, name, args=(), timeout=300):
    exe = BUILD / name
    subprocess.run(['g++', '-O3', '-std=c++17', str(HERE / source), '-o', str(exe)], check=True)
    proc = subprocess.run([str(exe)] + list(args), check=True, text=True, capture_output=True, timeout=timeout)
    return proc.stdout


print('=== BD-14 PART 8: EXACT CHECKS FOR SIZES 45..55 ===')

# ---------------------------------------------------------------------------
# 1. Rebuild G46 from the determinant-+-1 strong-pair templates.
# ---------------------------------------------------------------------------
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
    assert g > 0
    V = [[val // g for val in row] for row in first]
    assert math.gcd(*[abs(val) for row in V for val in row]) == 1
    cXa = cXb = cYa = cYb = 0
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

ADJ = [0] * N
for i, p in enumerate(PERMS):
    for j, q in enumerate(PERMS):
        if i != j and relative(p, q) in D46:
            ADJ[i] |= 1 << j
assert all(a.bit_count() == 46 for a in ADJ)
assert all(((ADJ[i] >> j) & 1) == ((ADJ[j] >> i) & 1) for i in range(N) for j in range(N))
adj_path = BUILD / 'adjacency46.txt'
adj_path.write_text('\n'.join(' '.join('1' if (ADJ[i] >> j) & 1 else '0' for j in range(N))
                             for i in range(N)) + '\n')
print('G46 rebuilt from 38 old + 4 new determinant-+-1 templates: symmetric 46-regular')

x = sp.symbols('x')
p46 = sp.Matrix([[1 if (ADJ[i] >> j) & 1 else 0 for j in range(N)] for i in range(N)]).charpoly(x).as_expr()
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
# 2. Indexed deletion fibres, left-S5 action, sibling lemma.
# ---------------------------------------------------------------------------
SIG = [[0] * N for _ in range(5)]
FIBRE = [[0] * N for _ in range(5)]
for j in range(5):
    sigs = sorted({tuple(v for v in p if v != j) for p in PERMS})
    mp = {s: k for k, s in enumerate(sigs)}
    assert len(sigs) == 24
    for i, p in enumerate(PERMS):
        SIG[j][i] = mp[tuple(v for v in p if v != j)]
    for i in range(N):
        for k in range(N):
            if SIG[j][i] == SIG[j][k]:
                FIBRE[j][i] |= 1 << k
ACT = [[0] * N for _ in range(N)]
for gi, g in enumerate(PERMS):
    for i, p in enumerate(PERMS):
        ACT[gi][i] = WORD_INDEX[''.join(str(g[x]) for x in p)]


def verts(m):
    out = []
    while m:
        b = m & -m
        out.append(b.bit_length() - 1)
        m ^= b
    return out


def mask_of(vs):
    out = 0
    for v in vs:
        out |= 1 << v
    return out


def transform_mask(m, gi):
    out = 0
    for v in verts(m):
        out |= 1 << ACT[gi][v]
    return out


for gi, g in enumerate(PERMS):
    for i in range(N):
        assert transform_mask(ADJ[i], gi) == ADJ[ACT[gi][i]]
        for j in range(5):
            assert transform_mask(FIBRE[j][i], gi) == FIBRE[g[j]][ACT[gi][i]]
sibling_checks = 0
for j in range(5):
    for i in range(N):
        for k in range(i + 1, N):
            if SIG[j][i] == SIG[j][k]:
                sibling_checks += 1
                assert (ADJ[i] >> k) & 1
assert sibling_checks == 1200
print('left-S5 adjacency/fibre transport verified; 1200 deletion-sibling checks passed')


def connected_mask(m):
    if not m:
        return False
    reached = m & -m
    frontier = reached
    while frontier:
        near = 0
        f = frontier
        while f:
            b = f & -f
            i = b.bit_length() - 1
            f ^= b
            near |= ADJ[i]
        frontier = near & m & ~reached
        reached |= frontier
    return reached == m


def external_boundary(cm):
    near = 0
    for v in verts(cm):
        near |= ADJ[v]
    return (near & ~cm & FULL).bit_count()


def closure_mask(core_mask, J):
    cur = core_mask
    rounds = []
    while True:
        remove = 0
        for v in verts(cur):
            if any((FIBRE[j][v] & cur).bit_count() == 1 for j in J):
                remove |= 1 << v
        if not remove:
            return cur, rounds
        rounds.append(remove.bit_count())
        cur &= ~remove


def component_data(C):
    cm = mask_of(C)
    near = 0
    for v in C:
        near |= ADJ[v]
    U_mask = FULL & ~(cm | near)
    U = verts(U_mask)
    J = []
    for j in range(5):
        cnt = Counter(SIG[j][c] for c in C)
        if any(v == 1 for v in cnt.values()):
            J.append(j)
    core_mask, rounds = closure_mask(U_mask, J)
    return U, J, verts(core_mask), rounds


# ---------------------------------------------------------------------------
# 3. Boundary minima e1..e10 (recomputed from part-6/7 tools).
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
print('boundary minima e1..e10 and S*=empty 9/10-set census verified')

# New exact boundary extension: e11=84, e12=84, e13=87.
ext_outputs = {}
for T6 in (88, 89, 90, 93, 94):
    ext_outputs[T6] = compile_and_run('boundary_extend.cpp', 'boundary_extend', [str(adj_path), str(T6)])


def parse_levels(text):
    levels = {}
    empty = None
    for line in text.splitlines():
        if line.startswith('LEVEL '):
            toks = line.split()
            k = int(toks[1].split('=')[1]); cutoff = int(toks[2].split('=')[1])
            size = int(toks[3].split('=')[1]); mn = int(toks[4].split('=')[1]); mx = int(toks[5].split('=')[1])
            levels[(k, cutoff)] = (size, mn, mx)
        elif line.startswith('EMPTY '):
            toks = line.split(); empty = (int(toks[1].split('=')[1]), int(toks[2].split('=')[1]))
    return levels, empty


L = {}
E = {}
for T6, txt in ext_outputs.items():
    L[T6], E[T6] = parse_levels(txt)
assert L[88][(10, 84)] == (120, 82, 84) and E[88] == (11, 83)
assert L[89][(11, 84)] == (22, 84, 84) and E[89] == (12, 83)
assert L[90][(12, 84)] == (2, 84, 84) and E[90] == (13, 83)
assert L[93][(12, 87)][0] == 266 and E[93] == (13, 86)
assert L[94][(13, 87)] == (52, 87, 87)
e11, e12, e13 = 84, 84, 87
print('boundary extension certified: e11=84 e12=84 e13=87 (no 11-set<=83, 12-set<=83, 13-set<=86)')

outconn = compile_and_run('connectivity23.cpp', 'connectivity23', [str(adj_path)])
assert 'VERTEX CONNECTIVITY >= 23' in outconn
print('Q (73-vertex common non-neighbour graph) vertex connectivity >= 23 verified')

# ---------------------------------------------------------------------------
# 4. Cores, fixed-deletion closures, and exact matrix-unit bridges.
# ---------------------------------------------------------------------------
Q0 = [j for j in range(N) if j != 0 and not ((ADJ[0] >> j) & 1)]
assert len(Q0) == 73
Q0mask = mask_of(Q0)
core_mask, core_rounds = closure_mask(Q0mask, range(5))
assert core_mask.bit_count() == 58 and core_rounds == [13, 2]
core0 = verts(core_mask)
base_support = ['01234'] + [WORDS[i] for i in core0]
assert len(base_support) == 59
cores = {}
for v in range(N):
    Qv = mask_of([j for j in range(N) if j != v and not ((ADJ[v] >> j) & 1)])
    cv, rd = closure_mask(Qv, range(5))
    assert cv.bit_count() == 58 and rd == [13, 2]
    cores[v] = cv
assert len({cores[v] for v in range(N)}) == 120
print('120 partner-closed cores C_v rebuilt: rounds 13+2, size 58')

bridges = json.loads((HERE / 'data' / 'bridges.json').read_text())
line_records = bridges['line_core0']
assert len(line_records) == 27
assert len({r['cw'] for r in line_records}) == 27
BRIDGE_WORDS = {r['cw'] for r in line_records}
B27_closure, B27_rounds = closure_mask(core_mask & ~mask_of(sorted(BRIDGE_WORDS)), range(5))
assert B27_closure == 0 and B27_rounds == [15, 9, 5, 2]
F4 = {WORD_INDEX[w] for w in ('14203', '14302', '24103', '30412')}
F4_closure, F4_rounds = closure_mask(core_mask & ~mask_of(sorted(F4)), range(5))
assert F4_closure.bit_count() == 49 and F4_rounds == [2, 2, 1]
assert F4_closure & mask_of(sorted(BRIDGE_WORDS))
print('closure C_v minus 27 bridge words = empty (rounds 15+9+5+2); C_v minus 4-word set has core 49 (2+2+1)')


def verify_line(rec, support_words):
    u, v, j, Eidx = rec['u'], rec['v'], rec['j'], rec['E']
    assert [k for k in range(5) if u[k] != v[k]] == [j]
    mu = [unit_matrix(x) for x in u]
    mv = [unit_matrix(x) for x in v]
    E = unit_matrix(Eidx)
    anchor = '01234'
    assert anchor in support_words
    vu = eval_word_int(anchor, mu)
    vv = eval_word_int(anchor, mv)
    W0 = mat_scalar(vu, E)
    W1 = mat_scalar(vv, E)
    assert W0 in (0, 1) and W1 in (0, 1) and (W0 or W1)
    d = {}
    for w in support_words:
        if w == anchor:
            continue
        hu = mat_scalar(eval_word_int(w, mu), E)
        hv = mat_scalar(eval_word_int(w, mv), E)
        assert hu in (0, 1) and hv in (0, 1), (w, hu, hv)
        c = hu * W1 - hv * W0
        if c:
            d[w] = c
    assert len(d) == 1 and next(iter(d.values())) in (1, -1), d
    return d


for rec in line_records:
    d = verify_line(rec, base_support)
    assert d == {WORDS[rec['cw']]: rec['d']}
print('27 common-line bridge records verified exactly on the full 59-word core-0 support')


def verify_cross(rec, wordsC, wordsT):
    u, v, j, Eidx = rec['u'], rec['v'], rec['j'], rec['E']
    assert [k for k in range(5) if u[k] != v[k]] == [j]
    mu = [unit_matrix(x) for x in u]
    mv = [unit_matrix(x) for x in v]
    E = unit_matrix(Eidx)
    nz_u, nz_v = [], []
    for w in list(wordsC) + list(wordsT):
        eu = eval_word_int(w, mu)
        ev = eval_word_int(w, mv)
        if any(val for row in eu for val in row):
            assert eu == E
            nz_u.append(w)
        if any(val for row in ev for val in row):
            assert ev == E
            nz_v.append(w)
    assert len(nz_u) == 1 and len(nz_v) == 1
    assert (nz_u[0] in wordsC and nz_v[0] in wordsT) or (nz_v[0] in wordsC and nz_u[0] in wordsT)
    return nz_u[0], nz_v[0]


# Reconstruct edge-orbit cores and verify simple-cross records.
edge_bridge_specs = {
    'edge_01324': ([0, 2], 54),
    'edge_02134': ([0, 6], 54),
    'edge_0_1': ([0, 1], 46),
    'edge_0_24': ([0, 24], 46),
    'edge_0_8': ([0, 8], 44),
    'edge_0_14': ([0, 14], 44),
}
endpoint_counts = {}
for name, (C, expected_core_size) in edge_bridge_specs.items():
    U, J, core, rounds = component_data(C)
    assert len(core) == expected_core_size
    wordsC = {WORDS[x] for x in C}
    wordsT = {WORDS[x] for x in core}
    recs = bridges['c2'][name]
    tws = set()
    for rec in recs:
        verify_cross(rec, wordsC, wordsT)
        assert rec['tw'] in core and rec['cw'] in C
        tws.add(rec['tw'])
    endpoint_counts[name] = len(tws)
    assert len(tws) == len(recs)
assert endpoint_counts == {'edge_01324': 12, 'edge_02134': 12, 'edge_0_1': 8,
                           'edge_0_24': 8, 'edge_0_8': 7, 'edge_0_14': 10}
print('c=2 simple-cross bridge endpoint sets verified:', endpoint_counts)

C4 = [0, 1, 24, 25]
U4, J4, core4, _ = component_data(C4)
assert len(U4) == 52 and core4 == U4 and J4 == [2]
c4_recs = bridges['c4']
c4_tws = set()
for rec in c4_recs:
    verify_cross(rec, {WORDS[x] for x in C4}, {WORDS[x] for x in U4})
    assert rec['tw'] in U4 and rec['cw'] in C4
    c4_tws.add(rec['tw'])
assert len(c4_recs) == 12 and len(c4_tws) == 12
print('c=4 simple-cross bridge set verified: 12 distinct T-side endpoints')

# ---------------------------------------------------------------------------
# 5. Isolated-vertex (c=1) branch.
# ---------------------------------------------------------------------------
fib_masks = []
for j in range(5):
    groups = defaultdict(int)
    for idx, v in enumerate(core0):
        groups[SIG[j][v]] |= 1 << idx
    fib_masks.extend(groups.values())
fib_masks = sorted(set(fib_masks))
FULL58 = (1 << 58) - 1
pc4 = 0
pc4_connected = 0
for R in itertools.combinations(range(58), 4):
    rm = 0
    for i in R:
        rm |= 1 << i
    T = FULL58 ^ rm
    ok = True
    for fm in fib_masks:
        if (T & fm).bit_count() == 1:
            ok = False
            break
    if not ok:
        continue
    pc4 += 1
    if connected_mask(mask_of([core0[i] for i in range(58) if (T >> i) & 1])):
        pc4_connected += 1
assert pc4 == 21865 and pc4_connected == 21865
size55_c1_total = 120 * math.comb(73, 54)
size55_c1_residual = 120 * pc4
size55_c1_singleton = size55_c1_total - size55_c1_residual
assert size55_c1_total == 19102374018237417600
assert size55_c1_residual == 2623800
assert size55_c1_singleton == 19102374018234793800
print('size-55 c=1 census: 21,865 partner-closed 4-deletions per vertex, all connected;')
print('  residual=', size55_c1_residual, 'singleton-linked=', size55_c1_singleton)

# Exact SAT certificates: proper partner-closed component bound.
core0_set = set(core0); Q0_set = set(Q0)
Ccnt = len(core0); Qcnt = len(Q0)
cpos = {v: i + 1 for i, v in enumerate(core0)}
qpos = {v: Ccnt + j + 1 for j, v in enumerate(Q0)}


def sat_component_bound(s):
    """SAT instance: exists nonempty partner-closed D subset C0, |D| <= s-2,
    with at most 74-s external G46-neighbours in Q0."""
    maxm = s - 2
    K = 74 - s
    clauses = [[cpos[v] for v in core0]]
    for j in range(5):
        groups = defaultdict(list)
        for v in core0:
            groups[SIG[j][v]].append(v)
        for v in core0:
            sibs = [u for u in groups[SIG[j][v]] if u != v]
            clauses.append(([-cpos[v]] + [cpos[u] for u in sibs]) if sibs else [-cpos[v]])
    top = Ccnt + Qcnt
    cnf = CardEnc.atmost(lits=[cpos[v] for v in core0], bound=maxm, top_id=top, encoding=EncType.seqcounter)
    clauses += cnf.clauses
    top = max(top, cnf.nv)
    for w in Q0:
        zw = qpos[w]
        if w in core0_set:
            clauses.append([-cpos[w], -zw])
            for d in core0:
                if d != w and ((ADJ[w] >> d) & 1):
                    clauses.append([-cpos[d], cpos[w], zw])
        else:
            for d in core0:
                if (ADJ[w] >> d) & 1:
                    clauses.append([-cpos[d], zw])
    cnf2 = CardEnc.atmost(lits=[qpos[w] for w in Q0], bound=K, top_id=top, encoding=EncType.seqcounter)
    clauses += cnf2.clauses
    with Solver(name='cadical153', bootstrap_with=clauses) as sol:
        return sol.solve()


for s in range(45, 56):
    assert sat_component_bound(s) is False
# Encoding sanity control: small size has a valid component, so SAT.
assert sat_component_bound(17) is True
print('exact Boolean SAT UNSAT certificates: no partner-closed proper component of sizes 45..55 with N_Q0 <= 74-s')
print('  (encoding control s=17 is SAT)')
print('c=1 branch sizes 45..55: singleton linkage or 27-line-bridge on two-component remainder')

# ---------------------------------------------------------------------------
# 6. Edge (c=2) orbit table, exact max-flow connectivity, bridge coverage.
# ---------------------------------------------------------------------------
outedge = compile_and_run('edge_orbits.cpp', 'edge_orbits', [str(adj_path)], timeout=300)
edge_orbits = []
for line in outedge.splitlines():
    if not line.startswith('ORBIT '):
        continue
    t = line.split()
    a, b = int(t[1]), int(t[2])
    ext = int(t[4]); mult = int(t[6]); U = int(t[8])
    ji = t.index('J'); ci = t.index('core'); ki = t.index('kappa')
    J = [int(x) for x in t[ji + 1:ci]]
    core_sz = int(t[ci + 1]); kappa = int(t[ki + 1])
    edge_orbits.append(dict(a=a, b=b, ext=ext, mult=mult, U=U, J=J, core=core_sz, kappa=kappa))
assert len(edge_orbits) == 31 and sum(o['mult'] for o in edge_orbits) == 2760
expected_edge_hist = Counter({56: 120, 58: 120, 60: 180, 61: 120, 62: 60, 64: 240,
                              66: 360, 68: 480, 69: 240, 70: 600, 75: 120, 84: 120})
hist_all = Counter()
for o in edge_orbits:
    hist_all[o['ext']] += o['mult']
assert hist_all == expected_edge_hist

bridge_key = {(0, 2): 12, (0, 6): 12, (0, 1): 8, (0, 24): 8, (0, 8): 7, (0, 14): 10}
c2_counts = {}
for s in range(45, 56):
    B = 120 - s
    Tsz = s - 2
    eligible = [o for o in edge_orbits if o['ext'] <= B]
    for o in eligible:
        assert o['kappa'] > B - o['ext'], (s, o)
        if o['core'] < Tsz:
            continue
        key = (o['a'], o['b'])
        assert key in bridge_key
        assert o['core'] - Tsz < bridge_key[key], (s, o, bridge_key[key])
    c2_counts[s] = sum(o['mult'] * math.comb(o['U'], Tsz) for o in eligible)
print('edge orbit table: 31 orbits, 2760 edges; exact Dinic kappa > 74-s for all eligible orbits')
print('c=2 branch sizes 45..55: residual cores 54,46,44 covered by 12,8,7/10 endpoint sets')

# ---------------------------------------------------------------------------
# 7. Low-boundary 5-set and 6-set component branches (c=5,6).
# ---------------------------------------------------------------------------
outlow56 = compile_and_run('low56_census.cpp', 'low56_census', [str(adj_path)], timeout=300)
low5 = []  # (tuple, ext)
low6 = []
hist5_line = hist6_line = None
for line in outlow56.splitlines():
    if line.startswith('LOW5 '):
        t = line.split(); vs = tuple(map(int, t[1:6])); ext = int(t[7]); low5.append((tuple(sorted(vs)), ext))
    elif line.startswith('LOW6 '):
        t = line.split(); vs = tuple(map(int, t[1:7])); ext = int(t[8]); low6.append((tuple(sorted(vs)), ext))
    elif line.startswith('HIST5 '):
        hist5_line = line
    elif line.startswith('HIST6 '):
        hist6_line = line
assert hist5_line == 'HIST5 total=2910481 71:10 73:10 74:10 75:20 76:95 77:60 78:300'
assert hist6_line == 'HIST6 total=84753910 74:6 76:18 77:24 78:93'
assert len(low5) == 50 and len(low6) == 6


def orbit_reps(subsets):
    seen = set(); reps = {}
    for tup in subsets:
        tup = tuple(sorted(tup))
        if tup in seen:
            continue
        orb = {tuple(sorted(ACT[gi][x] for x in tup)) for gi in range(N)}
        rep = min(orb)
        reps[rep] = len(orb)
        seen |= orb
    return reps


class Dinic:
    def __init__(self, n):
        self.n = n; self.g = [[] for _ in range(n)]
    def add_edge(self, s, t, cap):
        self.g[s].append([t, cap, len(self.g[t])])
        self.g[t].append([s, 0, len(self.g[s]) - 1])
    def bfs(self, s, t):
        lev = [-1] * self.n; lev[s] = 0; q = [s]
        for v in q:
            for to, cap, rev in self.g[v]:
                if cap > 0 and lev[to] < 0:
                    lev[to] = lev[v] + 1; q.append(to)
        self.lev = lev
        return lev[t] >= 0
    def dfs(self, v, t, up):
        if v == t:
            return up
        while self.it[v] < len(self.g[v]):
            e = self.g[v][self.it[v]]
            to, cap, rev = e
            if cap > 0 and self.lev[to] == self.lev[v] + 1:
                got = self.dfs(to, t, min(up, cap))
                if got:
                    e[1] -= got; self.g[to][rev][1] += got; return got
            self.it[v] += 1
        return 0
    def flow(self, s, t, limit=1000):
        out = 0
        while out < limit and self.bfs(s, t):
            self.it = [0] * self.n
            while out < limit:
                got = self.dfs(s, t, limit - out)
                if not got:
                    break
                out += got
        return out


def exact_kappa_induced(U):
    m = len(U)
    if m <= 1:
        return m
    for i in range(m):
        if ((sum(1 for j in range(m) if j != i and ((ADJ[U[i]] >> U[j]) & 1)))) == 0 and m > 1:
            pass
    mn = 10**9
    for i in range(m):
        for j in range(i + 1, m):
            if (ADJ[U[i]] >> U[j]) & 1:
                continue
            D = Dinic(2 * m); INF = 1000
            for k in range(m):
                D.add_edge(2 * k, 2 * k + 1, 1)
            for a in range(m):
                for b in range(m):
                    if a != b and ((ADJ[U[a]] >> U[b]) & 1):
                        D.add_edge(2 * a + 1, 2 * b, INF)
            fl = D.flow(2 * i + 1, 2 * j, m)
            mn = min(mn, fl)
    return mn


def analyze_low_orbits(items, k):
    reps = orbit_reps([v for v, e in items])
    out = []
    for rep in sorted(reps):
        ext = external_boundary(mask_of(rep))
        U, J, core, rounds = component_data(rep)
        kap = exact_kappa_induced(U)
        out.append(dict(rep=rep, ext=ext, orb=reps[rep], U=len(U), J=J,
                        core=len(core), kappa=kap))
    return out


orb5 = analyze_low_orbits(low5, 5)
orb6 = analyze_low_orbits(low6, 6)
assert len(orb5) == 10 and all(o['orb'] == 120 for o in orb5)
assert len(orb6) == 2 and all(o['orb'] == 60 for o in orb6)
assert sum(1 for o in orb5 if o['ext'] <= 71) == 2
assert sum(1 for o in orb5 if o['ext'] <= 73) == 4
assert sum(1 for o in orb5 if o['ext'] <= 74) == 6
print('low-boundary orbits: 5-sets <=75 have 10 orbits (2 <=71, 4 <=73, 6 <=74); 6-sets <=74 have 2 orbits')

c5_counts = {}
for s in range(45, 50):
    B = 120 - s; Tsz = s - 5
    elig = [o for o in orb5 if o['ext'] <= B]
    for o in elig:
        assert o['kappa'] > B - o['ext']
        assert o['core'] < Tsz
    c5_counts[s] = sum(o['orb'] * math.comb(o['U'], Tsz) for o in elig)
c6_counts = {}
for s in range(45, 47):
    B = 120 - s; Tsz = s - 6
    elig = [o for o in orb6 if o['ext'] <= B]
    for o in elig:
        assert o['kappa'] > B - o['ext']
        assert o['core'] < Tsz
    c6_counts[s] = sum(o['orb'] * math.comb(o['U'], Tsz) for o in elig)
print('c=5 branch sizes 45..49 and c=6 branch sizes 45..46: all remainders connected and singleton-linked')

# ---------------------------------------------------------------------------
# 8. Sharpened survivor table and exact counts.
# ---------------------------------------------------------------------------
MU = {1: 46, 2: 56, 3: 63, 4: 64, 5: 71, 6: 74, 7: 78, 8: 80, 9: 82, 10: 82}


def lower_bound(c):
    if c <= 10:
        return MU[c]
    if c == 11:
        return 84
    if c == 12:
        return 84
    return 100 - c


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


expected_surv = {
    45: [1, 2, 3, 4, 5, 6], 46: [1, 2, 3, 4, 5, 6], 47: [1, 2, 3, 4, 5],
    48: [1, 2, 3, 4, 5], 49: [1, 2, 3, 4, 5], 50: [1, 2, 3, 4],
    51: [1, 2, 3, 4], 52: [1, 2, 3, 4], 53: [1, 2, 3, 4],
    54: [1, 2, 3, 4], 55: [1, 2, 3, 4],
}
for s, exp in expected_surv.items():
    assert survivors(s) == exp, (s, survivors(s))
print('sharpened survivor table for sizes 45..55 verified; every survivor is c in {1..6}')
print('  exact wall: sizes 17..44 remain; size-44 survivors are', survivors(44))

print('exact counts:')
for s in range(52, 56):
    print(f'  s={s} c=1: {120 * math.comb(73, s - 1)}')
print(f'  s=55 c=1 residual partner-closed: {size55_c1_residual}')
for s in range(45, 56):
    print(f'  s={s} c=2: {c2_counts[s]}')
for s in range(45, 50):
    print(f'  s={s} c=5: {c5_counts[s]}')
for s in range(45, 47):
    print(f'  s={s} c=6: {c6_counts[s]}')

print('BD-14 PART 8: every disconnected support of size 45..55 is rigid over every field')
print('  c=1,2 proved here; c=3,4 by verify_c34.py (sizes 45..55); c=5 (45..49); c=6 (45..46).')
print('=== ALL BD-14 PART-8 EXACT CHECKS PASSED ===')
