#!/usr/bin/env python3
"""Exact BD-14 part-9 checker for disconnected supports of sizes 41..44.

All arithmetic is exact integer/rational or exact Boolean SAT.  No floating
point, randomness, network access, or finite-field sampling is used.
Inputs: the accepted determinant-+-1 templates of part 6 and the bridge
records copied/generated in this package.
"""
from __future__ import annotations
import csv, itertools, json, math, subprocess, sys
from collections import Counter, defaultdict, deque
from pathlib import Path
import sympy as sp
from pysat.card import CardEnc, EncType
from pysat.solvers import Solver

HERE = Path(__file__).resolve().parent
ROOT = next(p for p in HERE.parents if (p / 'research/bd14/templates_m3_d5.tsv').is_file())
BUILD = ROOT / '.scratch' / 'bd14-part9-build'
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


def compile_and_run(source, name, args=(), timeout=600):
    exe = BUILD / name
    subprocess.run(['g++', '-O3', '-std=c++17', str(HERE / source), '-o', str(exe)], check=True)
    proc = subprocess.run([str(exe)] + list(args), check=True, text=True, capture_output=True, timeout=timeout)
    return proc.stdout


print('=== BD-14 PART 9: EXACT CHECKS FOR DISCONNECTED SUPPORTS OF SIZES 41..44 ===')

# ---------------------------------------------------------------------------
# 1. Rebuild G46 and its exact spectrum.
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
    flex = r['flexible']; a, b = r['word0'], r['word1']
    delta = tuple(map(int, r['delta']))
    assert [k for k in range(5) if TX[k] != TY[k]] == [flex]
    assert relative(tuple(map(int, a)), tuple(map(int, b))) == delta
    ex = {w: eval_word_int(w, TX) for w in WORDS}
    ey = {w: eval_word_int(w, TY) for w in WORDS}
    nz = [M for M in list(ex.values()) + list(ey.values()) if any(v for row in M for v in row)]
    first = nz[0]; g0 = 0
    for row in first:
        for val in row:
            g0 = math.gcd(g0, abs(val))
    V = [[val // g0 for val in row] for row in first]
    assert math.gcd(*[abs(val) for row in V for val in row]) == 1
    cXa = cXb = cYa = cYb = 0
    for w in WORDS:
        sx = primitive_scalar_multiple(ex[w], V); sy = primitive_scalar_multiple(ey[w], V)
        assert sx is not None and sy is not None
        if w == a: cXa, cYa = sx, sy
        elif w == b: cXb, cYb = sx, sy
        else: assert sx == 0 and sy == 0
    det = cXa * cYb - cYa * cXb
    assert abs(det) == 1 and det == r['det']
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
adj_path.write_text('\n'.join(' '.join('1' if (ADJ[i] >> j) & 1 else '0' for j in range(N)) for i in range(N)) + '\n')
print('G46 rebuilt: symmetric 46-regular on 120 words')
x = sp.symbols('x')
p46 = sp.Matrix([[1 if (ADJ[i] >> j) & 1 else 0 for j in range(N)] for i in range(N)]).charpoly(x).as_expr()
expected46 = (x**9 * (x - 46) * (x - 1)**4 * (x + 1)**6 * (x + 3)**10
              * (x**2 - 21*x + 18)**4 * (x**2 - 5*x - 26)**4
              * (x**2 + 2*x - 9)**5 * (x**2 + 6*x - 9)**5
              * (x**3 - 2*x**2 - 29*x + 12)**5
              * (x**3 + 8*x**2 - 9*x - 114)**5
              * (x**4 + 8*x**3 + 9*x**2 - 28*x - 10)**6)
assert sp.expand(p46 - expected46) == 0
for fac, mult in sp.factor_list(p46, x)[1]:
    if sp.degree(fac, x) == 1 and sp.expand(fac - (x - 46)) == 0:
        assert mult == 1; continue
    rts = sp.real_roots(fac)
    assert len(rts) == sp.degree(fac, x)
    assert all(bool(sp.simplify(r * r < 405)) for r in rts)
print('chi_G46 exact; every nontrivial root r satisfies r^2 < 405')

# ---------------------------------------------------------------------------
# 2. Deletion fibres, left-S5 action, sibling lemma.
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
        b = m & -m; out.append(b.bit_length() - 1); m ^= b
    return out


def mask_of(vs):
    out = 0
    for v in vs: out |= 1 << v
    return out


def transform_mask(m, gi):
    out = 0
    for v in verts(m): out |= 1 << ACT[gi][v]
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


def connected(m):
    if not m: return False
    reached = m & -m; frontier = reached
    while frontier:
        near = 0; f = frontier
        while f:
            b = f & -f; near |= ADJ[b.bit_length() - 1]; f ^= b
        frontier = near & m & ~reached; reached |= frontier
    return reached == m


def external(cm):
    near = 0
    for v in verts(cm): near |= ADJ[v]
    return (near & ~cm & FULL).bit_count()


def closure(core, J):
    cur = core; rounds = []
    while True:
        rem = 0
        for v in verts(cur):
            if any((FIBRE[j][v] & cur).bit_count() == 1 for j in J):
                rem |= 1 << v
        if not rem: return cur, rounds
        rounds.append(rem.bit_count()); cur &= ~rem


def comp_data(C):
    cm = mask_of(C); assert connected(cm)
    ext = external(cm); near = 0
    for v in C: near |= ADJ[v]
    U = FULL & ~(cm | near)
    J = [j for j in range(5) if any((FIBRE[j][v] & cm).bit_count() == 1 for v in C)]
    core, rounds = closure(U, J)
    return ext, U, J, core, rounds


def no_singleton(T, J):
    return not any((FIBRE[j][v] & T).bit_count() == 1 for j in J for v in verts(T))


def linked(C, T, J):
    S = mask_of(C) | T
    return any((FIBRE[j][v] & S).bit_count() == 1 for j in J for v in verts(T))


def canonical_orbit(C):
    images = {tuple(sorted(ACT[gi][v] for v in C)) for gi in range(N)}
    return min(images), images


# ---------------------------------------------------------------------------
# 3. Boundary minima e1..e14 and low-boundary censuses.
# ---------------------------------------------------------------------------
out5 = compile_and_run('boundary5.cpp', 'boundary5', [str(adj_path)])
lines5 = {int(line.split()[1]): int(line.split()[7]) for line in out5.splitlines() if line.startswith('depth ')}
assert lines5 == {1: 46, 2: 56, 3: 63, 4: 64, 5: 71}
outlow = compile_and_run('low_boundary.cpp', 'low_boundary', [str(adj_path)])
assert 'mu6=74 mu7=78 mu8=80 mu9=82 VERIFIED' in outlow
low7_raw = []
for line in outlow.splitlines():
    if line.startswith('LOW7 '):
        t = line.split(); vs = tuple(map(int, t[1:8])); ex = int(t[9]); assert t[8] == 'ext'
        low7_raw.append((vs, ex))
assert len(low7_raw) == 224
assert Counter(ex for _, ex in low7_raw) == Counter({78: 14, 79: 14, 80: 196})
outlev = compile_and_run('boundary_levels.cpp', 'boundary_levels', [str(adj_path)])
assert 'connected6_containing0 84753910 min6 74' in outlev
assert 'S6_le86 19294 S7_le85 7021 S8_le84 1580 S9_le83 108 S10_le82 10' in outlev
assert 'S9_boundary82 90 boundary83 18 S10_boundary82 10' in outlev
assert 'max_sstar_boundary82_9sets 0 max_sstar_boundary82_10sets 0 max_reachable_after_delta0_10sets 0' in outlev

ext_text = {T6: compile_and_run('boundary_extend.cpp', f'boundary_extend_{T6}', [str(adj_path), str(T6)])
            for T6 in (88, 89, 90, 93, 94)}


def parse_levels(text):
    levels = {}; empty = None
    for line in text.splitlines():
        if line.startswith('LEVEL '):
            toks = line.split()
            k = int(toks[1].split('=')[1]); cutoff = int(toks[2].split('=')[1])
            size = int(toks[3].split('=')[1]); mn = int(toks[4].split('=')[1]); mx = int(toks[5].split('=')[1])
            levels[(k, cutoff)] = (size, mn, mx)
        elif line.startswith('EMPTY '):
            toks = line.split(); empty = (int(toks[1].split('=')[1]), int(toks[2].split('=')[1]))
    return levels, empty


LL = {}; EE = {}
for T6, txt in ext_text.items():
    LL[T6], EE[T6] = parse_levels(txt)
assert LL[88][(10, 84)] == (120, 82, 84) and EE[88] == (11, 83)
assert LL[89][(11, 84)] == (22, 84, 84) and EE[89] == (12, 83)
assert LL[90][(12, 84)] == (2, 84, 84) and EE[90] == (13, 83)
assert LL[93][(12, 87)][0] == 266 and EE[93] == (13, 86)
assert LL[94][(13, 87)] == (52, 87, 87) and EE[94] == (14, 86)
print('boundary extension certified: e11=84 e12=84 e13=87 and no 14-set with boundary <=86 (e14>=87)')
print('sharpened lower bound: e_c >= 101-c for every c >= 14')

MU = {1: 46, 2: 56, 3: 63, 4: 64, 5: 71, 6: 74, 7: 78, 8: 80, 9: 82, 10: 82}


def lower_bound(c):
    if c <= 10: return MU[c]
    if c in (11, 12): return 84
    if c == 13: return 87
    return 101 - c


def survivors(s):
    out = []
    for c in range(1, s // 2 + 1):
        b = s - c
        if b > 73: continue
        if not (46 * 46 * c * b < 405 * (120 - c) * (120 - b)): continue
        if lower_bound(c) <= 120 - s: out.append(c)
    return out


expected_surv = {44: [1,2,3,4,5,6], 43: [1,2,3,4,5,6], 42: [1,2,3,4,5,6,7], 41: [1,2,3,4,5,6,7]}
for s, exp in expected_surv.items():
    assert survivors(s) == exp, (s, survivors(s))
assert survivors(40) == [1,2,3,4,5,6,7,8]
print('survivor tables verified: 44,43 -> 1..6; 42,41 -> 1..7; e14 refinement removes c=20 at size 40')

# ---------------------------------------------------------------------------
# 4. Cores and bridge data; matrix-unit bridge verification.
# ---------------------------------------------------------------------------
bridges = json.loads((HERE / 'data' / 'bridges.json').read_text())
line_records = bridges['line_core0']
assert len(line_records) == 27 and len({r['cw'] for r in line_records}) == 27
BRIDGE_WORDS = {r['cw'] for r in line_records}

Q0 = [j for j in range(N) if j != 0 and not ((ADJ[0] >> j) & 1)]
assert len(Q0) == 73
Q0mask = mask_of(Q0)
core_mask, core_rounds = closure(Q0mask, range(5))
assert core_mask.bit_count() == 58 and core_rounds == [13, 2]
core0 = verts(core_mask)
base_support = ['01234'] + [WORDS[i] for i in core0]
assert len(base_support) == 59
cores = {}
for v in range(N):
    Qv = mask_of([j for j in range(N) if j != v and not ((ADJ[v] >> j) & 1)])
    cv, rd = closure(Qv, range(5))
    assert cv.bit_count() == 58 and rd == [13, 2]
    cores[v] = cv
assert len(set(cores.values())) == 120
B27_closure, B27_rounds = closure(core_mask & ~mask_of(sorted(BRIDGE_WORDS)), range(5))
assert B27_closure == 0 and B27_rounds == [15, 9, 5, 2]
print('120 partner-closed cores C_v rebuilt; 27 bridge words close C_0 to empty (15+9+5+2)')


def verify_line(rec, support_words):
    u, v, j, Eidx = rec['u'], rec['v'], rec['j'], rec['E']
    assert [k for k in range(5) if u[k] != v[k]] == [j]
    mu = [unit_matrix(x) for x in u]; mv = [unit_matrix(x) for x in v]; E = unit_matrix(Eidx)
    anchor = '01234'
    vu = eval_word_int(anchor, mu); vv = eval_word_int(anchor, mv)
    W0 = mat_scalar(vu, E); W1 = mat_scalar(vv, E)
    assert W0 in (0, 1) and W1 in (0, 1) and (W0 or W1)
    d = {}
    for w in support_words:
        if w == anchor: continue
        hu = mat_scalar(eval_word_int(w, mu), E); hv = mat_scalar(eval_word_int(w, mv), E)
        assert hu in (0, 1) and hv in (0, 1)
        c = hu * W1 - hv * W0
        if c: d[w] = c
    assert len(d) == 1 and next(iter(d.values())) in (1, -1), d
    return d


for rec in line_records:
    d = verify_line(rec, base_support)
    assert d == {WORDS[rec['cw']]: rec['d']}
print('27 common-line bridge records verified exactly on the full 59-word core-0 support')


def eval_word_unit(word, mats):
    cur = 'I'
    for ch in word:
        x = mats[int(ch)]
        if cur == 'I': cur = x
        elif cur is None or x is None: return None
        else:
            r, c = divmod(cur, 3); s, t = divmod(x, 3)
            if c != s: return None
            cur = r * 3 + t
    return cur


def verify_cross(rec, C, T):
    C = set(C); T = set(T)
    assert rec['word_u'] in C and rec['word_v'] in T
    assert [k for k in range(5) if rec['u'][k] != rec['v'][k]] == [rec['j']]
    for w in C | T:
        eu = eval_word_unit(WORDS[w], rec['u']); ev = eval_word_unit(WORDS[w], rec['v'])
        if w == rec['word_u']: assert eu == rec['E'] and ev is None, (w, eu, ev)
        elif w == rec['word_v']: assert ev == rec['E'] and eu is None, (w, eu, ev)
        else: assert eu is None and ev is None, ('extra nonzero', w, eu, ev, rec)


def orient_cross_record(rec, cw, tw, C, T):
    for u, v in ((rec['u'], rec['v']), (rec['v'], rec['u'])):
        r = dict(j=rec['j'], E=rec['E'], word_u=cw, word_v=tw, u=u, v=v)
        try:
            verify_cross(r, C, T)
            return r
        except AssertionError:
            pass
    raise AssertionError(('cannot orient record', rec, cw, tw))


# ---------------------------------------------------------------------------
# 5. c=1: isolated component.  SAT component exclusion + 27 line bridges.
# ---------------------------------------------------------------------------
core0_set = set(core0); Q0_set = set(Q0); Ccnt = len(core0); Qcnt = len(Q0)
cpos = {v: i + 1 for i, v in enumerate(core0)}
qpos = {v: Ccnt + j + 1 for j, v in enumerate(Q0)}


def sat_component_bound(s):
    maxm = s - 2; K = 74 - s
    clauses = [[cpos[v] for v in core0]]
    for j in range(5):
        groups = defaultdict(list)
        for v in core0: groups[SIG[j][v]].append(v)
        for v in core0:
            sibs = [u for u in groups[SIG[j][v]] if u != v]
            clauses.append(([-cpos[v]] + [cpos[u] for u in sibs]) if sibs else [-cpos[v]])
    top = Ccnt + Qcnt
    cnf = CardEnc.atmost(lits=[cpos[v] for v in core0], bound=maxm, top_id=top, encoding=EncType.seqcounter)
    clauses += cnf.clauses; top = max(top, cnf.nv)
    for w in Q0:
        zw = qpos[w]
        if w in core0_set:
            clauses.append([-cpos[w], -zw])
            for d in core0:
                if d != w and ((ADJ[w] >> d) & 1): clauses.append([-cpos[d], cpos[w], zw])
        else:
            for d in core0:
                if (ADJ[w] >> d) & 1: clauses.append([-cpos[d], zw])
    cnf2 = CardEnc.atmost(lits=[qpos[w] for w in Q0], bound=K, top_id=top, encoding=EncType.seqcounter)
    clauses += cnf2.clauses
    with Solver(name='cadical153', bootstrap_with=clauses) as sol:
        return sol.solve()


for s in (41, 42, 43, 44):
    assert sat_component_bound(s) is False
assert sat_component_bound(17) is True
print('exact Boolean SAT UNSAT for c=1 proper partner-closed components at sizes 41..44 (control size 17 SAT)')

c1_counts = {s: N * math.comb(73, s - 1) for s in (41, 42, 43, 44)}
# Exact de-duplicated count of supports with at least one G46-isolated word.
# Only pairs of isolated words can occur: the maximum number of common
# non-neighbours of an independent triple is 37, below 41-3=38.
pair_common_hist = Counter()
for a, b in itertools.combinations(range(N), 2):
    if (ADJ[a] >> b) & 1: continue
    common = FULL
    common &= ~(ADJ[a] | (1 << a)); common &= ~(ADJ[b] | (1 << b))
    pair_common_hist[common.bit_count()] += 1
max_triple_common = -1
independent_triples = 0
for a in range(N):
    for b in range(a + 1, N):
        if (ADJ[a] >> b) & 1: continue
        m1 = (~(ADJ[a] | (1 << a)) & ~(ADJ[b] | (1 << b)) & FULL)
        cand = [v for v in verts(m1) if v > b]
        for c in cand:
            common = m1 & ~(ADJ[c] | (1 << c)) & FULL
            independent_triples += 1
            max_triple_common = max(max_triple_common, common.bit_count())
assert independent_triples == 58200 and max_triple_common == 37
assert 41 - 3 > max_triple_common
c1_distinct = {}
for s in (41, 42, 43, 44):
    pair_over = sum(cnt * math.comb(q, s - 2) for q, cnt in pair_common_hist.items() if q >= s - 2)
    c1_distinct[s] = c1_counts[s] - pair_over
print('c=1 component-rooted counts:', c1_counts)
print('c=1 pairwise-isolated overcounts/subtracted distinct counts:', {s: c1_counts[s]-c1_distinct[s] for s in c1_distinct})
print('c=1 distinct isolated-vertex support counts:', c1_distinct)

# ---------------------------------------------------------------------------
# 6. c=2: edge orbits, exact Dinic connectivity, special cut certificates,
#    closure cores and residual simple-cross bridges.
# ---------------------------------------------------------------------------
outedge = compile_and_run('edge_orbits.cpp', 'edge_orbits', [str(adj_path)])
edge_orbits = []
for line in outedge.splitlines():
    if not line.startswith('ORBIT '): continue
    t = line.split()
    a, b = int(t[1]), int(t[2]); ext = int(t[4]); mult = int(t[6]); U = int(t[8])
    ji = t.index('J'); ci = t.index('core'); ki = t.index('kappa')
    J = [int(x) for x in t[ji + 1:ci]]; core_sz = int(t[ci + 1]); kappa = int(t[ki + 1])
    edge_orbits.append(dict(C=(a, b), ext=ext, mult=mult, U=U, J=J, core_sz=core_sz, kappa=kappa))
assert len(edge_orbits) == 31 and sum(o['mult'] for o in edge_orbits) == 2760

# Verify endpoint simple-cross records from part 8 on their full cores.
edge_name_C = {'edge_01324': (0, 2), 'edge_02134': (0, 6), 'edge_0_1': (0, 1),
               'edge_0_24': (0, 24), 'edge_0_8': (0, 8), 'edge_0_14': (0, 14)}
c2_endpoints = {}
for name, C in edge_name_C.items():
    ext, U, J, core, rounds = comp_data(C)
    wordsC = {WORDS[v] for v in C}; wordsT = {WORDS[v] for v in verts(core)}
    recs = bridges['c2_endpoints'][name]
    tws = set()
    for rec in recs:
        orient_cross_record(rec, rec['cw'], rec['tw'], C, verts(core))
        assert rec['cw'] in C and rec['tw'] in verts(core)
        tws.add(rec['tw'])
    c2_endpoints[C] = sorted(tws)
    assert len(tws) == len(recs)
assert {C: len(v) for C, v in c2_endpoints.items()} == {
    (0, 2): 12, (0, 6): 12, (0, 1): 8, (0, 24): 8, (0, 8): 7, (0, 14): 10}
print('c=2 endpoint simple-cross records verified: 12,12,8,8,7,10 endpoints')


class Dinic:
    def __init__(self, n):
        self.n = n; self.g = [[] for _ in range(n)]
    def add_edge(self, u, v, c):
        self.g[u].append([v, c, len(self.g[v])]); self.g[v].append([u, 0, len(self.g[u]) - 1])
    def flow(self, ss, tt, limit):
        out = 0; n = self.n
        while out < limit:
            lev = [-1] * n; lev[ss] = 0; q = deque([ss])
            while q:
                u = q.popleft()
                for v, c, r in self.g[u]:
                    if c > 0 and lev[v] < 0: lev[v] = lev[u] + 1; q.append(v)
            if lev[tt] < 0: break
            it = [0] * n
            def dfs(u, f):
                if u == tt: return f
                while it[u] < len(self.g[u]):
                    e = self.g[u][it[u]]; v, c, r = e
                    if c > 0 and lev[v] == lev[u] + 1:
                        got = dfs(v, min(f, c))
                        if got:
                            e[1] -= got; self.g[v][r][1] += got; return got
                    it[u] += 1
                return 0
            while out < limit:
                got = dfs(ss, limit - out)
                if not got: break
                out += got
        return out


def build_split_flow(U):
    m = len(U); idx = {v: i for i, v in enumerate(U)}; n = 2 * m
    D = Dinic(n)
    for i in range(m): D.add_edge(2 * i, 2 * i + 1, 1)
    for i, u in enumerate(U):
        for j, v in enumerate(U):
            if u != v and ((ADJ[u] >> v) & 1): D.add_edge(2 * i + 1, 2 * j, 1000)
    return D, idx


def sccs_kosaraju(n, adj):
    seen = [False] * n; order = []
    for st in range(n):
        if seen[st]: continue
        stack = [(st, 0)]; seen[st] = True
        while stack:
            u, i = stack[-1]
            if i < len(adj[u]):
                v = adj[u][i]; stack[-1] = (u, i + 1)
                if not seen[v]: seen[v] = True; stack.append((v, 0))
            else:
                order.append(u); stack.pop()
    radj = [[] for _ in range(n)]
    for u in range(n):
        for v in adj[u]: radj[v].append(u)
    comp = [-1] * n; groups = []; c = 0
    for st in reversed(order):
        if comp[st] >= 0: continue
        stack = [st]; comp[st] = c; grp = [st]
        while stack:
            u = stack.pop()
            for v in radj[u]:
                if comp[v] < 0: comp[v] = c; grp.append(v); stack.append(v)
        groups.append(grp); c += 1
    return comp, groups


def all_mincut_sets_after_flow(U, D0, idx, s, t, deficit):
    # copy Dinic graph state and run flow
    D = Dinic(D0.n)
    D.g = [[e[:] for e in row] for row in D0.g]
    ss = 2 * idx[s] + 1; tt = 2 * idx[t]
    fl = D.flow(ss, tt, deficit + 1)
    if fl > deficit:
        return fl, None
    # residual graph
    n = D.n
    adj = [[v for v, c, r in D.g[u] if c > 0] for u in range(n)]
    comp, groups = sccs_kosaraju(n, adj); nc = len(groups)
    dag = [set() for _ in range(nc)]
    for u in range(n):
        for v in adj[u]:
            if comp[u] != comp[v]: dag[comp[u]].add(comp[v])
    cs = comp[ss]; ct = comp[tt]
    reach = {cs}; q = [cs]
    while q:
        x = q.pop()
        for y in dag[x]:
            if y not in reach: reach.add(y); q.append(y)
    rdag = [[] for _ in range(nc)]
    for x in range(nc):
        for y in dag[x]: rdag[y].append(x)
    can = {ct}; q = [ct]
    while q:
        y = q.pop()
        for x in rdag[y]:
            if x not in can: can.add(x); q.append(x)
    free = [x for x in range(nc) if x not in reach and x not in can]
    assert len(free) <= 20
    cuts = set()
    for m in range(1 << len(free)):
        S = set(reach)
        for i, x in enumerate(free):
            if (m >> i) & 1: S.add(x)
        ok = True
        for x in list(S):
            for y in dag[x]:
                if y not in S: ok = False; break
            if not ok: break
        if not ok: continue
        cut = frozenset(U[i] for i in range(len(U)) if comp[2 * i] in S and comp[2 * i + 1] not in S)
        assert len(cut) == fl
        cuts.add(cut)
    return fl, cuts


def certify_special_cuts(C, max_deficit):
    cm = mask_of(C); near = 0
    for v in C: near |= ADJ[v]
    U = verts(FULL & ~(cm | near)); m = len(U)
    deg = {v: sum((ADJ[v] >> w) & 1 for w in U) for v in U}
    valid_neigh = {}
    for x in U:
        Nx = frozenset(w for w in U if w != x and ((ADJ[x] >> w) & 1))
        valid_neigh.setdefault(Nx, []).append(x)
    D0, idx = build_split_flow(U)
    pairs_checked = 0; low_pairs = 0
    for ii in range(m):
        for jj in range(ii + 1, m):
            u, v = U[ii], U[jj]
            if (ADJ[u] >> v) & 1: continue
            pairs_checked += 1
            fl, cuts = all_mincut_sets_after_flow(U, D0, idx, u, v, max_deficit)
            if cuts is None: continue
            low_pairs += 1
            for cut in cuts:
                assert cut in valid_neigh, (C, max_deficit, u, v, fl, sorted(cut))
    # Once every small separator is a singleton neighbourhood, check that
    # removing its centre leaves a graph still connected after the remaining
    # deletions allowed by the deficit budget.
    for x in U:
        dx = deg[x]
        if dx > max_deficit: continue
        Nx = sum(1 << w for w in U if w != x and ((ADJ[x] >> w) & 1))
        rest = mask_of(U) & ~(Nx | (1 << x))
        assert connected(rest), (C, x, 'rest disconnected')
        extra = max_deficit - dx - 1
        if extra > 0:
            rv = verts(rest)
            for R in itertools.combinations(rv, extra):
                assert connected(rest & ~mask_of(R)), (C, x, R)
    print(f'  special cut certificate C={C}: U={m}, deficit={max_deficit}, pairs={pairs_checked}, low-flow pairs={low_pairs}')


# Max deletion numbers at size 41 (B=79); these cover sizes 41..44.
for C, dmax in [((0, 2), 23), ((0, 6), 23), ((0, 1), 21), ((0, 24), 21),
                ((0, 7), 19), ((0, 26), 19)]:
    certify_special_cuts(C, dmax)


def key_res(c, C, R):
    return f'{c}|' + ','.join(map(str, C)) + '|' + ','.join(map(str, sorted(R)))


def lookup_res_bridge(c, C, R, T):
    k = key_res(c, C, R)
    assert k in bridges['residual'], ('missing residual bridge', k)
    rec = bridges['residual'][k]
    verify_cross(rec, C, verts(T))
    return rec


c2_counts = {}; c2_residual = {}
special_c2 = {(0, 2), (0, 6), (0, 1), (0, 24), (0, 7), (0, 26)}
for s in (41, 42, 43, 44):
    B = 120 - s; Tsz = s - 2
    total = 0; explicit_res = 0
    for o in edge_orbits:
        ext = o['ext']
        if ext > B: continue
        C = o['C']; ext2, U, J, core, rounds = comp_data(C)
        assert ext2 == ext and U.bit_count() == o['U'] and core.bit_count() == o['core_sz'] and J == o['J']
        deficit = B - ext
        if C in special_c2 and o['kappa'] <= deficit:
            pass  # exact cut certificate above
        else:
            assert o['kappa'] > deficit, (s, C, o['kappa'], deficit)
        total += o['mult'] * math.comb(U.bit_count(), Tsz)
        if Tsz > core.bit_count(): continue
        d = core.bit_count() - Tsz
        eps = c2_endpoints.get(C)
        if eps is not None and d < len(eps):
            continue
        if eps is not None:
            extra = d - len(eps)
            if extra < 0: continue
            rem = [v for v in verts(core) if v not in eps]
            combos = [tuple(sorted(set(eps) | set(ex))) for ex in itertools.combinations(rem, extra)]
        else:
            combos = list(itertools.combinations(verts(core), d))
        for R in combos:
            T = core & ~mask_of(R)
            if not no_singleton(T, J): continue
            assert connected(T)
            lookup_res_bridge(2, C, R, T)
            explicit_res += o['mult']
    c2_counts[s] = total; c2_residual[s] = explicit_res
    print(f'  size {s} c=2: eligible supports={total}, explicit residual supports={explicit_res}')
print('c=2 branch sizes 41..44 certified (connectivity/cut lemma, closure, endpoint or residual bridges)')

# ---------------------------------------------------------------------------
# 7. c=3,4,5,6,7: exact low-boundary censuses and orbit connectivity.
# ---------------------------------------------------------------------------
def census_c(c, cutoff):
    found = {}; total_connected = 0; hist = Counter()
    for tail in itertools.combinations(range(1, N), c - 1):
        C = (0,) + tail; cm = mask_of(C)
        if not connected(cm): continue
        total_connected += 1; ext = external(cm); hist[ext] += 1
        if ext > cutoff: continue
        canon, orb = canonical_orbit(C)
        if canon not in found: found[canon] = orb
    assert total_connected == (2047 if c == 3 else 83113)
    recs = []
    for C, orb in found.items():
        ext, U, J, core, rounds = comp_data(C)
        assert ext <= cutoff
        recs.append(dict(c=c, C=C, orb=orb, mult=len(orb), ext=ext, U=U, J=J, core=core, rounds=rounds))
    recs.sort(key=lambda r: (r['ext'], r['C']))
    return recs, hist


REC34 = {}
for c in (3, 4):
    recs, hist = census_c(c, 79)
    REC34[c] = recs
    if c == 3:
        assert len(recs) == 204 and sum(r['mult'] for r in recs) == 24240
        assert Counter({e: hist[e] for e in sorted(hist) if e <= 79}) == Counter({
            63: 3, 64: 3, 66: 6, 67: 12, 68: 12, 69: 13, 70: 6, 71: 36, 72: 12,
            73: 42, 74: 57, 75: 92, 76: 54, 77: 60, 78: 114, 79: 84})
    else:
        assert len(recs) == 299 and sum(r['mult'] for r in recs) == 33690
        assert Counter({e: hist[e] for e in sorted(hist) if e <= 79}) == Counter({
            64: 1, 70: 20, 71: 24, 72: 12, 73: 24, 74: 52, 75: 68, 76: 162,
            77: 188, 78: 296, 79: 276})
print('c=3 and c=4 connected censuses through boundary <=79: 204 and 299 orbits')

out56 = compile_and_run('low56_census.cpp', 'low56_census', [str(adj_path)], timeout=600)
subs56 = {5: [], 6: []}
hist_line = {}
for line in out56.splitlines():
    if line.startswith('LOW5 '):
        t = line.split(); assert t[6] == 'ext'; subs56[5].append(tuple(map(int, t[1:6])))
    elif line.startswith('LOW6 '):
        t = line.split(); assert t[7] == 'ext'; subs56[6].append(tuple(map(int, t[1:7])))
    elif line.startswith('HIST5 '): hist_line[5] = line
    elif line.startswith('HIST6 '): hist_line[6] = line
assert hist_line[5] == 'HIST5 total=2910481 71:10 73:10 74:10 75:20 76:95 77:60 78:300'
assert hist_line[6] == 'HIST6 total=84753910 74:6 76:18 77:24 78:93'
assert len(subs56[5]) == 735 and len(subs56[6]) == 249


def orbit_reps(subsets, c):
    seen = set(); recs = []
    for vs in subsets:
        tup = tuple(sorted(vs))
        if tup in seen: continue
        orb = {tuple(sorted(ACT[gi][x] for x in tup)) for gi in range(N)}
        rep = min(orb); seen |= orb
        ext, U, J, core, rounds = comp_data(rep)
        recs.append(dict(c=c, C=rep, orb=orb, mult=len(orb), ext=ext, U=U, J=J, core=core, rounds=rounds))
    recs.sort(key=lambda r: (r['ext'], r['C']))
    return recs


REC56 = {c: orbit_reps(subs56[c], c) for c in (5, 6)}
assert len(REC56[5]) == 147 and all(r['mult'] == 120 for r in REC56[5])
assert len(REC56[6]) == 49 and Counter(r['mult'] for r in REC56[6]) == Counter({120: 36, 60: 10, 20: 3})

# c=7 low-boundary sets (containing word 0) from the low_boundary output.
low7_subsets = [vs for vs, ex in low7_raw if ex <= 79]
assert len(low7_subsets) == 28
REC7 = orbit_reps(low7_subsets, 7)
assert len(REC7) == 4 and all(r['mult'] == 120 for r in REC7)
assert sorted(r['ext'] for r in REC7) == [78, 78, 79, 79]
print('low-boundary censuses loaded: c=5 (147 orbits), c=6 (49 orbits), c=7 ext<=79 (4 orbits)')

# Exact max-flow connectivity for every c=3..7 orbit used at sizes 41..44.
all_orbs = REC34[3] + REC34[4] + REC56[5] + REC56[6] + REC7
reps_path = BUILD / 'connectivity_reps.txt'
with reps_path.open('w') as fh:
    for r in all_orbs:
        fh.write(str(r['c']) + ' ' + ' '.join(map(str, r['C'])) + f' {80 - r["ext"]}\n')
# compile c34_connectivity through compile_and_run helper building the binary
exe_conn = BUILD / 'c34_connectivity'
subprocess.run(['g++', '-O3', '-std=c++17', str(HERE / 'c34_connectivity.cpp'), '-o', str(exe_conn)], check=True)
conn_out = subprocess.run([str(exe_conn), str(adj_path), str(reps_path), '8'], check=True, text=True, capture_output=True, timeout=600).stdout
conn_data = {}; pairs_checked = 0
for line in conn_out.splitlines():
    if line.startswith('FAIL '): raise AssertionError(line)
    if not line.startswith('CONN '): continue
    t = line.split(); c = int(t[4]); ci = t.index('C'); ui = t.index('U')
    C = tuple(map(int, t[ci + 1:ui]))
    cap = int(t[t.index('cap') + 1]); fm = int(t[t.index('flow_min') + 1])
    us = int(t[ui + 1]); np = int(t[t.index('nonadjacent_pairs') + 1])
    conn_data[(c, C)] = (cap, fm, us, np); pairs_checked += np
assert len(conn_data) == len(all_orbs)
assert pairs_checked > 150000
for r in all_orbs:
    cap, fm, us, np = conn_data[(r['c'], r['C'])]
    assert cap == 80 - r['ext'] and fm >= cap and us == r['U'].bit_count()
print(f'exact Dinic vertex-connectivity caps passed for {len(all_orbs)} orbits; nonadjacent pairs={pairs_checked}')

# Verify the 12 parent-quad c=4 endpoint records from part 8.
C4BASE = (0, 1, 24, 25)
base4_rec = next(r for r in REC34[4] if r['C'] == C4BASE)
base4_wordsT = {WORDS[v] for v in verts(base4_rec['core'])}
c4_endpoint_words = set()
for rec in bridges['c4_endpoints']:
    orient_cross_record(rec, rec['cw'], rec['tw'], C4BASE, verts(base4_rec['core']))
    assert rec['cw'] in C4BASE and rec['tw'] in verts(base4_rec['core'])
    c4_endpoint_words.add(rec['tw'])
assert len(c4_endpoint_words) == 12
C4_EPS = sorted(c4_endpoint_words)
print('12 parent-quad c=4 endpoint simple-cross records verified')

# Branch counts and residual bridges for c=3,4,5,6,7.
counts = {}; explicit_residual = {}
for s in (44, 43, 42, 41):
    B = 120 - s
    present = [1, 2, 3, 4, 5, 6] + ([7] if s <= 42 else [])
    for c in present:
        Tsz = s - c
        total = 0; res_support = 0
        if c in (3, 4, 5, 6, 7):
            recs = REC34[c] if c in (3, 4) else (REC56[c] if c in (5, 6) else REC7)
            for r in recs:
                ext = r['ext']
                if ext > B: continue
                C = r['C']; U = r['U']; core = r['core']; J = r['J']; mult = r['mult']
                cap, fm, us, np = conn_data[(c, C)]
                assert cap > B - ext and fm >= B - ext + 1
                total += mult * math.comb(U.bit_count(), Tsz)
                if Tsz > core.bit_count(): continue
                d = core.bit_count() - Tsz
                if c == 4 and C == C4BASE:
                    if d < 12: continue  # endpoint survives
                    extra = d - 12; assert 0 <= extra <= 3
                    rem = [v for v in verts(core) if v not in C4_EPS]
                    combos = [tuple(sorted(set(C4_EPS) | set(ex))) for ex in itertools.combinations(rem, extra)]
                else:
                    assert 0 <= d <= 6
                    combos = list(itertools.combinations(verts(core), d))
                for R in combos:
                    T = core & ~mask_of(R)
                    if not no_singleton(T, J): continue
                    assert connected(T)
                    lookup_res_bridge(c, C, R, T)
                    res_support += mult
        elif c == 1:
            total = c1_counts[s]
        elif c == 2:
            total = c2_counts[s]; res_support = c2_residual[s]
        else:
            raise AssertionError(c)
        counts[(s, c)] = total; explicit_residual[(s, c)] = res_support
        print(f'COUNT s={s} c={c} rooted_supports={total} explicit_residual_bridged={res_support}')
print('all c=3..7 closure/connectivity/bridge assignments verified')

# ---------------------------------------------------------------------------
# 8. Exact branch totals and wall at size 40.
# ---------------------------------------------------------------------------
print('exact component-rooted totals per size:')
for s in (41, 42, 43, 44):
    parts = [(c, counts[(s, c)]) for c in sorted(c for (ss, c) in counts if ss == s)]
    tot = sum(v for _, v in parts)
    print(f'  s={s}: ' + ' '.join(f'c{c}={v}' for c, v in parts) + f' ROOTED_TOTAL={tot}')

# Size-40 frontier: four residual c=2 orbit families have no matrix-unit
# simple-cross bridge; the current exact certificate stops here.
subprocess.run(['g++', '-O3', '-std=c++17', str(HERE / 'search_bridges.cpp'), '-o', str(BUILD / 'search_bridges')], check=True)


def has_no_simple_cross(C, T):
    p = BUILD / 'wall_support.txt'
    p.write_text(' '.join(map(str, list(C) + verts(T))) + '\n')
    pr = subprocess.run([str(BUILD / 'search_bridges'), str(p), str(len(C)), '1'], text=True, capture_output=True)
    return pr.returncode == 1 and 'CROSS ' not in pr.stdout


for C, extras in [((0, 2), (67, 70, 91, 94)), ((0, 6), (82, 88, 92, 94))]:
    ext, U, J, core, rounds = comp_data(C)
    assert ext == 56 and core.bit_count() == 54
    R = tuple(sorted(set(c2_endpoints[C]) | set(extras)))
    assert len(R) == 16
    T = core & ~mask_of(R); assert T.bit_count() == 38 and connected(T) and no_singleton(T, J)
    assert has_no_simple_cross(C, T)
    print(f'  size-40 c=2 obstruction: C={C} core=54 delete={R} T_words={[WORDS[v] for v in verts(T)][:6]}... no simple-cross record')
for C in ((0, 1), (0, 24)):
    ext, U, J, core, rounds = comp_data(C)
    assert ext == 58 and core.bit_count() == 46
    R = tuple(sorted(c2_endpoints[C]))
    assert len(R) == 8
    T = core & ~mask_of(R); assert T.bit_count() == 38 and connected(T) and no_singleton(T, J)
    assert has_no_simple_cross(C, T)
    print(f'  size-40 c=2 obstruction: C={C} core=46 delete={R} no simple-cross record')
print('exact wall: sizes 41..44 are certified over every field; the first uncovered frontier is size 40 (survivors c=1..8 after e14>=87 removes c=20, with the four c=2 residual families above blocking the current simple-cross method)')
print('No claim is made for any support below size 40 or for other size-40 branches.')
print('=== ALL BD-14 PART-9 EXACT CHECKS PASSED (SIZES 41--44) ===')
