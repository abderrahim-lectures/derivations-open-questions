#!/usr/bin/env python3
"""Exact BD-14 part-10 checker for disconnected supports of sizes 38..40.

Every arithmetic step is exact integer/rational, exact algebraic root
isolation, or exact Boolean SAT.  No floating point, randomness, network,
or finite-field sampling is used.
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
BUILD = ROOT / '.scratch' / 'bd14-part10-build'
BUILD.mkdir(parents=True, exist_ok=True)

PERMS = list(itertools.permutations(range(5)))
WORDS = [''.join(map(str, p)) for p in PERMS]
WORD_INDEX = {w: i for i, w in enumerate(WORDS)}
N = 120
FULL = (1 << N) - 1


def inverse(p):
    q = [0] * len(p)
    for i, v in enumerate(p): q[v] = i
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
    for ch in word: out = matmul_int(out, mats[int(ch)])
    return out


def primitive_scalar_multiple(M, V):
    if all(v == 0 for row in M for v in row): return 0
    for i in range(3):
        for j in range(3):
            if V[i][j] != 0:
                if M[i][j] % V[i][j]: return None
                s = M[i][j] // V[i][j]
                if all(M[a][b] == s * V[a][b] for a in range(3) for b in range(3)): return s
                return None
    return None


def mat_scalar(M, V):
    if all(v == 0 for row in M for v in row): return 0
    for i in range(3):
        for j in range(3):
            if V[i][j] != 0:
                if M[i][j] % V[i][j]: return None
                s = M[i][j] // V[i][j]
                if all(M[a][b] == s * V[a][b] for a in range(3) for b in range(3)): return s
                return None
    return None


def build_exe(source, name):
    exe = BUILD / name
    subprocess.run(['g++', '-O3', '-std=c++17', str(HERE / source), '-o', str(exe)], check=True)
    return exe


def compile_and_run(source, name, args=(), timeout=900):
    exe = build_exe(source, name)
    proc = subprocess.run([str(exe)] + list(args), check=True, text=True, capture_output=True, timeout=timeout)
    return proc.stdout


print('=== BD-14 PART 10: EXACT CHECKS FOR DISCONNECTED SUPPORTS OF SIZES 38..40 ===', flush=True)

# ---------------------------------------------------------------------------
# 1. Rebuild G46 and its exact spectrum.
# ---------------------------------------------------------------------------
with (HERE / 'data' / 'templates_m3_d5.tsv').open() as fh:
    rows = list(csv.DictReader(fh, delimiter='\t'))
assert len(rows) == 38
D42 = {tuple(map(int, r['delta'])) for r in rows}
D42 |= {inverse(d) for d in list(D42)}
assert len(D42) == 42
D46 = set(D42)
new_records = json.loads((HERE / 'data' / 'new_templates.json').read_text())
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
        for val in row: g0 = math.gcd(g0, abs(val))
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
        if i != j and relative(p, q) in D46: ADJ[i] |= 1 << j
assert all(a.bit_count() == 46 for a in ADJ)
assert all(((ADJ[i] >> j) & 1) == ((ADJ[j] >> i) & 1) for i in range(N) for j in range(N))
adj_path = BUILD / 'adjacency46.txt'
adj_path.write_text('\n'.join(' '.join('1' if (ADJ[i] >> j) & 1 else '0' for j in range(N)) for i in range(N)) + '\n')
print('G46 rebuilt: symmetric 46-regular on 120 words', flush=True)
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
print('chi_G46 exact; every nontrivial root r satisfies r^2 < 405', flush=True)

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
            if SIG[j][i] == SIG[j][k]: FIBRE[j][i] |= 1 << k
ACT = [[0] * N for _ in range(N)]
for gi, g in enumerate(PERMS):
    for i, p in enumerate(PERMS): ACT[gi][i] = WORD_INDEX[''.join(str(g[x]) for x in p)]


def verts(m):
    out = []
    while m:
        b = m & -m; out.append(b.bit_length() - 1); m ^= b
    return out


def mask_of(vs):
    out = 0
    for v in vs: out |= 1 << v
    return out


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
            if any((FIBRE[j][v] & cur).bit_count() == 1 for j in J): rem |= 1 << v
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


def canonical_orbit(C):
    images = {tuple(sorted(ACT[gi][v] for v in C)) for gi in range(N)}
    return min(images), images


for gi, g in enumerate(PERMS):
    for i in range(N):
        near = 0
        for v in verts(ADJ[i]): near |= 1 << ACT[gi][v]
        assert near == ADJ[ACT[gi][i]]
        for j in range(5):
            fm = 0
            for v in verts(FIBRE[j][i]): fm |= 1 << ACT[gi][v]
            assert fm == FIBRE[g[j]][ACT[gi][i]]
sibling_checks = 0
for j in range(5):
    for i in range(N):
        for k in range(i + 1, N):
            if SIG[j][i] == SIG[j][k]:
                sibling_checks += 1; assert (ADJ[i] >> k) & 1
assert sibling_checks == 1200
print('left-S5 adjacency/fibre transport verified; 1200 deletion-sibling checks passed', flush=True)

# ---------------------------------------------------------------------------
# 3. Boundary minima and exact census inputs.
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
assert len(low7_raw) == 224 and Counter(ex for _, ex in low7_raw) == Counter({78: 14, 79: 14, 80: 196})
outlev = compile_and_run('boundary_levels_print.cpp', 'boundary_levels_print', [str(adj_path)])
assert 'S9_boundary82 90 boundary83 18 S10_boundary82 10' in outlev
assert 'BOUNDARY LEVELS 9 (e9=82) AND 10 (e10=82) CERTIFIED' in outlev
low9_subsets = []; low10_subsets = []
for line in outlev.splitlines():
    if line.startswith('LOW9 '):
        t = line.split(); low9_subsets.append(tuple(map(int, t[1:10]))); assert t[10] == 'ext' and t[11] == '82'
    elif line.startswith('LOW10 '):
        t = line.split(); low10_subsets.append(tuple(map(int, t[1:11]))); assert t[11] == 'ext' and t[12] == '82'
assert len(low9_subsets) == 90 and len(low10_subsets) == 10
out_ext95 = compile_and_run('boundary_extend.cpp', 'boundary_extend_95', [str(adj_path), '95'], timeout=900)
assert 'LEVEL k=13 cutoff=88 size=312 min=87 max=88' in out_ext95
assert 'EMPTY level=14 cutoff=87' in out_ext95
print('boundary minima e1..e10 recomputed; e11=e12=84, e13=87 inherited from part 9; e14>=88 (EMPTY level14 cutoff87), tail 102-c', flush=True)

MU = {1: 46, 2: 56, 3: 63, 4: 64, 5: 71, 6: 74, 7: 78, 8: 80, 9: 82, 10: 82}


def lower_bound(c):
    if c <= 10: return MU[c]
    if c in (11, 12): return 84
    if c == 13: return 87
    return 102 - c


def survivors(s):
    out = []
    for c in range(1, s // 2 + 1):
        b = s - c
        if b > 73: continue
        if not (46 * 46 * c * b < 405 * (120 - c) * (120 - b)): continue
        if lower_bound(c) <= 120 - s: out.append(c)
    return out


assert survivors(40) == [1, 2, 3, 4, 5, 6, 7, 8]
assert survivors(39) == [1, 2, 3, 4, 5, 6, 7, 8]
assert survivors(38) == [1, 2, 3, 4, 5, 6, 7, 8, 9, 10]
print('refined survivor tables: s=40,39 -> c in 1..8; s=38 -> c in 1..10 (c19 eliminated by e14>=88)', flush=True)

# ---------------------------------------------------------------------------
# 4. Core-0 data, line records, c1 SAT, endpoint data.
# ---------------------------------------------------------------------------
bridges = json.loads((HERE / 'data' / 'bridges.json').read_text())
line_records = bridges['line_core0']
assert len(line_records) == 27 and len({r['cw'] for r in line_records}) == 27
BRIDGE_WORDS = {r['cw'] for r in line_records}
Q0 = [j for j in range(N) if j != 0 and not ((ADJ[0] >> j) & 1)]
assert len(Q0) == 73
Q0mask = mask_of(Q0)
core_mask0, core_rounds0 = closure(Q0mask, range(5))
assert core_mask0.bit_count() == 58 and core_rounds0 == [13, 2]
core0 = verts(core_mask0)
base_support = ['01234'] + [WORDS[i] for i in core0]
assert len(base_support) == 59
cores = {}
for v in range(N):
    Qv = mask_of([j for j in range(N) if j != v and not ((ADJ[v] >> j) & 1)])
    cv, rd = closure(Qv, range(5))
    assert cv.bit_count() == 58 and rd == [13, 2]
    cores[v] = cv
assert len(set(cores.values())) == 120
B27_closure, B27_rounds = closure(core_mask0 & ~mask_of(sorted(BRIDGE_WORDS)), range(5))
assert B27_closure == 0 and B27_rounds == [15, 9, 5, 2]
print('120 partner-closed cores C_v rebuilt; 27 bridge words close C_0 to empty (15+9+5+2)', flush=True)


def verify_line(rec, support_words):
    u, v, j, Eidx = rec['u'], rec['v'], rec['j'], rec['E']
    assert [k for k in range(5) if u[k] != v[k]] == [j]
    mu = [unit_matrix(x) for x in u]; mv = [unit_matrix(x) for x in v]; E = unit_matrix(Eidx)
    anchor = '01234'
    W0 = mat_scalar(eval_word_int(anchor, mu), E); W1 = mat_scalar(eval_word_int(anchor, mv), E)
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
print('27 common-line bridge records verified exactly on the full 59-word core-0 support', flush=True)


def eval_word_unit(word, mats):
    cur = None
    for ch in word:
        xx = mats[int(ch)]
        if cur is None: cur = xx
        elif cur is None or xx is None: return None
        else:
            r, c = divmod(cur, 3); s, t = divmod(xx, 3)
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
            verify_cross(r, C, T); return r
        except AssertionError:
            pass
    raise AssertionError(('cannot orient record', rec, cw, tw))


# SAT proper-component exclusion for c=1.
Ccnt = len(core0); Qcnt = len(Q0)
cpos = {v: i + 1 for i, v in enumerate(core0)}
qpos = {v: Ccnt + j + 1 for j, v in enumerate(Q0)}
core0_set = set(core0)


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


for s in (38, 39, 40): assert sat_component_bound(s) is False
assert sat_component_bound(17) is True
print('c=1 exact Boolean SAT UNSAT for proper partner-closed components at s=38,39,40 (control 17 SAT)', flush=True)

c1_rooted = {s: N * math.comb(73, s - 1) for s in (38, 39, 40)}
print('c=1 rooted counts:', c1_rooted, flush=True)

# Endpoint bridge datasets.
c2_endpoint_C_by_name = {'edge_01324': (0, 2), 'edge_02134': (0, 6), 'edge_0_1': (0, 1),
                         'edge_0_24': (0, 24), 'edge_0_8': (0, 8), 'edge_0_14': (0, 14)}
c2_endpoints = {}
for name, C in c2_endpoint_C_by_name.items():
    ext, U, J, core, rounds = comp_data(C)
    recs = bridges['c2_endpoints'][name]
    tws = set()
    for rec in recs:
        orient_cross_record(rec, rec['cw'], rec['tw'], C, verts(core))
        assert rec['cw'] in C and rec['tw'] in verts(core)
        tws.add(rec['tw'])
    assert len(tws) == len(recs)
    c2_endpoints[C] = sorted(tws)
assert {C: len(v) for C, v in c2_endpoints.items()} == {
    (0, 2): 12, (0, 6): 12, (0, 1): 8, (0, 24): 8, (0, 8): 7, (0, 14): 10}

C4BASE = (0, 1, 24, 25)
_, _, _, base4_core, _ = comp_data(C4BASE)
c4_endpoint_words = set()
for rec in bridges['c4_endpoints']:
    orient_cross_record(rec, rec['cw'], rec['tw'], C4BASE, verts(base4_core))
    assert rec['cw'] in C4BASE and rec['tw'] in verts(base4_core)
    c4_endpoint_words.add(rec['tw'])
assert len(c4_endpoint_words) == 12
C4_EPS = sorted(c4_endpoint_words)
print('endpoint simple-cross records verified: c=2 counts 12,12,8,8,7,10; parent quad c=4 12', flush=True)

# ---------------------------------------------------------------------------
# 5. c=2 connectivity: 31 edge orbits, exact Dinic and special cuts.
# ---------------------------------------------------------------------------
outedge = compile_and_run('edge_orbits.cpp', 'edge_orbits', [str(adj_path)])
edge_orbits = []
for line in outedge.splitlines():
    if not line.startswith('ORBIT '): continue
    t = line.split(); a, b = int(t[1]), int(t[2])
    ext = int(t[t.index('ext') + 1]); mult = int(t[t.index('mult') + 1])
    U = int(t[t.index('U') + 1]); ji = t.index('J'); ci = t.index('core'); ki = t.index('kappa')
    J = [int(z) for z in t[ji + 1:ci]]; core_sz = int(t[ci + 1]); kappa = int(t[ki + 1])
    edge_orbits.append(dict(C=(a, b), ext=ext, mult=mult, U=U, J=J, core_sz=core_sz, kappa=kappa))
assert len(edge_orbits) == 31 and sum(o['mult'] for o in edge_orbits) == 2760
for o in edge_orbits:
    ext, U, J, core, rounds = comp_data(o['C'])
    assert ext == o['ext'] and U.bit_count() == o['U'] and core.bit_count() == o['core_sz'] and J == o['J']
C_orbits = {o['C']: o for o in edge_orbits}

# Special cut certificate (integer Dinic + residual SCC enumeration).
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
    D = Dinic(D0.n); D.g = [[e[:] for e in row] for row in D0.g]
    ss = 2 * idx[s] + 1; tt = 2 * idx[t]
    fl = D.flow(ss, tt, deficit + 1)
    if fl > deficit: return fl, None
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
        xx = q.pop()
        for yy in dag[xx]:
            if yy not in reach: reach.add(yy); q.append(yy)
    rdag = [[] for _ in range(nc)]
    for xx in range(nc):
        for yy in dag[xx]: rdag[yy].append(xx)
    can = {ct}; q = [ct]
    while q:
        yy = q.pop()
        for xx in rdag[yy]:
            if xx not in can: can.add(xx); q.append(xx)
    free = [xx for xx in range(nc) if xx not in reach and xx not in can]
    assert len(free) <= 20
    cuts = set()
    for m in range(1 << len(free)):
        Sset = set(reach)
        for i, xx in enumerate(free):
            if (m >> i) & 1: Sset.add(xx)
        ok = True
        for xx in list(Sset):
            for yy in dag[xx]:
                if yy not in Sset: ok = False; break
            if not ok: break
        if not ok: continue
        cut = frozenset(U[i] for i in range(len(U)) if comp[2 * i] in Sset and comp[2 * i + 1] not in Sset)
        assert len(cut) == fl
        cuts.add(cut)
    return fl, cuts


def certify_special_cuts(C, max_deficit):
    cm = mask_of(C); near = 0
    for v in C: near |= ADJ[v]
    U = verts(FULL & ~(cm | near)); m = len(U)
    deg = {v: sum((ADJ[v] >> w) & 1 for w in U) for v in U}
    valid_neigh = {}
    for xx in U:
        Nx = frozenset(w for w in U if w != xx and ((ADJ[xx] >> w) & 1))
        valid_neigh.setdefault(Nx, []).append(xx)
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
            for cut in cuts: assert cut in valid_neigh
    for xx in U:
        dx = deg[xx]
        if dx > max_deficit: continue
        Nx = sum(1 << w for w in U if w != xx and ((ADJ[xx] >> w) & 1))
        rest = mask_of(U) & ~(Nx | (1 << xx))
        assert connected(rest)
        extra = max_deficit - dx - 1
        if extra > 0:
            rv = verts(rest)
            for R in itertools.combinations(rv, extra):
                assert connected(rest & ~mask_of(R))
    print(f'  special cut certificate C={C}: U={m}, deficit={max_deficit}, pairs={pairs_checked}, low-flow={low_pairs}', flush=True)


special82 = [((0, 2), 26), ((0, 6), 26), ((0, 1), 24), ((0, 24), 24),
             ((0, 7), 22), ((0, 26), 22), ((0, 25), 22), ((0, 8), 21),
             ((0, 3), 18), ((0, 30), 18), ((0, 5), 16), ((0, 54), 16),
             ((0, 10), 16), ((0, 36), 16), ((0, 9), 14), ((0, 32), 14),
             ((0, 11), 12), ((0, 56), 12)]
special82_map = dict(special82)
for C, dmax in special82:
    assert C in C_orbits and 82 - C_orbits[C]['ext'] == dmax
    certify_special_cuts(C, dmax)
print('c=2 special min-cut certificates certified at size-38 maxima (cover sizes 38,39,40)', flush=True)

# ---------------------------------------------------------------------------
# 6. Component censuses c=3..10 through boundary <=82 and exact connectivity.
# ---------------------------------------------------------------------------
subs = {c: [] for c in range(3, 11)}
for c in (3, 4):
    tot = 0
    for tail in itertools.combinations(range(1, N), c - 1):
        C = (0,) + tail; cm = mask_of(C)
        if not connected(cm): continue
        tot += 1
        if external(cm) <= 82: subs[c].append(C)
    assert tot == (2047 if c == 3 else 83113)
out56 = compile_and_run('low56_census82.cpp', 'low56_census82', [str(adj_path)], timeout=900)
hist5 = hist6 = None
for line in out56.splitlines():
    if line.startswith('LOW5 '): subs[5].append(tuple(map(int, line.split()[1:6])))
    elif line.startswith('LOW6 '): subs[6].append(tuple(map(int, line.split()[1:7])))
    elif line.startswith('HIST5 '): hist5 = line
    elif line.startswith('HIST6 '): hist6 = line
assert hist5 == 'HIST5 total=2910481 71:10 73:10 74:10 75:20 76:95 77:60 78:300 79:230 80:710 81:615 82:1035'
assert hist6 == 'HIST6 total=84753910 74:6 76:18 77:24 78:93 79:108 80:492 81:330 82:1026'
assert len(subs[5]) == 3095 and len(subs[6]) == 2097
out8 = compile_and_run('c8_census82.cpp', 'c8_census82', [str(adj_path)], timeout=900)
for line in out8.splitlines():
    if line.startswith('LOW7 '): subs[7].append(tuple(map(int, line.split()[1:8])))
    elif line.startswith('LOW8 '): subs[8].append(tuple(map(int, line.split()[1:9])))
assert len(subs[7]) == 1113 and len(subs[8]) == 392
subs[9] = low9_subsets; subs[10] = low10_subsets
assert len(subs[9]) == 90 and len(subs[10]) == 10


def orbit_reps(subsets, c):
    seen = set(); recs = []
    for vs in subsets:
        tup = tuple(sorted(vs))
        if tup in seen: continue
        orb = {tuple(sorted(ACT[gi][xx] for xx in tup)) for gi in range(N)}
        rep = min(orb); seen |= orb
        ext, U, J, core, rounds = comp_data(rep)
        recs.append(dict(c=c, C=rep, mult=len(orb), ext=ext, U=U, J=J, core=core, rounds=rounds))
    recs.sort(key=lambda r: (r['ext'], r['C']))
    return recs


RECS = {c: orbit_reps(subs[c], c) for c in range(3, 11)}
expected_recc = {3: (326, 38880), 4: (747, 84990), 5: (619, 74280), 6: (374, 41940),
                 7: (159, 19080), 8: (59, 5880), 9: (10, 1200), 10: (2, 120)}
for c, (no, sm) in expected_recc.items():
    assert len(RECS[c]) == no and sum(r['mult'] for r in RECS[c]) == sm
all_recs = [r for c in range(3, 11) for r in RECS[c]]
assert len(all_recs) == 2296
reps_path = BUILD / 'connectivity82_reps.txt'
with reps_path.open('w') as fh:
    for r in all_recs: fh.write(str(r['c']) + ' ' + ' '.join(map(str, r['C'])) + f' {83 - r["ext"]}\n')
exe_conn = build_exe('c34_connectivity.cpp', 'c34_connectivity')
conn_out = subprocess.run([str(exe_conn), str(adj_path), str(reps_path), '99'], check=True, text=True, capture_output=True, timeout=900).stdout
conn_data = {}; pairs_checked = 0
for line in conn_out.splitlines():
    if line.startswith('FAIL '): raise AssertionError(line)
    if not line.startswith('CONN '): continue
    t = line.split(); c = int(t[4]); ci = t.index('C'); ui = t.index('U')
    C = tuple(map(int, t[ci + 1:ui])); cap = int(t[t.index('cap') + 1]); fm = int(t[t.index('flow_min') + 1])
    us = int(t[ui + 1]); np = int(t[t.index('nonadjacent_pairs') + 1])
    conn_data[(c, C)] = (cap, fm, us, np); pairs_checked += np
assert len(conn_data) == 2296 and pairs_checked == 659521
for r in all_recs:
    cap, fm, us, np = conn_data[(r['c'], r['C'])]
    assert cap == 83 - r['ext'] and fm >= cap and us == r['U'].bit_count()
print('component censuses c=3..10 through boundary <=82: 2296 orbits; exact Dinic caps 83-ext pass (659521 pairs)', flush=True)

# ---------------------------------------------------------------------------
# 7. Residual enumeration and wide affine/common-line bridge certificates.
# ---------------------------------------------------------------------------
exe_enum = build_exe('enum_residuals_base.cpp', 'enum_residuals_base')
exe_wide = build_exe('global_wide.cpp', 'global_wide')
rescore_path = BUILD / '_core_tmp.txt'; base_path = BUILD / '_base_tmp.txt'; C_path = BUILD / '_C_tmp.txt'


def enumerate_residuals(core_mask, J, Tsz, base_deleted=()):
    core_words = verts(core_mask)
    d = len(core_words) - Tsz
    if d < 0: return None, 0
    base = list(sorted(base_deleted))
    if base and d < len(base): return None, 0
    extra = d - len(base)
    if extra < 0: return None, 0
    rescore_path.write_text(' '.join(map(str, core_words)) + '\n')
    base_path.write_text(' '.join(map(str, base)) + '\n')
    proc = subprocess.run([str(exe_enum), str(rescore_path), ','.join(map(str, J)), str(extra), str(base_path)],
                          check=True, text=True, capture_output=True, timeout=900)
    Rs = []
    for line in proc.stdout.splitlines():
        if line.startswith('RES'):
            R = frozenset(map(int, line.split()[1:]))
            assert len(R) == d and R <= set(core_words)
            T = core_mask & ~mask_of(R)
            assert no_singleton(T, J)
            Rs.append(R)
    return Rs, (d, extra)


wide_cache = {}


def parse_int_list(s):
    return [] if s == '' else [int(z) for z in s.split(',')]


def get_wide_candidates(C, core_words):
    key = (tuple(sorted(C)), tuple(core_words))
    if key in wide_cache: return wide_cache[key]
    C_path.write_text(' '.join(map(str, sorted(C))) + '\n')
    rescore_path.write_text(' '.join(map(str, core_words)) + '\n')
    proc = subprocess.run([str(exe_wide), str(C_path), str(rescore_path), '50000000'],
                          check=True, text=True, capture_output=True, timeout=900)
    recs = []
    for line in proc.stdout.splitlines():
        if not line.startswith('CAND '): continue
        kv = dict(tok.split('=', 1) for tok in line.split()[1:])
        j = int(kv['j']); E = int(kv['E']); cw = int(kv['cw'])
        pure = tuple(parse_int_list(kv['pure'])); mixed = tuple(parse_int_list(kv['mixed']))
        CA = frozenset(parse_int_list(kv['CA']))
        CB = []
        if kv['CB']:
            for z in kv['CB'].split(','):
                w, u = z.split(':'); CB.append((int(w), int(u)))
        recs.append((j, E, cw, pure, mixed, CA, tuple(CB)))
    assert recs
    wide_cache[key] = recs
    return recs


verified_wide_ids = set()
verified_wide_count = 0


def verify_wide_record(C, core_words, rec):
    global verified_wide_count
    rid = id(rec)
    if rid in verified_wide_ids: return
    j, E, cw, pure, mixed, CA, CB = rec
    assert [k for k in range(5) if pure[k] != mixed[k]] == [j]
    Cset = set(C)
    pure_C = [(w, eval_word_unit(WORDS[w], pure)) for w in sorted(C)]
    pure_C = [(w, e) for w, e in pure_C if e is not None]
    assert pure_C == [(cw, E)], (C, pure_C, rec)
    mixed_C = [(w, eval_word_unit(WORDS[w], mixed)) for w in sorted(C)]
    mixed_C = [(w, e) for w, e in mixed_C if e is not None]
    assert all(e == E for w, e in mixed_C)
    core_pure = {w: eval_word_unit(WORDS[w], pure) for w in core_words}
    core_pure = {w: e for w, e in core_pure.items() if e is not None}
    assert set(core_pure) == set(CA)
    core_mixed = {w: eval_word_unit(WORDS[w], mixed) for w in core_words}
    core_mixed = {w: e for w, e in core_mixed.items() if e is not None}
    assert len(CB) == len(set(w for w, u in CB))
    assert core_mixed == dict(CB)
    assert CB
    verified_wide_ids.add(rid); verified_wide_count += 1


def find_wide_match(R, cands, C, core_words):
    d = len(R); match = None
    for rec in cands:
        j, E, cw, pure, mixed, CA, CB = rec
        if len(CA) > d or len(CB) > d + 1: continue
        if not CA.issubset(R): continue
        surv = None; cnt = 0
        for w, u in CB:
            if w not in R:
                cnt += 1
                if cnt == 1: surv = (w, u)
                else: break
        if cnt == 1 and surv[1] == E:
            match = rec; break
    if match is None: return None
    verify_wide_record(C, core_words, match)
    return match


# c=2 residual branch for sizes 38..40.
c2_counts = {}; c2_residual_counts = {}; c2_bridged_counts = {}
for s in (40, 39, 38):
    B = 120 - s; Tsz = s - 2
    total = 0; residual_total = 0; bridged = 0; disconnected_residual = 0
    for o in edge_orbits:
        if o['ext'] > B: continue
        C = o['C']; ext, U, J, core, rounds = comp_data(C)
        deficit = B - ext
        if C not in special82_map:
            assert o['kappa'] > deficit, (s, C, o['kappa'], deficit)
        else:
            assert special82_map[C] >= deficit
        total += o['mult'] * math.comb(U.bit_count(), Tsz)
        base = c2_endpoints.get(C, [])
        Rs, info = enumerate_residuals(core, J, Tsz, base)
        if Rs is None: continue
        core_words = verts(core)
        cands = get_wide_candidates(C, core_words) if Rs else None
        for R in Rs:
            residual_total += 1
            T = core & ~mask_of(R)
            if not connected(T):
                assert any(((ADJ[x] & T) == 0) for x in verts(T)), ('disconnected T without isolated vertex', s, C, sorted(R))
                disconnected_residual += 1; continue
            rec = find_wide_match(R, cands, C, core_words)
            assert rec is not None, ('unmatched c2 residual', s, C, sorted(R))
            bridged += 1
    assert disconnected_residual == 0
    c2_counts[s] = total; c2_residual_counts[s] = residual_total; c2_bridged_counts[s] = bridged
    assert bridged == residual_total
    print(f'  c=2 s={s}: rooted={total} residuals={residual_total} connected_bridged={bridged} disconnected={disconnected_residual}', flush=True)
print('c=2 branches s=38,39,40 certified by affinity bridge/cut certificates', flush=True)

# c=3..10 residual branch for sizes 38..40.
branch_counts = {}
res_counts = {}; bridged_counts = {}
for s in (40, 39, 38):
    B = 120 - s
    for c in survivors(s):
        if c == 1:
            branch_counts[(s, c)] = c1_rooted[s]
            continue
        if c == 2:
            branch_counts[(s, c)] = c2_counts[s]
            res_counts[(s, c)] = c2_residual_counts[s]
            bridged_counts[(s, c)] = c2_bridged_counts[s]
            continue
        Tsz = s - c
        total = 0; residual_total = 0; bridged = 0
        for r in RECS[c]:
            if r['ext'] > B: continue
            C = r['C']; ext = r['ext']; U = r['U']; J = r['J']; core = r['core']; mult = r['mult']
            cap, fm, us, np = conn_data[(c, C)]
            assert cap == 83 - ext and fm >= 83 - ext
            assert fm >= (B + 1 - ext)
            total += mult * math.comb(U.bit_count(), Tsz)
            base = C4_EPS if (c == 4 and C == C4BASE) else []
            Rs, info = enumerate_residuals(core, J, Tsz, base)
            if Rs is None: continue
            core_words = verts(core)
            cands = get_wide_candidates(C, core_words) if Rs else None
            for R in Rs:
                residual_total += 1
                T = core & ~mask_of(R)
                assert connected(T), ('disconnected residual for c>=3', s, c, C, sorted(R))
                rec = find_wide_match(R, cands, C, core_words)
                assert rec is not None, ('unmatched residual', s, c, C, sorted(R))
                bridged += 1
        branch_counts[(s, c)] = total
        res_counts[(s, c)] = residual_total
        bridged_counts[(s, c)] = bridged
        print(f'  s={s} c={c}: distinct={total} residuals={residual_total} bridged={bridged}', flush=True)
print(f'wide affine/common-line candidate templates independently rechecked: {verified_wide_count}', flush=True)
expected_res = {(40, 2): 1638, (40, 3): 1242, (40, 4): 3558,
                (39, 2): 2718, (39, 3): 1664, (39, 4): 11512, (39, 5): 5,
                (38, 2): 3201, (38, 3): 1960, (38, 4): 33714}
for key, val in expected_res.items():
    assert res_counts.get(key, 0) == val, (key, res_counts.get(key, 0), val)
    assert bridged_counts.get(key, 0) == val, (key, bridged_counts.get(key, 0), val)
assert verified_wide_count == 102

# Final counts.
for s in (40, 39, 38):
    print(f'FINAL s={s}:')
    for c in survivors(s):
        label = 'rooted_pairs' if c in (1, 2) else 'distinct_supports'
        print(f'  c={c} {label}={branch_counts[(s,c)]} residuals={res_counts.get((s,c),0)} bridged={bridged_counts.get((s,c),0)}')
print('All c=2 rooted candidate totals:', c2_counts)
print('All s=38,39,40 survivor branches proved over every field.')
print('Remaining wall: sizes 10..16 outside C_{9,16} union E_{10,16}; sizes 17..37 (first uncovered size 37; refined survivors there are c in 1..10 after e14>=88).')
print('=== ALL BD-14 PART-10 EXACT CHECKS PASSED (SIZES 38..40) ===')
