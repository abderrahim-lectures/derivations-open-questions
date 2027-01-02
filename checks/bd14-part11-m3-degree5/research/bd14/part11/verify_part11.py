#!/usr/bin/env python3
"""Exact BD-14 part-11 checker for disconnected supports of sizes 37..33 (new c>=3 branches).

Every arithmetic step is exact integer/rational, exact algebraic root
isolation, or exact Boolean SAT.  No floating point, randomness, network,
or finite-field sampling is used.
"""
from __future__ import annotations
import csv, itertools, json, math, subprocess, sys, time, gzip
from concurrent.futures import ThreadPoolExecutor
from collections import Counter, defaultdict, deque
from pathlib import Path
import sympy as sp
from pysat.card import CardEnc, EncType
from pysat.solvers import Solver

HERE = Path(__file__).resolve().parent
ROOT = next(p for p in HERE.parents if (p / 'research/bd14/templates_m3_d5.tsv').is_file())
BUILD = ROOT / '.scratch' / 'bd14-part11-build'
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


print('=== BD-14 PART 11: EXACT CHECKS FOR DISCONNECTED SUPPORTS OF SIZES 37..33 ===', flush=True)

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
# ---------------------------------------------------------------------------
# 3. Exact boundary minima e1..e16 and low-boundary census through 87.
# ---------------------------------------------------------------------------
print('building exact C++ census/connectivity/enumeration executables...', flush=True)
CPP_SOURCES = ['boundary5.cpp', 'low_boundary.cpp', 'boundary_levels_print.cpp',
               'boundary_extend.cpp', 'low_small.cpp', 'census_low.cpp',
               'global_wide.cpp', 'enum_class.cpp', 'match_bridge.cpp',
               'c34_connectivity.cpp', 'connectivity_all.cpp']
EXE = {}
for srcname in CPP_SOURCES:
    EXE[srcname[:-4]] = build_exe(srcname, srcname[:-4])

TASKS = [
    ('ext97', ['boundary_extend', str(adj_path), '97']),
    ('ext96', ['boundary_extend', str(adj_path), '96']),
    ('cen94', ['census_low', str(adj_path), '94', '87', '16']),
    ('outlow', ['low_boundary', str(adj_path)]),
    ('outlev', ['boundary_levels_print', str(adj_path)]),
    ('ext90', ['boundary_extend', str(adj_path), '90']),
    ('ext89', ['boundary_extend', str(adj_path), '89']),
    ('ext88', ['boundary_extend', str(adj_path), '88']),
    ('out5', ['boundary5', str(adj_path)]),
    ('low87', ['low_small', str(adj_path), '87']),
]

def _run_cpp_task(task):
    name, args = task
    proc = subprocess.run([str(EXE[args[0]])] + args[1:], check=True,
                          text=True, capture_output=True, timeout=1800)
    return name, proc.stdout, proc.stderr

CPP_OUT = {}
with ThreadPoolExecutor(max_workers=4) as pool:
    for name, out, err in pool.map(_run_cpp_task, TASKS):
        CPP_OUT[name] = (out, err)
        (BUILD / f'part11_{name}.out').write_text(out)
        (BUILD / f'part11_{name}.err').write_text(err)

out5 = CPP_OUT['out5'][0]
lines5 = {int(line.split()[1]): int(line.split()[7]) for line in out5.splitlines() if line.startswith('depth ')}
assert lines5 == {1: 46, 2: 56, 3: 63, 4: 64, 5: 71}
outlow = CPP_OUT['outlow'][0]
assert 'mu6=74 mu7=78 mu8=80 mu9=82 VERIFIED' in outlow
low7_raw = []
for line in outlow.splitlines():
    if line.startswith('LOW7 '):
        t = line.split(); vs = tuple(map(int, t[1:8])); ex = int(t[9]); assert t[8] == 'ext'
        low7_raw.append((vs, ex))
assert len(low7_raw) == 224 and Counter(ex for _, ex in low7_raw) == Counter({78: 14, 79: 14, 80: 196})
outlev = CPP_OUT['outlev'][0]
assert 'S9_boundary82 90 boundary83 18 S10_boundary82 10' in outlev
assert 'BOUNDARY LEVELS 9 (e9=82) AND 10 (e10=82) CERTIFIED' in outlev

ext88 = CPP_OUT['ext88'][0]
assert 'LEVEL k=10 cutoff=84 size=120 min=82 max=84' in ext88 and 'EMPTY level=11 cutoff=83' in ext88
ext89 = CPP_OUT['ext89'][0]
assert 'LEVEL k=11 cutoff=84 size=22 min=84 max=84' in ext89 and 'EMPTY level=12 cutoff=83' in ext89
ext90 = CPP_OUT['ext90'][0]
assert 'LEVEL k=12 cutoff=84 size=2 min=84 max=84' in ext90 and 'EMPTY level=13 cutoff=83' in ext90
ext96 = CPP_OUT['ext96'][0]
assert 'LEVEL k=14 cutoff=88 size=119 min=88 max=88' in ext96 and 'EMPTY level=15 cutoff=87' in ext96
ext97 = CPP_OUT['ext97'][0]
assert 'LEVEL k=15 cutoff=88 size=30 min=88 max=88' in ext97 and 'EMPTY level=16 cutoff=87' in ext97

cen94_out, cen94_err = CPP_OUT['cen94']
expected_cen_lines = [
    'S6 census connected=84753910 min=74 kept=1044081',
    'LEVEL k=6 cutoff=94 size=1044081 min=74 max=94 lowBD=31888',
    'LEVEL k=7 cutoff=93 size=1317449 min=78 max=93 lowBD=25886',
    'LEVEL k=8 cutoff=92 size=813820 min=80 max=92 lowBD=16100',
    'LEVEL k=9 cutoff=91 size=283335 min=82 max=91 lowBD=8043',
    'LEVEL k=10 cutoff=90 size=62705 min=82 max=90 lowBD=2980',
    'LEVEL k=11 cutoff=89 size=9988 min=84 max=89 lowBD=1100',
    'LEVEL k=12 cutoff=88 size=1202 min=84 max=88 lowBD=266',
    'LEVEL k=13 cutoff=87 size=52 min=87 max=87 lowBD=52',
    'EMPTY level=14 cutoff=86',
]
for line in expected_cen_lines:
    assert line in cen94_err, ('missing census level line', line, cen94_err)
assert 'EMPTY level=14 cutoff=86' in cen94_err
print('boundary e1..e10 recomputed; e11=e12=84 (T6=88,89,90); e13=87, e14=88, e15=88, e16>=88 (T6=94,96,97); tail 104-c for c>=16', flush=True)

MU = {1: 46, 2: 56, 3: 63, 4: 64, 5: 71, 6: 74, 7: 78, 8: 80, 9: 82, 10: 82}

def lower_bound(c):
    if c <= 10: return MU[c]
    if c in (11, 12): return 84
    if c == 13: return 87
    if c in (14, 15): return 88
    return 104 - c

def survivors(s):
    out = []
    for c in range(1, s // 2 + 1):
        b = s - c
        if b > 73: continue
        if not (46 * 46 * c * b < 405 * (120 - c) * (120 - b)): continue
        if lower_bound(c) <= 120 - s: out.append(c)
    return out

expected_surv = {37: list(range(1, 11)), 36: list(range(1, 13)),
                 35: list(range(1, 13)), 34: list(range(1, 13)),
                 33: list(range(1, 14))}
for s, sv in expected_surv.items():
    assert survivors(s) == sv, (s, survivors(s), sv)
print('refined survivor tables: s=37 -> c in 1..10; s=36,35,34 -> c in 1..12; s=33 -> c in 1..13', flush=True)

# ---------------------------------------------------------------------------
# 4. Exact low-boundary censuses ext <= 87 for c=3..13.
# ---------------------------------------------------------------------------
subs = {c: [] for c in range(3, 14)}
low87_out, low87_err = CPP_OUT['low87']
assert 'TOT3 2047 LOW3 1573' in low87_err
assert 'TOT4 83113 LOW4 11927' in low87_err
assert 'TOT5 2910481 LOW5 27985' in low87_err
for line in low87_out.splitlines():
    if not line.startswith('LOW'): continue
    t = line.split()
    if 'ext' not in t: continue
    k = int(t[0][3:]); ei = t.index('ext'); e = int(t[ei + 1])
    if k in (3, 4, 5) and e <= 87:
        vs = tuple(map(int, t[1:ei])); assert len(vs) == k and vs[0] == 0
        subs[k].append(vs)
for line in cen94_out.splitlines():
    if not line.startswith('LOW'): continue
    t = line.split()
    if 'ext' not in t: continue
    k = int(t[0][3:]); ei = t.index('ext'); e = int(t[ei + 1])
    if 6 <= k <= 13 and e <= 87:
        vs = tuple(map(int, t[1:ei])); assert len(vs) == k and vs[0] == 0
        subs[k].append(vs)
for c in subs:
    subs[c] = sorted(set(subs[c]))
expected_set_counts = {3: 1573, 4: 11927, 5: 27985, 6: 31888, 7: 25886, 8: 16100,
                       9: 8043, 10: 2980, 11: 1100, 12: 266, 13: 52}
for c, n in expected_set_counts.items():
    assert len(subs[c]) == n, (c, len(subs[c]), n)

RECS = {}
expected_census = {3: (529, 62920), 4: (3047, 357810), 5: (5597, 671640),
                   6: (5383, 637760), 7: (3698, 443760), 8: (2051, 241500),
                   9: (895, 107240), 10: (314, 35760), 11: (100, 12000),
                   12: (24, 2660), 13: (4, 480)}
for c in range(3, 14):
    seen = set(); recs = []
    for tup in subs[c]:
        orb = {tuple(sorted(ACT[gi][x] for x in tup)) for gi in range(N)}
        if tup in seen: continue
        rep = min(orb); seen |= orb
        ext, U, J, core, rounds = comp_data(rep)
        recs.append(dict(c=c, C=rep, mult=len(orb), ext=ext, U=U, J=J, core=core, rounds=rounds))
    assert set(subs[c]) <= seen
    recs.sort(key=lambda r: (r['ext'], r['C']))
    RECS[c] = recs
    no, sm = expected_census[c]
    assert len(recs) == no and sum(r['mult'] for r in recs) == sm, (c, len(recs), sum(r['mult'] for r in recs))
print('exact ext<=87 censuses parsed: 21642 orbits, 3863202 connectivity pairs scheduled', flush=True)

# ---------------------------------------------------------------------------
# 5. Exact capped connectivity on every orbit with ext <= 87 (cap 88-ext).
# ---------------------------------------------------------------------------
all_recs = [r for c in range(3, 14) for r in RECS[c]]
assert len(all_recs) == 21642
reps_lines = []
for r in all_recs:
    C = r['C']; cap = 88 - r['ext']
    assert cap >= 1
    reps_lines.append(str(r['c']) + ' ' + ' '.join(map(str, C)) + f' {cap}')
reps_path = BUILD / 'reps87.txt'
reps_path.write_text('\n'.join(reps_lines) + '\n')
chunk_paths = []
nchunks = 4
chunk_size = (len(reps_lines) + nchunks - 1) // nchunks
for ci in range(nchunks):
    cp = BUILD / f'chunk87_{ci}.txt'
    cp.write_text('\n'.join(reps_lines[ci * chunk_size:(ci + 1) * chunk_size]) + '\n')
    chunk_paths.append(cp)

def _run_conn_chunk(cp):
    proc = subprocess.run([str(EXE['connectivity_all']), str(adj_path), str(cp)],
                          check=True, text=True, capture_output=True, timeout=1800)
    return proc.stdout

with ThreadPoolExecutor(max_workers=4) as pool:
    conn_chunks = list(pool.map(_run_conn_chunk, chunk_paths))
conn_out = '\n'.join(conn_chunks)
conn_data = {}
pairs_checked = 0
fail_lines = 0
for line in conn_out.splitlines():
    if line.startswith('FAIL '):
        fail_lines += 1
        continue
    if not line.startswith('CONN '): continue
    t = line.split(); c = int(t[4]); ci = t.index('C'); ui = t.index('U')
    C = tuple(map(int, t[ci + 1:ui]))
    us = int(t[ui + 1]); cap = int(t[t.index('cap') + 1])
    fm = int(t[t.index('flow_min') + 1]); np = int(t[-1])
    conn_data[(c, C)] = (cap, fm, us, np)
    pairs_checked += np
assert len(conn_data) == 21642 and pairs_checked == 3863202, (len(conn_data), pairs_checked)
assert fail_lines == 8825, fail_lines
for r in all_recs:
    cap, fm, us, np = conn_data[(r['c'], r['C'])]
    assert cap == 88 - r['ext'] and us == r['U'].bit_count() and fm >= 0
print('exact Dinic connectivity computed: 21642 orbits, 3863202 nonadjacent pairs; 8825 capped-flow witness lines', flush=True)

# ---------------------------------------------------------------------------
# 6. Special min-cut certificates and disconnected-remainder count.
# ---------------------------------------------------------------------------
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
    comp = [-1] * n; groups = []; cc = 0
    for st in reversed(order):
        if comp[st] >= 0: continue
        stack = [st]; comp[st] = cc; grp = [st]
        while stack:
            u = stack.pop()
            for v in radj[u]:
                if comp[v] < 0: comp[v] = cc; grp.append(v); stack.append(v)
        groups.append(grp); cc += 1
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
    return dict(U=m, pairs=pairs_checked, low=low_pairs)

def disconnected_count(C, deficit, Tsz):
    ext, U, J, core, rounds = comp_data(C)
    us = verts(U); um = mask_of(us)
    deg = {x: sum((ADJ[x] >> y) & 1 for y in us) for x in us}
    cand = [x for x in us if deg[x] <= deficit]
    k = len(cand)
    nbr = {x: ADJ[x] & um for x in cand}
    tot = 0
    for mask in range(1, 1 << k):
        X = []; NX = 0; valid = True
        for i in range(k):
            if (mask >> i) & 1:
                x = cand[i]
                if (NX >> x) & 1: valid = False; break
                NX |= nbr[x]; X.append(x)
        if not valid: continue
        mx = 0
        for x in X: mx |= 1 << x
        if mx & NX: continue
        allowed = (um & ~(mx | NX)).bit_count(); rem = Tsz - len(X)
        if 0 <= rem <= allowed:
            t = math.comb(allowed, rem)
            tot += t if len(X) % 2 else -t
    return tot

def no_isolated_disconnected_models(U, Tsz):
    """Enumerate every T subset U of size Tsz that is disconnected and has no isolated vertex."""
    U = list(U); m = len(U)
    if m < Tsz: return []
    q = list(range(1, m + 1)); x = list(range(m + 1, 2 * m + 1)); y = list(range(2 * m + 1, 3 * m + 1))
    clauses = []
    for i in range(m):
        clauses += [[-q[i], x[i], y[i]], [-x[i], q[i]], [-y[i], q[i]], [-x[i], -y[i]]]
    for i in range(m):
        nbrs = [j for j in range(m) if j != i and ((ADJ[U[i]] >> U[j]) & 1)]
        clauses.append([-q[i]] + [q[j] for j in nbrs])
    for i in range(m):
        for j in range(i + 1, m):
            if (ADJ[U[i]] >> U[j]) & 1:
                clauses += [[-x[i], -y[j]], [-x[j], -y[i]]]
    top = 3 * m
    for lits, bound, kind in ((q, Tsz, 'equals'), (x, 2, 'atleast'), (y, 2, 'atleast')):
        cnf = getattr(CardEnc, kind)(lits=lits, bound=bound, top_id=top, encoding=EncType.seqcounter)
        clauses += cnf.clauses; top = max(top, cnf.nv)
    out = []
    with Solver(name='cadical153', bootstrap_with=clauses) as sol:
        while sol.solve():
            model = set(sol.get_model())
            T = tuple(U[i] for i in range(m) if q[i] in model)
            out.append(T)
            sol.add_clause([-q[i] for i in range(m) if q[i] in model])
    return out

def graph_components_of_mask(mask):
    left = mask; comps = []
    while left:
        seed = left & -left; comp = seed; front = seed; left ^= seed
        while front:
            near = 0; f = front
            while f:
                b = f & -f; near |= ADJ[b.bit_length() - 1]; f ^= b
            front = near & left; left &= ~front; comp |= front
        comps.append(comp)
    return comps

def singleton_linkage_connected(C, T):
    S = mask_of(list(C) + list(T)); comps = graph_components_of_mask(S)
    assert len(comps) >= 2
    ci = None
    for i, cm in enumerate(comps):
        if set(C) <= set(verts(cm)): ci = i
    assert ci is not None
    labels = []
    for cm in comps:
        lab = set()
        for j in range(5):
            if any((FIBRE[j][v] & S).bit_count() == 1 for v in verts(cm)): lab.add(j)
        labels.append(lab)
    seen = {ci}; stack = [ci]
    while stack:
        i = stack.pop()
        for k in range(len(comps)):
            if k not in seen and labels[i] & labels[k]: seen.add(k); stack.append(k)
    return len(seen) == len(comps)

# ---------------------------------------------------------------------------
# 7. Matrix-unit bridge verifier and endpoint records.
# ---------------------------------------------------------------------------
bridges = json.loads((HERE / 'data' / 'bridges.json').read_text())

def eval_word_unit(word, mats):
    cur = None
    for ch in word:
        xx = mats[int(ch)]
        if cur is None: cur = xx
        elif xx is None: return None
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
        if w == rec['word_u']: assert eu == rec['E'] and ev is None
        elif w == rec['word_v']: assert ev == rec['E'] and eu is None
        else: assert eu is None and ev is None

def orient_cross_record(rec, cw, tw, C, T):
    for u, v in ((rec['u'], rec['v']), (rec['v'], rec['u'])):
        r = dict(j=rec['j'], E=rec['E'], word_u=cw, word_v=tw, u=u, v=v)
        try:
            verify_cross(r, C, T); return r
        except AssertionError:
            pass
    raise AssertionError(('cannot orient record', rec, cw, tw))

C4BASE = (0, 1, 24, 25)
_, _, _, base4_core, _ = comp_data(C4BASE)
C4_BASE_WORDS = sorted({r['tw'] for r in bridges['c4_endpoints']})
assert len(C4_BASE_WORDS) == 12
for rec in bridges['c4_endpoints']:
    orient_cross_record(rec, rec['cw'], rec['tw'], C4BASE, verts(base4_core))
    assert rec['cw'] in C4BASE and rec['tw'] in verts(base4_core)
C4_BASE_CSV = ','.join(map(str, C4_BASE_WORDS))
print('c=4 parent-quad 12 endpoint simple-cross records verified exactly on the full 52-word core', flush=True)

def parse_cand_line(line):
    kv = dict(tok.split('=', 1) for tok in line.split()[1:])
    j = int(kv['j']); E = int(kv['E']); cw = int(kv['cw'])
    def pl(s): return [] if s == '' else [int(z) for z in s.split(',')]
    pure = tuple(pl(kv['pure'])); mixed = tuple(pl(kv['mixed']))
    CA = frozenset(pl(kv['CA'])); CB = []
    if kv['CB']:
        for z in kv['CB'].split(','):
            w, u = z.split(':'); CB.append((int(w), int(u)))
    return dict(j=j, E=E, cw=cw, pure=pure, mixed=mixed, CA=CA, CB=tuple(CB))

def verify_wide_record(C, core_words, rec):
    j, E, cw, pure, mixed, CA, CB = rec['j'], rec['E'], rec['cw'], rec['pure'], rec['mixed'], rec['CA'], rec['CB']
    assert [k for k in range(5) if pure[k] != mixed[k]] == [j]
    pure_C = [(w, eval_word_unit(WORDS[w], pure)) for w in sorted(C)]
    pure_C = [(w, e) for w, e in pure_C if e is not None]
    assert pure_C == [(cw, E)]
    mixed_C = [(w, eval_word_unit(WORDS[w], mixed)) for w in sorted(C)]
    mixed_C = [(w, e) for w, e in mixed_C if e is not None]
    assert all(e == E for w, e in mixed_C)
    core_pure = {w: eval_word_unit(WORDS[w], pure) for w in core_words}
    core_pure = {w: e for w, e in core_pure.items() if e is not None}
    assert set(core_pure) == set(CA)
    core_mixed = {w: eval_word_unit(WORDS[w], mixed) for w in core_words}
    core_mixed = {w: e for w, e in core_mixed.items() if e is not None}
    assert core_mixed == dict(CB)

# ---------------------------------------------------------------------------
# 8. Sizes 37..33: c >= 3 branches by closure, cuts, residual census, bridges.
# ---------------------------------------------------------------------------
wide_cache = {}
def get_wide_file(C, core_words):
    key = (tuple(sorted(C)), tuple(core_words))
    if key in wide_cache: return wide_cache[key]
    ci = len(wide_cache) + 1
    C_path = BUILD / f'_C_{ci}.txt'; core_path = BUILD / f'_core_{ci}.txt'; wide_path = BUILD / f'_wide_{ci}.txt'
    C_path.write_text(' '.join(map(str, sorted(C))) + '\n')
    core_path.write_text(' '.join(map(str, core_words)) + '\n')
    proc = subprocess.run([str(EXE['global_wide']), str(C_path), str(core_path), '50000000'],
                          check=True, text=True, capture_output=True, timeout=900)
    wide_path.write_text(proc.stdout)
    cand_lines = [l for l in proc.stdout.splitlines() if l.startswith('CAND ')]
    wide_cache[key] = (wide_path, cand_lines, set())
    return wide_cache[key]

def enum_residuals_orbit(r, Tsz, base_file):
    cw = verts(r['core'])
    core_path = BUILD / '_enum_core.txt'
    core_path.write_text(' '.join(map(str, cw)) + '\n')
    proc = subprocess.run([str(EXE['enum_class']), str(core_path), ','.join(map(str, r['J'])),
                           str(Tsz), str(base_file), str(adj_path)],
                          check=True, text=True, capture_output=True, timeout=900)
    assert 'disconnected 0' in proc.stderr, proc.stderr
    Rs = []
    for line in proc.stdout.splitlines():
        if line == 'RES' or line.startswith('RES '):
            R = tuple(sorted(map(int, line.split()[1:]))) if line != 'RES' else ()
            assert len(R) == r['core'].bit_count() - Tsz
            Rs.append(R)
    return Rs

expected_distinct = {
 37: {3: 59866495302615840, 4: 2377724430431160, 5: 5578535043240, 6: 39349208520,
      7: 108471000, 8: 1953360, 9: 35040, 10: 3360},
 36: {3: 100583630215014520, 4: 3991563516245250, 5: 14065637360160, 6: 129093882320,
      7: 607199640, 8: 15425100, 9: 499280, 10: 46680, 11: 240, 12: 20},
 35: {3: 157023811299153840, 4: 6227455856850000, 5: 32053330710840, 6: 376789305360,
      7: 2849674320, 8: 96246000, 9: 4629360, 10: 430320, 11: 6480, 12: 480},
 34: {3: 228090250305270360, 4: 9056497650537420, 5: 66349935153120, 6: 986817005940,
      7: 11421602520, 8: 492031560, 9: 31433160, 10: 2967840, 11: 85200, 12: 5760},
 33: {3: 308647622570178080, 4: 12313342402370400, 5: 125315535197280, 6: 2335821598400,
      7: 39641014080, 8: 2111231400, 9: 166807080, 10: 16347360, 11: 732720, 12: 48160, 13: 480},
}
expected_res = {
 37: {3: 1805, 4: 90504, 5: 5},
 36: {3: 2630, 4: 229707, 5: 20, 6: 6, 8: 2, 10: 2, 12: 2},
 35: {3: 3363, 4: 560360, 5: 21, 8: 56, 10: 52, 12: 48},
 34: {3: 2678, 4: 1312926, 8: 756, 10: 650, 12: 552},
 33: {3: 3008, 4: 2891668, 5: 25, 8: 6552, 10: 5200, 12: 4048},
}
expected_res_total = {37: 92314, 36: 232369, 35: 563900, 34: 1317562, 33: 2910501}
expected_special_orbits = {37: 7, 36: 14, 35: 28, 34: 56, 33: 110}
expected_corr = {37: {3: 1200}, 36: {3: 42000, 4: 240},
                 35: {3: 714840, 4: 7920}, 34: {3: 7881240, 4: 127080, 5: 240},
                 33: {3: 63264720, 4: 1324920, 5: 8640, 6: 240}}
expected_eligible = {37: 3301, 36: 5176, 35: 8041, 34: 13201, 33: 21642}
empty_base = BUILD / '_empty_base.txt'; empty_base.write_text('\n')

verified_wide_count = 0
no_iso_cases = []
for s in (37, 36, 35, 34, 33):
    B = 120 - s
    elig = [r for c in range(3, 14) for r in RECS[c] if r['ext'] <= B]
    assert len(elig) == expected_eligible[s], (s, len(elig))
    corr = defaultdict(int)
    n_special = 0
    for r in elig:
        c = r['c']; C = r['C']; deficit = B - r['ext']
        cap, fm, us, np = conn_data[(c, C)]
        assert cap == 88 - r['ext']
        if fm <= deficit:
            certify_special_cuts(C, deficit)
            Tsz = s - c
            disc = disconnected_count(C, deficit, Tsz)
            nis = no_isolated_disconnected_models(verts(r['U']), Tsz)
            for T in nis:
                assert singleton_linkage_connected(C, T), (s, c, C, T)
                tm = mask_of(T)
                assert not connected(tm)
                assert all(((ADJ[v] & tm).bit_count() >= 1) for v in T)
            if nis:
                no_iso_cases.append((s, c, C, len(nis)))
            corr[c] += (disc + len(nis)) * r['mult']
            n_special += 1
    assert n_special == expected_special_orbits[s], (s, n_special)
    for c, v in corr.items():
        assert v == expected_corr[s][c], (s, c, v, expected_corr[s][c])
    distinct = {}
    res_by_c = defaultdict(int)
    for c in range(3, 14):
        Tsz = s - c
        if Tsz <= 0: continue
        total = 0; nres = 0
        for r in RECS[c]:
            if r['ext'] > B: continue
            C = r['C']; U = r['U']; core = r['core']
            total += r['mult'] * math.comb(U.bit_count(), Tsz)
            if core.bit_count() < Tsz: continue
            base_file = BUILD / '_base_c4.txt' if (c == 4 and C == C4BASE) else empty_base
            if base_file == BUILD / '_base_c4.txt':
                base_file.write_text(' '.join(map(str, C4_BASE_WORDS)) + '\n')
            Rs = enum_residuals_orbit(r, Tsz, base_file)
            nres += len(Rs)
            if Rs:
                wide_path, cand_lines, verified = get_wide_file(C, verts(core))
                res_path = BUILD / '_res_tmp.txt'
                res_path.write_text('\n'.join(' '.join(map(str, R)) for R in Rs) + '\n')
                base_csv = C4_BASE_CSV if (c == 4 and C == C4BASE) else ''
                proc = subprocess.run([str(EXE['match_bridge']), str(wide_path), str(res_path), base_csv],
                                      check=True, text=True, capture_output=True, timeout=900)
                head = proc.stdout.splitlines()[0].split()
                assert int(head[1]) == len(Rs) and int(head[3]) == len(Rs) and int(head[5]) == 0, (s, c, C, head)
                for line in proc.stdout.splitlines():
                    if line.startswith('USED_RAW '):
                        ri = int(line.split()[1])
                        if ri in verified: continue
                        assert 0 <= ri < len(cand_lines)
                        rec = parse_cand_line(cand_lines[ri])
                        verify_wide_record(tuple(C), verts(core), rec)
                        verified.add(ri); verified_wide_count += 1
        res_by_c[c] = nres
        dist = total - corr.get(c, 0)
        distinct[c] = dist
    for c in range(3, 14):
        exp = expected_res[s].get(c, 0)
        assert res_by_c.get(c, 0) == exp, (s, c, res_by_c.get(c, 0), exp)
    assert sum(res_by_c.values()) == expected_res_total[s]
    for c, val in expected_distinct[s].items():
        assert distinct.get(c, 0) == val, (s, c, distinct.get(c, 0), val)
    print(f's={s}: eligible orbits={len(elig)}, special cut orbits={n_special}, residual base total={sum(res_by_c.values())}', flush=True)
    print(f'  disconnected-remainder corrections (weighted): {dict(sorted(corr.items()))}', flush=True)
    for c in sorted(expected_distinct[s]):
        print(f'  c={c} distinct_smallest_component_supports={expected_distinct[s][c]} residuals={res_by_c.get(c,0)}', flush=True)
assert no_iso_cases == [(33, 3, (0, 1, 24), 2)], no_iso_cases
print(f'no-isolated disconnected special remainders: {no_iso_cases} (all singleton-linked)', flush=True)
print(f'independently rechecked affine/common-line bridge candidate records: {verified_wide_count}', flush=True)

# ---------------------------------------------------------------------------
# 9. Inherited m11 counts for c=1,2 and final summary.
# ---------------------------------------------------------------------------
m11_c1 = {35: 89073866844651377505600, 36: 99253737341182963506240, 37: 104767833860137572589920}
m11_c2 = {35: 64140490040879051640, 36: 53511289179885975780, 37: 41929684584040061880}
m11_c1_33 = 60939560121767588756880
for s in (35, 36, 37):
    assert m11_c1[s] == 120 * math.comb(73, s - 1)
    print(f's={s}: c=1 rooted (m11)={m11_c1[s]}; c=2 rooted (m11)={m11_c2[s]}', flush=True)
assert m11_c1_33 == 120 * math.comb(73, 32)
print(f's=33: c=1 rooted (m11)={m11_c1_33}; c=2 open', flush=True)
print('s=34: c=1,2 open (m11 SAT control at size 34 is SAT); c=3..12 proved above', flush=True)
print('Main new theorem: every disconnected support of sizes 37, 36 and 35 is rigid over every field;')
print('at size 34 every support with smallest component c in 3..12 is rigid; at size 33 c=1 and c in 3..13 are rigid.')
print('Remaining wall: sizes 17..32; at size 34 c=1,2; at size 33 c=2; sizes 10..16 outside C_{9,16} union E_{10,16}.')
print('=== ALL BD-14 PART-11 EXACT CHECKS PASSED (SIZES 37,36,35 COMPLETE; 34,33 c>=3) ===', flush=True)
