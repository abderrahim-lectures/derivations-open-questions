#!/usr/bin/env python3
"""Exact BD-14 part-8 checker for smallest components c=3,4, sizes 45..55.

All arithmetic is exact integer arithmetic.  No floating point, randomness,
network access, or finite-field sampling is used.  The only inputs outside
this package are the accepted part-6/7 graph templates.
"""
from __future__ import annotations

import csv
import itertools
import json
import math
import re
import subprocess
from collections import Counter, defaultdict
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = next(p for p in HERE.parents if (p / 'research/bd14/templates_m3_d5.tsv').is_file())
BUILD = ROOT / '.scratch' / 'bd14-part8-c34-build'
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


def eval_word_int(word, mats):
    out = [[1, 0, 0], [0, 1, 0], [0, 0, 1]]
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


def compile_source(source, name):
    exe = BUILD / name
    subprocess.run(['g++', '-O3', '-std=c++17', str(HERE / source), '-o', str(exe)], check=True)
    return exe


print('=== BD-14 PART 8: EXACT C=3,4 CERTIFICATES FOR SIZES 45..55 ===')

# Rebuild G46 and certify the four new determinant-+-1 templates.
with (ROOT / 'research/bd14/templates_m3_d5.tsv').open() as fh:
    rows = list(csv.DictReader(fh, delimiter='\t'))
assert len(rows) == 38
D46 = {tuple(map(int, r['delta'])) for r in rows}
D46 |= {inverse(d) for d in list(D46)}
assert len(D46) == 42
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
    D46.add(delta)
    D46.add(inverse(delta))
assert len(D46) == 46
ADJ = [0] * N
for i, p in enumerate(PERMS):
    for j, q in enumerate(PERMS):
        if i != j and relative(p, q) in D46:
            ADJ[i] |= 1 << j
assert all(a.bit_count() == 46 for a in ADJ)
assert all(((ADJ[i] >> j) & 1) == ((ADJ[j] >> i) & 1) for i in range(N) for j in range(N))
print('G46 rebuilt; four new determinant-+-1 templates verified; symmetric 46-regular')

# Indexed deletion fibres and the exact left-S5 action.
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


def mask(vs):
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


def connected(m):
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


def external(cmask):
    near = 0
    for v in verts(cmask):
        near |= ADJ[v]
    return (near & ~cmask & FULL).bit_count()


def closure(core, J):
    cur = core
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
    cm = mask(C)
    assert connected(cm)
    ext = external(cm)
    near = 0
    for v in C:
        near |= ADJ[v]
    U = FULL & ~(cm | near)
    J = [j for j in range(5) if any((FIBRE[j][v] & cm).bit_count() == 1 for v in C)]
    core, rounds = closure(U, J)
    return ext, U, J, core, rounds


def canonical_orbit(C):
    images = {tuple(sorted(ACT[gi][v] for v in C)) for gi in range(N)}
    return min(images), images


EXPECTED_LOW_HIST = {
    3: {63: 3, 64: 3, 66: 6, 67: 12, 68: 12, 69: 13, 70: 6,
        71: 36, 72: 12, 73: 42, 74: 57, 75: 92},
    4: {64: 1, 70: 20, 71: 24, 72: 12, 73: 24, 74: 52, 75: 68},
}


def census(c, cutoff=75):
    found = {}
    hist = Counter()
    total_connected = 0
    for tail in itertools.combinations(range(1, N), c - 1):
        C = (0,) + tail
        cm = mask(C)
        if not connected(cm):
            continue
        total_connected += 1
        ext = external(cm)
        hist[ext] += 1
        if ext > cutoff:
            continue
        canon, orbit = canonical_orbit(C)
        if canon in found:
            assert found[canon] == orbit
        else:
            found[canon] = orbit
    low_hist = {e: hist[e] for e in sorted(hist) if e <= cutoff}
    assert low_hist == EXPECTED_LOW_HIST[c]
    assert min(hist) == (63 if c == 3 else 64)
    assert total_connected == (2047 if c == 3 else 83113)
    records = []
    for C, orbit in found.items():
        assert 0 in C
        ext, U, J, core, rounds = component_data(C)
        assert ext <= cutoff
        for target in orbit:
            assert connected(mask(target))
            assert external(mask(target)) == ext
        records.append(dict(c=c, C=C, orbit=orbit, mult=len(orbit), ext=ext,
                            U=U, J=J, core=core, rounds=rounds, cap=76 - ext))
    records.sort(key=lambda r: (r['ext'], r['C']))
    containing0_low = sum(low_hist.values())
    assert sum(r['mult'] for r in records) == containing0_low * N // c
    return records, hist, total_connected


RECS = {}
for c in (3, 4):
    recs, hist, total_connected = census(c)
    RECS[c] = recs
    assert len(recs) == (100 if c == 3 else 58)
    assert sum(r['mult'] for r in recs) == (11760 if c == 3 else 6030)
    orbit_hist = Counter(r['mult'] for r in recs)
    assert orbit_hist == (Counter({120: 97, 40: 3}) if c == 3
                          else Counter({60: 11, 120: 44, 30: 3}))
    print(f'c={c} connected containing 0: {total_connected}; e_c={min(hist)}; '
          f'low-boundary hist={EXPECTED_LOW_HIST[c]}')
    print(f'c={c} low-boundary orbits={len(recs)} components={sum(r["mult"] for r in recs)} '
          f'orbit-sizes={dict(sorted(orbit_hist.items()))}')
REC_MAP = {(c, r['C']): r for c in (3, 4) for r in RECS[c]}
BASE4 = (0, 1, 24, 25)
AB4 = {(0, 2, 6, 8), (0, 2, 6, 12)}
C3_RESIDUAL = {(0, 2, 6), (0, 2, 8), (0, 6, 12), (0, 8, 12)}
assert {r['C'] for r in RECS[3] if 42 <= r['core'].bit_count()} == C3_RESIDUAL
assert {r['C'] for r in RECS[4] if 41 <= r['core'].bit_count()} == {BASE4} | AB4
assert {r['C'] for r in RECS[4] if 42 <= r['core'].bit_count()} == {BASE4} | AB4

# Exact per-orbit capped vertex connectivity.  Cap 76-ext covers every
# deletion number k=120-s-ext for all s=45..55, since cap=k+1 at s=45.
adj_path = BUILD / 'adjacency46.txt'
adj_path.write_text('\n'.join(' '.join(str((a >> j) & 1) for j in range(N)) for a in ADJ) + '\n')
reps_path = BUILD / 'connectivity_reps.txt'
with reps_path.open('w') as fh:
    for c in (3, 4):
        for r in RECS[c]:
            fh.write(str(c) + ' ' + ' '.join(map(str, r['C'])) + f' {r["cap"]}\n')
conn_exe = compile_source('c34_connectivity.cpp', 'c34_connectivity')
proc = subprocess.run([str(conn_exe), str(adj_path), str(reps_path), '8'],
                      check=True, text=True, capture_output=True)
(BUILD / 'connectivity.out').write_text(proc.stdout)
conn_data = {}
pairs_checked = 0
for line in proc.stdout.splitlines():
    if line.startswith('CONN '):
        t = line.split()
        c = int(t[4])
        ci = t.index('C')
        ui = t.index('U')
        C = tuple(map(int, t[ci + 1:ui]))
        cap = int(t[t.index('cap') + 1])
        flow_min = int(t[t.index('flow_min') + 1])
        np = int(t[t.index('nonadjacent_pairs') + 1])
        conn_data[(c, C)] = (cap, flow_min, int(t[ui + 1]),
                             int(t[t.index('mindeg') + 1]), np)
        pairs_checked += np
    elif line.startswith('FAIL '):
        raise AssertionError(line)
assert len(conn_data) == 158
assert pairs_checked == 73248
for key, r in REC_MAP.items():
    cap, flow_min, usize, mindeg, np = conn_data[key]
    assert cap == r['cap'] and flow_min >= cap and usize == r['U'].bit_count()
    assert mindeg >= cap and np > 0
print(f'exact max-flow connectivity passed for {len(conn_data)} orbits; '
      f'nonadjacent pairs={pairs_checked}; cap histogram={dict(sorted(Counter(r["cap"] for r in REC_MAP.values()).items()))}')

# Exact matrix-unit evaluation and simple-cross verification.
def eval_word_unit(word, mats):
    cur = 'I'
    for ch in word:
        x = mats[int(ch)]
        if cur == 'I':
            cur = x
        elif cur is None or x is None:
            return None
        else:
            r, c = divmod(cur, 3)
            s, t = divmod(x, 3)
            if c != s:
                return None
            cur = r * 3 + t
    return cur


def verify_cross(rec, C, T):
    C, T = set(C), set(T)
    assert C.isdisjoint(T) and rec['word_u'] in C and rec['word_v'] in T
    assert [k for k in range(5) if rec['u'][k] != rec['v'][k]] == [rec['j']]
    for w in C | T:
        eu = eval_word_unit(WORDS[w], rec['u'])
        ev = eval_word_unit(WORDS[w], rec['v'])
        if w == rec['word_u']:
            assert eu == rec['E'] and ev is None, (w, eu, ev, rec)
        elif w == rec['word_v']:
            assert ev == rec['E'] and eu is None, (w, eu, ev, rec)
        else:
            assert eu is None and ev is None, ('extra nonzero', w, eu, ev, rec)


def parse_cross_line(line):
    t = line.split()
    assert t[0] == 'CROSS' and t[1] == 'j' and t[3] == 'E'
    assert t[5] == 'word_u' and t[7] == 'word_v' and t[9] == 'u' and t[15] == 'v'
    rec = dict(j=int(t[2]), E=int(t[4]), word_u=int(t[6]), word_v=int(t[8]),
               u=list(map(int, t[10:15])), v=list(map(int, t[16:21])))
    cu, cv = t[22], t[24]
    assert t[21] == 'component_u' and t[23] == 'component_v'
    if cu == 'T':
        assert cv == 'C'
        rec['word_u'], rec['word_v'] = rec['word_v'], rec['word_u']
        rec['u'], rec['v'] = rec['v'], rec['u']
    else:
        assert cu == 'C' and cv == 'T'
    return rec


search_exe = compile_source('search_bridges.cpp', 'search_bridges')
search_counter = 0


def run_search(C, T, c, max_records):
    global search_counter
    search_counter += 1
    path = BUILD / f'search_support_{search_counter}.txt'
    path.write_text(' '.join(map(str, list(C) + list(T))) + '\n')
    proc = subprocess.run([str(search_exe), str(path), str(c), str(max_records)],
                          text=True, capture_output=True)
    assert proc.returncode == 0, (proc.stdout, proc.stderr)
    records = [parse_cross_line(line) for line in proc.stdout.splitlines() if line.startswith('CROSS ')]
    assert records
    return records, proc.stderr


def transport_record(rec, gi):
    g = PERMS[gi]
    u = [None] * 5
    v = [None] * 5
    for k in range(5):
        u[g[k]] = rec['u'][k]
        v[g[k]] = rec['v'][k]
    return dict(j=g[rec['j']], E=rec['E'], word_u=ACT[gi][rec['word_u']],
                word_v=ACT[gi][rec['word_v']], u=u, v=v)


ORBIT_MAPS = {}


def orbit_map(r):
    C = r['C']
    if C not in ORBIT_MAPS:
        out = {}
        for gi in range(N):
            target = tuple(sorted(ACT[gi][v] for v in C))
            out.setdefault(target, gi)
        assert set(out) == r['orbit'] and len(out) == r['mult']
        ORBIT_MAPS[C] = out
    return ORBIT_MAPS[C]


def no_singleton(T, J):
    return not any((FIBRE[j][v] & T).bit_count() == 1 for j in J for v in verts(T))


def linked(C, T, J):
    S = mask(C) | T
    return any((FIBRE[j][v] & S).bit_count() == 1 for j in J for v in verts(T))


def verify_transport(r, bridge, baseT, core_subset=False):
    C = r['C']
    baseT = baseT if isinstance(baseT, int) else mask(baseT)
    verify_cross(bridge, C, verts(baseT))
    assert connected(baseT)
    if core_subset:
        assert baseT & ~r['core'] == 0 and no_singleton(baseT, r['J'])
    checked = 0
    for target, gi in orbit_map(r).items():
        C2 = set(target)
        T2 = transform_mask(baseT, gi)
        br2 = transport_record(bridge, gi)
        ext2, U2, J2, core2, rounds2 = component_data(tuple(target))
        assert ext2 == r['ext'] and rounds2 == r['rounds']
        if core_subset:
            R2 = transform_mask(r['core'] & ~baseT, gi)
            assert T2 == (core2 & ~R2)
            assert no_singleton(T2, J2)
        elif baseT == r['U']:
            assert T2 == U2
        verify_cross(br2, C2, verts(T2))
        assert connected(T2)
        checked += 1
    assert checked == r['mult']
    return checked


# Exhaustive simple-cross census on the 56-word parent quad support.
base = REC_MAP[(4, BASE4)]
parent_records, parent_stderr = run_search(base['C'], verts(base['U']), 4, 1000)
assert len(parent_records) == 480
assert 'searched 2361960 ordered slice pairs; records 480' in parent_stderr
by_t_word = defaultdict(list)
for rec in parent_records:
    verify_cross(rec, base['C'], verts(base['U']))
    by_t_word[rec['word_v']].append(rec)
expected_t_words = {75, 77, 81, 83, 85, 87, 99, 101, 105, 107, 109, 111}
assert set(by_t_word) == expected_t_words
old101 = dict(j=4, E=7, word_u=1, word_v=101,
              u=[6, 1, 3, 1, 0], v=[6, 1, 3, 1, 8])
assert old101 in by_t_word[101]
selected_parent = {}
for w in sorted(by_t_word):
    selected_parent[w] = old101 if w == 101 else by_t_word[w][0]
assert selected_parent[105] == dict(j=0, E=1, word_u=1, word_v=105,
                                    u=[0, 2, 6, 1, 0], v=[4, 2, 6, 1, 0])
for w, rec in selected_parent.items():
    assert verify_transport(base, rec, base['U']) == 30
print('parent quad exhaustive simple-cross census: 480 ordered records, 12 T-side words')
print('12 selected parent bridges directly verified on all 30 transports (360 full-support checks)')
for w, rec in selected_parent.items():
    print('PARENT_BRIDGE', json.dumps(rec, sort_keys=True))

# Residual subsets of a terminal core.  Only sizes d=0 and d=1 are needed.
RESIDUAL_CACHE = {}


def residual_subsets(r, s):
    key = (s, r['c'], r['C'])
    if key in RESIDUAL_CACHE:
        return RESIDUAL_CACHE[key]
    t = s - r['c']
    d = r['core'].bit_count() - t
    assert d in (0, 1), (key, d)
    out = []
    for R in itertools.combinations(verts(r['core']), d):
        T = r['core'] & ~mask(R)
        if no_singleton(T, r['J']):
            out.append((R, T))
    RESIDUAL_CACHE[key] = out
    return out


# Exact support counts and a complete certificate assignment for every size.
EXPECTED_TOTALS = {
    45: {3: 51343758836120, 4: 1813047079560},
    46: {3: 14035069767960, 4: 474709227480},
    47: {3: 3439914657600, 4: 110382099360},
    48: {3: 749961372160, 4: 22576798260},
    49: {3: 144036825600, 4: 4013565120},
    50: {3: 24076938480, 4: 610756200},
    51: {3: 3449232040, 4: 77968800},
    52: {3: 414970680, 4: 8121750},
    53: {3: 40773960, 4: 663000},
    54: {3: 3142080, 4: 39780},
    55: {3: 178080, 4: 1560},
}
COUNT_ROWS = {}
for s in range(45, 56):
    for c in (3, 4):
        total = singleton = bridged = components = orbit_count = 0
        for r in RECS[c]:
            ext = r['ext']
            if ext > 120 - s:
                continue
            k = 120 - s - ext
            t = s - c
            assert k >= 0 and r['U'].bit_count() == t + k
            assert r['cap'] > k
            b = s - c
            assert b <= 73
            assert 46 * 46 * c * b < 405 * (120 - c) * (120 - b)
            mult = r['mult']
            per_component = math.comb(r['U'].bit_count(), k)
            subtotal = mult * per_component
            total += subtotal
            components += mult
            orbit_count += 1
            if c == 4 and r['C'] == BASE4:
                assert k == 56 - s and k <= 11
                if s == 55:
                    residuals = residual_subsets(r, s)
                    assert len(residuals) == 36 and per_component == 52
                    singleton += mult * (per_component - len(residuals))
                    bridged += mult * len(residuals)
                else:
                    # Twelve distinct T-side words: every k<=11 deletion
                    # leaves at least one selected simple-cross bridge intact.
                    assert len(selected_parent) == 12
                    bridged += subtotal
            elif ((c == 3 and s == 45 and r['C'] in C3_RESIDUAL) or
                  (c == 4 and s in (45, 46) and r['C'] in AB4)):
                residuals = residual_subsets(r, s)
                singleton += subtotal - mult * len(residuals)
                bridged += mult * len(residuals)
            else:
                assert t > r['core'].bit_count(), (s, c, r['C'], t, r['core'].bit_count())
                singleton += subtotal
        assert total == EXPECTED_TOTALS[s][c]
        assert singleton + bridged == total
        COUNT_ROWS[(s, c)] = dict(total=total, singleton=singleton, bridged=bridged,
                                  components=components, orbits=orbit_count)
        print(f'COUNT s={s} c={c} orbits={orbit_count} components={components} '
              f'total={total} singleton_assigned={singleton} bridge_assigned={bridged}')

# Direct size-55 c=3 enumeration on each of the two orbit representatives.
size55_c3 = 0
for r in RECS[3]:
    if r['ext'] > 65:
        continue
    k = 65 - r['ext']
    per = 0
    for R in itertools.combinations(verts(r['U']), k):
        T = r['U'] & ~mask(R)
        assert connected(T) and linked(r['C'], T, r['J'])
        per += 1
    assert per == math.comb(r['U'].bit_count(), k)
    size55_c3 += r['mult'] * per
    print(f'SIZE55_C3 C={[WORDS[v] for v in r["C"]]} ext={r["ext"]} mult={r["mult"]} '
          f'U={r["U"].bit_count()} core={r["core"].bit_count()} rounds={r["rounds"]} '
          f'per_component={per} transported={r["mult"] * per} all_connected_linked=1')
assert size55_c3 == 178080

# Direct size-55 c=4 census: 16 linked and 36 residual deletions per base quad.
r55 = base
res55 = residual_subsets(r55, 55)
assert len(res55) == 36
res55_map = {R: T for R, T in res55}
linked_deletions = []
for w in verts(r55['U']):
    T = r55['U'] & ~(1 << w)
    assert connected(T)
    if linked(r55['C'], T, r55['J']):
        linked_deletions.append(w)
    else:
        assert (w,) in res55_map
assert len(linked_deletions) == 16
old_bridge = selected_parent[101]
new_bridge = selected_parent[105]
old_count = new_count = 0
for R, T in res55:
    if R == (101,):
        new_count += verify_transport(r55, new_bridge, T, core_subset=True)
    else:
        assert 101 not in R
        old_count += verify_transport(r55, old_bridge, T, core_subset=True)
assert old_count == 1050 and new_count == 30
linked_count = 0
for w in linked_deletions:
    baseT = r55['U'] & ~(1 << w)
    for target, gi in orbit_map(r55).items():
        T2 = transform_mask(baseT, gi)
        g = PERMS[gi]
        J2 = [g[j] for j in r55['J']]
        assert linked(target, T2, J2)
        linked_count += 1
assert linked_count == 480
print(f'SIZE55_C4 C={[WORDS[v] for v in BASE4]} ext=64 mult=30 U=52 core=52 J={r55["J"]} '
      f'total=1560 connected=1560 singleton_linked={linked_count} '
      f'old_bridge_101={old_count} new_bridge_105={new_count}')
print('SIZE55_C4 residual deletion indices=', [R[0] for R, _ in res55])
print('SIZE55_C4 residual deletion words=', [WORDS[R[0]] for R, _ in res55])

# Search and directly verify every residual terminal-core bridge and transport.
bridge46 = {}
residual_total_c3_45 = 0
for r in RECS[3]:
    if r['C'] not in C3_RESIDUAL:
        continue
    residuals = residual_subsets(r, 45)
    assert len(residuals) == 1 and residuals[0][0] == ()
    T = residuals[0][1]
    records, _ = run_search(r['C'], verts(T), 3, 1)
    br = records[0]
    residual_total_c3_45 += verify_transport(r, br, T, core_subset=True)
    print(f'RESIDUAL s=45 c=3 C={r["C"]} words={[WORDS[v] for v in r["C"]]} '
          f'ext={r["ext"]} mult={r["mult"]} U={r["U"].bit_count()} core={r["core"].bit_count()} '
          f'J={r["J"]} rounds={r["rounds"]} bridge={json.dumps(br, sort_keys=True)}')
assert residual_total_c3_45 == 400

residual_total_c4_46 = 0
for r in RECS[4]:
    if r['C'] not in AB4:
        continue
    residuals = residual_subsets(r, 46)
    assert len(residuals) == 1 and residuals[0][0] == ()
    T = residuals[0][1]
    records, _ = run_search(r['C'], verts(T), 4, 1)
    br = records[0]
    bridge46[r['C']] = br
    residual_total_c4_46 += verify_transport(r, br, T, core_subset=True)
    print(f'RESIDUAL s=46 c=4 C={r["C"]} ext={r["ext"]} mult={r["mult"]} '
          f'core={r["core"].bit_count()} J={r["J"]} bridge={json.dumps(br, sort_keys=True)}')
assert residual_total_c4_46 == 120
assert bridge46[(0, 2, 6, 8)]['word_v'] == 43
assert bridge46[(0, 2, 6, 12)]['word_v'] == 46

residual_total_c4_45 = 0
exceptional = []
for r in RECS[4]:
    if r['C'] not in AB4:
        continue
    residuals = residual_subsets(r, 45)
    assert len(residuals) == 10
    deletion_indices = [R[0] for R, _ in residuals]
    expected = ([44, 45, 68, 69, 90, 91, 104, 105, 110, 111]
                if r['C'] == (0, 2, 6, 8) else
                [44, 45, 46, 47, 64, 88, 104, 105, 106, 107])
    assert deletion_indices == expected
    for R, T in residuals:
        br = bridge46[r['C']]
        if br['word_v'] in R:
            records, _ = run_search(r['C'], verts(T), 4, 1)
            br = records[0]
            exceptional.append((r['C'], R, br))
        residual_total_c4_45 += verify_transport(r, br, T, core_subset=True)
    print(f'RESIDUAL s=45 c=4 C={r["C"]} mult={r["mult"]} residual_deletions={deletion_indices} '
          f'residual_words={[WORDS[w] for w in deletion_indices]}')
assert residual_total_c4_45 == 1200
assert len(exceptional) == 1
Cexc, Rexc, bexc = exceptional[0]
assert Cexc == (0, 2, 6, 12) and Rexc == (46,) and bexc['word_v'] == 44
print('RESIDUAL s=45 c=4 exceptional', Cexc, Rexc, json.dumps(bexc, sort_keys=True))
print('residual transported totals: c3_s45=400 c4_s46=120 c4_s45=1200; all direct checks passed')

# The exact scope wall of this package: at s=44 the parent quad has k=12,
# so the 12-word pigeonhole cover no longer guarantees a surviving bridge;
# the four c=3 terminal cores and the two c=4 cores also require d=1 censuses.
assert 56 - 44 == 12
for r in RECS[3]:
    if r['C'] in C3_RESIDUAL:
        assert r['core'].bit_count() - (44 - 3) == 1
for r in RECS[4]:
    if r['C'] in AB4:
        assert r['core'].bit_count() - (44 - 4) == 2
print('scope wall: sizes 45..55 proved; no size-44 claim (parent cover k=12; new core-deletion censuses)')
print('=== ALL BD-14 PART-8 C=3,4 EXACT CHECKS PASSED (SIZES 45--55) ===')
