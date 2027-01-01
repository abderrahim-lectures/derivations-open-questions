#!/usr/bin/env python3
"""Exact verification for the M3 degree-5 all-five-supports theorem (m5, d10).

What is checked here:
1. The 38 part-1 strong templates (via copied verify_m3_d5_templates.py) give 42 deltas.
2. A standalone exact search proves: if h in P_5(F) satisfies D_j h = 0 for all
   j (D_j substitutes x_j = I), and h != 0, then |supp(h)| >= 8.  Consequently
   K cap P[S] = 0 for every support S with |S| <= 7, over every field.
3. bad1440.txt (produced by scan5.cpp) contains 1440 uncovered 5-supports with
   disconnected forced-edge graph; it splits into 12 orbits of size 120 under
   variable relabeling.  Each orbit has A-graph component partition 4+1; for
   each representative the linear condition matrix for the 4+1 contraction
   argument has rank 4 with an explicit 4x4 minor determinant +-1 (hence rank 4
   in every characteristic), and nullspace exactly the coordinate of the
   isolated word.
4. A size-6 uncovered support exists, documenting why settling 5-supports does
   not trivially settle larger supports; and an explicit nonzero K-vector of
   minimal support size 8 is verified (sharpness of the support bound).
Exact integer/rational arithmetic only.
"""
import csv
import itertools
import math
from collections import defaultdict, deque
from pathlib import Path
import sympy as sp

HERE = Path(__file__).resolve().parent
PERMS = list(itertools.permutations(range(5)))
PID = {p: i for i, p in enumerate(PERMS)}
P4 = sorted(itertools.permutations(range(4)))
IDX4 = {p: i for i, p in enumerate(P4)}
P3 = sorted(itertools.permutations(range(3)))
IDX3 = {p: i for i, p in enumerate(P3)}

def pstr(p):
    return "".join(map(str, p))

def delword4(p, j):
    return tuple((x - 1 if x > j else x) for x in p if x != j)

# ---------- 1. deltas and A-graph ----------
rows = list(csv.DictReader((HERE / "templates_m3_d5.tsv").open(newline=""), delimiter="\t"))
assert len(rows) == 38
base = {r["delta"] for r in rows}
def invstr(d):
    out = [0] * 5
    for i, x in enumerate(d):
        out[int(x)] = i
    return "".join(map(str, out))
A = set(base)
for d in base:
    A.add(invstr(d))
assert len(A) == 42
A = {tuple(map(int, d)) for d in A}
adj = [set() for _ in range(120)]
for i, p in enumerate(PERMS):
    ip = [0] * 5
    for r, x in enumerate(p):
        ip[x] = r
    for k, q in enumerate(PERMS):
        if i == k:
            continue
        d = tuple(ip[q[r]] for r in range(5))
        if d in A:
            adj[i].add(k)

def components(S):
    S = set(S)
    seen = set()
    out = []
    for s in S:
        if s in seen:
            continue
        c = []
        stack = [s]
        seen.add(s)
        while stack:
            u = stack.pop()
            c.append(u)
            for v in adj[u]:
                if v in S and v not in seen:
                    seen.add(v)
                    stack.append(v)
        out.append(tuple(sorted(c)))
    out.sort(key=lambda c: (-len(c), c))
    return out

# delcode for D_j
delcode = [[None] * 5 for _ in range(120)]
for i, p in enumerate(PERMS):
    for j in range(5):
        delcode[i][j] = tuple(x for x in p if x != j)

def is_uncovered_part1(S):
    if len(components(S)) == 1:
        return False
    for j in range(5):
        if len({delcode[i][j] for i in S}) == len(S):
            return False
    return True

# pair fibers for forced edges
pairfiber = {}
for j in range(5):
    for k in range(j + 1, 5):
        codes = {}
        fid = [0] * 120
        for i, p in enumerate(PERMS):
            rem = sorted(x for x in range(5) if x not in (j, k))
            rank = {v: r for r, v in enumerate(rem)}
            key = tuple(rank[x] for x in p if x not in (j, k))
            if key not in codes:
                codes[key] = len(codes)
            fid[i] = codes[key]
        assert len(codes) == 6
        pairfiber[(j, k)] = fid

def forced_edges(S):
    E = []
    for (j, k), fid in pairfiber.items():
        cnt = defaultdict(int)
        for s in S:
            cnt[fid[s]] += 1
        if any(v == 1 for v in cnt.values()):
            E.append((j, k))
    return E

def connected_on_5(E):
    g = [set() for _ in range(5)]
    for j, k in E:
        g[j].add(k)
        g[k].add(j)
    seen = {0}
    stack = [0]
    while stack:
        u = stack.pop()
        for v in g[u]:
            if v not in seen:
                seen.add(v)
                stack.append(v)
    return len(seen) == 5

print("== 1. Part-1 templates ==")
print("38 templates give 42 symmetric deltas; A-Cayley graph degree:",
      sorted({len(x) for x in adj}))

# ---------- 2. K support bound: no nonempty partner-closed support of size <= 7 ----------
# Necessary condition for h in K=cap ker D_j with support S:
# for every s in S and j in 0..4 there is t != s in S with del_j(t)=del_j(s).
partners = [[[] for _ in range(5)] for _ in range(120)]
for j in range(5):
    buckets = defaultdict(list)
    for i, p in enumerate(PERMS):
        buckets[tuple(x for x in p if x != j)].append(i)
    for lst in buckets.values():
        assert len(lst) == 5
        for i in lst:
            partners[i][j] = [t for t in lst if t != i]
            assert len(partners[i][j]) == 4

def find_partner_support(maxk, all_starts=False):
    """Exact DFS: is there S with 1<=|S|<=maxk, id in S (or any start),
    satisfying the necessary j-partner closure property?"""
    starts = range(120) if all_starts else [0]
    total_nodes = 0
    for start in starts:
        S = [start]
        inS = {start}
        found = [None]
        nodes = [0]
        def dfs(depth):
            nodes[0] += 1
            bi = bj = None
            # deterministic first unsatisfied (i,j)
            for i in S:
                for j in range(5):
                    if not any(t in inS for t in partners[i][j]):
                        bi, bj = i, j
                        break
                if bi is not None:
                    break
            if bi is None:
                found[0] = tuple(sorted(S))
                return
            if depth == maxk:
                return
            for t in partners[bi][bj]:
                if t in inS:
                    continue
                inS.add(t)
                S.append(t)
                dfs(depth + 1)
                S.pop()
                inS.remove(t)
                if found[0] is not None:
                    return
        dfs(1)
        total_nodes += nodes[0]
        if found[0] is not None:
            return found[0], total_nodes
    return None, total_nodes

print("\n== 2. Kernel K = cap_j ker D_j: minimum support = 8 ==")
# WLOG fix 01234 in S: any nonempty S can be moved by variable relabelling so
# one chosen element becomes 01234. Also independently scan all 120 starts.
nodes_by_k = {}
for k in range(2, 8):
    sol, nodes = find_partner_support(k, all_starts=False)
    nodes_by_k[k] = nodes
    assert sol is None, (k, sol)
# independent sanity check over all starts for k=7 (slower but still tiny)
sol_all, nodes_all = find_partner_support(7, all_starts=True)
assert sol_all is None
print("no nonempty partner-closed support of size <=7")
print("DFS node counts (fixed start 01234), k=2..7:", [nodes_by_k[k] for k in range(2, 8)])
print("independent all-120-starts check for k=7:", nodes_all, "nodes, result none")
sol8, nodes8 = find_partner_support(8, all_starts=False)
assert sol8 is not None and len(sol8) == 8
print("size-8 partner-closed support found:", [pstr(PERMS[i]) for i in sol8], "(nodes", nodes8, ")")

# Verify K vector on that support and that support is A-connected (sharpness).
S8 = list(sol8)
assert len(components(S8)) == 1
M8 = sp.zeros(120, 8)
for j in range(5):
    for col, ii in enumerate(S8):
        M8[j * 24 + IDX4[delword4(PERMS[ii], j)], col] = 1
assert M8.rank() == 7
ns8 = M8.nullspace()
assert len(ns8) == 1
v8 = list(ns8[0])
# scale to primitive integer vector
den = 1
for x in v8:
    den = math.lcm(den, int(sp.fraction(x)[1]))
v8i = [int(x * den) for x in v8]
g8 = 0
for x in v8i:
    g8 = math.gcd(g8, abs(x))
v8i = [x // g8 for x in v8i]
print("K vector on size-8 support (primitive):", v8i)
print("size-8 support A-components sizes:", [len(c) for c in components(S8)])

# ---------- 3. bad1440 structure and 12 representatives ----------
print("\n== 3. The 1440 forced-disconnected uncovered 5-supports ==")
bad_lines = [ln.split() for ln in (HERE / "bad1440.txt").read_text().strip().splitlines()]
bad = [tuple(sorted(PID[tuple(map(int, w))] for w in ws)) for ws in bad_lines]
assert len(bad) == 1440 and len(set(bad)) == 1440
# exact left S5 orbit decomposition
def relabel(S, pi):
    return tuple(sorted(PID[tuple(pi[x] for x in PERMS[i])] for i in S))

syms5 = list(itertools.permutations(range(5)))
orbits = {}
for S in bad:
    can = min(relabel(S, pi) for pi in syms5)
    orbits.setdefault(can, []).append(S)
orbit_sizes = sorted(len(v) for v in orbits.values())
print("left S_5 orbits:", len(orbits), "sizes:", orbit_sizes)
assert len(orbits) == 12 and orbit_sizes == [120] * 12
# every bad support really is uncovered by part 1 and forced-disconnected
assert all(is_uncovered_part1(S) for S in bad)
assert all(not connected_on_5(forced_edges(S)) for S in bad)

reps = sorted(orbits.keys())
for ri, can in enumerate(reps):
    S = list(can)
    comps = components(S)
    assert [len(c) for c in comps] == [4, 1], (ri, comps)
    C = list(comps[0])
    iso = comps[1][0]
    # order columns as C (4) followed by isolated word
    order = C + [iso]
    Sstr = [pstr(PERMS[i]) for i in order]
    # Build condition matrix: for each j, for every 4-word q != D_j(iso),
    # coefficient of w_q in D_j f must vanish if all D_j f are supported on
    # the single word D_j(iso) (i.e. no j separates).
    rowsM = []
    for j in range(5):
        tau = delword4(PERMS[iso], j)
        terms = defaultdict(list)
        for idx, s in enumerate(order):
            q = delword4(PERMS[s], j)
            terms[q].append(idx)
        for q, lst in sorted(terms.items()):
            if q == tau:
                continue
            r = [0] * 5
            for idx in lst:
                r[idx] = 1
            rowsM.append(tuple(r))
    rowsM = sorted(set(rowsM))
    M = sp.Matrix(rowsM)
    assert M.rank() == 4
    # find explicit 4x4 minor with det +-1 over all row/column choices
    unit = None
    for rc in itertools.combinations(range(len(rowsM)), 4):
        for cc in itertools.combinations(range(5), 4):
            sub = sp.Matrix([[rowsM[i][j] for j in cc] for i in rc])
            det = int(sub.det())
            if abs(det) == 1:
                unit = (rc, cc, det)
                break
        if unit:
            break
    assert unit is not None, ri
    ns = M.nullspace()
    assert len(ns) == 1 and list(ns[0]) == [0, 0, 0, 0, 1], (ri, ns)
    # forced graph missing edges: print mask summary
    FE = forced_edges(S)
    # verify singleton iso is isolated in A-graph
    assert all(iso not in adj[c] for c in C)
    print(f"rep {ri:2d}: {Sstr}  C-size=4 iso={pstr(PERMS[iso])}  "
          f"forced_edges={len(FE)}  rank=4  unit_minor det={unit[2]} at rows{unit[0]} cols{unit[1]}")

# ---------- 4. larger-support wall examples ----------
print("\n== 4. Larger-support wall ==")
S0 = tuple(sorted(PID[tuple(map(int, w))] for w in ["01234", "01243", "01324", "03412", "10234"]))
assert is_uncovered_part1(S0)
# count one-vertex extensions that remain uncovered by part 1
ext_total = 0
ext_unc = 0
example6 = None
for v in range(120):
    if v in S0:
        continue
    ext_total += 1
    T = tuple(sorted(S0 + (v,)))
    if is_uncovered_part1(T):
        ext_unc += 1
        if example6 is None:
            example6 = T
print("S0={01234,01243,01324,03412,10234}: uncovered:", is_uncovered_part1(S0))
print(f"one-vertex extensions of S0 uncovered by part-1 criteria: {ext_unc}/{ext_total}")
print("example size-6 uncovered support:", [pstr(PERMS[i]) for i in example6])
print("its forced-edge graph connected:", connected_on_5(forced_edges(example6)))
print("NOTE: supports of size >=6 are untouched by the all-five-support theorem;")
print("for |S|>=8 the K-ambiguity can be nonzero (size-8 K vector above).")
print("\nALL PART2 M5 VERIFICATION CHECKS PASSED")
