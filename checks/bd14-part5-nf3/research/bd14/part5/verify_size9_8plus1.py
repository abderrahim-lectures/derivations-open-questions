#!/usr/bin/env python3
"""Exact certificate: degree-5 supports of size 9 with pair-graph component
type 8+1 are rigid over every field.

Result (all fields, all characteristics):
  Let F be any field, f,g in P_5(F), S = supp(f).  Suppose the induced
  42-delta pair graph G_A[S] has exactly two connected components, of sizes
  8 and 1 (equivalently, S = {s} union D with s pair-isolated from D and D
  pair-connected).  Then
        Z_{M_3(F)}(f) subseteq Z_{M_3(F)}(g)  ==>  g = lambda f
  for some lambda in F.

Proof reduction:
  * If some u in D is a singleton deletion fibre of D_j on S (for some j),
    the singleton-contraction lemma (Lemma A in size9_8plus1_proof.md)
    gives g = lambda f.
  * Otherwise every u in D has an S-partner for every j: either another
    word of D with the same j-deletion, or the word s itself when the
    j-deletion agrees with s.  After relabelling the word s to 01234,
    the exhaustive DFS below shows that exactly 19 sets D satisfy this
    condition; all are the minimum kernel cores from part 3 (contraction
    kernel dimension 1, vector all +-1, pair-connected, partner-closed).
    Hence S lies in the part-3 class C_9 = {size 9, pair graph
    disconnected, K cap P[S] != 0}, for which part 3 proved rigidity over
    every field.  (No reproof of C_9 is included here; the script verifies
    the membership hypothesis K cap P[S] != 0 directly.)

Only integer arithmetic and exact rational RREF are used; no floating point,
no randomness.  Run:
    python3 verify_size9_8plus1.py
"""
import itertools
from collections import defaultdict
from fractions import Fraction

# ---------------------------------------------------------------------------
# 1. Certified 42-delta pair graph of part 1 (38 templates + inverses).
# ---------------------------------------------------------------------------
DELTAS_38 = [
    "04231", "02134", "20134", "10234", "02341", "01324", "01423", "01243",
    "01432", "40123", "04123", "03214", "31204", "30124", "13204", "12304",
    "20143", "02143", "21034", "10243", "10324", "30214", "10342", "04213",
    "02314", "03124", "04321", "32104", "02431", "34210", "31024", "03241",
    "10423", "43201", "04132", "21304", "10432", "21043",
]
assert len(DELTAS_38) == 38 and len(set(DELTAS_38)) == 38

def inv(p):
    q = [0]*len(p)
    for i, x in enumerate(p):
        q[x] = i
    return tuple(q)

def rel(p, q):
    ip = inv(p)
    return tuple(ip[x] for x in q)

def pstr(p):
    return "".join(map(str, p))

A = {tuple(map(int, d)) for d in DELTAS_38}
A_sym = set(A) | {inv(d) for d in A}
assert len(A_sym) == 42
# The four adjacent transpositions are present.
for d in ["10234", "02134", "01324", "01243"]:
    assert tuple(map(int, d)) in A_sym

P = list(itertools.permutations(range(5)))
PID = {p: i for i, p in enumerate(P)}
N = 120
adj = [set() for _ in range(N)]
for i, p in enumerate(P):
    for k, q in enumerate(P):
        if i != k and rel(p, q) in A_sym:
            adj[i].add(k)
assert all(len(adj[i]) == 42 for i in range(N))

def components(S):
    unseen = set(S)
    out = []
    while unseen:
        root = min(unseen); unseen.remove(root)
        stack = [root]; comp = []
        while stack:
            u = stack.pop(); comp.append(u)
            for v in list(unseen):
                if v in adj[u]:
                    unseen.remove(v); stack.append(v)
        out.append(tuple(sorted(comp)))
    return sorted(out, key=lambda c: (-len(c), c))

# ---------------------------------------------------------------------------
# 2. Deletion words, partners, and kernel K = cap_j ker D_j.
# ---------------------------------------------------------------------------
def delword(p, j):
    # delete symbol j and standardize the remaining 4 symbols to 0..3
    return tuple(x - 1 if x > j else x for x in p if x != j)

partners = [[[] for _ in range(5)] for _ in range(N)]
for j in range(5):
    buckets = defaultdict(list)
    for i, p in enumerate(P):
        buckets[delword(p, j)].append(i)
    for b in buckets.values():
        assert len(b) == 5
        for i in b:
            partners[i][j] = [t for t in b if t != i]

def rref_frac(rows, n):
    """Exact rational RREF; returns pivot columns and reduced nonzero rows."""
    M = [[Fraction(x) for x in row] for row in rows if any(x != 0 for x in row)]
    m = len(M); r = 0; pivots = []
    for c in range(n):
        piv = None
        for i in range(r, m):
            if M[i][c] != 0:
                piv = i; break
        if piv is None:
            continue
        M[r], M[piv] = M[piv], M[r]
        invp = M[r][c]
        if invp != 1:
            M[r] = [x/invp for x in M[r]]
        for i in range(m):
            if i != r and M[i][c] != 0:
                f = M[i][c]; Mi, Mr = M[i], M[r]
                M[i] = [Mi[t] - f*Mr[t] for t in range(n)]
        pivots.append(c); r += 1
        if r == m:
            break
    return pivots, M[:r]

def kernel_basis_frac(rows, n):
    pivots, R = rref_frac(rows, n)
    free = [c for c in range(n) if c not in pivots]
    basis = []
    for f in free:
        v = [Fraction(0)]*n; v[f] = Fraction(1)
        for ri, pc in enumerate(pivots):
            v[pc] = -R[ri][f]
        basis.append(v)
    return basis

def contraction_matrix(D):
    rows = []
    for j in range(5):
        buckets = defaultdict(list)
        for ci, w in enumerate(D):
            buckets[delword(P[w], j)].append(ci)
        for b in buckets.values():
            row = [0]*len(D)
            for ci in b:
                row[ci] += 1
            rows.append(row)
    return rows

s = PID[(0, 1, 2, 3, 4)]      # identity word 01234
nonnbr = sorted(set(range(N)) - {s} - adj[s])
assert len(nonnbr) == 77

# ---------------------------------------------------------------------------
# 3. Exhaustive DFS for D (size 8) satisfying the near-partner condition:
#    for every u in D and every j, either delword(u,j)==delword(s,j), or
#    some v in D\{u} has delword(v,j)==delword(u,j).
#
# Completeness of the DFS: pick the least element r of D first.  At a state
# S subseteq D, if some u in S has an unmet requirement (no partner in S and
# no match with s), any valid D must contain at least one candidate partner
# v in D; all such v >= r are branched on.  Once every requirement of S is
# met, S is closed; if |S|<8, choose the next root v in D\S in increasing
# order (any valid D is reached through its roots in this order).  Every
# branch only appends elements >= r, so no valid D is missed; duplicates
# are removed by storing frozensets.
# ---------------------------------------------------------------------------
def req_cands(u, j):
    if delword(P[u], j) == delword(P[s], j):
        return None  # requirement satisfied by the isolated word s
    return [v for v in partners[u][j] if v in nonnbr]

nonnbr_set = set(nonnbr)
DS = set()
nodes = [0]

def search(S, inS, minel, lastroot):
    nodes[0] += 1
    if len(S) > 8:
        return
    unmet = None
    for u in S:
        for j in range(5):
            cand = req_cands(u, j)
            if cand is None:
                continue
            if not any(v in inS for v in cand):
                unmet = (u, j, cand); break
        if unmet is not None:
            break
    if unmet is not None:
        if len(S) >= 8:
            return
        u, j, cand = unmet
        for v in cand:
            if v in inS or v < minel:
                continue
            S.append(v); inS.add(v)
            search(S, inS, minel, lastroot)
            inS.remove(v); S.pop()
        return
    # Closed
    if len(S) == 8:
        DS.add(frozenset(S)); return
    # Add the next root in increasing order.
    absent = [v for v in nonnbr if v not in inS and v > lastroot]
    for v in absent:
        S.append(v); inS.add(v)
        search(S, inS, minel, v)
        inS.remove(v); S.pop()

for r in nonnbr:
    search([r], {r}, r, r)

assert len(DS) == 19, len(DS)

# ---------------------------------------------------------------------------
# 3b. Independent cross-check against the part-3 minimum kernel cores.
# The two base cores h1,h2 from part 3 (size9_proof.md) generate the 90
# minimum kernel supports under S5 relabelling x reversal.  Translating each
# isolated extension to put the isolated word at 01234 must reproduce the
# same 19 D sets.
# ---------------------------------------------------------------------------
H1W = "01234 01324 01423 01432 10234 10324 10423 10432".split()
H1C = [-1, 1, 1, -1, 1, -1, -1, 1]
H2W = "01234 01243 02134 02143 12340 12430 21340 21430".split()
H2C = [1, -1, -1, 1, -1, 1, 1, -1]

def check_kernel(ws, cs):
    D = [PID[tuple(map(int, w))] for w in ws]
    assert len(set(D)) == 8 and all(abs(c) == 1 for c in cs)
    for j in range(5):
        sums = defaultdict(int)
        for w, c in zip(D, cs):
            sums[delword(P[w], j)] += c
        assert all(v == 0 for v in sums.values())

check_kernel(H1W, H1C)
check_kernel(H2W, H2C)

SYMS = list(itertools.permutations(range(5)))
def relabel_support(S, pi):
    return tuple(sorted(PID[tuple(pi[x] for x in P[i])] for i in S))
def reverse_support(S):
    return tuple(sorted(PID[P[i][::-1]] for i in S))

cores = set()
for ws in (H1W, H2W):
    C = tuple(sorted(PID[tuple(map(int, w))] for w in ws))
    for revflag in (False, True):
        Cr = reverse_support(C) if revflag else C
        for pi in SYMS:
            cores.add(relabel_support(Cr, pi))
assert len(cores) == 90

DS_from_cores = set()
for C in cores:
    for t in range(N):
        if t in C:
            continue
        if any(u in adj[t] for u in C):
            continue
        # left relabelling pi maps word t to identity 01234: pi(P[t][k])=k
        pi = inv(P[t])
        T = relabel_support(tuple(C) + (t,), pi)
        assert s in T
        DS_from_cores.add(frozenset(i for i in T if i != s))
assert len(DS_from_cores) == 19
assert DS_from_cores == DS
print("independent core cross-check: h1,h2 in K; 90 minimum cores; translated isolated extensions = 19 D (matches DFS exactly)")

# ---------------------------------------------------------------------------
# 4. Verify that all 19 supports S={s} union D lie in part-3 class C_9.
# ---------------------------------------------------------------------------
print("M3 degree-5 pair graph: 38 templates, 42 symmetric deltas, 120 vertices, degree 42")
print("word s = 01234; non-neighbors of s:", len(nonnbr))
print("near-partner DFS nodes:", nodes[0], "; exact D count:", len(DS))
summary = []
for idx, Df in enumerate(sorted(DS, key=lambda x: tuple(sorted(x)))):
    D = sorted(Df)
    words = [pstr(P[i]) for i in D]
    # s pair-isolated from D (automatic from D subset nonnbr, check)
    assert all(s not in adj[u] for u in D)
    comps = components(D)
    assert len(comps) == 1, (idx, "D not pair-connected")
    # D itself is partner-closed (verified for all 19)
    pc = all(
        any(v in Df and v != u for v in partners[u][j])
        for u in D for j in range(5)
    )
    assert pc, (idx, "D not partner-closed")
    # Contraction kernel on D: exact rational nullspace of the 5 contraction maps
    rows = contraction_matrix(D)
    basis = kernel_basis_frac(rows, 8)
    rank = 8 - len(basis)
    assert len(basis) == 1 and rank == 7
    h = basis[0]
    assert all(x != 0 for x in h) and all(abs(x) == 1 for x in h)
    # Explicitly check h is in K = cap_j ker D_j over Z
    for j in range(5):
        sums = defaultdict(int)
        for ci, w in enumerate(D):
            sums[delword(P[w], j)] += int(h[ci])
        assert all(v == 0 for v in sums.values())
    # S = {s} union D is pair-disconnected with component sizes 8 and 1
    Sset = set(D) | {s}
    compsS = components(Sset)
    assert [len(c) for c in compsS] == [8, 1]
    # K cap P[S] != 0: h (extended by 0 at s) is a nonzero element of K
    # supported in S.  Hence S is in C_9 by definition.
    summary.append((idx, words, rank, h))
    print(f"D {idx:02d}: {' '.join(words)} | pair-connected=True | partner-closed=True | "
          f"rank(D_j|D)={rank} | K-kernel=1D all+-1")

print("All 19 translated supports S={01234}+D are pair-disconnected (8+1) and have K cap P[S] != 0,")
print("so they belong to the part-3 C_9 class (rigid over every field).")
print("THEOREM CERTIFIED: over every field, degree-5 supports |S|=9 with pair-graph component type 8+1 satisfy Z(f)<=Z(g) => g=lambda f.")
