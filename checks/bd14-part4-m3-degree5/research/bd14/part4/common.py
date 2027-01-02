#!/usr/bin/env python3
"""Common exact definitions for BD-14 part 4 (integer/rational only)."""
import itertools, csv
from collections import defaultdict
from fractions import Fraction
from math import gcd, lcm
from pathlib import Path
import sympy as sp
from sympy.matrices.normalforms import smith_normal_form

HERE = Path(__file__).resolve().parent
ROOT = next(p for p in HERE.parents if (p / 'research/bd14/part2/templates_m3_d5.tsv').is_file())
TEMPLATES = ROOT / 'research/bd14/part2/templates_m3_d5.tsv'

P5 = list(itertools.permutations(range(5)))
W5 = [''.join(map(str, p)) for p in P5]
IDX = {w: i for i, w in enumerate(W5)}
P4 = list(itertools.permutations(range(4)))

def inv(p):
    q = [0]*5
    for i, x in enumerate(p):
        q[x] = i
    return tuple(q)

def pw(s):
    return tuple(map(int, s))

def rel(p, q):
    ip = inv(p)
    return tuple(ip[x] for x in q)

rows = list(csv.DictReader(open(TEMPLATES), delimiter='\t'))
assert len(rows) == 38
base = {pw(r['delta']) for r in rows}
A = base | {inv(d) for d in base}
assert len(A) == 42

ADJ = [[False]*120 for _ in range(120)]
for i in range(120):
    for k in range(120):
        if i != k and rel(P5[i], P5[k]) in A:
            ADJ[i][k] = True

def pair_components(S):
    """S: list of word strings or indices. Returns components as sorted lists of indices into S."""
    n = len(S)
    ids = [IDX[w] if isinstance(w, str) else w for w in S]
    par = list(range(n))
    def find(x):
        while par[x] != x:
            par[x] = par[par[x]]
            x = par[x]
        return x
    for i in range(n):
        for j in range(i+1, n):
            if ADJ[ids[i]][ids[j]]:
                a, b = find(i), find(j)
                if a != b:
                    par[a] = b
    out = defaultdict(list)
    for i in range(n):
        out[find(i)].append(i)
    return sorted(out.values(), key=lambda c: (len(c), c))

def delete(w, syms):
    return ''.join(c for c in w if c not in syms)

_d2_cache = {}
def D2_rows(a, b):
    key = (tuple(sorted(a)), tuple(sorted(b)))
    if key in _d2_cache:
        return _d2_cache[key]
    out = []
    for j in key[0]:
        for k in key[1]:
            rem = [c for c in '01234' if c not in (str(j), str(k))]
            for u in [''.join(p) for p in itertools.permutations(rem)]:
                row = [0]*120
                for i, w in enumerate(W5):
                    # delete symbols j,k; u has remaining symbols already standardized to their actual letters
                    if delete(w, {str(j), str(k)}) == u:
                        row[i] = 1
                out.append(row)
    _d2_cache[key] = out
    return out

CUTS = []
for mask in range(1, 31):
    aa = [i for i in range(5) if (mask >> i) & 1]
    bb = [i for i in range(5) if not ((mask >> i) & 1)]
    if 0 in aa and bb:
        CUTS.append((tuple(aa), tuple(bb)))
assert len(CUTS) == 15

def canonical_nullspace(rows_sub, n):
    """Exact Q nullspace of integer matrix rows x n, returned as canonical primitive integer vectors."""
    if not rows_sub:
        out = []
        for j in range(n):
            v = [0]*n; v[j] = 1; out.append(v)
        return out
    M = sp.Matrix(rows_sub)
    ns = M.nullspace()
    out = []
    for v in ns:
        L = 1
        for x in v:
            L = sp.ilcm(L, sp.denom(x))
        ints = [int(x*L) for x in v]
        g = 0
        for x in ints:
            g = gcd(g, abs(x))
        ints = [int(x//g) for x in ints]
        first = next(x for x in ints if x)
        if first < 0:
            ints = [-x for x in ints]
        out.append(ints)
    return out

def cut_submatrix(S, a, b):
    cols = [IDX[w] if isinstance(w, str) else w for w in S]
    rr = D2_rows(tuple(a), tuple(b))
    return [[row[c] for c in cols] for row in rr]

def cut_nullspace_basis(S, a, b):
    return canonical_nullspace(cut_submatrix(S, a, b), len(S))

def unit_snf(M):
    """True iff every nonzero Smith invariant factor of integer matrix M is +-1 (or M has no entries)."""
    if M.rows == 0 or M.cols == 0:
        return True
    Sm = smith_normal_form(M, domain=sp.ZZ)
    for ii in range(min(Sm.rows, Sm.cols)):
        vv = int(Sm[ii, ii])
        if vv not in (0, 1, -1):
            return False
    return True

def fails_partner(S):
    for s in S:
        for j in range(5):
            sj = ''.join(c for c in s if c != str(j))
            if not any(t != s and ''.join(c for c in t if c != str(j)) == sj for t in S):
                return True, (s, j)
    return False, None

# minimum kernel cores from part 3 (global representatives)
MIN_KERNEL_BASES = [
    (['01234','01324','01423','01432','10234','10324','10423','10432'],
     [-1,1,1,-1,1,-1,-1,1]),
    (['01234','01243','02134','02143','12340','12430','21340','21430'],
     [1,-1,-1,1,-1,1,1,-1]),
]

def all_min_kernel_supports():
    """The 90 minimum kernel supports (as frozensets of word strings) by S5 relabeling of the two bases."""
    out = set()
    for words, coeff in MIN_KERNEL_BASES:
        for rev in (False, True):
            ws = [w[::-1] for w in words] if rev else list(words)
            for perm in itertools.permutations(range(5)):
                T = frozenset(''.join(str(perm[int(c)]) for c in w) for w in ws)
                out.add(T)
    return out

def relabel_words(S, perm):
    return tuple(sorted(''.join(str(perm[int(c)]) for c in w) for w in S))

def canonical_orbit(S, use_reversal=True):
    best = None
    for perm in itertools.permutations(range(5)):
        T = relabel_words(S, perm)
        if best is None or T < best:
            best = T
        if use_reversal:
            R = tuple(sorted(w[::-1] for w in T))
            if R < best:
                best = R
    return best
