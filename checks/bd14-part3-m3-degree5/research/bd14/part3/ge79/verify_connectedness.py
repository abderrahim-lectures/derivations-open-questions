#!/usr/bin/env python3
"""Exact certificate for the optimal BD-14 degree-5 pair-graph threshold.

No floating-point evaluation, numerical eigenvalue routine, or randomness is
used.  SymPy charpoly and real_roots use exact integer/rational arithmetic;
root comparisons are exact algebraic comparisons.
"""
import csv
import itertools
from pathlib import Path
import sympy as sp

HERE = Path(__file__).resolve().parent
ROOT = next(parent for parent in HERE.parents if (parent / 'research/bd14/templates_m3_d5.tsv').is_file())
PERMS = list(itertools.permutations(range(5)))
WORDS = [''.join(map(str, p)) for p in PERMS]

def inverse(p):
    q = [0] * len(p)
    for i, value in enumerate(p):
        q[value] = i
    return tuple(q)

def relative(p, q):
    """p^{-1}q in one-line notation, exactly as in census6.cpp."""
    ip = inverse(p)
    return tuple(ip[value] for value in q)

with (ROOT / 'research/bd14/templates_m3_d5.tsv').open() as handle:
    rows = list(csv.DictReader(handle, delimiter='\t'))
DELTAS = {tuple(map(int, row['delta'])) for row in rows}
assert len(rows) == 38
DELTAS |= {inverse(d) for d in list(DELTAS)}
ADJ = [[False] * 120 for _ in range(120)]
for i, p in enumerate(PERMS):
    for j, q in enumerate(PERMS):
        if i != j and relative(p, q) in DELTAS:
            ADJ[i][j] = True

N = 120
R = 42
FULL = (1 << N) - 1
ADJM = [sum(1 << j for j in range(N) if ADJ[i][j]) for i in range(N)]

print('=== BD-14 PART 3: EXACT PAIR-GRAPH CONNECTEDNESS CERTIFICATE ===')
print('vertices', N, 'regular_degree', R, 'symmetric_deltas', len(DELTAS))
assert N == len(PERMS) == 120 and R == 42 and len(DELTAS) == 42
assert all(row.bit_count() == R for row in ADJM)
assert all(ADJ[i][j] == ADJ[j][i] for i in range(N) for j in range(N))
print('adjacency: symmetric, 42-regular; all checks exact')

# Save the exact integer matrix for independent checkers.
(HERE / 'adjacency.txt').write_text(''.join(
    ' '.join('1' if ADJ[i][j] else '0' for j in range(N)) + '\n'
    for i in range(N)))

x = sp.symbols('x')
M = sp.Matrix([[int(ADJ[i][j]) for j in range(N)] for i in range(N)])
p = M.charpoly(x).as_expr()
expected = ((x-42)*(x-4)*x**10*(x+6)**10*(x+2)**17
            *(x**2-21*x+55)**4*(x**2-5*x-29)**4
            *(x**2-x-3)**4*(x**2+3*x-3)**4*(x**2+6*x-8)**5
            *(x**3-6*x**2-24*x+32)**5
            *(x**4+8*x**3-2*x**2-72*x+40)**6)
assert sp.degree(p, x) == 120
assert sp.expand(p - expected) == 0
print('charpoly factorization (exact integer computation):')
print(sp.factor(p))

# Every factor other than x-42 has all its roots real and strictly between
# -18 and 18.  real_roots and the comparisons below are exact, not evalf.
coeff, factors = sp.factor_list(p, x)
assert coeff == 1
assert sum(sp.degree(f, x)*m for f, m in factors) == 120
nontrivial = [(f, m) for f, m in factors if sp.expand(f - (x-42)) != 0]
assert len(nontrivial) == len(factors)-1
assert any(sp.expand(f - (x-42)) == 0 and m == 1 for f, m in factors)
for f, multiplicity in nontrivial:
    roots = sp.real_roots(f)
    degree = sp.degree(f, x)
    assert len(roots) == degree  # all roots real, counted without multiplicity
    checks = [sp.simplify(abs(r) < 18) for r in roots]
    assert all(bool(check) for check in checks)
    print('root bound |lambda| < 18:', f, 'multiplicity', multiplicity,
          'real_roots', len(roots), 'verified', True)
print('spectral norm on 1-perp: lambda < 18 (exact root isolation)')

# If C,D are disjoint with no edge between them, the expander mixing lemma
# and lambda < 18 give 49*|C|*|D| < 9*(120-|C|)*(120-|D|), equivalently
# (|C|+27)*(|D|+27) < 3969.  For a disconnected support of size >=79,
# choose a smallest component C and put D=S\C.  Counting gives |D|<=77.
# This exact finite enumeration records the resulting bound |C|<=18.
solutions = [(c, b) for c in range(1, 78) for b in range(c, 78)
             if 79 <= c+b <= 120 and (c+27)*(b+27) < 3969]
assert solutions
max_c = max(c for c, b in solutions)
max_s = max(c+b for c, b in solutions)
assert max_c == 18 and max_s == 88
print('mixing/counting finite bound: max smallest-component size', max_c,
      'max size not excluded by this step', max_s)
print('size-18 boundary solutions', [(c, b) for c, b in solutions if c == 18])

# Exact external-neighborhood minima for connected components of sizes 1,2,3.
def external_size(mask, union_adj):
    return (union_adj & ~mask & FULL).bit_count()

single_min = min((ADJM[v] & FULL).bit_count() for v in range(N))
assert single_min == 42
print('connected size 1: count', N, 'minimum external neighborhood', single_min)

pair_count = 0
pair_min = N+1
pair_arg = None
for u, v in itertools.combinations(range(N), 2):
    if not ADJ[u][v]:
        continue
    pair_count += 1
    mask = (1 << u) | (1 << v)
    value = external_size(mask, ADJM[u] | ADJM[v])
    if value < pair_min:
        pair_min, pair_arg = value, (u, v)
assert pair_count == 2520 and pair_min == 54
print('connected size 2: count', pair_count, 'minimum external neighborhood',
      pair_min, 'example', [WORDS[i] for i in pair_arg])

triple_count = 0
triple_min = N+1
triple_arg = None
for u, v, w in itertools.combinations(range(N), 3):
    edges = int(ADJ[u][v]) + int(ADJ[u][w]) + int(ADJ[v][w])
    if edges < 2:
        continue
    triple_count += 1
    mask = (1 << u) | (1 << v) | (1 << w)
    value = external_size(mask, ADJM[u] | ADJM[v] | ADJM[w])
    if value < triple_min:
        triple_min, triple_arg = value, (u, v, w)
assert triple_count == 71320 and triple_min == 61
print('connected size 3: count', triple_count, 'minimum external neighborhood',
      triple_min, 'example', [WORDS[i] for i in triple_arg])

# Adding one vertex to C removes only that vertex from the old external
# neighborhood; every other old external vertex remains external.  Thus the
# boundary drops by at most one per added vertex.  Starting from a connected
# triple gives |N(C)| >= 61-(c-3) = 64-c for c>=3.
for c in range(1, 19):
    lower = 42 if c == 1 else 54 if c == 2 else 64-c
    assert lower > 41
print('for every 1 <= c <= 18, external-neighborhood lower bound exceeds 41')
print('outside a support of size s >= 79 there are at most 41 vertices')

# Sharpness: a vertex and all its 77 nonneighbors form a disconnected
# 78-support, so the connectedness threshold 79 is optimal.
for v in range(N):
    nonneighbors = FULL & ~(ADJM[v] | (1 << v))
    assert nonneighbors.bit_count() == 77
    support = nonneighbors | (1 << v)
    assert support.bit_count() == 78
    assert all(not ADJ[v][u] for u in range(N)
               if u != v and ((support >> u) & 1))
print('sharpness: every vertex plus its 77 nonneighbors is disconnected of size 78')
print('MAXIMUM DISCONNECTED SUPPORT SIZE = 78')
print('THEOREM: every support with |S| >= 79 has connected pair graph')
print('ALL-FIELD CONSEQUENCE: Z(f) subseteq Z(g) implies g=lambda*f for |S| >= 79')
print('ALL EXACT CHECKS PASSED')
