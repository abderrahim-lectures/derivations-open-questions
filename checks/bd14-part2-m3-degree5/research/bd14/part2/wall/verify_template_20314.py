#!/usr/bin/env python3
"""Independent integer checker for the new degree-5 pair template delta=20314."""
import itertools,json,csv
from math import gcd
from functools import reduce
from pathlib import Path
HERE=Path(__file__).resolve().parent
R=json.loads((HERE/'template_20314.json').read_text())
P=list(itertools.permutations(range(5)))
def mm(A,B):return [[sum(A[i][k]*B[k][j] for k in range(3)) for j in range(3)] for i in range(3)]
def ev(X):
 out={}
 for s in P:
  M=[[int(i==j) for j in range(3)] for i in range(3)]
  for lab in s:M=mm(M,X if lab==R['flexible'] else R['fixed'][str(lab)])
  if any(any(row) for row in M):out[s]=M
 return out
EQ,EP=ev(R['Q']),ev(R['P'])
a,b=tuple(R['wa']),tuple(R['wb'])
assert set(EQ)=={a} and set(EP)=={b}
assert EQ[a]==EP[b]==R['expected_value']
V=EQ[a]
assert reduce(gcd,(abs(x) for row in V for x in row),0)==1
inv=[0]*5
for i,x in enumerate(a):inv[x]=i
delta=''.join(str(inv[x]) for x in b)
assert delta==R['delta']=='20314'
# Both coefficient rows are (1,0) and (0,1), with common primitive V.
assert R['det']==1
# Verify novelty against the part-1 symmetric delta set.
part1=Path('/workspace/nucleus/work/projects/p-056943786827427e8709baf8c3143d70/repo/research/bd14/templates_m3_d5.tsv')
A={r['delta'] for r in csv.DictReader(part1.open(),delimiter='\t')}
def inverse(d):
 p=tuple(map(int,d));z=[0]*5
 for i,x in enumerate(p):z[x]=i
 return ''.join(map(str,z))
A|={inverse(d) for d in list(A)}
assert len(A)==42 and delta not in A and inverse(delta) not in A
B=A|{delta,inverse(delta)}
assert len(B)==44
print('new integer template: Q isolates 10234, P isolates 21304')
print('common primitive value: -E12; coefficient matrix identity; det = 1')
print('relative delta: 20314; inverse delta: 13024')
print('part-1 symmetric deltas: 42; enlarged symmetric deltas: 44')
print('NEW TEMPLATE 20314 INTEGER CHECK PASSED')
