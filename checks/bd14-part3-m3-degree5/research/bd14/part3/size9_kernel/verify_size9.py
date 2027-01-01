#!/usr/bin/env python3
"""Independent exact verifier for the BD-14 size-9 all-field certificate.

Run from any directory: python3 .ultramath/smyci10zz/m11/verify_size9.py
No floating point and no randomness are used.
"""
import itertools
import json
import csv
from collections import defaultdict,Counter
from pathlib import Path
import sympy as sp

HERE=Path(__file__).resolve().parent
ROOT=next(p for p in Path(__file__).resolve().parents
          if (p/'research/bd14/part2/templates_m3_d5.tsv').exists())
CERT=json.loads((HERE/'size9_certificates.json').read_text())
P=list(itertools.permutations(range(5))); PID={p:i for i,p in enumerate(P)}
P4=list(itertools.permutations(range(4))); I4={p:i for i,p in enumerate(P4)}
SYMS=list(itertools.permutations(range(5)))
UNITS=[(r,c) for r in range(3) for c in range(3)]

def pw(s): return tuple(map(int,s))
def ps(p): return ''.join(map(str,p))
def inv(p):
    q=[0]*5
    for i,x in enumerate(p): q[x]=i
    return tuple(q)
def rel(p,q): return tuple(inv(p)[x] for x in q)
def delword(p,j): return tuple(x-1 if x>j else x for x in p if x!=j)
def relabel(S,pi): return tuple(sorted(PID[tuple(pi[x] for x in P[i])] for i in S))
def reverse(S): return tuple(sorted(PID[P[i][::-1]] for i in S))
def transform_word(p,pi,rev):
    q=p[::-1] if rev else p
    return tuple(pi[x] for x in q)
def transform_support(S,pi,rev):
    return tuple(sorted(PID[transform_word(P[i],pi,rev)] for i in S))
def canon(S):
    return min(min(relabel(S,pi) for pi in SYMS),
               min(relabel(reverse(S),pi) for pi in SYMS))

# Certified part-1 pair graph.
rows=list(csv.DictReader((ROOT/'research/bd14/part2/templates_m3_d5.tsv').open(),delimiter='\t'))
A={pw(r['delta']) for r in rows}; A|={inv(d) for d in list(A)}
assert len(rows)==38 and len(A)==42
adj=[0]*120
for i,p in enumerate(P):
    for k,q in enumerate(P):
        if i!=k and rel(p,q) in A: adj[i]|=1<<k
# Reversal is a genuine symmetry of this pair graph, not just a census convention.
for i,p in enumerate(P):
    for k,q in enumerate(P):
        assert bool((adj[i]>>k)&1)==bool((adj[PID[p[::-1]]]>>PID[q[::-1]])&1)

def components(S):
    unseen=set(S); out=[]
    while unseen:
        root=min(unseen); unseen.remove(root); stack=[root]; comp=[]
        while stack:
            u=stack.pop(); comp.append(u)
            for v in list(unseen):
                if (adj[u]>>v)&1:
                    unseen.remove(v); stack.append(v)
        out.append(tuple(sorted(comp)))
    return sorted(out,key=lambda c:(-len(c),c))

def word_value(T,p):
    r,c=T[p[0]]
    for x in p[1:]:
        u,v=T[x]
        if c!=u: return -1
        c=v
    return 3*r+c

# Full integer contraction matrix.
M=sp.zeros(120,120)
for col,p in enumerate(P):
    for j in range(5): M[j*24+I4[delword(p,j)],col]=1

def alignment(C,s):
    rowsA=[]
    for j in range(5):
        tau=delword(P[s],j); buckets=defaultdict(list)
        for col,i in enumerate(C): buckets[delword(P[i],j)].append(col)
        for q,cols in buckets.items():
            if q==tau: continue
            row=[0]*8
            for col in cols: row[col]=1
            rowsA.append(tuple(row))
    return sorted(set(rowsA))

# ---- 1. Verify every base kernel, bridge, and aligned-contraction minor. ----
bases=[]
template_count=0
a=sp.symbols('a')
for bi,b in enumerate(CERT['bases']):
    C=[PID[pw(w)] for w in b['words']]; coeff=b['coefficients']
    assert len(C)==8 and len(set(C))==8 and len(coeff)==8
    assert all(abs(c)==1 for c in coeff)
    assert len(components(C))==1
    # h_C is in K over Z, hence over every field.
    for j in range(5):
        sums=defaultdict(int)
        for i,c in zip(C,coeff): sums[delword(P[i],j)]+=c
        assert all(v==0 for v in sums.values())
    tmap={}
    for t in b['templates']:
        template_count+=1
        s=PID[pw(t['added_word'])]; j=t['variable']; V=t['V_unit']
        assert s not in C and all(not ((adj[s]>>c)&1) for c in C)
        d0=tuple(t['slice0_units']); d1=tuple(t['slice1_units'])
        assert len(d0)==len(d1)==5
        assert [k for k in range(5) if d0[k]!=d1[k]]==[j]
        assert d0[j]==t['X_unit'] and d1[j]==t['Y_unit']
        HW=[]
        for digits in (d0,d1):
            T=[UNITS[d] for d in digits]
            H=0
            for i,c in zip(C,coeff):
                v=word_value(T,P[i])
                if v>=0:
                    assert v==V
                    H+=c
            v=word_value(T,P[s])
            if v>=0: assert v==V
            W=1 if v==V else 0
            HW.append((H,W))
        assert HW==[(t['H0'],t['W0']),(t['H1'],t['W1'])]
        H0,W0=HW[0]; H1,W1=HW[1]
        det=H0*W1-H1*W0
        assert abs(det)==1 and det==t['det']
        # For f=h+a*w_s put x_j=u*X+v*Y with
        # u=H1+a*W1, v=-(H0+a*W0).  Then f=0 and h=a*det*E_V.
        u=H1+a*W1; v=-(H0+a*W0)
        assert sp.expand(H0*u+H1*v-a*det)==0
        assert sp.expand((H0+a*W0)*u+(H1+a*W1)*v)==0
        # The aligned system has a unit 7x7 minor and h_C in its kernel.
        R=alignment(C,s); rs=t['alignment_minor_rows']; cs=t['alignment_minor_cols']
        minor=sp.Matrix([[R[r][c] for c in cs] for r in rs])
        md=int(minor.det())
        assert abs(md)==1 and md==t['alignment_minor_det']
        assert all(sum(row[k]*coeff[k] for k in range(8))==0 for row in R)
        tmap[s]=t
    bases.append({'C':C,'coeff':coeff,'templates':tmap})
assert template_count==48
print('verified base kernels, 48 determinant +/-1 bridges, and 48 unit alignment minors over Z')

# ---- 2. Exhaustive minimum-kernel-support census. ----
partners=[[[] for _ in range(5)] for _ in range(120)]
for j in range(5):
    buckets=defaultdict(list)
    for i,p in enumerate(P): buckets[tuple(x for x in p if x!=j)].append(i)
    for bucket in buckets.values():
        for i in bucket: partners[i][j]=[t for t in bucket if t!=i]

def closed_supports(k):
    """All partner-closed k-supports containing word 01234 (P index 0)."""
    out=set(); S=[0]; inS={0}; nodes=[0]
    def dfs():
        nodes[0]+=1
        bi=bj=None
        for i in S:
            for j in range(5):
                if not any(t in inS for t in partners[i][j]):
                    bi,bj=i,j; break
            if bi is not None: break
        if bi is None:
            absent=[i for i in range(120) if i not in inS]
            for extra in itertools.combinations(absent,k-len(S)):
                out.add(tuple(sorted(S+list(extra))))
            return
        if len(S)>=k: return
        for t in partners[bi][bj]:
            if t in inS: continue
            S.append(t); inS.add(t); dfs(); inS.remove(t); S.pop()
    dfs()
    return out,nodes[0]

fixed8,nodes8=closed_supports(8)
assert len(fixed8)==6
for S in fixed8:
    ns=M[:,S].nullspace()
    assert len(ns)==1 and all(x!=0 for x in ns[0])
all_C={relabel(S,pi) for S in fixed8 for pi in SYMS}
assert len(all_C)==90
for C in all_C:
    assert len(components(C))==1
    ns=M[:,C].nullspace(); assert len(ns)==1 and all(x!=0 for x in ns[0])
orbits={canon(C) for C in all_C}
assert len(orbits)==2
assert {canon(tuple(b['C'])) for b in bases}==orbits
print('minimum K supports: 6 fixed-id, 90 total, 2 relabelling/reversal orbits; DFS nodes',nodes8)

# ---- 3. Construct the complete size-9 class and audit exact 9-supports. ----
class_set=set(); origin={}; distribution=Counter()
for C in all_C:
    isolated=[s for s in range(120) if s not in C
              and all(not ((adj[s]>>c)&1) for c in C)]
    distribution[len(isolated)]+=1
    for s in isolated:
        S=tuple(sorted(C+(s,)))
        assert S not in origin
        class_set.add(S); origin[S]=(C,s)
assert len(class_set)==2280
assert distribution==Counter({28:60,20:30})
for S,(C,s) in origin.items():
    assert [len(c) for c in components(S)]==[8,1]

fixed9,nodes9=closed_supports(9)
assert len(fixed9)==672
disconnected9fixed={S for S in fixed9 if len(components(S))>1}
assert len(disconnected9fixed)==152
bad9fixed=set()
for S in sorted(disconnected9fixed):
    ns=M[:,S].nullspace()
    assert ns  # over Q; completeness in other characteristics needs no rank test
    bad9fixed.add(S)
    # Over Q there is no disconnected exact-9 kernel support: the unique
    # kernel vector already vanishes at the added singleton word.  A rank drop
    # in positive characteristic can only enlarge K on this already-certified S.
    assert len(ns)==1 and any(x==0 for x in ns[0])
assert bad9fixed==disconnected9fixed
assert len(bad9fixed)==152
full9={relabel(S,pi) for S in bad9fixed for pi in SYMS}
assert full9==class_set
print('size-9 class:',len(class_set),'supports; isolated-extension distribution',dict(distribution))
print('partner-closed size-9 census: 672 fixed-id, 152 disconnected (all in the class); DFS nodes',nodes9,
      '; no additional disconnected support in any characteristic')

# ---- 4. Cover every class member by a certified base under exact symmetries. ----
cover={}
for C in all_C:
    found=None
    for bi,b in enumerate(bases):
        for rev in (False,True):
            for pi in SYMS:
                if transform_support(b['C'],pi,rev)==C:
                    found=(bi,rev,pi); break
            if found: break
        if found: break
    assert found is not None
    cover[C]=found
assert len(cover)==90
usage=Counter()
for S,(C,s) in origin.items():
    bi,rev,pi=cover[C]; b=bases[bi]
    candidates=[bs for bs in b['templates']
                if transform_word(P[bs],pi,rev)==P[s]]
    assert len(candidates)==1
    bs=candidates[0]
    assert transform_support(tuple(sorted(tuple(b['C'])+(bs,))),pi,rev)==S
    usage[(bi,ps(P[bs]))]+=1
assert sum(usage.values())==2280
print('symmetry coverage:',sum(usage.values()),'of',len(class_set),
      'supports; certified base templates used:',len(usage),'of 48')
print('ALL SIZE-9 K/PAIR-CONFLICT CERTIFICATES PASSED: 2280 supports, EVERY FIELD')
