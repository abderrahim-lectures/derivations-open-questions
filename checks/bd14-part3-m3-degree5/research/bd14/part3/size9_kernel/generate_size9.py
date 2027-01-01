#!/usr/bin/env python3
"""Generate exact all-field certificates for the BD-14 size-9 K/pair class.

Only integer arithmetic and deterministic enumeration are used.  The output is
size9_certificates.json in this directory.  See size9_proof.md for the proof.
"""
import itertools
import json
import csv
from collections import defaultdict
from pathlib import Path
import sympy as sp

HERE=Path(__file__).resolve().parent
ROOT=next(p for p in Path(__file__).resolve().parents
          if (p/'research/bd14/part2/templates_m3_d5.tsv').exists())
P=list(itertools.permutations(range(5))); PID={p:i for i,p in enumerate(P)}
P4=list(itertools.permutations(range(4))); I4={p:i for i,p in enumerate(P4)}
UNITS=[(r,c) for r in range(3) for c in range(3)]

def pw(s): return tuple(map(int,s))
def ps(p): return ''.join(map(str,p))
def inv(p):
    q=[0]*5
    for i,x in enumerate(p): q[x]=i
    return tuple(q)
def rel(p,q): return tuple(inv(p)[x] for x in q)
def delword(p,j): return tuple(x-1 if x>j else x for x in p if x!=j)

rows=list(csv.DictReader((ROOT/'research/bd14/part2/templates_m3_d5.tsv').open(),delimiter='\t'))
A={pw(r['delta']) for r in rows}; A|={inv(d) for d in list(A)}
assert len(rows)==38 and len(A)==42
adj=[0]*120
for i,p in enumerate(P):
    for k,q in enumerate(P):
        if i!=k and rel(p,q) in A: adj[i]|=1<<k

BASES=[
    (['01234','01324','01423','01432','10234','10324','10423','10432'],
     [-1,1,1,-1,1,-1,-1,1]),
    (['01234','01243','02134','02143','12340','12430','21340','21430'],
     [1,-1,-1,1,-1,1,1,-1]),
]

def word_value(T,p):
    r,c=T[p[0]]
    for x in p[1:]:
        u,v=T[x]
        if c!=u: return -1
        c=v
    return 3*r+c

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

def unit_minor(rows):
    for cols in itertools.combinations(range(8),7):
        for rs in itertools.combinations(range(len(rows)),7):
            M=sp.Matrix([[rows[r][c] for c in cols] for r in rs])
            d=int(M.det())
            if abs(d)==1: return list(rs),list(cols),d
    raise AssertionError('no unit minor')

def generate_base(words,coeff):
    C=[PID[pw(w)] for w in words]; HSET=set(C)
    isolated=[s for s in range(120) if s not in HSET
              and all(not ((adj[s]>>c)&1) for c in C)]
    # key=(s,j,fixed four unit indices,V) -> {unit at j:(H,W,full digits)}.
    groups=defaultdict(dict)
    for digits in itertools.product(range(9),repeat=5):
        T=[UNITS[d] for d in digits]
        hv=[word_value(T,P[i]) for i in C]
        positions={v for v in hv if v>=0}
        if len(positions)!=1: continue
        V=next(iter(positions))
        Hval=sum(c for c,v in zip(coeff,hv) if v==V)
        for s in isolated:
            v=word_value(T,P[s])
            if v>=0 and v!=V: continue
            W=1 if v==V else 0
            for j in range(5):
                fixed=digits[:j]+digits[j+1:]
                groups[(s,j,fixed,V)][digits[j]]=(Hval,W,digits)
    best={}
    for (s,j,fixed,V),recs in groups.items():
        items=sorted(recs.items())
        for xi in range(len(items)):
            x,(H1,W1,d1)=items[xi]
            for yi in range(xi+1,len(items)):
                y,(H2,W2,d2)=items[yi]
                det=H1*W2-H2*W1
                if abs(det)!=1: continue
                # Prefer determinant +1, then lexicographically smallest data.
                score=(det!=1,j,fixed,V,x,y)
                if s not in best or score<best[s][0]:
                    best[s]=(score,det,j,V,x,y,H1,W1,H2,W2,d1,d2)
    assert set(best)==set(isolated),(len(best),len(isolated))
    templates=[]
    for s in isolated:
        score,det,j,V,x,y,H1,W1,H2,W2,d1,d2=best[s]
        R=alignment(C,s)
        rs,cs,md=unit_minor(R)
        templates.append({
            'added_word':ps(P[s]),'variable':j,'V_unit':V,
            'slice0_units':list(d1),'slice1_units':list(d2),
            'X_unit':x,'Y_unit':y,
            'H0':H1,'W0':W1,'H1':H2,'W1':W2,'det':det,
            'alignment_minor_rows':rs,'alignment_minor_cols':cs,
            'alignment_minor_det':md,
        })
    print('base',words[0],'kernel words',len(C),'isolated extensions',len(isolated),
          'det +/-1 bridges',len(templates),flush=True)
    return {'words':words,'coefficients':coeff,'templates':templates}

out={'description':'BD-14 part 3 size-9 K/pair conflict base certificates; integer arithmetic only',
     'bases':[generate_base(w,c) for w,c in BASES]}
(HERE/'size9_certificates.json').write_text(json.dumps(out,indent=2,sort_keys=True)+'\n')
print('wrote',HERE/'size9_certificates.json')
