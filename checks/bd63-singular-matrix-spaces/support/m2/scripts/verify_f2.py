#!/usr/bin/env python3
"""Independent exact verification of the full F_2 list produced by m3_f2_full.c.
Checks: RREF basis validity, mutual distinctness, all elements singular, and
maximality against every vector of M_3(F_2) by exact E(V)=V computation."""
from collections import Counter

def det2(x):
    a=(x>>0)&1;b=(x>>1)&1;c=(x>>2)&1;d=(x>>3)&1;e=(x>>4)&1;f=(x>>5)&1;g=(x>>6)&1;h=(x>>7)&1;i=(x>>8)&1
    return (a*((e*i)^(f*h)) ^ b*((d*i)^(f*g)) ^ c*((d*h)^(e*g)))&1

sing=[det2(x)==0 for x in range(512)]

def parse(fname):
    spaces=[]; cur=None
    for line in open(fname):
        line=line.strip()
        if line.startswith('SPACE'):
            dim=int(line.split('dim=')[1].split()[0])
            piv=line.split('pivots=')[1]
            cur={'dim':dim,'piv':piv,'rows':[]}
        elif line.startswith('ROW'):
            s=line.split()[0][3:]
            v=0
            for j,ch in enumerate(s):
                if ch=='1': v|=1<<j
            cur['rows'].append(v)
        elif line=='END':
            spaces.append(cur);cur=None
    return spaces

def elements(rows):
    el={0}
    for r in rows: el |= {x^r for x in list(el)}
    return frozenset(el)

def check_rref(s):
    rows=s['rows']; piv=list(map(int,s['piv']))
    # dimension and pivot count
    if len(piv)!=s['dim'] or len(rows)!=s['dim']: return False
    # each row leading bit is pivot and RREF conditions
    for i,(r,p) in enumerate(zip(rows,piv)):
        if ((r>>p)&1)!=1: return False
        # no nonzero bits < p
        if r & ((1<<p)-1): return False
        # no bits at other pivots
        for q in piv:
            if q!=p and ((r>>q)&1): return False
    return True

spaces=parse('data/m3_f2_full_spaces.txt')
print("spaces parsed:",len(spaces))
assert Counter(s['dim'] for s in spaces)=={3:168,4:1176,5:490,6:14}
seen=set()
for idx,s in enumerate(spaces):
    assert check_rref(s), (idx,s)
    el=elements(s['rows'])
    assert len(el)==(1<<s['dim'])
    assert all(sing[x] for x in el), ("nonsingular",idx)
    # maximality: E = {b: b+v singular for all v in V}
    E=[b for b in range(512) if all(sing[b^v] for v in el)]
    assert frozenset(E)==el, ("not maximal",idx,len(E),len(el))
    key=el
    assert key not in seen, ("duplicate",idx)
    seen.add(key)
print("all 1848 spaces: valid RREF, singular, maximal, distinct: OK")
print("dimension counts:",dict(Counter(s['dim'] for s in spaces)))
