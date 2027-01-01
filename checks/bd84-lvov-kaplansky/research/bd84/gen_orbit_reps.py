#!/usr/bin/env python3
"""Generate canonical orbit representatives of nonzero multilinear degree-3
coefficient vectors over F_q under S_3 (variable relabeling) x reversal x scalar
multiplication, for q=2,3,4,5.  Field elements: prime q standard; q=4 encoded
0,1,2(w),3(w+1) with w^2=w+1.
Output: one line per rep: six coefficients c0..c5 followed by is_in_W flag.
"""
import sys, itertools
from collections import deque

def field(q):
    if q in (2,3,5,7):
        add=lambda a,b:(a+b)%q
        mul=lambda a,b:(a*b)%q
        inv=[0]*q
        for a in range(1,q): inv[a]=pow(a,q-2,q)
    elif q==4:
        add=lambda a,b:a^b
        mt=[[0]*4 for _ in range(4)]
        mt[1]=[0,1,2,3]
        mt[2]=[0,2,3,1]
        mt[3]=[0,3,1,2]
        mul=lambda a,b:mt[a][b]
        inv=[0,1,3,2]  # 2*3=1
    else: raise ValueError
    return add,mul,inv

PERMS=[
 (0,1,2),(0,2,1),(1,0,2),(1,2,0),(2,0,1),(2,1,0)
]
def build_group():
    idx={p:i for i,p in enumerate(PERMS)}
    gens=[]
    # variable relabelings pi: word p -> pi(p_j)
    for pi in [(1,0,2),(0,2,1)]:  # generate S3
        g=[]
        for p in PERMS:
            np=tuple(pi[p[j]] for j in range(3))
            g.append(idx[np])
        gens.append(g)
    # reversal
    g=[idx[(p[2],p[1],p[0])] for p in PERMS]
    gens.append(g)
    # closure of generators (permutations on positions)
    allg={tuple(range(6))}
    frontier=[tuple(range(6))]
    while frontier:
        cur=frontier.pop()
        for gen in gens:
            # compose: applying gen maps old position i to gen[i]; new vector at gen[i]=old[i]
            # permutation on vectors: coordinate j gets old coordinate invgen[j]
            # represent action as mapping old index -> new index: gen
            # composition: first cur (old->mid), then gen (mid->new): gen[cur[i]]
            nc=tuple(gen[cur[i]] for i in range(6))
            if nc not in allg:
                allg.add(nc); frontier.append(nc)
    return list(allg)

def act(vec, g):
    # word i moves to position g[i]
    out=[0]*6
    for i in range(6): out[g[i]]=vec[i]
    return tuple(out)

def normalize(vec, add, mul, inv):
    for x in vec:
        if x!=0:
            c=inv[x]
            return tuple(mul(c,y) for y in vec)
    return None

def orbits(q):
    add,mul,inv=field(q)
    group=build_group()
    # enumerate all nonzero normalized vectors? Instead BFS over all vectors q^6 (small <=15625)
    seen=set()
    reps=[]
    allvecs=list(itertools.product(range(q),repeat=6))
    for v in allvecs:
        if v in seen: continue
        # orbit under group and scaling
        orb=set()
        dq=deque()
        dq.append(v); orb.add(v)
        while dq:
            x=dq.popleft()
            for g in group:
                y=act(x,g)
                for c in range(q):
                    if c==0: continue
                    z=tuple(mul(c,t) for t in y)
                    if z not in orb:
                        orb.add(z); dq.append(z)
        seen |= orb
        nv=normalize(v,add,mul,inv)
        if nv is not None:
            # canonical rep = lexicographically smallest normalized in orbit
            cands=[normalize(x,add,mul,inv) for x in orb if any(x)]
            reps.append(min(cands))
    return sorted(set(reps)), group

if __name__=='__main__':
    q=int(sys.argv[1])
    reps, group=orbits(q)
    add,mul,inv=field(q)
    def inW(v):
        # even: indices 0(012),3(120),4(201); odd: 1,2,5
        ev=0; od=0
        for i in (0,3,4): ev=add(ev,v[i])
        for i in (1,2,5): od=add(od,v[i])
        return ev==0 and od==0
    print(f"# q={q} group_order={len(group)} normalized_orbits={len(reps)}")
    for v in reps:
        print(' '.join(map(str,v))+f" {1 if inW(v) else 0}")
