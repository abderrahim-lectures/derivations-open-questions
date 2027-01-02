#!/usr/bin/env python3
import pickle, itertools
from collections import deque
q=3
with open('data/m3_q3_chart_max.pkl','rb') as f: data=pickle.load(f)
maxes=data['maxes']
def basis_mats(pivots,rows):
    A=(1,0,0,0,1,0,0,0,0)
    mats=[A]
    for row in rows:
        c11,c12,c13,c21,c23,c31,c32=row
        mats.append((c11%q,c12%q,c13%q,c21%q,0,c23%q,c31%q,c32%q,0))
    return mats
def mat_mul(A,B,p=3):
    # A,B 3x3 tuples
    return tuple(sum(A[3*i+k]*B[3*k+j] for k in range(3))%p for i in range(3) for j in range(3))
def mat_inv2(B,p=3):
    (a,b,c,d)=B
    det=(a*d-b*c)%p
    inv=pow(det,p-2,p)
    return ((d*inv)%p,(-b*inv)%p,(-c*inv)%p,(a*inv)%p)
def mat3_from_block(B,u,v,lam,lam2,invB,p=3):
    # Q=[[B,0],[v^T,lam]], P=[[B^{-1},u],[0,lam2]]
    # B given 2x2 row-major; u column2; v row2
    Q=(B[0],B[1],0, B[2],B[3],0, v[0]%p,v[1]%p,lam%p)
    P=(invB[0],invB[1],u[0]%p, invB[2],invB[3],u[1]%p, 0,0,lam2%p)
    return P,Q
def apply(P,Q,mats,p=3):
    return tuple(sorted(set(mat_mul(mat_mul(P,M,p),Q,p) for M in mats)))
def span_set(mats,p=3):
    el={(0,)*9}
    for M in mats:
        new=set()
        for e in el:
            for c in range(p):
                new.add(tuple((e[i]+c*M[i])%p for i in range(9)))
        el=new
    return frozenset(el)
def key(mats): return span_set(mats)
# generators B in GL2(F3)
def mat2mul(A,B,p=3): return ((A[0]*B[0]+A[1]*B[2])%p,(A[0]*B[1]+A[1]*B[3])%p,(A[2]*B[0]+A[3]*B[2])%p,(A[2]*B[1]+A[3]*B[3])%p)
def gen_gl2(p=3):
    eb=[(1,1,0,1),(1,0,1,1),(0,1,1,0)]
    seen={(1,0,0,1)}; front=list(seen)
    while front:
        new=[]
        for A in front:
            for g in eb:
                for prod in (mat2mul(A,g),mat2mul(g,A)):
                    if prod not in seen: seen.add(prod); new.append(prod)
        front=new
    return seen
GL2=gen_gl2(3)
print("GL2 size",len(GL2))
I2=(1,0,0,1)
gens=[]
# B generators
for B in [(1,1,0,1),(1,0,1,1),(0,1,1,0)]:
    invB=mat_inv2(B,3)
    gens.append((B,(0,0),(0,0),1,1))
# scalar lam,lam2 variation
for B in [I2,(2,0,0,1),(1,0,0,2)]:
    invB=mat_inv2(B,3)
    for lam in [1,2]:
        for lam2 in [1,2]:
            gens.append((B,(0,0),(0,0),lam,lam2))
# v shears
for v in [(1,0),(0,1),(1,1),(1,2),(2,1)]:
    gens.append((I2,(0,0),v,1,1))
# u shears
for u in [(1,0),(0,1),(1,1),(1,2),(2,1)]:
    gens.append((I2,u,(0,0),1,1))
# build list P,Q
gens_pq=[]
for (B,u,v,lam,lam2) in gens:
    invB=mat_inv2(B,3)
    gens_pq.append(mat3_from_block(B,u,v,lam,lam2,invB))
# BFS on 24 spaces
keys=[key(basis_mats(p,r)) for p,r,d in maxes]
key_to_idx={k:i for i,k in enumerate(keys)}
assert len(key_to_idx)==24
unvis=set(range(24)); orbits=[]
while unvis:
    start=next(iter(unvis)); orb={start}; dq=deque([start])
    while dq:
        i=dq.popleft(); mats=tuple(sorted(keys[i]))
        for P,Q in gens_pq:
            nm=apply(P,Q,mats)
            k=frozenset(nm)
            j=key_to_idx.get(k)
            assert j is not None
            if j not in orb:
                orb.add(j); dq.append(j)
    unvis-=orb; orbits.append(sorted(orb))
print("orbits under Stab_G(A0):",len(orbits))
for orb in orbits:
    print("size",len(orb),"dims",set(maxes[i][2] for i in orb),"indices",orb)
# Verify generators really stabilize A0=diag(1,1,0)
A0=(1,0,0, 0,1,0, 0,0,0)
for P,Q in gens_pq:
    assert mat_mul(mat_mul(P,A0),Q)==A0, (P,Q)
# Verify orbit partition sizes expected and compute group counts
assert sorted(len(o) for o in orbits)==[1,1,4,18], [len(o) for o in orbits]
# Compute exact rank-2 element counts for one representative of each orbit
from collections import Counter
def rank3_mod(m):
    A=[list(m[0:3]),list(m[3:6]),list(m[6:9])]
    r=0
    for c in range(3):
        p=None
        for i in range(r,3):
            if A[i][c]%3: p=i;break
        if p is None: continue
        A[r],A[p]=A[p],A[r]
        inv=pow(A[r][c]%3,3-2,3)
        A[r]=[(x*inv)%3 for x in A[r]]
        for i in range(3):
            if i!=r and A[i][c]%3:
                f=A[i][c]%3
                A[i]=[(A[i][j]-f*A[r][j])%3 for j in range(3)]
        r+=1
    return r
def rep_stats(orb):
    i=orb[0]
    piv,rows,d=maxes[i]
    mats=basis_mats(piv,rows) # list 3x3 tuples
    # span elements
    el={(0,)*9}
    for M in mats:
        new=set()
        for e in el:
            for c in range(3):
                new.add(tuple((e[k]+c*M[k])%3 for k in range(9)))
        el=new
    return d, Counter(rank3_mod(list(e)) for e in el)
orb_stats=[]
for orb in orbits:
    d,ranks=rep_stats(orb)
    orb_stats.append({'chart_count':len(orb),'dim':d,'rank2':ranks[2]})
    print("orbit stats: chart_count",len(orb),"dim",d,"rank2",ranks[2])
# Exact orbit-stabilizer double counting:
# |GL_3(F_3)| = 11232; |G| = |GL_3|^2; |Stab_G(A0)| = 15552
GL3_order=11232
G_order=GL3_order**2
stabA0=15552
assert G_order==126157824
# identify labels by chart_count and dim
# orbit chart_count 18 dim3 -> Alt; 4 dim5 -> C12; 1 dim6 -> two compression classes
orb_stats_sorted=sorted(orb_stats,key=lambda x:(x['dim'],x['chart_count']))
# expected: dim3 count18 rank2 26; dim5 count4 rank2 192; dim6 count1 rank2 624 twice
assert [(o['dim'],o['chart_count'],o['rank2']) for o in orb_stats_sorted]==[(3,18,26),(5,4,192),(6,1,624),(6,1,624)], orb_stats_sorted
counts=[]
for label,chart_count,rank2 in [('Alt (dim3)',18,26),('C(1,2) (dim5)',4,192),('C(0,1) (dim6)',1,624),('C(2,3) (dim6)',1,624)]:
    num=rank2*stabA0
    assert num % chart_count==0
    stabV=num//chart_count
    assert G_order % stabV==0
    orb_size=G_order//stabV
    counts.append((label,chart_count,rank2,stabA0*rank2,stabV,orb_size))
    print(f"{label}: chart_count={chart_count}, rank2_in_rep={rank2}, |Stab_G(V)|={stabV}, orbit_size={orb_size}")
total=sum(c[5] for c in counts)
print("total maximal singular subspaces over F_3 =",total)
assert total==5811
