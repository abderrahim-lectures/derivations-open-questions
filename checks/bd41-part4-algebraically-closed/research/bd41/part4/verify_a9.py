#!/usr/bin/env python3
"""Exact certificate for A9 over every field (BD-41 part 4).

Basis: [1, x, y, u=xy, v=yx, r=x^2=y^2, p=xyx, q=yxy, w=xyxy].
All arithmetic is exact (integers / rationals / finite fields); no floating point.
"""
import itertools, json
from pathlib import Path
import sympy as sp

NAMES = ["1","x","y","u","v","r","p","q","w"]
IDX = {n:i for i,n in enumerate(NAMES)}
N = 9

def build_table():
    T = [[[0]*N for _ in range(N)] for __ in range(N)]
    def put(a,b,terms):
        for k,v in terms.items():
            T[IDX[a]][IDX[b]][IDX[k]] += v
    put("1","1",{"1":1})
    for nm in NAMES[1:]:
        put("1",nm,{nm:1}); put(nm,"1",{nm:1})
    # nonzero products of the radical basis
    put("x","x",{"r":1}); put("y","y",{"r":1})
    put("x","y",{"u":1}); put("y","x",{"v":1})
    put("x","v",{"p":1}); put("u","x",{"p":1})
    put("y","u",{"q":1}); put("v","y",{"q":1})
    put("u","u",{"w":1}); put("x","q",{"w":1}); put("p","y",{"w":1})
    return T

T = build_table()

def mul(x,y):
    out=[0]*N
    for i,xi in enumerate(x):
        if xi:
            for j,yj in enumerate(y):
                if yj:
                    c=xi*yj
                    for k in range(N):
                        if T[i][j][k]: out[k]+=c*T[i][j][k]
    return out

# 1. associativity on all 9^3 basis triples (exact integer arithmetic)
basis = [[1 if j==i else 0 for j in range(N)] for i in range(N)]
for i,j,k in itertools.product(range(N), repeat=3):
    lhs = mul(mul(basis[i],basis[j]), basis[k])
    rhs = mul(basis[i], mul(basis[j],basis[k]))
    assert lhs == rhs, (NAMES[i],NAMES[j],NAMES[k],lhs,rhs)
assoc_triples = N**3

# 2. symbolic square-zero classification over Q (hence over every field)
lam,a,b,cu,cv,cr,cp,cq,cw = sp.symbols('lam a b cu cv cr cp cq cw')
z = [lam,a,b,cu,cv,cr,cp,cq,cw]
sq = mul(z,z)
sq = [sp.expand(x) for x in sq]
# constant coordinate = lam^2
assert sp.expand(sq[0] - lam**2) == 0
# with lam=0, the degree-2 coordinates r,u,v are
sd = [sp.expand(x.subs(lam,0)) for x in sq]
assert sp.expand(sd[IDX['r']] - (a**2+b**2)) == 0
assert sp.expand(sd[IDX['u']] - a*b) == 0
assert sp.expand(sd[IDX['v']] - a*b) == 0
# When lam=a=b=0, all coordinates except w vanish identically and w-coordinate = cu^2
s0 = [sp.expand(x.subs({lam:0,a:0,b:0})) for x in sd]
for k,nm in enumerate(NAMES):
    if nm != 'w':
        assert s0[k] == 0, (nm, s0[k])
assert sp.expand(s0[IDX['w']] - cu**2) == 0
# Consequences (printed in exact output): lam^2=0 => lam=0; ab=0 and a^2+b^2=0 => a=b=0
# (if a=0 then b^2=0; if b=0 then a^2=0; field has no zero divisors); then cu^2=0 => cu=0.
# Thus S(A9)=span{v,r,p,q,w}, dim 5.

# 3. functional phi = coefficient of u=xy
phi = [0]*N; phi[IDX['u']] = 1
comm_xy = [T[IDX['x']][IDX['y']][k] - T[IDX['y']][IDX['x']][k] for k in range(N)]
assert comm_xy == [0,0,0,1,-1,0,0,0,0]
val = sum(phi[i]*comm_xy[i] for i in range(N))
assert val == 1
S_basis = ['v','r','p','q','w']
assert all(phi[IDX[nm]] == 0 for nm in S_basis)

# 4. augmentation ideal J (dim 8) is nilpotent J^5=0, strictly nonunital
rad_idx=[1,2,3,4,5,6,7,8]
# every fivefold product of radical basis elements is zero
for inds in itertools.product(rad_idx, repeat=5):
    v=basis[inds[0]]
    for ii in inds[1:]:
        v=mul(v,basis[ii])
    assert all(c==0 for c in v)
# u^2=w gives J^4 != 0 (so nilpotency index is 5)
assert mul(basis[IDX['u']],basis[IDX['u']]) == basis[IDX['w']]
# no two-sided identity in J: any two-sided identity e would satisfy e*u=u with e in J,
# impossible since J is nilpotent and nonzero (e*u=u => e^4*u=u while J^5=0).
# Direct check: for every e in the 8 basis-like? A linear check: no e in J with e*v=v all v.
# Solve e*a=a for all radical basis a via linear algebra over Q.
import sympy as sp2
# matrix of conditions e*a = a; unknown e in J (8 coords)
rows=[]; rhs=[]
for a_nm in NAMES[1:]:
    a_vec=basis[IDX[a_nm]]
    # columns for e_j * a
    for out in range(N):
        row=[0]*8
        for jj,jidx in enumerate(rad_idx):
            # (basis[jidx]*a)[out]
            val=T[jidx][IDX[a_nm]][out]
            row[jj]=val
        rows.append(row); rhs.append(a_vec[out])
M=sp.Matrix(rows); bb=sp.Matrix(rhs)
assert M.rank() < M.row_join(bb).rank()  # inconsistent => no identity (also none one-sided)

# 5. exhaustive finite-field checks F_2,F_3 (the symbolic proof covers every field)
ff_results={}
for p in (2,3):
    count=p**N; sz=0; span_rows=[]
    # enumerate all elements and collect square-zero ones
    for elem in itertools.product(range(p), repeat=N):
        # square via table mod p
        sqv=[0]*N
        for i,xi in enumerate(elem):
            if xi:
                for j,xj in enumerate(elem):
                    if xj:
                        c=(xi*xj)%p
                        for k in range(N):
                            if T[i][j][k]: sqv[k]=(sqv[k]+c*T[i][j][k])%p
        if all(x%p==0 for x in sqv):
            sz+=1
            span_rows.append(elem)
    # rank mod p
    def rank_mod(rows,p):
        R=[[x%p for x in r] for r in rows]; rank=0; m=len(R); n=len(R[0])
        for c in range(n):
            piv=None
            for r in range(rank,m):
                if R[r][c]%p: piv=r; break
            if piv is None: continue
            R[rank],R[piv]=R[piv],R[rank]
            inv=pow(R[rank][c],-1,p); R[rank]=[(x*inv)%p for x in R[rank]]
            for r in range(m):
                if r!=rank and R[r][c]%p:
                    f=R[r][c]%p
                    R[r]=[(R[r][j]-f*R[rank][j])%p for j in range(n)]
            rank+=1
            if rank==m: break
        return rank
    dimS=rank_mod(span_rows,p)
    assert sz==p**5, (p,sz)
    assert dimS==5, (p,dimS)
    # phi vanishes on all S; phi([x,y]) = 1 mod p
    assert all(sum(phi[i]*e[i] for i in range(N))%p==0 for e in span_rows)
    assert sum(phi[i]*(T[IDX['x']][IDX['y']][i]-T[IDX['y']][IDX['x']][i]) for i in range(N))%p==1
    ff_results[p]={"elements":count,"square_zero_count":sz,"dim_span_S":dimS,"phi_commutator":1}

out={
 "algebra":"A9",
 "basis":NAMES,
 "dimension":9,
 "associativity_triples_checked":assoc_triples,
 "symbolic_square_zero":{
   "constant":"lam^2",
   "degree2_r":"a^2+b^2",
   "degree2_u":"a*b",
   "degree2_v":"a*b",
   "w_after_lam_a_b_zero":"cu^2",
   "S_basis":S_basis,
   "dim_span_S":5
 },
 "phi":"coefficient of u=xy",
 "commutator_xy_yx":"u-v",
 "phi_commutator":int(val),
 "augmentation_ideal":{"dimension":8,"J5_zero":True,"J4_nonzero":True,"has_two_sided_identity":False},
 "finite_field_checks":{str(k):v for k,v in ff_results.items()},
 "certificate":"exact over every field; no characteristic restriction"
}
Path(__file__).with_name("a9_certificate.json").write_text(json.dumps(out,indent=1)+"\n")
print("A9 certificate over every field")
print("  dimension 9, all", assoc_triples, "associativity triples verified")
print("  symbolic z^2: constant = lam^2; degree-2 r,u,v = a^2+b^2, a*b, a*b; after lam=a=b=0 only w = cu^2")
print("  S(A9) = span{v,r,p,q,w}, dim 5; phi = coeff of u; phi([x,y]) = 1")
print("  augmentation ideal dim 8: J^5=0, J^4!=0, no two-sided identity")
for p in (2,3):
    r=ff_results[p]
    print(f"  F_{p}: |S|={r['square_zero_count']}, dim span S={r['dim_span_S']}, phi([x,y])={r['phi_commutator']}")
print("ALL A9 CHECKS PASSED")
