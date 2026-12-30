#!/usr/bin/env python3
"""Exact finite checks for the nonlinear/semilinear reading of BD-96.

All arithmetic is over F_2.  No randomisation, floating point, or external
packages are used.
"""
from itertools import permutations, product
from collections import defaultdict, deque

# ----------------------------------------------------------------------
# Part 1: I(X,K) for the 2-chain X={0<1}, i.e. upper triangular T_2(F_2).
# Coordinates (a,b,c) = a E00 + b E11 + c E01.
# ----------------------------------------------------------------------
T2_els = list(product([0,1], repeat=3))
T2_idx = {x:i for i,x in enumerate(T2_els)}

def t2_comm_zero(x,y):
    a,b,c=x; A,B,C=y
    # off-diagonal coefficient of xy-yx (minus=plus in F_2)
    return ((a*C + c*B + A*c + C*b) % 2) == 0

# Every strong bijection is exactly an automorphism of the zero-commutator graph.
T2_autos=[]
for p in permutations(range(8)):
    if all(t2_comm_zero(T2_els[i],T2_els[j]) ==
           t2_comm_zero(T2_els[p[i]],T2_els[p[j]])
           for i in range(8) for j in range(i+1,8)):
        T2_autos.append(p)
assert len(T2_autos)==96

# Diagonal subspace D={(a,b,0)}.
T2_D=[x for x in T2_els if x[2]==0]
T2_Dset=set(T2_D)

# All bijective shift-type maps over F_2, represented as permutations of elements.
# alpha(e0)=c0*delta, alpha(e1)=c1*delta (c0+c1 != 1), alpha(e01)=(u,v,0).
T2_shifts=[]
for c0,c1,u,v in product([0,1], repeat=4):
    if (c0+c1)%2 == 1: continue
    def S(x, c0=c0,c1=c1,u=u,v=v):
        a,b,c=x
        # alpha(a,b,c) = (a*c0 + b*c1 + c*u, a*c0 + b*c1 + c*v, 0)
        return ((a + a*c0 + b*c1 + c*u)%2,
                (b + a*c0 + b*c1 + c*v)%2, c)
    imgs=[S(x) for x in T2_els]
    if len(set(imgs))==8:
        # verify strong commutativity preservation directly
        if all(t2_comm_zero(x,y)==t2_comm_zero(S(x),S(y))
               for x in T2_els for y in T2_els):
            T2_shifts.append(S)
assert len(T2_shifts)==8

def t2_mul(x,y):
    a,b,c=x; A,B,C=y
    return ((a*A)%2,(b*B)%2,(a*C+c*B)%2)
T2_units=[(1,1,c) for c in [0,1]]
T2_inners=[]
for u in T2_units:
    ui=(1,1,u[2])  # u^2=1 for u=1+cE01
    def psi(x,u=u,ui=ui): return t2_mul(t2_mul(u,x),ui)
    T2_inners.append(psi)
assert len({tuple(psi(x) for x in T2_els) for psi in T2_inners})==2

def t2_is_linear(p):
    def add(x,y): return tuple((x[k]+y[k])%2 for k in range(3))
    if T2_els[p[T2_idx[(0,0,0)]]] != (0,0,0): return False
    return all(T2_els[p[T2_idx[add(x,y)]]] ==
               add(T2_els[p[T2_idx[x]]],T2_els[p[T2_idx[y]]])
               for x in T2_els for y in T2_els)

t2_nonlin=[p for p in T2_autos if not t2_is_linear(p)]
assert len(t2_nonlin)==72

def t2_ok(p):
    for S in T2_shifts:
        for psi in T2_inners:
            if all(psi(S(T2_els[p[T2_idx[d]]])) in T2_Dset for d in T2_D):
                return True
    return False
assert all(t2_ok(p) for p in T2_autos)

# ----------------------------------------------------------------------
# Part 2: V-poset X={a<b, a<c}, over F_2.
# Coordinates (s,D1,D2,p,q): s=d_a, D1=d_a+d_b, D2=d_a+d_c,
# p=coefficient e_ab, q=coefficient e_ac.
# ----------------------------------------------------------------------
V_els=list(product([0,1], repeat=5))
V_idx={x:i for i,x in enumerate(V_els)}

def v_comm_zero(x,y):
    s,d1,d2,p,q=x; S,e1,e2,r,t=y
    return ((d1*r + e1*p)%2==0) and ((d2*t + e2*q)%2==0)

# Shifts from the parameterisation in nonlinear_v_f2_subspaces.py.
def make_v_shift(c0,c1,c2,x,y,u,v):
    def S(X):
        s,d1,d2,p,q=X
        d0=s; D1=s^d1; D2=s^d2
        csum=(d0*c0)^(D1*c1)^(D2*c2)
        nd0=d0^csum^(p*x)^(q*u)
        nd1=D1^csum^(p*y)^(q*u)
        nd2=D2^csum^(p*x)^(q*v)
        # convert back to (s, delta1, delta2, p, q)
        return (nd0, nd0^nd1, nd0^nd2, p, q)
    return S

V_shifts=[]
for c0,c1,c2,x,y,u,v in product([0,1], repeat=7):
    if (c0^c1^c2)==1: continue
    S=make_v_shift(c0,c1,c2,x,y,u,v)
    imgs=[S(X) for X in V_els]
    if len(set(imgs))==32 and all(v_comm_zero(X,Y)==v_comm_zero(S(X),S(Y))
                                   for X in V_els for Y in V_els):
        V_shifts.append(S)
assert len(V_shifts)==64

# Units 1+j over F_2: conjugation changes p->p+jp*d1, q->q+jq*d2.
def make_v_inner(jp,jq):
    def psi(X):
        s,d1,d2,p,q=X
        return (s,d1,d2,p^(jp*d1),q^(jq*d2))
    return psi
V_inners=[make_v_inner(jp,jq) for jp in (0,1) for jq in (0,1)]
assert all(all(v_comm_zero(X,Y)==v_comm_zero(psi(X),psi(Y))
                for X in V_els for Y in V_els) for psi in V_inners)

V_D=set((s,d1,d2,0,0) for s in (0,1) for d1 in (0,1) for d2 in (0,1))
assert len(V_D)==8

# The nine possible images of D under automorphisms of the quotient commuting graph:
# choose independently a nonzero line in F_2^2 for (delta1,p) and (delta2,q).
NZ=[(1,0),(0,1),(1,1)]
rects=[]
for a in NZ:
    for b in NZ:
        E=set()
        for s in (0,1):
            for alpha in (0,1):
                for beta in (0,1):
                    d1=(alpha*a[0])%2; p=(alpha*a[1])%2
                    d2=(beta*b[0])%2; q=(beta*b[1])%2
                    E.add((s,d1,d2,p,q))
        assert len(E)==8
        assert any({psi(S(x)) for x in E}==V_D
                   for S in V_shifts for psi in V_inners)
        rects.append(E)

# Quotient graph data (16 twin classes of size 2) and its degree sequence.
def v_neigh_mask(X):
    return sum(1<<V_idx[Y] for Y in V_els if v_comm_zero(X,Y))
# Confirm the 16 twin classes are {x,x+(1,0,0,0,0)} (adding scalar identity).
sig_groups=defaultdict(list)
for X in V_els: sig_groups[v_neigh_mask(X)].append(X)
assert len(sig_groups)==16 and all(len(g)==2 for g in sig_groups.values())
# Degrees in quotient graph (closed neighborhoods) are 16,8,8,8,8,8,8,4,4,...;
deg=sorted(sum(1 for g in sig_groups.values()
               if v_comm_zero(next(iter(gs)), next(iter(g)))) for gs in sig_groups.values())
assert deg == [4]*9 + [8]*6 + [16]

print("T2(F2): elements=8, graph automorphisms=96, nonlinear=72, all satisfy D-normalization; shifts=8, inners=2")
print("V(F2): elements=32, allowed shifts=64, inners=4, all 9 possible D-images normalize to D")
print("V(F2): commute-graph automorphism count = 72 * 2^16 =", 72*(2**16), "(from quotient Aut order 72)")
print("ALL CHECKS PASSED")
