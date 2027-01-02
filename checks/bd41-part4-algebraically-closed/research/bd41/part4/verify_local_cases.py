#!/usr/bin/env python3
"""Exact checks for local nilpotent profiles and proof identities (BD-41 part 4)."""
import itertools, json
from pathlib import Path
import sympy as sp

# ---- profile enumeration ----
def compositions(total, parts):
    if parts==1:
        yield (total,); return
    for first in range(1, total-parts+2):
        for rest in compositions(total-first, parts-1):
            yield (first,)+rest

def profiles(total):
    out=[]
    for s in range(4,total):  # number of layers, J^s != 0, J^{s+1}=0
        for tail in compositions(total-2,s-1):
            d=(2,)+tail
            # generation by 2 elements implies d_{i+1} <= 2 d_i
            if all(d[i+1] <= 2*d[i] for i in range(len(d)-1)):
                out.append(d)
    return out

# dim J=5 (local unital dim6): only (2,1,1,1)
p5=profiles(5)
assert p5==[(2,1,1,1)], p5
# dim J=6 (local unital dim7 / strict dim6): profiles with d1=2,s>=4,<=6
p6=profiles(6)
assert set(p6)=={(2,1,1,1,1),(2,1,1,2),(2,1,2,1),(2,2,1,1)}, p6
# dim J=7 (local unital dim8 / strict dim7)
p7=profiles(7)
expected7={(2,1,1,1,1,1),(2,1,1,1,2),(2,1,1,2,1),(2,1,2,1,1),(2,1,2,2),
           (2,2,1,1,1),(2,2,1,2),(2,2,2,1),(2,3,1,1)}
assert set(p7)==expected7, p7

# exclusion bookkeeping for dim J=7
d2_one=[d for d in p7 if d[1]==1]
assert set(d2_one)=={(2,1,1,1,1,1),(2,1,1,1,2),(2,1,1,2,1),(2,1,2,1,1),(2,1,2,2)}
# (2,1,1,1,1,1) excluded by m11 profile_211111; the other four have J^6=0 and d2=1:
# m12 Lemma 1 (graded commutative) applies. (2,3,1,1) excluded by Lemma 3 (G3=G4=1).
# (2,2,1,2) is impossible for any graded 2-generated algebra (Hilbert dimension).
remaining=[d for d in p7 if d not in d2_one and d not in [(2,3,1,1),(2,2,1,2)]]
assert set(remaining)=={(2,2,2,1),(2,2,1,1,1)}, remaining

# ---- Lemma 3: symmetric quadruple product implies (xy-yx)^2=0 ----
a,b,c,d=sp.symbols('a b c d')
# Write [x,y]^2 = xyxy - xyyx - yxxy + yxyx. Under the conclusion of Lemma 3,
# every quadruple product (u v w z) equals T(u,v,w,z)v with T symmetric.
def T(*args): return sp.Symbol('T_'+''.join(args))
expr = T('x','y','x','y') - T('x','y','y','x') - T('y','x','x','y') + T('y','x','y','x')
# T symmetric means all equal T_xxyy
assert sp.expand(expr.subs({T('x','y','x','y'):T('x','x','y','y'),
                            T('x','y','y','x'):T('x','x','y','y'),
                            T('y','x','x','y'):T('x','x','y','y'),
                            T('y','x','y','x'):T('x','x','y','y')}))==0

# ---- lifting identity for profile H (used in wall analysis) ----
# In the free associative algebra, e^2=0 implies
# z = e + t[e,f] + t^2(e f^2 - f e f) satisfies z^2=0. Check symbolically using
# noncommutative expansion over the free algebra on e,f with relation e^2=0 via words.
def mul_free(A,B):
    out={}
    for wa,ca in A.items():
        for wb,cb in B.items():
            w=wa+wb
            # words are tuples; reduce occurrences of ('e','e') to zero
            if any(w[i]=='e' and w[i+1]=='e' for i in range(len(w)-1)): continue
            out[w]=out.get(w,0)+ca*cb
            if out[w]==0: del out[w]
    return out
def add_free(A,B,scale=1):
    out=dict(A)
    for w,c in B.items():
        out[w]=out.get(w,0)+scale*c
        if out[w]==0: del out[w]
    return out
E={('e',):1}; F={('f',):1}
EF=mul_free(E,F); FE=mul_free(F,E)
Qq=add_free(EF,FE,-1)  # q=[e,f]
r=add_free(mul_free(mul_free(E,mul_free(F,F)),{():1}),
           mul_free(mul_free(F,mul_free(E,F)),{():1}),-1)  # e f^2 - f e f
# z = e + t q + t^2 r; e^2=0 already (word ee killed)
tt=sp.Symbol('t')
def scalar_mul(A,c): return {w:c*val for w,val in A.items()}
Z=add_free(add_free(E,scalar_mul(Qq,tt)),scalar_mul(r,tt**2))
Z2=mul_free(Z,Z)
Z2_low={w:c for w,c in Z2.items() if len(w)<=4}
assert Z2_low=={}, Z2_low  # vanishes modulo J^5=0 (all words length >=5 lie in J^5)

out={
 "profiles_local_nilpotent_5":p5,
 "profiles_local_nilpotent_6":p6,
 "profiles_local_nilpotent_7":p7,
 "dim7_excluded_d2_eq_1":d2_one,
 "dim7_excluded_structural":[(2,3,1,1),(2,2,1,2)],
 "dim7_remaining_wall":remaining,
 "lemma3_commutator_square_zero_identity":True,
 "profile_H_lifting_identity_z2_zero":True,
 "exact_arithmetic":"integer/combinatorial and exact polynomial identities",
}
Path(__file__).with_name("local_cases.json").write_text(json.dumps(out,indent=1)+"\n")
print("Local nilpotent profile and identity checks (exact)")
print("  J dim5 profiles:",p5)
print("  J dim6 profiles:",p6)
print("  J dim7 profiles:",p7)
print("  J dim7 excluded: d2=1 profiles",d2_one,"plus (2,3,1,1),(2,2,1,2)")
print("  J dim7 remaining wall profiles:",remaining)
print("  Lemma 3 symmetric-quadruple identity and profile-H lifting identity z^2=0 verified")
print("ALL LOCAL CASE CHECKS PASSED")
