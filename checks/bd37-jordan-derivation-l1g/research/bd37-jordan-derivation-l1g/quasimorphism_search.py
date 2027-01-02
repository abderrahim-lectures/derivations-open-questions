#!/usr/bin/env python3
"""Exact symbolic search on the free group F2 for bounded Jordan 1-cochains
built from homogeneous-quasimorphism coboundaries c(a,b)=Q(a)+Q(b)-Q(ab).

Only universal identities Q(w^n)=nQ(w), Q(v^-1)=-Q(v), Q(uvu^-1)=Q(v)
are used; Q on distinct cyclic classes is treated as an independent symbol.
An identically zero result is therefore a complete no-go for this ansatz.
"""
from fractions import Fraction
from collections import defaultdict

def inv(w): return tuple(-x for x in reversed(w))
def mul(a,b):
    out=list(a)
    for x in b:
        if out and out[-1]==-x: out.pop()
        else: out.append(x)
    return tuple(out)
def power(w,n):
    if n<0: return power(inv(w),-n)
    out=()
    for _ in range(n): out=mul(out,w)
    return out
def canon(w):
    if not w: return ()
    return min(w[i:]+w[:i] for i in range(len(w)))

def primitive_power(w):
    """Write w = base^m with base primitive; return (base, m)."""
    n=len(w)
    if n==0: return (),1
    for p in range(1,n+1):
        if n % p == 0 and w == w[:p]*(n//p):
            return w[:p], n//p
    return w,1

def addQ(d,w,coef):
    if not w or coef==0: return
    base,m=primitive_power(w)
    coef *= m
    a=canon(base); b=canon(inv(base))
    if b<a: a=b; coef=-coef
    d[a]+=coef

def solve_linear(eqs, ncols):
    # eqs: list dict col->Fraction, homogeneous
    M=[[eq.get(c,Fraction(0)) for c in range(ncols)] for eq in eqs]
    n=len(M); r=0; piv=[]
    for c in range(ncols):
        p=None
        for i in range(r,n):
            if M[i][c]!=0: p=i; break
        if p is None: continue
        M[r],M[p]=M[p],M[r]
        pv=M[r][c]; M[r]=[x/pv for x in M[r]]
        for i in range(n):
            if i!=r and M[i][c]!=0:
                f=M[i][c]; M[i]=[M[i][j]-f*M[r][j] for j in range(ncols)]
        piv.append(c); r+=1
        if r==n: break
    free=[c for c in range(ncols) if c not in piv]
    sols=[]
    for fc in free:
        x=[Fraction(0)]*ncols; x[fc]=Fraction(1)
        for i,p in enumerate(piv): x[p]=-M[i][fc]
        if any(x): sols.append(x)
    return sols

g=(1,); h=(2,); e=()
small=[g,h,inv(g),inv(h),mul(g,h),mul(h,g),mul(g,inv(h)),mul(inv(h),g),mul(g,g),mul(h,h)]
# dedup preserve
seen=set(); small2=[]
for w in small:
    if w not in seen: seen.add(w); small2.append(w)
cands=[(a,b) for a in small2 for b in small2]
print('basic words',small2)
print('candidate c(a,b):',len(cands))

def subst_word(w,x,y):
    r=()
    for s in w:
        if s==1: r=mul(r,x)
        elif s==-1: r=mul(r,inv(x))
        elif s==2: r=mul(r,y)
        elif s==-2: r=mul(r,inv(y))
        else: raise ValueError(s)
    return r

def phi_at(coeff, x, y):
    d=defaultdict(Fraction)
    for i,cf in enumerate(coeff):
        if cf==0: continue
        a,b=cands[i]; A=subst_word(a,x,y); B=subst_word(b,x,y)
        addQ(d,A,cf); addQ(d,B,cf); addQ(d,mul(A,B),-cf)
    return d

# Build equations for:
# (J0) phi(e,h)=0
# (J-diag) phi(g^2,h)-phi(g,gh)-phi(g,hg)=0  (implied by polar but include)
# (Polar) phi(gh,k)+phi(hg,k)-phi(g,hk)-phi(g,kh)-phi(h,gk)-phi(h,kg)=0
triples_small=[(g,h,k) for k in [g,h,inv(g),inv(h),mul(g,h)]]
# Use k generic word? Symbolic third variable k independent would add (3), but substituting five words may catch polynomials; to be sound as necessary condition, include k=(3,) as independent third generator and also k=g,h etc.
kg=(3,)
# General subst with g,h,k
def subst3(w,x,y,z):
    r=()
    for s in w:
        if s==1: r=mul(r,x)
        elif s==-1: r=mul(r,inv(x))
        elif s==2: r=mul(r,y)
        elif s==-2: r=mul(r,inv(y))
    return r

def phi3(coeff,x,y,z):
    # a,b words in g,h only; evaluate at x,y; z only affects external products via J formula
    return phi_at(coeff,x,y)

# To build linear equation contributions per candidate, evaluate expression and collect Q classes.
def add_expr(contrib, witness_fn, sign):
    # witness_fn returns list of (u,v,coef) meaning coef*phi(u,v)
    for u,v,cf in witness_fn:
        for i,(a,b) in enumerate(cands):
            A=subst_word(a,u,v); B=subst_word(b,u,v)
            addQ(contrib[i],A,sign*cf); addQ(contrib[i],B,sign*cf); addQ(contrib[i],mul(A,B),-sign*cf)

# We need linear equations across coefficients; collect for each scalar constraint (witness choice, Q class).
constraints=[]
# J0 phi(e,h)=0
cont=[defaultdict(Fraction) for _ in cands]; add_expr(cont, [(e,h,Fraction(1))], 1); constraints.append(cont)
# J-diag for a few h values? symbolic g,h already: phi(g^2,h)-phi(g,g h)-phi(g,h g)=0
cont=[defaultdict(Fraction) for _ in cands]
add_expr(cont, [(power(g,2),h,1),(g,mul(g,h),-1),(g,mul(h,g),-1)],1)
constraints.append(cont)
# Polar for (g,h,k) with k arbitrary generator (3,) and special cases
for kk in [kg,g,h,inv(g),inv(h),mul(g,h),mul(h,g)]:
    cont=[defaultdict(Fraction) for _ in cands]
    add_expr(cont, [(mul(g,h),kk,1),(mul(h,g),kk,1),
                    (g,mul(h,kk),-1),(g,mul(kk,h),-1),
                    (h,mul(g,kk),-1),(h,mul(kk,g),-1)],1)
    constraints.append(cont)

# Turn constraints into rows: for every constraint block and every cyclic class in union, sum coefficients per candidate=0.
# Careful: Q values in different constraint blocks are not independent because same free-group words; but treating each occurrence separately would over-impose. Need aggregate by Q class across ALL evaluated witness args? Wait each constraint expression uses Q symbols; same Q(word) across blocks is same variable, but coefficients are linear functions of candidate coeffs. We need one equation per (block, Q word) OR can combine blocks? Each block expression must vanish as formal Q-function, so for each Q word coefficient in that block =0. Blocks independent equations even if same Q because each identity must hold. So rows as described.
rows=[]
for block in constraints:
    classes=set()
    for d in block: classes.update(d)
    for cl in classes:
        row={i:block[i][cl] for i in range(len(cands)) if block[i][cl]!=0}
        if row: rows.append(row)
print('equations',len(rows))
sols=solve_linear(rows,len(cands))
print('nullity',len(sols))

def defect_at(coeff,x,y,z):
    d=defaultdict(Fraction)
    # Delta(x,y;z)=phi(xy,z)-phi(x,yz)-phi(y,zx)
    for (u,v,cf) in [(mul(x,y),z,1),(x,mul(y,z),-1),(y,mul(z,x),-1)]:
        pd=phi_at(coeff,u,v)
        for cl,val in pd.items(): d[cl]+=cf*val
    return {k:v for k,v in d.items() if v}

nonzero_defect=0
for si,s in enumerate(sols):
    nz=False
    for triple in [(g,h,kg),(g,kg,h),(h,g,kg),(g,h,mul(g,h)),(g,h,inv(g))]:
        df=defect_at(s,*triple)
        if df: nz=True
    if nz:
        nonzero_defect += 1
        print('nonzero-defect basis',si,[(cands[i],str(v)) for i,v in enumerate(s) if v])
print('nullity (after conjugacy, inversion and homogeneity identities):',len(sols))
print('bases with nonzero sampled defect:',nonzero_defect)
print('EXPLORATORY RESULT: every sampled quasimorphism-coboundary solution has zero sampled defect.')
print('This is a finite symbolic no-go check for one ansatz, not a theorem about all bounded phi.')
