#!/usr/bin/env python3
"""Exact verification of the 13 listed F_2 minimal reduced 3-dimensional LLD matrix models
from de Seguins Pazzis, arXiv:1405.1575 (Theorem in Section LLDsection), plus the
dim V = 3 part; exact F_2 arithmetic only and deterministic."""
import itertools, json, sys

def rank_mod2(rows):
    R=[r[:] for r in rows]; m=len(R)
    if m==0: return 0
    n=len(R[0]); rr=0
    for c in range(n):
        piv=None
        for i in range(rr,m):
            if R[i][c]&1: piv=i; break
        if piv is None: continue
        R[rr],R[piv]=R[piv],R[rr]
        for i in range(m):
            if i!=rr and (R[i][c]&1):
                R[i]=[R[i][j]^R[rr][j] for j in range(n)]
        rr+=1
        if rr==m: break
    return rr

def nullspace_mod2(rows):
    R=[r[:] for r in rows]; m=len(R); n=len(R[0]) if m else 0
    piv=[]; rr=0
    for c in range(n):
        q=None
        for i in range(rr,m):
            if R[i][c]&1: q=i; break
        if q is None: continue
        R[rr],R[q]=R[q],R[rr]
        for i in range(m):
            if i!=rr and (R[i][c]&1):
                R[i]=[R[i][j]^R[rr][j] for j in range(n)]
        piv.append(c); rr+=1
        if rr==m: break
    free=[c for c in range(n) if c not in piv]
    basis=[]
    for fc in free:
        v=[0]*n; v[fc]=1
        for i,c in enumerate(piv): v[c]=R[i][fc]
        basis.append(v)
    return basis

def coeff_mats(entries):
    """entries m x n of tuples (cx,cy,cz) over F2; return 3 matrices m x n."""
    m=len(entries); n=len(entries[0])
    A=[[[0]*n for _ in range(m)] for _ in range(3)]
    for i in range(m):
        for k in range(n):
            for j in range(3): A[j][i][k]=entries[i][k][j]&1
    return A

def sub_matrix(entries, p):
    """M(p) for p in F2^3."""
    m=len(entries); n=len(entries[0])
    return [[sum(p[j]*entries[i][k][j] for j in range(3))&1 for k in range(n)] for i in range(m)]

def is_LLD(entries, params_subset, n):
    """whether subspace of operator space spanned by params_subset is LLD:
       for every u in F2^n exists nonzero coefficient vector in span(params_subset) with M(p)u=0."""
    # params_subset: list of basis vectors in F2^3 for T (dim 1,2,3); enumerate all nonzero combos
    m=len(entries)
    combos=[]
    k=len(params_subset)
    for coeff in itertools.product([0,1],repeat=k):
        if any(coeff): combos.append([sum(coeff[t]*params_subset[t][j] for t in range(k))&1 for j in range(3)])
    for u in itertools.product([0,1],repeat=n):
        ok=False
        for p in combos:
            M=sub_matrix(entries,p)
            v=[sum(M[i][k]*u[k] for k in range(n))&1 for i in range(m)]
            if all(x==0 for x in v): ok=True; break
        if not ok: return False
    return True

def is_reduced(entries,m,n):
    # common kernel 0
    A=coeff_mats(entries)
    # stack all 8 (or 3) matrices in params? matrix M(p) for all p (8 matrices)
    rows=[]
    for p in itertools.product([0,1],repeat=3):
        if any(p): rows.extend(sub_matrix(entries,p))
    ker=nullspace_mod2(rows) if rows else []
    red_kernel = len(ker)==0
    # essential range = F2^m: span of all image columns; rank of column vectors
    cols=[]
    for p in itertools.product([0,1],repeat=3):
        if any(p):
            M=sub_matrix(entries,p)
            for k in range(n):
                cols.append([M[i][k] for i in range(m)])
    red_range = rank_mod2(cols)==m
    return red_kernel and red_range

def rank_dist_f2(entries):
    cnt={}; m=len(entries); n=len(entries[0])
    for p in itertools.product([0,1],repeat=3):
        if not any(p): continue
        r=rank_mod2(sub_matrix(entries,p)); cnt[r]=cnt.get(r,0)+1
    return tuple(sorted(cnt.items()))

def T(entries): return [[tuple(e) for e in row] for row in entries]
def entry(*c): return tuple(c)

models=[]
# helper e(cx,cy,cz)
def M(rows): return T(rows)
x=(1,0,0); y=(0,1,0); z=(0,0,1); o=(0,0,0)
# Case (b) dim U=2 dim V=3, 3x2
models.append(('b_u2_v3', M([
 [x, o],
 [y, y],
 [o, z]]),3,2))
# Case (c) dim U=3 dim V=3, six 3x3
models.append(('c1', M([[o,x,y],[x,o,z],[y,z,o]]),3,3))
models.append(('c2', M([[o,x,entry(1,0,1)],[x,o,y],[entry(1,1,0),z,o]]),3,3))
models.append(('c3', M([[x,o,z],[y,y,o],[o,z,o]]),3,3))
models.append(('c4', M([[x,o,y],[entry(0,1,1),y,o],[o,z,o]]),3,3))
models.append(('c5', M([[x,y,o],[y,y,z],[o,z,o]]),3,3))
models.append(('c6', M([[x,o,y],[y,y,z],[o,z,o]]),3,3))
# Case (d) dim U=4 dim V=3, five 3x4
models.append(('d1', M([[x,o,y,o],[y,y,o,z],[o,z,o,o]]),3,4))
models.append(('d2', M([[x,o,y,z],[y,y,o,o],[o,z,o,o]]),3,4))
models.append(('d3', M([[x,o,z,o],[y,y,o,z],[o,z,o,o]]),3,4))
models.append(('d4', M([[x,o,y,z],[y,y,z,o],[o,z,o,o]]),3,4))
models.append(('d5', M([[y,o,z,z],[o,z,x,o],[x,x,o,y]]),3,4))
# Case (e) dim U=5 dim V=3, one 3x5
models.append(('e1', M([[x,o,y,z,o],[y,y,o,o,z],[o,z,o,o,o]]),3,5))

def main():
    out=[]; ok=True
    basis=[[1,0,0],[0,1,0],[0,0,1]]
    for name,ent,m,n in models:
        A=coeff_mats(ent)
        # dimension of span of coefficient matrices
        vec=[[A[j][i][k] for i in range(m) for k in range(n)] for j in range(3)]
        dim=rank_mod2(vec)
        lld=is_LLD(ent,basis,n)
        red=is_reduced(ent,m,n)
        # minimal: every hyperplane of S (7 nonzero linear functionals on F2^3) is not LLD
        hyps=[]
        for c in itertools.product([0,1],repeat=3):
            if not any(c): continue
            # basis of hyperplane {p: c.p=0}
            # find 2 independent vectors
            vecs=[p for p in itertools.product([0,1],repeat=3) if any(p) and sum(c[j]*p[j] for j in range(3))%2==0]
            b=[list(v) for v in vecs[:2]]
            # ensure independent
            if rank_mod2(b)<2:
                # pick any other
                for v in vecs:
                    if rank_mod2([b[0],list(v)])==2: b=[b[0],list(v)]; break
            hyps.append(is_LLD(ent,b,n))
        minimal = not any(hyps)
        rd=rank_dist_f2(ent)
        res={'name':name,'m':m,'n':n,'dim':dim,'LLD':lld,'reduced':red,'minimal':minimal,'rank_dist':rd}
        out.append(res)
        if dim!=3 or not lld or not red or not minimal: ok=False
    print(json.dumps(out,indent=2))
    # check rank distributions distinct for models with same (m,n)
    from collections import defaultdict
    grp=defaultdict(list)
    for r in out: grp[(r['m'],r['n'])].append((r['name'],r['rank_dist']))
    distinct=True
    for k,v in grp.items():
        vals=[x[1] for x in v]
        if len(set(vals))!=len(vals):
            distinct=False; print('DUP',k,v)
    print('ALL_F2_TRIPLES_OK' if ok else 'FAIL')
    print('RANKDIST_DISTINCT_WITHIN_DIM' if distinct else 'RANKDIST_COLLISION')
    return 0 if ok else 1

if __name__=='__main__': sys.exit(main())
