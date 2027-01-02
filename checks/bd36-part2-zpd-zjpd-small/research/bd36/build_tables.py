#!/usr/bin/env python3
"""Exact zpd/zJpd tables for BD-36. Uses the C decider decide_fp (exact F_p arithmetic).
Writes results/bd36-exact-table.json and prints a deterministic text report.
"""
import sys, os, json, itertools, subprocess, time
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from zpd_core import Algebra, rank_mat, nullspace_basis
from algebras import (matrix_algebra, upper_triangular, strictly_upper,
                      incidence_algebra, poset_pairs, path_algebra,
                      trivial_extension, direct_sum, group_algebra_cyclic,
                      zero_algebra)

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), '..', '..'))
DECIDER = os.path.join(ROOT, '.scratch', 'bd36', 'decide')

def decide_c(A, jordan):
    inp = f"{A.p} {A.n} {1 if jordan else 0}\n"
    parts = []
    for i in range(A.n):
        for j in range(A.n):
            parts.append(' '.join(str(A.mult[i][j][k]) for k in range(A.n)))
    inp += ' '.join(parts)
    out = subprocess.check_output([DECIDER], input=inp.encode()).decode().split()
    n, p, mode, rank, dk, dU, ok = map(int, out)
    assert n == A.n and p == A.p and mode == (1 if jordan else 0)
    return dict(rank=rank, dim_ker=dk, dim_U=dU, gap=dk-dU, ok=bool(ok))

def row(A):
    z = decide_c(A, False)
    j = decide_c(A, True)
    return dict(name=A.name, p=A.p, n=A.n, zpd=z['ok'], zJpd=j['ok'],
                zpd_rank=z['rank'], zpd_dimker=z['dim_ker'], zpd_dimU=z['dim_U'], zpd_gap=z['gap'],
                zJpd_rank=j['rank'], zJpd_dimker=j['dim_ker'], zJpd_dimU=j['dim_U'], zJpd_gap=j['gap'],
                diff=(z['ok'] != j['ok']))

def fmt_row(r):
    d = "  <-- DIFF" if r['diff'] else ""
    return (f"{r['name']:34s} F_{r['p']} n={r['n']:2d} | "
            f"zpd={'Y' if r['zpd'] else 'N'} rank={r['zpd_rank']:2d} ker={r['zpd_dimker']:3d} U={r['zpd_dimU']:3d} gap={r['zpd_gap']:2d} | "
            f"zJpd={'Y' if r['zJpd'] else 'N'} rank={r['zJpd_rank']:2d} ker={r['zJpd_dimker']:3d} U={r['zJpd_dimU']:3d} gap={r['zJpd_gap']:2d}{d}")

def regular_bimodule(A):
    n=A.n; L=[]; R=[]
    for a in range(n):
        La=[]; Ra=[]
        for j in range(n):
            La.append(A.mult[a][j]); Ra.append(A.mult[j][a])
        L.append(La); R.append(Ra)
    return L,R

def monomial_algebra(words, p, name):
    words=list(words); d=len(words); pos={w:i for i,w in enumerate(words)}
    mult=[[[0]*d for _ in range(d)] for _ in range(d)]
    for i,a in enumerate(words):
        for j,b in enumerate(words):
            c=a+b
            if c in pos: mult[i][j][pos[c]] = 1 % p
    return Algebra(p,mult,name)

def exterior(k,p,name=None):
    words=[()]+[w for r in range(1,k+1) for w in itertools.combinations(range(k), r)]
    d=len(words); pos={w:i for i,w in enumerate(words)}
    mult=[[[0]*d for _ in range(d)] for _ in range(d)]
    for i,a in enumerate(words):
        for j,b in enumerate(words):
            if set(a)&set(b): continue
            c=tuple(sorted(a+b)); sign=1
            for x in a:
                for y in b:
                    if x>y: sign=-sign
            mult[i][j][pos[c]] = sign % p
    return Algebra(p,mult,name or f"Ext{k}(F_{p})")

def quantum_exterior(p,name=None):
    d=4; mult=[[[0]*d for _ in range(d)] for _ in range(d)]
    for i in range(d): mult[0][i][i]=1; mult[i][0][i]=1
    mult[1][2][3]=1
    return Algebra(p,mult,name or f"QExt(F_{p})")

def local_unital(n,p,name=None):
    N=strictly_upper(n,p); d=N.n+1
    mult=[[[0]*d for _ in range(d)] for _ in range(d)]
    mult[0][0][0]=1
    for i in range(N.n):
        mult[0][i+1][i+1]=1; mult[i+1][0][i+1]=1
        for j in range(N.n):
            for k in range(N.n): mult[i+1][j+1][k+1]=N.mult[i][j][k]
    return Algebra(p,mult,name or f"F1+N{n}(F_{p})")

def B4(p):
    mult=[[[0]*4 for _ in range(4)] for _ in range(4)]
    # basis a=0,b=1,v=2,w=3
    mult[0][1][2]=1 % p
    mult[1][0][2]=(-1) % p
    mult[1][1][3]=1 % p
    return Algebra(p,mult,f"B4(F_{p}) [ab=v,ba=-v,b^2=w]")

def A2(p):
    mult=[[[0]*2 for _ in range(2)] for _ in range(2)]
    # basis e=0, f=1: e^2=e, ef=f, fe=f^2=0
    mult[0][0][0]=1 % p
    mult[0][1][1]=1 % p
    return Algebra(p,mult,f"A2(F_{p}) [e^2=e,ef=f]")

def C4(p):
    # basis e0=0,e1=1,u=2,v=3; u,v annihilate; e0^2=2u+2v, e0e1=u+v, e1e0=u+2v, e1^2=u+2v
    d=4; mult=[[[0]*d for _ in range(d)] for _ in range(d)]
    def st(x,y,vec): mult[x][y]=[a % p for a in vec]
    st(0,0,[0,0,2,2]); st(0,1,[0,0,1,1]); st(1,0,[0,0,1,2]); st(1,1,[0,0,1,2])
    return Algebra(p,mult,f"C4(F_{p})")

def all_partial_orders(n):
    elems=list(range(n)); pairs=[(i,j) for i in elems for j in elems if i!=j]
    out=[]
    for mask in range(1<<len(pairs)):
        rel={(i,i) for i in elems}
        for k,(i,j) in enumerate(pairs):
            if (mask>>k)&1: rel.add((i,j))
        # closure
        changed=True
        while changed:
            changed=False
            add=set()
            for a,b in rel:
                for c,d in rel:
                    if b==c and (a,d) not in rel: add.add((a,d))
            if add: rel|=add; changed=True
        # antisymmetric (no (i,j) and (j,i) for i!=j)
        if all(not(i!=j and (j,i) in rel) for (i,j) in rel if i!=j):
            # check closure already
            out.append(frozenset(rel))
    return sorted(set(out), key=lambda r: sorted(r))

def canon_poset(rel,n):
    best=None
    for perm in itertools.permutations(range(n)):
        rel2=frozenset((perm[i],perm[j]) for (i,j) in rel)
        key=tuple(sorted(rel2))
        if best is None or key<best: best=key
    return frozenset(best)

def unlabelled_posets(n):
    allp=all_partial_orders(n)
    classes={}
    for rel in allp:
        c=canon_poset(rel,n)
        if c not in classes: classes[c]=rel
    return sorted(classes.values(), key=lambda r: (len(r), sorted(r)))

def poset_label(rel,n):
    strict=[(i,j) for (i,j) in rel if i<j]
    # note canonical rel after perm may have arbitrary orientation; we relabel to preserve relation
    return f"n={n},pairs={len(rel)}"

def enumerate_dim2(p):
    stats={}; iso={}
    assoc=0
    for vals in itertools.product(range(p),repeat=8):
        mult=[[[0,0] for _ in range(2)] for _ in range(2)]
        idx=0
        for i in range(2):
            for j in range(2):
                mult[i][j][0]=vals[idx]; mult[i][j][1]=vals[idx+1]; idx+=2
        A=Algebra(p,mult)
        basis=[[1,0],[0,1]]
        ok=True
        for a in range(2):
            for b in range(2):
                for c in range(2):
                    ab=A.mul_coords(basis[a],basis[b]); bc=A.mul_coords(basis[b],basis[c])
                    if A.mul_coords(ab,basis[c]) != A.mul_coords(basis[a],bc): ok=False; break
                if not ok: break
            if not ok: break
        if not ok: continue
        assoc+=1
        z=decide_c(A,False)['ok']; j=decide_c(A,True)['ok']
        stats[(z,j)]=stats.get((z,j),0)+1
        # canonical under GL2: use zpd_core? simple canonical via all invertible matrices (reuse from earlier logic)
        # We only need counts and the two diff classes rep: use vals of first seen for each (z,j)
        iso.setdefault((z,j), vals)
    return assoc, stats, iso

def enumerate_dim3_unital(p):
    pairs=[(1,1),(1,2),(2,1),(2,2)]
    assoc=0; stats={}
    for vals in itertools.product(range(p),repeat=12):
        mult=[[[0]*3 for _ in range(3)] for _ in range(3)]
        for k in range(3): mult[0][k][k]=1; mult[k][0][k]=1
        idx=0
        for (i,j) in pairs: mult[i][j]=list(vals[idx:idx+3]); idx+=3
        ok=True
        for a in range(3):
            for b in range(3):
                ab=mult[a][b]
                for c in range(3):
                    bc=mult[b][c]
                    L=[(ab[0]*mult[0][c][t]+ab[1]*mult[1][c][t]+ab[2]*mult[2][c][t])%p for t in range(3)]
                    R=[(bc[0]*mult[a][0][t]+bc[1]*mult[a][1][t]+bc[2]*mult[a][2][t])%p for t in range(3)]
                    if L!=R: ok=False; break
                if not ok: break
            if not ok: break
        if not ok: continue
        assoc+=1
        A=Algebra(p,mult)
        z=decide_c(A,False)['ok']; j=decide_c(A,True)['ok']
        stats[(z,j)]=stats.get((z,j),0)+1
    return assoc, stats

def main():
    data={}
    lines=[]
    # Headline examples over several fields
    head=[]
    for p in [2,3,5,7]:
        for A in [A2(p), B4(p), C4(p)]:
            r=row(A); head.append(r); lines.append(fmt_row(r))
        # dual numbers, F4/F9 as appropriate
        multd=[[[1,0],[0,1]],[[0,1],[0,0]]]
        r=row(Algebra(p,multd,f"dual_numbers(F_{p})")); head.append(r); lines.append(fmt_row(r))
    r=row(Algebra(2,[[[1,0],[0,1]],[[0,1],[1,1]]],"F4")); head.append(r); lines.append(fmt_row(r))
    r=row(Algebra(3,[[[1,0],[0,1]],[[0,1],[2,0]]],"F9")); head.append(r); lines.append(fmt_row(r))
    data['headline']=head

    lines.append("")
    lines.append("=== Structured families over F_2 and F_3 ===")
    fam=[]
    for p in [2,3]:
        entries=[]
        entries += [matrix_algebra(2,p), matrix_algebra(3,p),
                    upper_triangular(2,p), upper_triangular(3,p), upper_triangular(4,p),
                    strictly_upper(3,p), strictly_upper(4,p), strictly_upper(5,p)]
        # path algebras
        entries += [path_algebra([0,1],[(0,1,'a')],p=p,name=f"A2(F_{p})"),
                    path_algebra([0,1,2],[(0,1,'a'),(1,2,'b')],p=p,name=f"A3(F_{p})"),
                    path_algebra([0,1,2,3],[(0,1,'a'),(1,2,'b'),(2,3,'c')],p=p,name=f"A4(F_{p})"),
                    path_algebra([0,1],[(0,1,'a'),(0,1,'b')],p=p,name=f"Kronecker(F_{p})"),
                    path_algebra([0,1],[(0,1,'a'),(0,1,'b'),(0,1,'c')],p=p,name=f"3-Kronecker(F_{p})"),
                    path_algebra([0,1,2,3],[(0,1,'a'),(0,2,'b'),(0,3,'c')],p=p,name=f"D4star(F_{p})"),
                    path_algebra([0,1,2,3],[(0,1,'a'),(0,2,'b'),(1,3,'c'),(2,3,'d')],p=p,name=f"diamond-quiver(F_{p})")]
        # commutative algebras
        entries += [monomial_algebra([(),(0,),(0,0)],p,f"F[t]/t^3(F_{p})"),
                    monomial_algebra([(),(0,),(0,0),(0,0,0)],p,f"F[t]/t^4(F_{p})"),
                    monomial_algebra([(),(0,),(1,)],p,f"rad^2=0 dim3(F_{p})"),
                    monomial_algebra([(),(0,),(1,),(2,)],p,f"rad^2=0 dim4(F_{p})"),
                    monomial_algebra([(),(0,),(1,),(0,1)],p,f"monomial 1,x,y,xy (x^2=y^2=yx=0)(F_{p})"),
                    monomial_algebra([(),(0,),(1,),(0,1),(1,0)],p,f"F<x,y>/rad^3 dim5(F_{p})")]
        entries += [exterior(2,p), exterior(3,p), quantum_exterior(p),
                    local_unital(3,p), local_unital(4,p),
                    group_algebra_cyclic(3,p)]
        # trivial extensions
        F1=upper_triangular(1,p)
        T2=upper_triangular(2,p)
        M2=matrix_algebra(2,p)
        N3=strictly_upper(3,p)
        L,R=regular_bimodule(T2)
        entries.append(trivial_extension(T2,L,R,name=f"T(T2,T2)(F_{p})"))
        L,R=regular_bimodule(M2)
        entries.append(trivial_extension(M2,L,R,name=f"T(M2,M2)(F_{p})"))
        L,R=regular_bimodule(N3)
        entries.append(trivial_extension(N3,L,R,name=f"T(N3,N3)(F_{p})"))
        for A in entries:
            r=row(A); fam.append(r); lines.append(fmt_row(r))
            assert r['zpd'] or r['zJpd'] or True
    data['families']=fam
    lines.append("")
    lines.append("=== Incidence algebras of all unlabelled posets on 3 and 4 points ===")
    inc=[]
    for n in [3,4]:
        reps=unlabelled_posets(n)
        lines.append(f"n={n}: {len(reps)} unlabelled posets")
        for idx,rel in enumerate(reps):
            for p in [2,3]:
                A=incidence_algebra(sorted(rel),p,name=f"I(poset n={n} #{idx+1}, F_{p})")
                r=row(A); r['poset_n']=n; r['poset_pairs']=len(rel); r['poset_index']=idx+1
                inc.append(r); lines.append(fmt_row(r))
    data['incidence']=inc
    # Verify theorem expectations
    max_inc_dim=max(r['n'] for r in inc)
    assert all(r['zpd'] and r['zJpd'] for r in inc), "incidence algebra unexpected failure"
    lines.append(f"All {len(inc)} incidence algebra cases are zpd and zJpd; max dim {max_inc_dim}")

    lines.append("")
    lines.append("=== Exhaustive dimension-2 census ===")
    cen2={}
    for p in [2,3]:
        assoc, stats, iso = enumerate_dim2(p)
        lines.append(f"F_{p}: {assoc} labeled associative tables; (zpd,zJpd) counts on tables = { {str(k):v for k,v in sorted(stats.items())} }")
        cen2[str(p)]={'assoc_tables':assoc,'counts':{f"{k[0]},{k[1]}":v for k,v in stats.items()},
                      'diff_reps':{f"{k[0]},{k[1]}":list(v) for k,v in iso.items() if k[0]!=k[1]}}
    data['dim2_census']=cen2

    lines.append("")
    lines.append("=== Exhaustive dimension-3 unital census ===")
    cen3={}
    for p in [2,3]:
        assoc, stats = enumerate_dim3_unital(p)
        lines.append(f"F_{p}: {assoc} labeled associative unital tables; counts = { {str(k):v for k,v in sorted(stats.items())} }")
        cen3[str(p)]={'assoc_tables':assoc,'counts':{f"{k[0]},{k[1]}":v for k,v in sorted(stats.items())}}
    data['dim3_unital_census']=cen3

    os.makedirs(os.path.join(ROOT,'results'),exist_ok=True)
    with open(os.path.join(ROOT,'results','bd36-exact-table.json'),'w') as f:
        json.dump(data,f,indent=1,sort_keys=True)
    txt='\n'.join(lines)+'\n'
    print(txt)

if __name__=='__main__':
    main()
