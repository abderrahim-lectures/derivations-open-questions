#!/usr/bin/env python3
"""Independent exact verifier for the m6 BD-14 part-3 class of 226,110
supports of sizes 12..16 over EVERY field.

Run from any directory:
    python3 .ultramath/smyci10zz/m6/research/bd14/part3/verify_class12_16.py

Uses only exact integer arithmetic, deterministic enumeration, and SHA-256
of an explicitly serialized canonical support list.  No randomness, no
floating point, and no runtime dependence on other members' files.
"""
import json,itertools,pathlib,collections,hashlib,time
HERE=pathlib.Path(__file__).resolve().parent
CERT=json.loads((HERE/'certificate.json').read_text())
TPDISK=HERE/'templates_m3_d5.tsv'
P=list(itertools.permutations(range(5)))
PID={p:i for i,p in enumerate(P)}
PERMS=[''.join(map(str,p)) for p in P]
UNITS=[(r,c) for r in range(3) for c in range(3)]
SYMS=list(itertools.permutations(range(5)))

def tim(g):
    return hashlib.sha256(('\n'.join(g)+'\n').encode()).hexdigest()

def dl(w,j):
    rem=[x for x in w if x!=str(j)]
    order=sorted(rem)
    mp={x:str(k) for k,x in enumerate(order)}
    return ''.join(mp[x] for x in rem)

def invd(s):
    out=[None]*5
    for i,x in enumerate(s): out[int(x)]=str(i)
    return ''.join(out)

def rel(p,q):
    ip=invd(p); return ''.join(ip[int(ch)] for ch in q)

def det_int(M):
    n=len(M); det=0
    for perm in itertools.permutations(range(n)):
        inv=sum(1 for a in range(n) for bb in range(a+1,n) if perm[a]>perm[bb])
        prod=1
        for r in range(n): prod*=M[r][perm[r]]
        det += (-1 if inv%2 else 1)*prod
    return det

def word_value(T,p):
    """Value of a product of five matrix units on a word; -1 means zero."""
    r,c=T[p[0]]
    for x in p[1:]:
        u,v=T[x]
        if c!=u: return -1
        c=v
    return 3*r+c

def transform_word(p,pi,rev):
    q=p[::-1] if rev else p
    return tuple(pi[x] for x in q)

def transform_support(S,pi,rev):
    return tuple(sorted(PID[transform_word(P[i],pi,rev)] for i in S))

t0=time.time()
# ---- 1. Pair graph from the copied part-1 strong templates. ----
D=set()
rows=[l for l in TPDISK.read_text().splitlines() if l.strip()]
assert len(rows)==39 # header + 38 templates
for l in rows[1:]:
    d=l.split('\t')[0]
    assert len(d)==5 and ''.join(sorted(d))=='01234'
    D|={d,invd(d)}
assert len(D)==42
adj=[[False]*120 for _ in range(120)]
for i,p in enumerate(PERMS):
    for k,q in enumerate(PERMS):
        if i!=k and rel(p,q) in D:
            adj[i][k]=True
print('part-1 pair graph rebuilt: 38 templates -> symmetric delta set',len(D))

# ---- 2. Verify each base kernel, its rank-7 unit minor, all templates, cliques. ----
all_by_size=collections.defaultdict(set)
assert len(CERT['bases'])==2
base_counts=[]
for b in CERT['bases']:
    bi=b['base_index']
    C=[PID[tuple(map(int,w))] for w in b['words']]
    coeff=b['coefficients']
    assert len(C)==8 and len(set(C))==8
    assert all(abs(c)==1 for c in coeff)
    Cset=set(C)
    # C is connected in pair graph
    vis={C[0]}; st=[C[0]]
    while st:
        u=st.pop()
        for v in C:
            if v not in vis and adj[u][v]: vis.add(v); st.append(v)
    assert len(vis)==8
    # h_C lies in every contraction kernel over Z
    for j in range(5):
        sums=collections.defaultdict(int)
        for w,c in zip(C,coeff):
            sums[dl(PERMS[w],j)]+=c
        assert all(v==0 for v in sums.values())
    # Contraction matrix restricted to C has a 7x7 minor det +-1.
    crows=[]
    for j in range(5):
        d={w:dl(PERMS[w],j) for w in C}
        for code in sorted(set(d.values())):
            crows.append([1 if d[w]==code else 0 for w in C])
    um=b['contraction_unit_minor']
    MM=[[crows[r][c] for c in um['cols']] for r in um['rows']]
    dv=det_int(MM)
    assert abs(dv)==1 and dv==um['det']
    # Q is exactly the common pair-nonneighborhood of C.
    Q=[PID[tuple(map(int,w))] for w in b['Q']]
    Qset=set(Q)
    Qcalc=[s for s in range(120) if s not in Cset and all(not adj[s][c] for c in C)]
    assert Q==Qcalc and len(Q)==len(Qset)
    # Verify all embedded m11 bridge templates and compute their zero-both sets.
    templates={}
    Z={}
    for sw,rec in b['templates'].items():
        s=PID[tuple(map(int,sw))]
        assert s in Qset
        assert len(rec['slice0_units'])==5 and len(rec['slice1_units'])==5
        var=rec['variable']; assert 0<=var<5
        assert [k for k in range(5) if rec['slice0_units'][k]!=rec['slice1_units'][k]]==[var]
        T0=[UNITS[x] for x in rec['slice0_units']]
        T1=[UNITS[x] for x in rec['slice1_units']]
        vals0=[word_value(T0,P[w]) for w in range(120)]
        vals1=[word_value(T1,P[w]) for w in range(120)]
        H=[0,0]
        for idx,Tvals in enumerate((vals0,vals1)):
            for w,c in zip(C,coeff):
                v=Tvals[w]
                if v>=0:
                    assert v==rec['V_unit']
                    H[idx]+=c
        W=[1 if vals0[s]==rec['V_unit'] else 0,
           1 if vals1[s]==rec['V_unit'] else 0]
        assert all(vals0[s]<0 or vals0[s]==rec['V_unit'] for _ in [0])
        assert all(vals1[s]<0 or vals1[s]==rec['V_unit'] for _ in [0])
        assert H==rec['H'] and W==rec['W']
        det=H[0]*W[1]-H[1]*W[0]
        assert abs(det)==1 and det==rec['det']
        Z[s]={w for w in Q if vals0[w]<0 and vals1[w]<0}
        templates[s]=rec
    assert set(templates)==Qset
    # Compatibility graph and exhaustive maximal-clique enumeration.
    graph={t:{u for u in Q if u!=t and u in Z[t] and t in Z[u]} for t in Q}
    computed_good=[]
    def rec(Cc,cands):
        # enumerate every clique of the compatibility graph exactly once
        if Cc:
            T=Cc
            vis={T[0]}; st=[T[0]]
            while st:
                u=st.pop()
                for v in T:
                    if v not in vis and adj[u][v]: vis.add(v); st.append(v)
            if len(vis)==len(T):
                S=C+list(T); ok=True
                for j in range(5):
                    cnt=collections.Counter(dl(PERMS[s],j) for s in S)
                    if not any(cnt[dl(PERMS[t],j)]==1 for t in T): ok=False; break
                if ok:
                    # Explicit compatibility check: every t's template kills T\{t}.
                    for t in T:
                        for u in T:
                            if u!=t: assert u in Z[t]
                    computed_good.append(tuple(sorted(T)))
        for v in sorted(cands):
            rec(Cc+[v], {u for u in cands if u>v and u in graph[v]})
    rec([],set(Q))
    computed_good.sort()
    stored_good=[]
    for Tw in b['good_cliques']:
        T=tuple(sorted(PID[tuple(map(int,w))] for w in Tw))
        assert all(t in Qset for t in T)
        stored_good.append(T)
    assert computed_good==stored_good
    sizes=collections.Counter(len(T) for T in computed_good)
    base_counts.append((bi,len(computed_good),dict(sorted(sizes.items()))))
    # Generate all symmetry images: precompute the 240 index maps and use bitmasks.
    symmaps=[]
    for pi in SYMS:
        for rev in (0,1):
            symmaps.append([PID[tuple(pi[x] for x in (P[i][::-1] if rev else P[i]))] for i in range(120)])
    for T in computed_good:
        base=set(C+list(T)); sz=len(base)
        for arr in symmaps:
            mask=0
            for s in base: mask |= 1<<arr[s]
            all_by_size[sz].add(mask)
    print('base',bi,': C connected; h_C in K; unit 7x7 minor det=',
          um['det'],'; templates',len(templates),'; good cliques',len(computed_good),
          'sizes',dict(sorted(sizes.items())))

# ---- 3. Exact support class counts and SHA-256 pins. ----
total=0
for sz in sorted(all_by_size):
    lines=[]
    for m in sorted(all_by_size[sz]):
        lines.append(' '.join(str(i) for i in range(120) if (m>>i)&1))
    lines.sort()
    h=hashlib.sha256(('\n'.join(lines)+'\n').encode()).hexdigest()
    assert str(sz) in CERT['support_counts']
    assert len(all_by_size[sz])==CERT['support_counts'][str(sz)]
    assert h==CERT['support_sha256'][str(sz)]
    total+=len(all_by_size[sz])
    print('size',sz,'distinct supports',len(all_by_size[sz]),'sha256',h)
assert total==CERT['total_supports']==2785950
assert sorted(all_by_size)==[9,10,11,12,13,14,15,16]
# every support bitmask has the expected popcount
for sz,ss in all_by_size.items():
    for m in ss: assert m.bit_count()==sz
print('base statistics:',base_counts)
print('total distinct supports covered:',total)
print('ALL EXACT CLASS9-16 CHECKS PASSED (EVERY FIELD) in %.2fs'%(time.time()-t0))
