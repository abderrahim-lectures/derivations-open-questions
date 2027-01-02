#!/usr/bin/env python3
"""Independent exact all-field verifier for certificate.json.

No randomness or floating-point arithmetic enters any certificate check.  The
claimed class is defined by the listed generated supports and S_5 x reversal;
the discovery/enumeration programs are not executed or trusted here.
"""
import argparse,csv,hashlib,itertools,json,time,collections
from pathlib import Path
from fractions import Fraction
from math import gcd,lcm
import sympy as sp
from sympy.matrices.normalforms import smith_normal_form

ROOT=Path(__file__).resolve().parent
CERT=json.loads((ROOT/'certificate.json').read_text())
BASE=json.loads((ROOT/'data/size8_cut_certificate.json').read_text())['reps']
OLD=json.loads((ROOT/'data/size9_16_certificate.json').read_text())
W5=[''.join(p) for p in itertools.permutations('01234')]
PID={w:i for i,w in enumerate(W5)}
UNITS=[(r,c) for r in range(3) for c in range(3)]
P4=[''.join(map(str,p)) for p in itertools.permutations(range(4))]

def file_sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
assert file_sha(ROOT/'data/size8_cut_certificate.json')==CERT['base_size8_certificate_sha256']
assert file_sha(ROOT/'data/templates_m3_d5.tsv')==CERT['pair_templates_sha256']
assert file_sha(ROOT/'data/size9_16_certificate.json')==CERT['old_class_certificate_sha256']

def invword(s):
    out=['']*5
    for i,c in enumerate(s):out[int(c)]=str(i)
    return ''.join(out)
rows=list(csv.DictReader(open(ROOT/'data/templates_m3_d5.tsv'),delimiter='\t'))
assert len(rows)==38
D={r['delta'] for r in rows};D|={invword(d) for d in list(D)}
assert len(D)==42

def rel(s,t):
    pos={c:i for i,c in enumerate(s)}
    return ''.join(str(pos[c]) for c in t)
ADJ=[[i!=j and rel(s,t) in D for j,t in enumerate(W5)] for i,s in enumerate(W5)]
assert all(ADJ[i][j]==ADJ[j][i] for i in range(120) for j in range(120))
DL=[[ ''.join(c for c in w if c!=str(j)) for j in range(5)] for w in W5]

def d2code(w,j,k):return ''.join(c for c in w if c not in (str(j),str(k)))
def standard_delete(w,j):
    rem=[c for c in w if c!=str(j)];order=sorted(rem)
    mp={x:str(k) for k,x in enumerate(order)}
    return ''.join(mp[x] for x in rem)
CUTS=[]
for mask0 in range(1,31):
    a=tuple(i for i in range(5) if mask0>>i&1)
    b=tuple(i for i in range(5) if not(mask0>>i&1))
    if 0 in a and b:CUTS.append((a,b))
assert len(CUTS)==15

def cutkey(cut):return (tuple(cut[0]),tuple(cut[1]))
def case_cut(case):return (tuple(case['cut'][0]),tuple(case['cut'][1]))

def components(S):
    ids=[PID[w] for w in S];n=len(ids);par=list(range(n))
    def find(x):
        while par[x]!=x:par[x]=par[par[x]];x=par[x]
        return x
    for i in range(n):
        for j in range(i):
            if ADJ[ids[i]][ids[j]]:
                a,b=find(i),find(j)
                if a!=b:par[a]=b
    out=collections.defaultdict(list)
    for i in range(n):out[find(i)].append(i)
    return sorted(out.values(),key=lambda c:(len(c),c))

def residual(S):
    comps=components(S)
    if len(comps)==1:return False
    ids=[PID[w] for w in S]
    for j in range(5):
        if len({DL[w][j] for w in ids})==len(S):return False
    cid={i:k for k,c in enumerate(comps) for i in c};link=[set() for _ in comps]
    for j in range(5):
        cnt=collections.Counter(DL[w][j] for w in ids)
        sing={cid[i] for i,w in enumerate(ids) if cnt[DL[w][j]]==1}
        for c in sing:
            for d in sing:
                if c!=d:link[c].add(d);link[d].add(c)
    seen={0};stack=[0]
    while stack:
        c=stack.pop()
        for d in link[c]:
            if d not in seen:seen.add(d);stack.append(d)
    return len(seen)<len(comps)

def rows_for(S,cut):
    a,b=cut;rowkeys=[]
    for j in a:
        for k in b:
            rem=[c for c in '01234' if c not in (str(j),str(k))]
            for u in itertools.permutations(rem):rowkeys.append((j,k,''.join(u)))
    ri={x:i for i,x in enumerate(rowkeys)};M=[[0]*len(S) for _ in rowkeys]
    for i,w in enumerate(S):
        for j in a:
            for k in b:M[ri[(j,k,d2code(w,j,k))]][i]=1
    return [r for r in M if any(r)]

def K_rows(S):
    M=[]
    for j in range(5):
        codes=[standard_delete(w,j) for w in S]
        for u in P4:
            row=[int(code==u) for code in codes]
            if any(row):M.append(row)
    return M

def nullspace(M,n):
    if not M:return [[int(i==j) for i in range(n)] for j in range(n)]
    A=[[Fraction(x) for x in row] for row in M];m=len(A);piv=[];r=0
    for c in range(n):
        p=next((i for i in range(r,m) if A[i][c]),None)
        if p is None:continue
        A[r],A[p]=A[p],A[r];z=A[r][c]
        if z!=1:A[r]=[x/z for x in A[r]]
        for i in range(m):
            if i!=r and A[i][c]:
                z=A[i][c];A[i]=[A[i][j]-z*A[r][j] for j in range(n)]
        piv.append(c);r+=1
    out=[]
    for f in range(n):
        if f in piv:continue
        v=[Fraction(0)]*n;v[f]=1
        for i,p in enumerate(piv):v[p]=-A[i][f]
        L=1
        for x in v:L=lcm(L,x.denominator)
        v=[int(x*L) for x in v];g=0
        for x in v:g=gcd(g,abs(x))
        v=[x//g for x in v]
        if next(x for x in v if x)<0:v=[-x for x in v]
        out.append(v)
    return out

def unit_snf(M):
    if not M:return True
    S=smith_normal_form(sp.Matrix(M),domain=sp.ZZ)
    return all(int(S[i,i]) in (0,1,-1) for i in range(min(S.rows,S.cols)))

def singleton_witness(S,cut):
    a,b=cut
    for j in a:
        for k in b:
            cnt=collections.Counter(d2code(w,j,k) for w in S)
            for i,w in enumerate(S):
                if cnt[d2code(w,j,k)]==1:return (i,j,k)
    return None

def mat_unit(idx):
    p,q=UNITS[idx]
    return tuple(tuple(int(i==p and j==q) for j in range(3)) for i in range(3))
def mat_add(A,B):
    return tuple(tuple(A[i][j]+B[i][j] for j in range(3)) for i in range(3))
def mat_scale(c,A):
    return tuple(tuple(c*A[i][j] for j in range(3)) for i in range(3))
def mat_mul(A,B):
    return tuple(tuple(sum(A[i][k]*B[k][j] for k in range(3)) for j in range(3)) for i in range(3))
ZERO=tuple(tuple(0 for _ in range(3)) for _ in range(3))
def eval_word(T,w):
    M=mat_unit(0);M=((1,0,0),(0,1,0),(0,0,1))
    for ch in w:M=mat_mul(M,T[int(ch)])
    return M
def eval_vec(vec,S,T):
    M=ZERO
    for c,w in zip(vec,S):
        if c:M=mat_add(M,mat_scale(c,eval_word(T,w)))
    return M
def scalar_E(c,mu_idx):
    return mat_scale(c,mat_unit(mu_idx))
def template_mats(edge,t):
    T0,j,alt,mu,lines,const,slope=edge['template']
    T=[mat_unit(x) for x in T0]
    T[j]=mat_add(T[j],mat_scale(t,mat_unit(alt)))
    return T,mu

def check_basis(S,M,basis,ns):
    n=len(S);d=len(basis);assert d==len(ns)
    for v in basis:
        assert len(v)==n and all(x in (-1,0,1) for x in v)
        for row in M:assert sum(row[i]*v[i] for i in range(n))==0
    Bm=[[basis[k][i] for k in range(d)] for i in range(n)]
    assert unit_snf(Bm)
    supps=[{i for i,x in enumerate(v) if x} for v in basis]
    assert set().union(*supps)==set(range(n))
    private=[]
    for k,supp in enumerate(supps):
        others=set().union(*(supps[j] for j in range(d) if j!=k)) if d>1 else set()
        pr=sorted(supp-others);assert pr and all(basis[k][i] in (-1,1) for i in pr)
        private.append(pr)
    comps=components(S);comp_of=[]
    for supp in supps:
        hits=[ci for ci,c in enumerate(comps) if supp<=set(c)]
        assert len(hits)==1;comp_of.append(hits[0])
    return comps,comp_of,private

def check_tree(S,basis,comps,comp_of,tree,old_count,check_new_only=False):
    par=list(range(len(comps)))
    def find(x):
        while par[x]!=x:par[x]=par[par[x]];x=par[x]
        return x
    for edge in tree:
        ca0,cb0=edge['components'];lines0={int(k):tuple(v) for k,v in edge['template'][4].items()}
        assert set(lines0)==set(range(old_count))
        lines={k:(lines0[k] if k<old_count else (0,0)) for k in range(len(basis))}
        # Old components are embedded by the caller into full component labels.
        ca,cb=edge['_full_components']
        T0list,j,alt,mu_idx=edge['template'][:4]
        for t in (0,1,2):
            T,mu=template_mats(edge,t);assert mu==mu_idx
            ks=range(old_count,len(basis)) if check_new_only else range(len(basis))
            for k in ks:
                a,b=lines[k]
                assert eval_vec(basis[k],S,T)==scalar_E(a+b*t,mu_idx)
        nzA=[k for k in range(len(basis)) if comp_of[k]==ca and lines[k]!=(0,0)]
        nzB=[k for k in range(len(basis)) if comp_of[k]==cb and lines[k]!=(0,0)]
        other=[k for k in range(len(basis)) if comp_of[k] not in (ca,cb) and lines[k]!=(0,0)]
        assert not other and nzA and nzB
        slopes=[k for k in range(len(basis)) if lines[k][1]!=0]
        assert len(slopes)==1
        def const_single(nz):return len(nz)==1 and lines[nz[0]][1]==0 and lines[nz[0]][0]!=0
        assert const_single(nzA) or const_single(nzB)
        cconst=ca if const_single(nzA) else cb;cvar=cb if cconst==ca else ca
        assert comp_of[slopes[0]]==cvar
        a,b=find(ca),find(cb);assert a!=b;par[a]=b
    assert len({find(k) for k in range(len(comps))})==1

PREP={}
def prepare(repidx,caseidx):
    key=(repidx,caseidx)
    if key in PREP:return PREP[key]
    rec=BASE[repidx];assert rec['rep_index']==repidx
    S=rec['support'];case=rec['cut_cases'][caseidx];cut=case_cut(case)
    comps0=components(S);assert [sorted(c) for c in comps0]==[sorted(c) for c in rec['components']]
    M=rows_for(S,cut);ns=nullspace(M,len(S));basis=case['basis']
    assert unit_snf(M)
    comps,comp_of,private=check_basis(S,M,basis,ns)
    assert comp_of==case['comp_of'] and private==case['private']
    # Map old component labels are already recomputed and identical here.
    for edge in case['tree']:edge['_full_components']=edge['components']
    check_tree(S,basis,comps,comp_of,case['tree'],len(basis),False)
    PREP[key]=(rec,case,comps0)
    return PREP[key]

def extended_case(S,citem,ns):
    rec,case,comps0=prepare(citem['rep'],citem['case'])
    S0=rec['support'];assert set(S0)<=set(S)
    oldpos=[S.index(w) for w in S0];oldbasis=case['basis'];basis=[]
    for v in oldbasis:
        u=[0]*len(S)
        for i,c in zip(oldpos,v):u[i]=c
        basis.append(u)
    oldcomps=[[S0[i] for i in c] for c in rec['components']]
    for block in citem['blocks']:
        assert len(block)>=2 and len(set(block))==len(block)
        assert all(w in S and w not in S0 for w in block)
        pos=[S.index(w) for w in block]
        for i in range(1,len(pos)):
            u=[0]*len(S);u[pos[0]]=1;u[pos[i]]=-1;basis.append(u)
    added=[w for b in citem['blocks'] for w in b]
    assert len(added)==len(set(added)) and set(S)==set(S0)|set(added)
    cut=case_cut(case);M=rows_for(S,cut)
    comps,comp_of,private=check_basis(S,M,basis,ns)
    # Map each old component to the unique full component containing it.
    cmap=[]
    for C in oldcomps:
        oldword=C[0];ci=next(k for k,c in enumerate(comps) if S.index(oldword) in c)
        cmap.append(ci)
    assert len(set(cmap))==len(cmap)
    tree=[]
    for edge0 in case['tree']:
        edge=dict(edge0);ca,cb=edge0['components'];edge['_full_components']=(cmap[ca],cmap[cb]);tree.append(edge)
    check_tree(S,basis,comps,comp_of,tree,len(oldbasis),True)
    return {'basis_dimension':len(basis),'private_coordinates':sum(len(p) for p in private),
            'components':len(comps),'templates':len(tree)}

def mask(S):
    z=0
    for w in S:z|=1<<PID[w]
    return z
SYM=[]
for pi in itertools.permutations(range(5)):
    for rev in (0,1):
        arr=[]
        for w in W5:
            q=w[::-1] if rev else w
            arr.append(PID[''.join(str(pi[int(c)]) for c in q)])
        SYM.append(arr)
def image(m,arr):
    z=0
    while m:
        l=m&-m;i=l.bit_length()-1;z|=1<<arr[i];m-=l
    return z
def closure(masks):
    out=set()
    for m in masks:
        for arr in SYM:out.add(image(m,arr))
    return out
def canon(m):return min(image(m,arr) for arr in SYM)
def support_pin(ss):
    lines=[' '.join(str(i) for i in range(120) if m>>i&1) for m in ss]
    lines.sort();return hashlib.sha256(('\n'.join(lines)+'\n').encode()).hexdigest()
def old_class(sz):
    seeds=set()
    for b in OLD['bases']:
        C=b['words']
        for T in b['good_cliques']:
            if len(C)+len(T)==sz:seeds.add(mask(C+T))
    return closure(seeds)

def main():
    ap=argparse.ArgumentParser();ap.add_argument('--only-size',type=int);ap.add_argument('--limit',type=int)
    args=ap.parse_args();t0=time.time();totgen=totcl=totorb=0;full=args.only_size is None and args.limit is None
    for cl in CERT['classes']:
        sz=cl['size']
        if args.only_size is not None and sz!=args.only_size:continue
        generated=cl['generated'][:args.limit] if args.limit else cl['generated']
        masks=set();stats=collections.Counter()
        for num,item in enumerate(generated):
            S=item['support'];assert len(S)==sz and len(set(S))==sz and S==sorted(S)
            assert residual(S)
            # Connected contraction graph: K cap P[S]=0, all fields.
            KM=K_rows(S);assert not nullspace(KM,sz);assert unit_snf(KM)
            # Disconnected contraction graph: classify all 15 cuts.
            cmap={case_cut(BASE[c['rep']]['cut_cases'][c['case']]):c for c in item['cases']}
            assert len(cmap)==len(item['cases']);eligible={};forced_singletons=0
            for cut in CUTS:
                if singleton_witness(S,cut) is not None:
                    forced_singletons+=1;continue
                M=rows_for(S,cut);assert unit_snf(M);ns=nullspace(M,sz)
                fz=[i for i in range(sz) if all(v[i]==0 for v in ns)] if ns else []
                if ns and not fz:eligible[cut]=ns
                else:assert cut not in cmap
            assert set(cmap)==set(eligible)
            for cut,citem in cmap.items():
                st=extended_case(S,citem,eligible[cut]);stats['cases']+=1
                stats['basis_vectors']+=st['basis_dimension'];stats['templates']+=st['templates']
            masks.add(mask(S));stats['K0']+=1;stats['singleton_forced_cuts']+=forced_singletons
            if num%250==0:print('size',sz,'progress',num,'of',len(generated),'seconds',round(time.time()-t0,1),flush=True)
        assert len(masks)==len(generated)
        print('size',sz,'generated verified',len(generated),'stats',dict(stats),flush=True)
        if args.limit:continue
        clmask=closure(masks);assert len(clmask)==cl['closure_count']
        assert support_pin(clmask)==cl['closure_sha256']
        orbits={canon(m) for m in masks};assert len(orbits)==cl['canonical_orbit_count']
        old=old_class(sz);assert len(old)==cl['old_class_count'];assert not(clmask&old)
        print('size',sz,'closure',len(clmask),'orbits',len(orbits),'old intersection',len(clmask&old),
              'sha256',support_pin(clmask),flush=True)
        totgen+=len(generated);totcl+=len(clmask);totorb+=len(orbits)
    if full:
        assert (totgen,totcl,totorb)==(CERT['total_generated_count'],CERT['total_closure_count'],CERT['total_canonical_orbit_count'])
        print('TOTAL generated',totgen,'orbits',totorb,'closure supports',totcl,flush=True)
        print('ALL M9 RESIDUAL-EXTENSION CERTIFICATES PASSED OVER EVERY FIELD',flush=True)
    print('verification seconds',round(time.time()-t0,3),flush=True)
if __name__=='__main__':main()
