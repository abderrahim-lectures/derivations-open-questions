#!/usr/bin/env python3
"""Exact verification for chain-ring zero-Jordan preserver classification.
All arithmetic is exact; no floating point or randomized checks.
"""
from itertools import product, permutations

INF = 10**9

class Ring:
    def __init__(self, name, elems, add, mul, zero, one, val, n, N):
        self.name=name; self.elems=list(elems)
        self.add=add; self.mul=mul; self.zero=zero; self.one=one
        self.val=val; self.n=n; self.N=N
        self.index={e:i for i,e in enumerate(self.elems)}
        # q is set by factory if needed
    def jordan_zero(self,x,y):
        if self.N==0:
            return True
        # direct: x*y + y*x == 0
        return self.add(self.mul(x,y), self.mul(y,x)) == self.zero
    def ideals(self):
        # I_i = elements of valuation >= i
        return [[x for x in self.elems if self.val(x)>=i] for i in range(self.n)]
    def layers(self):
        return [[x for x in self.elems if x!=self.zero and self.val(x)==i] for i in range(self.n)]

def make_Z_pn(p,n):
    mod=p**n
    elems=list(range(mod))
    def val(x):
        x%=mod
        if x==0: return INF
        v=0
        while x%p==0:
            v+=1; x//=p
        return v
    # N = n - v_p(2), with v_p(2)=INF if p=2 and 2=0 mod p^n
    if p!=2:
        N=n
    else:
        if n==1:
            N=0  # 2=0 in Z/2
        else:
            N=n-1 # v_p(2)=1 for n>=2
    def mul(x,y): return (x*y)%mod
    def add(x,y): return (x+y)%mod
    R=Ring(f"Z/{mod}", elems, add, mul, 0, 1, val, n, N); R.q=p; return R

def make_Fp_t_pn(p,n):
    # elements tuples of length n over F_p
    elems=list(product(range(p), repeat=n))
    def add(x,y): return tuple((a+b)%p for a,b in zip(x,y))
    def mul(x,y):
        res=[0]*n
        for i,a in enumerate(x):
            if a:
                for j,b in enumerate(y):
                    if b and i+j<n:
                        res[i+j]=(res[i+j]+a*b)%p
        return tuple(res)
    def val(x):
        for i,a in enumerate(x):
            if a%p!=0: return i
        return INF
    zero=tuple([0]*n); one=(1,)+(0,)*(n-1)
    N=0 if p==2 else n
    R=Ring(f"F_{p}[t]/(t^{n})", elems, add, mul, zero, one, val, n, N); R.q=p; return R

def make_quotient_ring(name, elems, add, mul, zero, one, val, n, N):
    return Ring(name, elems, add, mul, zero, one, val, n, N)

# ---------- criterion functions ----------
def preserves_bruteforce(f,A,B):
    for x in A.elems:
        for y in A.elems:
            if A.jordan_zero(x,y) and not B.jordan_zero(f[x],f[y]):
                return False
    return True

def arbitrary_criterion(f,A,B):
    if B.N==0:
        return True
    if A.N==0:
        minv=min(B.val(f[x]) for x in A.elems)
        return 2*minv >= B.N
    c=B.val(f[A.zero])
    for y in A.elems:
        if c+B.val(f[y]) < B.N:
            return False
    s=[]
    for i in range(A.n):
        vals=[B.val(f[x]) for x in A.layers()[i]]
        s.append(min(vals))
    for i in range(A.n):
        for j in range(A.n):
            if i+j>=A.N and s[i]+s[j] < B.N:
                return False
    return True

def additive_criterion(f,A,B):
    # f should be additive; use images of ideals I_i
    a=[]
    for i in range(A.n):
        vals=[B.val(f[x]) for x in A.elems if A.val(x)>=i]
        a.append(min(vals))
    for i in range(A.n):
        for j in range(A.n):
            if i+j>=A.N and a[i]+a[j] < B.N:
                return False
    return True

# ---------- tests ----------
def test_threshold_lemma():
    rings=[make_Z_pn(2,1),make_Z_pn(2,2),make_Z_pn(2,3),
           make_Z_pn(3,2),make_Z_pn(3,3),make_Z_pn(5,2),make_Z_pn(5,3),
           make_Fp_t_pn(2,2),make_Fp_t_pn(2,3),make_Fp_t_pn(3,2),make_Fp_t_pn(3,3),
           make_Fp_t_pn(5,2),make_Fp_t_pn(5,3)]
    for R in rings:
        bad=0
        for x in R.elems:
            for y in R.elems:
                jz=R.jordan_zero(x,y)
                th=(R.val(x)+R.val(y)>=R.N)
                if jz!=th:
                    bad+=1
        assert bad==0, (R.name,bad)
        print(f"threshold OK {R.name}: |R|={len(R.elems)}, n={R.n}, N={R.N}")

def all_maps(A,B):
    n=len(A.elems); m=len(B.elems)
    for idxs in product(range(m), repeat=n):
        yield {A.elems[i]: B.elems[idxs[i]] for i in range(n)}

def test_arbitrary_exhaustive():
    pairs=[(make_Z_pn(2,2),make_Z_pn(2,2)),
           (make_Fp_t_pn(2,2),make_Fp_t_pn(2,2)),
           (make_Z_pn(2,1),make_Z_pn(2,2)),
           (make_Z_pn(2,2),make_Z_pn(2,1)),
           (make_Fp_t_pn(2,2),make_Fp_t_pn(2,1)),
           (make_Fp_t_pn(2,1),make_Fp_t_pn(2,2))]
    for A,B in pairs:
        total=0; good=0; crit=0
        for f in all_maps(A,B):
            total+=1
            b=preserves_bruteforce(f,A,B)
            c=arbitrary_criterion(f,A,B)
            if b: good+=1
            if c: crit+=1
            assert b==c,(A.name,B.name,f,b,c)
        print(f"arbitrary exhaustive OK {A.name} -> {B.name}: maps={total}, preserving={good}, criterion={crit}")

def enumerate_additive_maps(A,B,p):
    """Enumerate all group homomorphisms for F_p-algebras (or Z/p^n? handled separately).
       Here use F_p-linear maps by choosing image of a basis."""
    # basis elements: for Fp[t]/t^n use (0,..,1,..0); works only A is make_Fp_t_pn
    # We'll pass p and identify basis by coordinates.
    # Generic: if A elements are tuples length n, basis vectors e_i.
    dimA=A.n; dimB=B.n
    basisA=[tuple(1 if k==i else 0 for k in range(dimA)) for i in range(dimA)]
    basisB=[tuple(1 if k==i else 0 for k in range(dimB)) for i in range(dimB)]
    def lincomb(coeffs, basis):
        # coeffs tuple of ints mod p
        res=[0]*len(basis[0])
        for c,b in zip(coeffs,basis):
            c%=p
            if c:
                for k in range(len(res)):
                    res[k]=(res[k]+c*b[k])%p
        return tuple(res)
    n=len(A.elems); m=len(B.elems)
    # enumerate images of basis elements: each is a coeff vector length dimB
    for imgs in product(range(p**dimB), repeat=dimA):
        # decode each img into F_p vector
        vecs=[]
        for k in range(dimA):
            z=imgs[k]//1
            coeffs=[]
            for _ in range(dimB):
                coeffs.append(z%p); z//=p
            vecs.append(tuple(coeffs))
        # build f on all elements: A element x = sum x_i basis_i
        f={}
        for x in A.elems:
            coeffs=tuple(x)
            img=[0]*dimB
            for xi,vi in zip(coeffs,vecs):
                if xi:
                    for k in range(dimB):
                        img[k]=(img[k]+xi*vi[k])%p
            f[x]=tuple(img)
        yield f

def test_additive_Fp_rings():
    for p,n,m in [(3,2,2),(3,3,3),(3,3,2),(3,2,3),(5,2,2),(2,2,2),(2,3,3)]:
        # only valid tuples; for p=2 relation may be vacuous -> all maps
        A=make_Fp_t_pn(p,n); B=make_Fp_t_pn(p,m)
        total=0; pres=0; crit=0; surj=0; surjpres=0
        for f in enumerate_additive_maps(A,B,p):
            total+=1
            b=preserves_bruteforce(f,A,B)
            c=additive_criterion(f,A,B)
            if b: pres+=1
            if c: crit+=1
            assert b==c,(A.name,B.name,f,b,c)
            if len(set(f.values()))==len(B.elems):
                surj+=1
                if b: surjpres+=1
        print(f"additive Fp exhaustive OK {A.name}->{B.name} p={p}: total={total}, preserving={pres}, surjective={surj}, surjective_preserving={surjpres}")
        if n==m:
            # expected number of F_p-linear bijective preservers when p odd and N=n
            if p!=2:
                exp=(p-1)**n * p**(n*(n-1)//2)
                assert surjpres==exp,(A.name,surjpres,exp)
                print(f"  bijective(=surjective self) preserving matches (p-1)^n p^(n(n-1)/2) = {exp}")

def test_Z_additive():
    # group homs Z/p^n -> Z/p^m are x -> c*x mod p^m with p^n c=0 mod p^m
    for p,n,m in [(3,2,2),(3,3,3),(3,2,3),(3,3,2),(5,2,2),(2,2,2),(2,3,3),(2,2,3),(2,3,2),(2,1,2),(2,2,1),(3,1,2),(3,2,1),(2,1,3),(5,1,2),(5,2,1)]:
        A=make_Z_pn(p,n); B=make_Z_pn(p,m)
        total=0; pres=0; crit=0
        modB=p**m; modA=p**n
        for c in range(modB):
            if (modA*c)%modB!=0: continue
            f={x:(c*x)%modB for x in A.elems}
            total+=1
            b=preserves_bruteforce(f,A,B)
            cr=additive_criterion(f,A,B)
            if b: pres+=1
            if cr: crit+=1
            assert b==cr,(A.name,B.name,c,b,cr)
        print(f"additive Z exhaustive OK {A.name}->{B.name}: homs={total}, preserving={pres}")


def count_arbitrary(A,B):
    """Exact count of arbitrary functions preserving zero Jordan products
       between finite chain rings, using the theorem's criterion."""
    if B.N==0:
        return len(B.elems)**len(A.elems)
    qB=B.q; nB=B.n; NB=B.N
    if A.N==0:
        m0=(NB+1)//2
        if m0>nB: return 0
        num_imgs_at_least=qB**(nB-m0)
        return num_imgs_at_least**len(A.elems)
    qA=A.q; nA=A.n; NA=A.N
    # layer sizes in A
    LA=[qA**(nA-i-1)*(qA-1) for i in range(nA)]
    # possible values for minimum valuation including INF
    vals=list(range(nB))+[INF]
    # count functions on layer of size L with exact minimum t
    def layer_count(L,t):
        if t==INF:
            return 1
        A_t=qB**(nB-t)
        A_next=qB**(nB-t-1)
        return A_t**L - A_next**L
    # choices for f(0) with exact valuation c
    def zero_count(c):
        if c==INF: return 1
        return qB**(nB-c)-qB**(nB-c-1)
    total=0
    from itertools import product
    for c in vals:
        # pair (0,0) and (0,y)
        if 2*c < NB: continue
        for s in product(vals, repeat=nA):
            # condition (0,y) all y (including 0 already checked)
            if any(c+si < NB for si in s): continue
            # condition nonzero layers
            ok=True
            for i in range(nA):
                for j in range(nA):
                    if i+j>=NA and s[i]+s[j]<NB:
                        ok=False; break
                if not ok: break
            if not ok: continue
            w=zero_count(c)
            for i in range(nA):
                w*=layer_count(LA[i],s[i])
            total+=w
    return total

def test_bijections_graph_aut():
    import math
    rings=[make_Z_pn(2,1),make_Z_pn(2,2),make_Fp_t_pn(2,2),make_Fp_t_pn(3,2)]
    for R in rings:
        elems=R.elems
        N=R.N; n=R.n
        # degrees in the zero-Jordan graph (count all y with x o y = 0)
        deg={x:sum(1 for y in elems if R.jordan_zero(x,y)) for x in elems}
        classes={}
        for x,d in deg.items(): classes.setdefault(d,[]).append(x)
        # analytic formula: if N==0: |R|! ; else blocks L_0,...,L_{N-1}, U={v>=N incl 0}
        if N==0:
            formula=math.factorial(len(elems))
            formula_blocks=[elems]
        else:
            layers=R.layers(); formula=1; formula_blocks=[]
            for i in range(N):
                formula*=math.factorial(len(layers[i])); formula_blocks.append(layers[i])
            U=[x for x in elems if R.val(x)>=N]
            formula*=math.factorial(len(U)); formula_blocks.append(U)
        # check degree classes equal formula blocks
        blocks_sorted=sorted([sorted(b) for b in classes.values()])
        formula_sorted=sorted([sorted(b) for b in formula_blocks])
        assert blocks_sorted==formula_sorted,(R.name,blocks_sorted,formula_sorted)
        # enumerate all degree-preserving permutations (all possible graph automorphisms)
        blocks=[classes[d] for d in sorted(classes)]
        cnt=0
        # recursive product of permutations within blocks
        def rec(k, mapping):
            nonlocal cnt
            if k==len(blocks):
                inv={v:u for u,v in mapping.items()}
                if preserves_bruteforce(mapping,R,R) and preserves_bruteforce(inv,R,R):
                    cnt+=1
                return
            B=blocks[k]
            for perm in permutations(B):
                for a,b in zip(B,perm): mapping[a]=b
                rec(k+1,mapping)
                for a in B: del mapping[a]
        rec(0,{})
        print(f"graph aut via degree classes OK {R.name}: N={N}, deg_classes={[len(b) for b in blocks]}, aut={cnt}, formula={formula}")
        assert cnt==formula,(R.name,cnt,formula)

def test_nonstandard_example():
    R=make_Fp_t_pn(3,3)
    # alpha(1)=1, alpha(t)=t, alpha(t^2)=2 t^2
    f={}
    one=(1,0,0); t=(0,1,0); t2=(0,0,1)
    vals={one:(1,0,0), t:(0,1,0), t2:(0,0,2)}
    for x in R.elems:
        a,b,c=x
        img=[(a*vals[one][k]+b*vals[t][k]+c*vals[t2][k])%3 for k in range(3)]
        f[x]=tuple(img)
    assert preserves_bruteforce(f,R,R)
    print("nonstandard example preserves: OK")
    # check linear bijective
    assert len(set(f.values()))==27
    # check not multiplicative at t,t
    assert f[R.mul(t,t)] != R.mul(f[t],f[t])
    print("nonstandard example nonmultiplicative: f(t^2)=",f[t2],"f(t)^2=",R.mul(f[t],f[t]))
    # count standard lambda*sigma maps for p=3,n=3
    # units: nonzero constant coefficient -> 18
    units=[u for u in R.elems if R.val(u)==0]
    # automorphisms: image of t any element val 1, fixes F_3; evaluate polynomial by substitution
    # build via linear map on basis with alpha(t)=g (val1), alpha(t^2)=g^2 automatically
    auts=[]
    for g in R.elems:
        if R.val(g)!=(1 if g!=R.zero else INF):
            pass
    for g in R.elems:
        if g!=R.zero and R.val(g)==1:
            h={}
            for x in R.elems:
                a,b,c=x
                # sigma(a+bt+ct2)=a*1+b*g+c*g^2
                g2=R.mul(g,g)
                img=[(a*(1 if k==0 else 0)+b*g[k]+c*g2[k])%3 for k in range(3)]
                h[x]=tuple(img)
            auts.append(h)
    autset=set(tuple(sorted(h.items())) for h in auts)
    assert len(autset)==6,len(autset)
    # standard maps lambda*sigma
    std=set()
    for u in units:
        for h in auts:
            m={x:R.mul(u,h[x]) for x in R.elems}
            std.add(tuple(sorted(m.items())))
    print("units=",len(units),"auts=",len(auts),"standard maps=",len(std))
    assert len(std)==108
    # enumerate all F3-linear bijective preservers and compare
    bipres=[]; allpres=[]
    for g in enumerate_additive_maps(R,R,3):
        if preserves_bruteforce(g,R,R):
            allpres.append(g)
            if len(set(g.values()))==27:
                bipres.append(g)
    print("all F3-linear preservers R3 self:",len(allpres),"bijective:",len(bipres),"ordered:",len(set(tuple(sorted(g.items())) for g in bipres)))
    assert len(allpres)>=len(bipres)==216
    # check std subset of bipres
    stdkeys=set(std)
    bipreskeys=set(tuple(sorted(g.items())) for g in bipres)
    assert stdkeys <= bipreskeys
    assert tuple(sorted(f.items())) not in stdkeys
    print("standard maps subset of bijective preservers: OK; explicit alpha is nonstandard: OK; nonstandard count=",len(bipreskeys-stdkeys))

def count_additive_Fp(n,m,p):
    """Exact number of F_p-linear zero-Jordan preservers F_p[t]/(t^n)->F_p[t]/(t^m),
       by summing over column valuations and using the additive criterion."""
    NA=0 if p==2 else n
    NB=0 if p==2 else m
    weights=[p**(m-w)-p**(m-w-1) for w in range(m)]+[1]  # last is zero vector, val INF
    symbols=list(range(m))+[INF]
    total=0
    for ws in product(symbols, repeat=n):
        a=[]; cur=INF
        for w in reversed(ws):
            cur=min(cur,w); a.append(cur)
        a.reverse()
        ok=True
        for i in range(n):
            for j in range(n):
                if i+j>=NA and a[i]+a[j]<NB:
                    ok=False; break
            if not ok: break
        if not ok: continue
        wt=1
        for w in ws:
            if w!=INF: wt*=weights[w]
        total+=wt
    return total
def test_count_formula():
    pairs=[(make_Z_pn(2,2),make_Z_pn(2,2)),
           (make_Z_pn(2,1),make_Z_pn(2,2)),
           (make_Z_pn(2,2),make_Z_pn(2,1)),
           (make_Fp_t_pn(2,2),make_Fp_t_pn(2,2))]
    for A,B in pairs:
        # brute count for small sets
        brute=sum(1 for f in all_maps(A,B) if arbitrary_criterion(f,A,B))
        formula=count_arbitrary(A,B)
        print(f"count formula OK {A.name}->{B.name}: brute={brute}, formula={formula}")
        assert brute==formula
    for A,B in [(make_Z_pn(2,2),make_Z_pn(2,2)),
                (make_Fp_t_pn(3,2),make_Fp_t_pn(3,2)),
                (make_Z_pn(3,2),make_Z_pn(3,2)),
                (make_Fp_t_pn(3,3),make_Fp_t_pn(3,3)),
                (make_Z_pn(2,3),make_Z_pn(2,3))]:
        c=count_arbitrary(A,B)
        print(f"arbitrary map count {A.name}->{B.name}: {c}  (total functions {len(B.elems)**len(A.elems)})")


def test_additive_count_formula():
    checks=[(2,2,3,27),(3,3,3,1215),(2,2,5,125),(3,2,3,135),(2,3,3,81),
            (2,2,2,16),(3,3,2,512)]
    for n,m,p,expected in checks:
        val=count_additive_Fp(n,m,p)
        print(f"additive count formula F_{p}[t]/t^{n} -> F_{p}[t]/t^{m}: {val} (expected {expected})")
        assert val==expected
    for n,m,p in [(3,3,5),(3,2,5),(4,4,3)]:
        print(f"additive count formula (computed) F_{p}[t]/t^{n} -> F_{p}[t]/t^{m}: {count_additive_Fp(n,m,p)}")


if __name__=='__main__':
    print("=== 1. Axiom/valuation threshold checks ===")
    test_threshold_lemma()
    print("=== 2. Exhaustive arbitrary-map criterion checks ===")
    test_arbitrary_exhaustive()
    print("=== 3. Exhaustive F_p-linear additive checks ===")
    test_additive_Fp_rings()
    print("=== 4. Additive homomorphisms between Z/p^n rings ===")
    test_Z_additive()
    print("=== 5. Bijective arbitrary maps / graph automorphisms ===")
    test_bijections_graph_aut()
    print("=== 6. Explicit nonstandard additive bijective preserver on F_3[t]/(t^3) ===")
    test_nonstandard_example()
    print("=== 7. Closed-form and enumerative counts for arbitrary maps ===")
    test_count_formula()
    print("=== 8. Exact counts for F_p-linear maps ===")
    test_additive_count_formula()
    print("ALL CHECKS PASSED")
