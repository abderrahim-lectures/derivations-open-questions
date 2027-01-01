"""Exact certificate for strictly nonunital dimension-7 examples over F_2 and F_3.

Construction: B = D x Z, where D = K[t; sigma]/(t^3) is the 6-dimensional
unital skew-polynomial algebra over K = F_{p^2} (p=2,3), and Z = F_p is the
1-dimensional zero-multiplication algebra.  B is strictly nonunital because
the zero factor has no identity, and N(B)=infinity via a functional phi on D
that vanishes on S(D)=K t^2 and is nonzero on a commutator of D.

Every claim is checked by exact enumeration of all p^7 elements (p=2,3)
and exact p^3 associativity triples; no floating point or randomness.
Outputs results/bd41-part3-strict7-certificates.json and
results/bd41-part3-strict7-output.txt.
"""
import json, itertools, sys, os

def make_field(p):
    # F_{p^2} = F_p[w]/(w^2 - alpha w - beta)
    if p == 2:
        # w^2 = w + 1 (irreducible over F2)
        # multiplication basis (1,w): w*w = 1 + w
        def mul(a,b):
            a0,a1=a; b0,b1=b
            c0=a0*b0 + a1*b1
            c1=a0*b1 + a1*b0 + a1*b1
            return (c0%p, c1%p)
        sigma = lambda a: ( (a[0]+a[1])%p, a[1])  # Frobenius x -> x^p = c+d w -> (c+d)+d w
        one=(1,0); zero=(0,0); w=(0,1)
    else:
        # w^2 = -1 = 2 over F3
        def mul(a,b):
            a0,a1=a; b0,b1=b
            c0=a0*b0 - a1*b1
            c1=a0*b1 + a1*b0
            return (c0%p, c1%p)
        sigma = lambda a: (a[0]%p, (-a[1])%p)  # Frobenius x -> x^3 = c - d w
        one=(1,0); zero=(0,0); w=(0,1)
    def add(a,b): return ((a[0]+b[0])%p,(a[1]+b[1])%p)
    def neg(a): return ((-a[0])%p,(-a[1])%p)
    return mul, add, sigma, one, zero, w

def build_D(p):
    fmul, fadd, sigma, kone, kzero, kw = make_field(p)
    # basis of D over F_p: 1, w, t, w t, t^2, w t^2
    # identify coefficient a_i in K as pair of coordinates in basis (1,w)
    # index mapping (i, j): i=power t (0,1,2), j=K-coordinate (0=1,1=w) -> 2*i+j
    def K_to_vec(a):
        return [a[0], a[1]]
    def vec_to_K(v):
        return (v[0]%p, v[1]%p)
    def K_or_zero(*terms):
        # terms are pairs (K_element, coefficient)?? just sum
        pass
    # build table D[i][j][k]
    d=6
    T=[[[0]*d for _ in range(d)] for _ in range(d)]
    # basis elements a0+a1 t+a2 t^2; coefficients a_i in K represented explicitly
    # get coefficient vectors of each basis element
    basis=[]
    for deg in range(3):
        for j in range(2):
            a=[kzero,kzero,kzero]
            a[deg]= (1,0) if j==0 else (0,1)
            basis.append(a)
    def mul_D(x,y):
        # x,y lists of 3 K elements for (a0,a1,a2)
        a0,a1,a2=x; b0,b1,b2=y
        c0=fmul(a0,b0)
        c1=fadd(fmul(a0,b1), fmul(a1,sigma(b0)))
        c2=fadd(fadd(fmul(a0,b2), fmul(a1,sigma(b1))), fmul(a2,b0))
        return [c0,c1,c2]
    for i,x in enumerate(basis):
        for j,y in enumerate(basis):
            z=mul_D(x,y)
            for deg in range(3):
                v=z[deg]
                # vector basis index k = 2*deg + 0/1
                T[i][j][2*deg+0]=v[0]%p
                T[i][j][2*deg+1]=v[1]%p
    return T, basis, (kone,kw)

def rank_mod(vectors,p):
    n=len(vectors[0]) if vectors else 0
    rows=[list(v) for v in vectors]
    r=0
    for col in range(n):
        piv=None
        for i in range(r,len(rows)):
            if rows[i][col]%p:
                piv=i; break
        if piv is None: continue
        rows[r],rows[piv]=rows[piv],rows[r]
        inv=pow(rows[r][col]%p,-1,p)
        rows[r]=[(x*inv)%p for x in rows[r]]
        for i in range(len(rows)):
            if i!=r and rows[i][col]%p:
                f=rows[i][col]%p
                rows[i]=[(rows[i][j]-f*rows[r][j])%p for j in range(n)]
        r+=1
        if r==len(rows): break
    return r

def certify(p):
    T6,_,_=build_D(p)
    # B = D x Z, basis 0..5 = D, 6 = z; Z zero multiplication
    n=7
    T=[[[0]*n for _ in range(n)] for _ in range(n)]
    for i in range(6):
        for j in range(6):
            for k in range(6):
                T[i][j][k]=T6[i][j][k]%p
    # phi on D: choose K-linear coefficient functional
    # basis order: 0=1,1=w,2=t,3=wt,4=t^2,5=wt^2
    # p=2: pick coeff of w in a1 i.e. index3? [w,t] = t? compute; test both
    # We will determine a functional below and check commutator; choose phi index 3 or 2.
    # Try candidate basis functionals and pick one with nonzero commutator.
    def mul_all(a,b):
        c=[0]*n
        for i in range(n):
            if a[i]:
                for j in range(n):
                    if b[j]:
                        for k in range(n):
                            if T[i][j][k]:
                                c[k]=(c[k]+a[i]*b[j]*T[i][j][k])%p
        return tuple(c)
    # associativity exact
    assoc_ok=True
    for i in range(n):
        for j in range(n):
            for k in range(n):
                for out in range(n):
                    L=sum(T[i][j][t]*T[t][k][out] for t in range(n))%p
                    R=sum(T[j][k][t]*T[i][t][out] for t in range(n))%p
                    if L!=R:
                        assoc_ok=False; break
                if not assoc_ok: break
            if not assoc_ok: break
        if not assoc_ok: break
    assert assoc_ok
    elems=list(itertools.product(range(p),repeat=n))
    S=[]
    for a in elems:
        if mul_all(a,a)==(0,)*n:
            S.append(a)
    # choose phi = coordinate extraction of index 2 or 3; test which works
    chosen=None
    for idx in range(6):
        phi=[0]*n; phi[idx]=1
        def ph(v): return sum(phi[i]*v[i] for i in range(n))%p
        if all(ph(s)==0 for s in S):
            # find commutator pair basis with ph nonzero
            wit=None
            for i in range(6):
                for j in range(i+1,6):
                    ei=[0]*n; ej=[0]*n; ei[i]=1; ej[j]=1
                    c=tuple((mul_all(tuple(ei),tuple(ej))[k]-mul_all(tuple(ej),tuple(ei))[k])%p for k in range(n))
                    val=ph(c)
                    if val:
                        wit=(i,j,c,val); break
                if wit: break
            if wit:
                chosen=(idx,phi,ph,wit); break
    assert chosen is not None
    idx,phi,ph,wit=chosen
    # phi vanishes on S by construction (verify explicitly)
    assert all(ph(s)==0 for s in S)
    # identities: check all left/right/two-sided identities on basis
    ids=[]; left_ids=[]; right_ids=[]
    for u in elems:
        left_ok=True; right_ok=True
        for i in range(n):
            ei=[0]*n; ei[i]=1; ei=tuple(ei)
            if mul_all(u,ei)!=ei: left_ok=False
            if mul_all(ei,u)!=ei: right_ok=False
            if not left_ok and not right_ok: break
        if left_ok: left_ids.append(u)
        if right_ok: right_ids.append(u)
        if left_ok and right_ok: ids.append(u)
    assert len(ids)==0 and len(left_ids)==0 and len(right_ids)==0
    # span S and commutator span dimensions
    dimS=rank_mod(S,p)
    # generate commutators from basis (bilinear span)
    comm_vecs=[]
    for i in range(n):
        for j in range(i+1,n):
            ei=[0]*n; ej=[0]*n; ei[i]=1; ej[j]=1
            c=tuple((mul_all(tuple(ei),tuple(ej))[k]-mul_all(tuple(ej),tuple(ei))[k])%p for k in range(n))
            comm_vecs.append(c)
    dimC=rank_mod(comm_vecs,p)
    return {
        'p':p,'dim':n,'basis':['1','w','t','wt','t^2','wt^2','z'],
        'associative':assoc_ok,'S_size':len(S),'spanS_dim':dimS,
        'commutator_span_dim':dimC,
        'phi':phi,
        'commutator_witness':{'x_index':wit[0],'y_index':wit[1],
            'x_basis':['1','w','t','wt','t^2','wt^2','z'][wit[0]],
            'y_basis':['1','w','t','wt','t^2','wt^2','z'][wit[1]],
            'commutator':list(wit[2]),'phi_value':wit[3]},
        'phi_zero_on_S':True,
        'two_sided_identities':len(ids),
        'left_identities':len(left_ids),
        'right_identities':len(right_ids),
        'table':T,
    }

if __name__=='__main__':
    res=[certify(2),certify(3)]
    os.makedirs('results',exist_ok=True)
    json.dump(res,open('results/bd41-part3-strict7-certificates.json','w'),indent=1)
    lines=[]
    for r in res:
        lines.append(f"p={r['p']} dim={r['dim']} assoc={r['associative']} |S|={r['S_size']} dimspanS={r['spanS_dim']} dimC={r['commutator_span_dim']} phi={r['phi']} phi_zero_on_S={r['phi_zero_on_S']} identities={r['two_sided_identities']} left={r['left_identities']} right={r['right_identities']} witness={r['commutator_witness']['x_basis']},{r['commutator_witness']['y_basis']} phi([x,y])={r['commutator_witness']['phi_value']}")
    txt='\n'.join(lines)+'\n'
    open('results/bd41-part3-strict7-output.txt','w').write(txt)
    print(txt,end='')
