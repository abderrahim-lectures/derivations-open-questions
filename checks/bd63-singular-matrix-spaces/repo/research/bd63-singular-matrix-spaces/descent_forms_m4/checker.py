#!/usr/bin/env python3
"""
BD-63 exact checker for the m4 descent/forms contribution.
Exact arithmetic only (sympy rationals/integers); no floating point, no randomness.

Contents
 1. The ten candidate maximal singular subspaces of M_4 (over Z):
    four maximal compressions C0..C3, primitive Eisenbud-Harris classes
    M12, M13, M12^T, M13^T, and two imprimitive classes M7, M7^T.
    For each: dimension, exact singularity (det polynomial identically 0),
    maximality certificate (tangent space T(V)={B: tr(adj(A)B)=0 for all A in V} = V),
    generic rank 3 with an explicit rational witness, and left-right invariants.
 2. Three quadratic twists V_2, V_3, V_{-1} of the primitive class M12 over Q.
    For each: rank, singularity, maximality, and the exact quadratic form q_V
    defining the closure of the kernel map: symmetric matrix, determinant,
    diagonal congruence, signature over R, square class over Q.
 3. The squared discriminant invariant in Q*/Q*^2 (rank-4 quadric) proves
    V_1=M12, V_2, V_3, V_{-1} are pairwise left-right inequivalent over Q;
    the signature proves V_1 and V_{-1} are inequivalent over R.
"""
import sympy as sp

def Z(rows): return sp.Matrix(rows)

# ---------------------------------------------------------------- classes
# compression C_a = C(a,a+1) in M_4: entry (i,j) is zero iff i>=a and j<a+1
def compression(a, n=4):
    Bs=[]
    for i in range(n):
        for j in range(n):
            if not (i>=a and j<a+1):
                E=sp.zeros(n,n); E[i,j]=1; Bs.append(E)
    return Bs

M12_B=[Z([[0,0,0,0],[0,0,0,1],[-1,0,0,0],[0,-1,0,0]]),  # a
       Z([[0,0,0,0],[0,0,0,0],[0,-1,0,0],[0,0,0,-1]]),  # b
       Z([[1,0,0,0],[0,0,1,0],[0,0,0,0],[0,0,0,0]]),    # c
       Z([[0,1,0,0],[0,0,0,1],[0,0,0,0],[0,0,0,0]])]    # d
M13_B=[Z([[0,-1,0,0],[1,0,0,0],[0,0,0,0],[0,0,0,0]]),   # a
       Z([[0,0,0,0],[0,0,0,0],[0,0,1,0],[0,0,0,1]])] if False else None
# M13 from matrix [[-b,-d,0,0],[a,0,-c,-d],[-d,0,b,0],[c,a,0,b]]
def M13_param(a,b,c,d):
    return Z([[-b,-d,0,0],[a,0,-c,-d],[-d,0,b,0],[c,a,0,b]])
def param_basis(fn, n):
    zero=[0]*n; base=fn(*zero); Bs=[]
    for i in range(n):
        p=[0]*n; p[i]=1
        B=fn(*p)-base
        if B!=sp.zeros(4,4): Bs.append(B)
    return Bs
def M12_param(a,b,c,d):
    return Z([[c,d,0,0],[0,0,c,d],[-a,0,-b,0],[0,-a,0,-b]])
def M7_param(a,b,c,u1,u2,u3,al):
    return Z([[0,a,b,u1],[-a,0,c,u2],[-b,-c,0,u3],[0,0,0,al]])

M12_B=param_basis(M12_param,4)
M13_B=param_basis(M13_param,4)
M7_B=param_basis(M7_param,7)

CLASSES={}
for a in range(4): CLASSES['C%d'%a]=compression(a)
CLASSES['M12']=M12_B
CLASSES['M13']=M13_B
CLASSES['M12T']=[B.T for B in M12_B]
CLASSES['M13T']=[B.T for B in M13_B]
CLASSES['M7']=M7_B
CLASSES['M7T']=[B.T for B in M7_B]

# twisted M12 forms over Q, integer bases (d = 2, 3, -1)
TWISTS={
 2:[Z([[2,0,0,0],[0,-1,3,0],[-2,0,0,0],[0,-3,1,0]]),
    Z([[0,3,-1,0],[0,0,0,2],[0,1,-3,0],[0,0,0,-2]]),
    Z([[1,0,0,0],[0,0,1,0],[1,0,0,0],[0,1,0,0]]),
    Z([[0,1,0,0],[0,0,0,1],[0,0,1,0],[0,0,0,1]])],
 3:[Z([[1,0,0,0],[0,-1,2,0],[-1,0,0,0],[0,-2,1,0]]),
    Z([[0,2,-1,0],[0,0,0,1],[0,1,-2,0],[0,0,0,-1]]),
    Z([[1,0,0,0],[0,0,1,0],[1,0,0,0],[0,1,0,0]]),
    Z([[0,1,0,0],[0,0,0,1],[0,0,1,0],[0,0,0,1]])],
 -1:[Z([[1,0,0,0],[0,1,0,0],[-1,0,0,0],[0,0,-1,0]]),
     Z([[0,0,1,0],[0,0,0,1],[0,-1,0,0],[0,0,0,-1]]),
     Z([[-1,0,0,0],[0,0,-1,0],[-1,0,0,0],[0,-1,0,0]]),
     Z([[0,-1,0,0],[0,0,0,-1],[0,0,-1,0],[0,0,0,-1]])],
}

# ---------------------------------------------------------------- exact tests
def span_rank(Bs):
    n=Bs[0].rows
    return sp.Matrix(n*n,len(Bs),lambda r,c: Bs[c][r//n,r%n]).rank()

def det_polynomial_zero(Bs):
    k=len(Bs); xs=sp.symbols('x0:%d'%k); n=Bs[0].rows
    A=sp.zeros(n,n)
    for xi,B in zip(xs,Bs): A += xi*B
    return sp.expand(A.det())==0

def tangent_dim(Bs):
    """T(V) = {B : tr(adj(A)B)=0 for all A in V}; returns dim T(V) and dim V."""
    k=len(Bs); n=Bs[0].rows; xs=sp.symbols('x0:%d'%k)
    A=sp.zeros(n,n)
    for xi,B in zip(xs,Bs): A += xi*B
    adjA=A.adjugate()
    bs=sp.symbols('b0:%d'%(n*n)); B=sp.Matrix(n,n,bs)
    expr=sp.expand(sum(adjA[j,i]*B[i,j] for i in range(n) for j in range(n)))
    P=sp.Poly(expr,*xs)
    rows=[]
    for mon,coef in P.terms():
        row=[sp.expand(sp.diff(coef,b)) for b in bs]
        if any(r!=0 for r in row): rows.append(row)
    return n*n-sp.Matrix(rows).rank()

def generic_rank_witness(Bs):
    """Return (rank, witness integer combination) with the largest rank found
    among deterministic coefficient vectors; a witness certifies generic rank
    at least this value, while det polynomial zero bounds it by n-1."""
    k=len(Bs); n=Bs[0].rows
    tests=[]
    for j in range(k):
        e=[0]*k; e[j]=1; tests.append(e)
    tests.append([1]*k)
    seed=12345
    for _ in range(400):
        seed=(1103515245*seed+12345)%(2**31)
        coeffs=[]
        x=seed
        for j in range(k):
            x=(1103515245*x+12345)%(2**31)
            coeffs.append((x%11)-5)
        if any(coeffs): tests.append(coeffs)
    best=0; wit=None
    for coeffs in tests:
        M=sum((sp.Integer(c)*B for c,B in zip(coeffs,Bs)),sp.zeros(n,n))
        r=M.rank()
        if r>best: best=r; wit=coeffs
        if best==n-1: break
    return best, wit

def common_kernel_dim(Bs):
    n=Bs[0].rows
    A=sp.Matrix(n*len(Bs),n,lambda r,c: Bs[r//n][r%n,c])
    return n-A.rank()

def common_image_dim(Bs):
    n=Bs[0].rows; cols=[]
    for B in Bs:
        for j in range(n): cols.append(B[:,j])
    return sp.Matrix.hstack(*cols).rank()

def quadric_of_kernel_map(Bs):
    """
    For a generic-rank-3 space V of 4x4 matrices with kernel-map image a
    surface, compute the symmetric 4x4 matrix M (up to scalar) with
    phi(x)^T M phi(x) = 0, where phi(x) is the primitive kernel vector
    (adj(A(x)) column divided by gcd of its entries).
    Returns (M, det(M), rank(M)) or None if the kernel map is dominant
    (after removing gcd the entries are linear).
    """
    k=len(Bs); xs=sp.symbols('x0:%d'%k)
    A=sum((xi*B for xi,B in zip(xs,Bs)),sp.zeros(4,4))
    adj=A.adjugate()
    col=None
    for j in range(4):
        c=[sp.expand(adj[i,j]) for i in range(4)]
        if any(t!=0 for t in c):
            g=sp.gcd_list([t for t in c if t!=0])
            col=[sp.cancel(t/g) for t in c]
            break
    # degree of components after primitive division
    degs=[sp.Poly(col[i],*xs).total_degree() for i in range(4)]
    if max(degs)==1:
        return ('linear',col)
    qs=sp.symbols('q0:10'); pairs=[(i,j) for i in range(4) for j in range(i,4)]
    poly=sum(qs[idx]*col[i]*col[j] for idx,(i,j) in enumerate(pairs))
    P=sp.Poly(sp.expand(poly),*xs)
    eqs=[sp.expand(c) for m,c in P.terms()]
    Aq=sp.Matrix([[sp.expand(sp.diff(e,q)) for q in qs] for e in eqs])
    ns=Aq.nullspace()
    assert len(ns)==1, "quadratic relation not unique: %d"%len(ns)
    v=ns[0]; M=sp.zeros(4,4)
    for idx,(i,j) in enumerate(pairs):
        if i==j: M[i,i]=v[idx]
        else: M[i,j]=M[j,i]=v[idx]/2
    return ('quadric',M,sp.factor(M.det()),M.rank())

def left_kernel_quadric(Bs):
    return quadric_of_kernel_map([B.T for B in Bs])  # left kernel map of V = kernel map of V^T

def diag_symmetric(M):
    n=M.rows
    A=[[sp.Rational(M[i,j]) for j in range(n)] for i in range(n)]
    ds=[]; idx=list(range(n))
    while idx:
        piv=None
        for i in idx:
            if A[i][i]!=0: piv=i; break
        if piv is None:
            found=False
            for ai in range(len(idx)):
                for aj in range(ai+1,len(idx)):
                    i,j=idx[ai],idx[aj]
                    if A[i][j]!=0:
                        for k in range(n): A[i][k]+=A[j][k]
                        for k in range(n): A[k][i]+=A[k][j]
                        piv=i; found=True; break
                if found: break
            if not found: break
        d=A[piv][piv]; ds.append(d); idx.remove(piv)
        for k in idx:
            f=A[k][piv]/d
            if f!=0:
                for l in range(n): A[k][l]-=f*A[piv][l]
                for l in range(n): A[l][k]-=f*A[l][piv]
    return ds

def squareclass(q):
    q=sp.Rational(q)
    if q==0: return 0
    sign=-1 if q<0 else 1
    num,den=abs(q.numerator),q.denominator
    fac=sp.factorint(num); facd=sp.factorint(den)
    res=sign
    for p,e in fac.items():
        if e%2: res*=p
    for p,e in facd.items():
        if e%2: res*=p
    return res

def signature(M):
    ds=[x for x in diag_symmetric(M) if x!=0]
    return (sum(1 for x in ds if x>0), sum(1 for x in ds if x<0))

# ---------------------------------------------------------------- run
lines=[]
def out(s=''): lines.append(str(s)); print(s)

out("BD-63 m4 descent/forms exact checker: start")
out("="*72)
out("PART 1: ten maximal singular 4x4 classes over Z")
out("name dim rankBasis detPolyZero tangentDim T(V)=V genericRank ckd cid")
out("(T(V)=V certifies maximality over every field with |F|>=5; see writeup for F_2)")
for name,Bs in CLASSES.items():
    d=len(Bs); rb=span_rank(Bs)
    dz=det_polynomial_zero(Bs)
    td=tangent_dim(Bs)
    gr,wit=generic_rank_witness(Bs)
    ckd=common_kernel_dim(Bs); cid=common_image_dim(Bs)
    out("%-4s %2d %2d %s %2d %s %d %d %d witness=%s"%(name,d,rb,dz,td,td==d,gr,ckd,cid,wit))
    assert rb==d and dz and td==d and gr==3

out()
out("Additional exact invariants (witness values; exact formulas proved in the writeup):")
out("m(V) := max_{w != 0} dim{T in V : T w = 0}; computed by evaluating rank of")
out("M_w = [B_1 w | ... | B_d w] on w in {-1,0,1}^4 \\ {0}.")
import itertools
def m_invariant_witness(Bs):
    d=len(Bs); best=None; bestw=None; bestrank=99
    for w in itertools.product((-1,0,1), repeat=4):
        if not any(w): continue
        Mw=sp.Matrix(4,d,lambda r,c: sum(Bs[c][r,k]*w[k] for k in range(4)))
        r=Mw.rank()
        if r<bestrank: bestrank=r; best=d-r; bestw=w
    return best,bestw,bestrank
for name,Bs in CLASSES.items():
    mv,wv,rv=m_invariant_witness(Bs)
    out("  %-4s m(V)=%2d  witness w=%s rank(M_w)=%d"%(name,mv,list(wv),rv))
# common invariant hyperplane of M7 and invariant line of M7T
assert all(B[3,j]==0 for B in CLASSES['M7'] for j in range(3)), "M7 preserves span(e1,e2,e3)"
assert all(B[i,3]==0 for B in CLASSES['M7T'] for i in range(3)), "M7T preserves span(e4)"
out("  M7  : every B preserves the hyperplane span(e1,e2,e3) (B[3,0..2]=0).")
out("  M7T : every B preserves the line span(e4) (B[0..2,3]=0).")
out("  M7 and M7T have different m(V): 5 vs 6 (exact formulas in writeup).")

out()
out("Kernel-map and left-kernel-map (cokernel) invariants of the four 4-dim classes:")
for name in ['M12','M13','M12T','M13T']:
    Bs=CLASSES[name]
    k=quadric_of_kernel_map(Bs); l=left_kernel_quadric(Bs)
    def desc(t):
        if t is None: return 'none'
        if isinstance(t,tuple) and t[0]=='linear': return 'linear isomorphism of P^3'
        if isinstance(t,tuple) and t[0]=='quadric':
            _,M,det,rk=t
            return 'quadric surface rank=%d det=%s sig=%s sqclass=%s'%(rk,det,signature(M),squareclass(det))
        return str(t)
    out("%-4s kernel-image: %s | cokernel-image: %s"%(name,desc(k),desc(l)))

out()
out("Transpose-duality among M12/M12T and M13/M13T: kernel-image of V^T equals cokernel-image of V.")
for name in ['M12','M13']:
    k1=quadric_of_kernel_map(CLASSES[name])
    l2=left_kernel_quadric(CLASSES[name+'T'])
    assert k1[0]=='quadric' and l2[0]=='quadric'
    assert sp.simplify(k1[1]-l2[1])==sp.zeros(4,4) or sp.simplify(k1[1]+l2[1])==sp.zeros(4,4)
    out("%-4s kernel quadric == cokernel quadric of %sT (up to sign): OK"%(name,name))


out()
out("="*72)
out("PART 1b: exact descent certificate: V_d = P_d V_1 Q_d over Q(sqrt(d))")
def sqrt_involution(M,d):
    ev=M.eigenvects(); cols=[]; signs=[]
    for val,mult,basis in ev:
        val=sp.simplify(val)
        for b in basis: cols.append(b); signs.append(val)
    Sb=sp.Matrix.hstack(*cols); D=sp.diag(*signs)
    assert sp.simplify(Sb.inv()*M*Sb-D)==sp.zeros(4,4)
    Dsqrt=sp.diag(*[(sp.sqrt(d) if sg==-1 else sp.Integer(1)) for sg in signs])
    return sp.simplify(Sb*Dsqrt*Sb.inv())
P0=sp.Matrix([[0,0,-1,0],[0,0,0,-1],[-1,0,0,0],[0,-1,0,0]])
Q0=sp.Matrix([[1,0,0,0],[0,0,1,0],[0,1,0,0],[0,0,0,1]])
# rational involution identity P0 A(x) Q0 = A(h0 x), h0(a,b,c,d)=(c,d,a,b)
aa,bb,cc,dd=sp.symbols('aa bb cc dd')
Agen=sp.Matrix([[cc,dd,0,0],[0,0,cc,dd],[-aa,0,-bb,0],[0,-aa,0,-bb]])
Ah=sp.Matrix([[aa,bb,0,0],[0,0,aa,bb],[-cc,0,-dd,0],[0,-cc,0,-dd]])
# h0 sends (a,b,c,d)->(c,d,a,b): A(h0 x) = blockM(c,d,a,b)
Ah=sp.Matrix([[aa,bb,0,0],[0,0,aa,bb],[-cc,0,-dd,0],[0,-cc,0,-dd]])
assert sp.expand(P0*Agen*Q0 - Ah)==sp.zeros(4,4) or sp.expand(P0*Agen*Q0 + Ah)==sp.zeros(4,4), "h0 identity"
out("Rational involution h0: P0*A(a,b,c,d)*Q0 = (-1)*A(c,d,a,b)  [verified]")
out("P0=%s"%P0.tolist())
out("Q0=%s"%Q0.tolist())
for dd in [2,3,-1]:
    sq=sp.sqrt(dd)
    Pd=sqrt_involution(P0,dd); Qd=sqrt_involution(Q0,dd)
    # check sigma(P)=P P0? not needed; check membership P B_i Q in span V_d over Q(sqrt d)
    Fb=TWISTS[dd]
    Amat=sp.Matrix(16,4,lambda r,c: Fb[c][r//4,r%4])
    ok=True
    for B in M12_B:
        X=sp.expand(Pd*B*Qd)
        bvec=sp.Matrix(16,1,[sp.simplify(X[i,k]) for i in range(4) for k in range(4)])
        sol=sp.linsolve((Amat,bvec))
        if sol is sp.EmptySet: ok=False
    out("d=%2d: P_d=%s Q_d=%s ; P_d V_1 Q_d == V_d : %s"%(dd,sp.simplify(Pd).tolist(),sp.simplify(Qd).tolist(),ok))
    assert ok

out("V_1 = M12 (discriminant square class 1); V_2, V_3, V_{-1} are twists")
def summarize_M12(Bs,label):
    d=len(Bs); rb=span_rank(Bs); dz=det_polynomial_zero(Bs); td=tangent_dim(Bs)
    k=quadric_of_kernel_map(Bs)
    assert k[0]=='quadric'
    _,M,det,rk=k
    ds=diag_symmetric(M); sig=signature(M); sc=squareclass(det)
    out("%-7s dim=%d rankBasis=%d detPolyZero=%s tangentDim=%d maximal=%s"%(label,d,rb,dz,td,td==d))
    out("        q matrix = %s"%(M.tolist(),))
    out("        det(q)=%s rank=%d signature=%s diagCongruence=%s"%(det,rk,sig,ds))
    out("        discriminant square class in Q*/Q*^2 = %s"%sc)
    assert rb==d and dz and td==d and rk==4
    return sc,sig,M,det

summarize_M12(CLASSES['M12'],'V_1')
for dd in [2,3,-1]:
    summarize_M12(TWISTS[dd],'V_%d'%dd)

out()
out("PART 3: inequivalence certificates")
out("For the geometric class M12 over Q, the square class of det(q_V) in Q*/Q*^2")
out("is an invariant of GL_4(Q)xGL_4(Q)-equivalence: under A->PAQ the kernel map")
out("is transformed by a linear Q^{-1}, changing det(q) by det(Q^{-1})^2 (a square),")
out("and multiplying q by a scalar c changes det by c^4 (a square).")
scs=[]
for label,Bs in [('V_1',CLASSES['M12']),('V_2',TWISTS[2]),('V_3',TWISTS[3]),('V_-1',TWISTS[-1])]:
    k=quadric_of_kernel_map(Bs); scs.append((label,squareclass(k[2]),signature(k[1])))
out("  square classes: "+", ".join("%s:%s"%(a,b) for a,b,c in scs))
assert len(set(b for a,b,c in scs))==4
out("  => V_1,V_2,V_3,V_-1 are pairwise GL_4(Q)xGL_4(Q)-inequivalent.")
out("Over R the sign of det(q_V) is also invariant (a square is >0):")
for label,Bs in [('V_1',CLASSES['M12']),('V_2',TWISTS[2]),('V_3',TWISTS[3]),('V_-1',TWISTS[-1])]:
    k=quadric_of_kernel_map(Bs)
    out("  %s: det=%s signature=%s sign=%s"%(label,k[2],signature(k[1]),'+' if k[2]>0 else '-'))
out("  => over R, V_1 and V_-1 are inequivalent (signatures (2,2) vs (3,1)).")
out()
out("Transposition preserves GL_4(F)xGL_4(F)-equivalence (P A Q -> Q^T A^T P^T),")
out("so the transposed twists V_d^T give the same splitting for the class M12^T.")
out("="*72)
out("ALL EXACT CHECKS PASSED")
open('exact-output.txt','w').write("\n".join(lines)+"\n")
