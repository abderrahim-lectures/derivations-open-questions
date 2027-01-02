"""Exact finite checks for zero-Jordan-product preservers on M_2.

Everything uses integer arithmetic modulo 2 or 3; no floating point.
"""
import itertools
from collections import Counter

def mul(x,y,p):
    a,b,c,d=x; e,f,g,h=y
    return ((a*e+b*g)%p, (a*f+b*h)%p, (c*e+d*g)%p, (c*f+d*h)%p)

def add(x,y,p):
    return tuple((x[i]+y[i])%p for i in range(4))

def jor(x,y,p):
    return add(mul(x,y,p),mul(y,x,p),p)

def mat_vecs(p):
    return list(itertools.product(range(p), repeat=4))

def linear_image(imgs,v,p):
    out=[0,0,0,0]
    for k,coef in enumerate(v):
        if coef:
            im=imgs[k]
            for t in range(4):
                out[t]=(out[t]+coef*im[t])%p
    return tuple(out)

def rank_rows(rows,p):
    a=[list(r) for r in rows]; rank=0
    for c in range(4):
        piv=next((i for i in range(rank,4) if a[i][c]%p),None)
        if piv is None: continue
        a[rank],a[piv]=a[piv],a[rank]
        inv=pow(a[rank][c],-1,p)
        a[rank]=[(x*inv)%p for x in a[rank]]
        for i in range(4):
            if i!=rank and a[i][c]%p:
                f=a[i][c]
                a[i]=[(a[i][j]-f*a[rank][j])%p for j in range(4)]
        rank+=1
    return rank

def check_conic_parameterization(p=5):
    # Coordinates A=[[z,x],[-y,-z]] have q=det(A)=x*y-z^2.
    # Parametrization [x:y:z]=[s^2:t^2:s*t] must exhaust q=0.
    def det_of_coord(x,y,z):
        return (x*y-z*z)%p
    def norm_proj(v):
        for c in v:
            if c%p:
                inv=pow(c,-1,p)
                return tuple((a*inv)%p for a in v)
        return None
    param_lines=set()
    for s in range(p):
        for t in range(p):
            if s==0 and t==0: continue
            x,y,z=(s*s%p,t*t%p,s*t%p)
            assert det_of_coord(x,y,z)==0
            param_lines.add(norm_proj((x,y,z)))
    cone_lines=set()
    for x in range(p):
        for y in range(p):
            for z in range(p):
                if (x,y,z)!=(0,0,0) and det_of_coord(x,y,z)==0:
                    cone_lines.add(norm_proj((x,y,z)))
    assert param_lines==cone_lines and len(cone_lines)==p+1
    return len(cone_lines)

def enumerate_m2_f2():
    p=2; V=mat_vecs(p); idx={v:i for i,v in enumerate(V)}
    zp=[(i,j) for i,x in enumerate(V) for j,y in enumerate(V) if jor(x,y,p)==(0,0,0,0)]
    good=0; good_bij=0; good_jordan=0; rank_counts=Counter(); all_bij_fixI=0
    I=(1,0,0,1)
    for imgs in itertools.product(V, repeat=4):
        out=[linear_image(imgs,v,p) for v in V]
        ok=all(jor(out[i],out[j],p)==(0,0,0,0) for i,j in zp)
        if not ok: continue
        good+=1
        r=rank_rows(imgs,p)
        rank_counts[r]+=1
        if r==4:
            good_bij+=1
            assert out[idx[I]]==I, (imgs,out[idx[I]])
            jordan_ok=all(out[idx[jor(x,y,p)]]==jor(out[idx[x]],out[idx[y]],p) for x in V for y in V)
            if jordan_ok: good_jordan+=1
        if r==4 and out[idx[I]]==I:
            all_bij_fixI+=1
    assert good==9088 and good_bij==1344 and all_bij_fixI==1344 and good_jordan==48
    assert rank_counts==Counter({4:1344,3:4872,2:2646,1:225,0:1})
    return len(zp), good, good_bij, good_jordan, dict(rank_counts)

def check_explicit_f2_counterexample():
    p=2; V=mat_vecs(p)
    # alpha(X)=X+tr(X)E12, E12=(0,1,0,0)
    def alpha(x):
        tr=(x[0]+x[3])%2
        return (x[0], (x[1]+tr)%2, x[2], x[3])
    assert len({alpha(x) for x in V})==16
    assert alpha((1,0,0,1))==(1,0,0,1)
    assert all(jor(alpha(x),alpha(y),p)==(0,0,0,0)
               for x in V for y in V if jor(x,y,p)==(0,0,0,0))
    # Witness that it is not a Jordan map:
    x=(0,0,0,1); y=(0,1,1,0)  # adjust exact witness checked below
    witnesses=[]
    for u in V:
        for v in V:
            if alpha(jor(u,v,p))!=jor(alpha(u),alpha(v),p):
                if not witnesses: witnesses=[(u,v,jor(u,v,p),jor(alpha(u),alpha(v),p),alpha(jor(u,v,p)))]
    assert witnesses
    return witnesses[0]

def check_m2_f3_exotic_rank3():
    p=3; V=mat_vecs(p); idx={v:i for i,v in enumerate(V)}
    # Decompose X=(tr X/2)I + A, A in sl2. 2^{-1}=2 mod 3.
    inv2=pow(2,-1,p)
    C=(1,0,0,2)                 # diag(1,-1), det C = 2, -det C = 1
    def alpha(X):
        tr=(X[0]+X[3])%p
        c=tr*inv2%p
        trI=(c,0,0,c)
        A=tuple((X[i]-trI[i])%p for i in range(4))
        # image = c*C + A = X + c*(C-I)
        return tuple((A[i]+c*C[i])%p for i in range(4))
    imgs=[alpha(e) for e in [(1,0,0,0),(0,1,0,0),(0,0,1,0),(0,0,0,1)]]
    assert rank_rows(imgs,p)==3
    # count checked pairs
    nz=sum(1 for x in V for y in V if jor(x,y,p)==(0,0,0,0))
    ok=all(jor(alpha(x),alpha(y),p)==(0,0,0,0)
           for x in V for y in V if jor(x,y,p)==(0,0,0,0))
    assert ok
    # It is not scalar times a Jordan homomorphism: alpha(I)=C is not scalar in F3 I.
    assert alpha((1,0,0,1))==C and C not in [(0,0,0,0),(1,0,0,1),(2,0,0,2)]
    return nz, rank_rows(imgs,p)

def check_f3_cone_similitudes():
    p=3
    V=list(itertools.product(range(p),repeat=3))
    def q(v):
        a,b,c=v
        return (-a*a-b*c)%p
    cone=[v for v in V if q(v)==0]
    nz=[v for v in V if q(v)!=0]
    def app(M,v):
        return tuple(sum(M[r][k]*v[k] for k in range(3))%p for r in range(3))
    gl3=[]; preserving=[]; non_similitude=0
    for rows in itertools.product(V,repeat=3):
        a,b,c=rows[0]; d,e,f=rows[1]; g,h,i=rows[2]
        det=(a*(e*i-f*h)-b*(d*i-f*g)+c*(d*h-e*g))%p
        if not det: continue
        gl3.append(rows)
        if all(q(app(rows,v))==0 for v in cone):
            preserving.append(rows)
            vals={(q(app(rows,v))*pow(q(v),-1,p))%p for v in nz}
            if len(vals)!=1: non_similitude+=1
    assert len(gl3)==11232 and len(preserving)==48 and non_similitude==0
    return len(cone)-1,len(gl3),len(preserving)

if __name__=='__main__':
    print('M2(F2) exhaustive (zpairs, good, bijective, Jordan, ranks):', enumerate_m2_f2())
    print('explicit F2 non-Jordan witness:', check_explicit_f2_counterexample())
    print('M2(F3) rank-3 exotic (pairs, rank):', check_m2_f3_exotic_rank3())
    print('sl2(F3) cone lemma (nonzero cone, |GL3|, preservers):', check_f3_cone_similitudes())
    print('conic parametrization over F5 (projective points checked):', check_conic_parameterization(5))
