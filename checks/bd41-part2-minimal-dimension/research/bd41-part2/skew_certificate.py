"""Exact verification of the 6-dimensional skew-polynomial examples
A = K[t; sigma]/(t^3) over F_q (q=2,3), where K=F_{q^2} and sigma is
the nontrivial Frobenius automorphism of K/F_q.

Basis over F_q: 1, w, t, w t, t^2, w t^2, where K = F_q[w]/(w^2 - c)
with c a non-square in F_q (c=1 for q=2 since w^2=w+1; c=2 for q=3
since w^2=-1).  Basis index 0..5 corresponds to (1,w,t,wt,t2,wt2).
"""
import itertools, json, sys
import numpy as np
from analyze_f2_dim8 import has_inf

def make_field(q):
    if q==2:
        # F4, w^2=w+1=3; element a + b w with a,b in F2 encoded a+2b
        def add(x,y): return x^y
        def mul(x,y):
            a,b=x&1,(x>>1)&1; c,d=y&1,(y>>1)&1
            # (a+bw)(c+dw)=ac + (ad+bc)w + bd w^2; w^2=w+1
            e0=a*c + b*d; e1=a*d+b*c+b*d
            return (e0%2)|((e1%2)<<1)
        def sig(x):
            a,b=x&1,(x>>1)&1
            # w -> w^2 = w+1
            return (a+b)%2 | (b<<1)  # wait value encoding a+2b: image a + b(w+1) = (a+b)+b w
        # correct sig: coefficient b of w stays b, constant a+b mod2
    elif q==3:
        # F9, w^2=2=-1; encode a+3b
        def add(x,y):
            a,b=x%3,x//3; c,d=y%3,y//3
            return ((a+c)%3)+3*((b+d)%3)
        def mul(x,y):
            a,b=x%3,x//3; c,d=y%3,y//3
            return ((a*c+2*b*d)%3)+3*((a*d+b*c)%3)
        def sig(x):
            a,b=x%3,x//3
            # sigma(w) = w^q = w^3 = 2w
            return a + 3*((2*b)%3)
    else:
        raise ValueError(q)
    return add,mul,sig

def table_skew(q):
    add,mul,sig = make_field(q)
    d=6
    def unpack(k):
        if q==2: return (k&1,(k>>1)&1)
        else: return (k%3,k//3)
    # element coords (a0,a1,a2,a3,a4,a5): A=a0+a1 w (const), B=a2+a3 w (t), C=a4+a5 w (t2)
    def prod(u,v):
        if q==2:
            A=u[0]+2*u[1]; B=u[2]+2*u[3]; C=u[4]+2*u[5]
            D=v[0]+2*v[1]; E=v[2]+2*v[3]; F=v[4]+2*v[5]
        else:
            A=u[0]+3*u[1]; B=u[2]+3*u[3]; C=u[4]+3*u[5]
            D=v[0]+3*v[1]; E=v[2]+3*v[3]; F=v[4]+3*v[5]
        # (A+Bt+Ct2)(D+Et+Ft2) = AD + (AE + B sig(D)) t + (AF + B sig(E) + C D) t2
        # because sigma^2 = id for quadratic extension
        c0=mul(A,D)
        c1=add(mul(A,E), mul(B,sig(D)))
        c2=add(add(mul(A,F), mul(B,sig(E))), mul(C,D))
        res=[0]*6
        res[0],res[1]=unpack(c0)
        res[2],res[3]=unpack(c1)
        res[4],res[5]=unpack(c2)
        return res
    M=np.zeros((d,d,d),dtype=np.int64)
    for i in range(d):
        ei=[1 if j==i else 0 for j in range(d)]
        for j in range(d):
            ej=[1 if k==j else 0 for k in range(d)]
            M[i,j]=prod(ei,ej)
    return M

def verify(q):
    p=q; d=6; M=table_skew(q)
    # unit
    for j in range(d):
        assert list(M[0,j])==[1 if k==j else 0 for k in range(d)]
        assert list(M[j,0])==[1 if k==j else 0 for k in range(d)]
    # associativity
    for i in range(d):
        for j in range(d):
            for k in range(d):
                lv=np.zeros(d,dtype=np.int64); rv=np.zeros(d,dtype=np.int64)
                for l in range(d):
                    lv=(lv+int(M[i,j,l])*M[l,k])%p
                    rv=(rv+int(M[j,k,l])*M[i,l])%p
                assert np.array_equal(lv,rv),(i,j,k)
    # enumerate all elements
    X=np.empty((p**d,d),dtype=np.int64); rr=np.arange(p**d)
    for i in range(d): X[:,i]=(rr//(p**i))%p
    sq=np.zeros((p**d,d),dtype=np.int64)
    for i in range(d):
        for j in range(d):
            c=M[i,j]
            if not c.any(): continue
            coeff=(X[:,i]*X[:,j])%p
            for k in np.nonzero(c)[0]:
                sq[:,k]=(sq[:,k]+coeff*int(c[k]))%p
    S=~sq.any(axis=1)
    # span S
    from analyze_f2_dim8 import rref
    B=rref(X[S],p,d)
    # phi = coordinate of e2 (coefficient of t's constant K-part)
    phi=np.zeros(d,dtype=np.int64); phi[2]=1; phi[3]=1
    assert not ((X[S]@phi)%p).any()
    # commutator [e1,e3] = e2? check phi nonzero
    c=(M[1,3]-M[3,1])%p
    phic=int(np.dot(phi,c)%p)
    assert phic!=0
    # has_inf check
    inf,sp,Sc,cd,ph=has_inf(M,p)
    assert inf
    return {'p':p,'dim':d,'assoc':True,'S_count':int(S.sum()),'spanS_dim':int(B.shape[0]),
            'comm_dim':int(has_inf(M,p)[3]),'phi':phi.tolist(),'phi_e1e3':phic,
            'has_inf':bool(inf),
            'table':M.tolist()}

if __name__=='__main__':
    out={}
    ok=True
    for q in (2,3):
        r=verify(q)
        print('q',q,'dim',r['dim'],'assoc',r['assoc'],'S_count',r['S_count'],
              'spanS_dim',r['spanS_dim'],'comm_dim',r['comm_dim'],'phi',r['phi'],
              'phi([e1,e3])',r['phi_e1e3'],'has_inf',r['has_inf'])
        out[str(q)]=r
    json.dump(out,open('research/bd41-part2/skew_certificates.json','w'),indent=1)
