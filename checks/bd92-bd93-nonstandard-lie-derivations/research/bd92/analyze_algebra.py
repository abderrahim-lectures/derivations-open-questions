"""Analyze a finite algebra for BD-92 / BD-93 hypotheses and derivation spaces."""
import sys, time
from finite_algebra import *

def mat_basis_from_space(A, S):
    # S basis in d^2 coordinates -> list of matrices
    d=A.d
    return [ [tuple(v[i*d:(i+1)*d]) for i in range(d)] for v in S.basis_vectors() ]

def analyze(A, e, verbose=True, do_R=True, do_spaces=True):
    p=A.p; d=A.d; out={}
    one=A.unit(); f=A.sub(one,e)
    assert A.mul(e,e)==e and e!=one and any(e), "e must be nontrivial idempotent"
    comps,proj=make_peirce(A,e)
    Ae,M,N,Af=comps
    out['dims']={'A':d,'eAe':Ae.dim(),'eAf':M.dim(),'fAe':N.dim(),'fAf':Af.dim()}
    c2=condition_2(A,comps)
    out['cond2']=c2
    # centres as spaces in ambient
    Ce=center_of(A,Ae); Cf=center_of(A,Af); ZA=center_of(A)
    out['Z_dims']={'Z(eAe)':Ce.dim(),'Z(fAf)':Cf.dim(),'Z(A)':ZA.dim()}
    # Z(A)e = e Z(A) e : image of ZA under x -> e x e
    ZAe=Space(p,d)
    for z in ZA.basis_vectors(): ZAe.add(A.mul(A.mul(e,z),e))
    ZAf=Space(p,d)
    for z in ZA.basis_vectors(): ZAf.add(A.mul(A.mul(f,z),f))
    out['Z_A_proj_dims']={'Z(A)e':ZAe.dim(),'Z(A)f':ZAf.dim()}
    out['Z_match']={'e':Ce.dim()==ZAe.dim() and all(ZAe.contains(x) for x in Ce.basis_vectors()) and all(Ce.contains(x) for x in ZAe.basis_vectors()),
                    'f':Cf.dim()==ZAf.dim() and all(ZAf.contains(x) for x in Cf.basis_vectors()) and all(Cf.contains(x) for x in ZAf.basis_vectors())}
    # (41) for corners
    def cond41(C):
        bas=C.basis_vectors(); k=len(bas)
        # x=sum c_i bas_i: [x,bas_j] in Z(C) for all j
        ZC=center_of(A,C)
        # annihilator of ZC in C coordinates? use ambient dual
        ann,_=nullspace(ZC.basis_vectors(),d,p)
        rows=[]
        for j in range(k):
            # [sum c_i bas_i, bas_j] = sum_i c_i comm(bas_i,bas_j)
            comms=[A.comm(bas[i],bas[j]) for i in range(k)]
            for w in ann:
                row=[sum(comms[i][t]*w[t] for t in range(d))%p for i in range(k)]
                rows.append(row)
        ker,_=nullspace(rows,k,p)
        X=Space(p,d)
        for c in ker:
            v=[0]*d
            for cc,b in zip(c,bas):
                if cc:
                    for t in range(d): v[t]=(v[t]+cc*b[t])%p
            X.add(v)
        return X.dim()==ZC.dim() and all(ZC.contains(x) for x in X.basis_vectors())
    if do_R or True:
        out['cond41']={'eAe':cond41(Ae),'fAf':cond41(Af)}
    # central ideals: nonzero ideal of C contained in Z(C).
    def has_central_ideal(C):
        """Literal check: exists nonzero ideal I of C with I subset Z(C).
        Equivalent: exists nonzero z in Z(C) with C*z subset Z(C) (then span(C z) is such an ideal)."""
        ZC=center_of(A,C); zb=ZC.basis_vectors(); z=len(zb)
        if z==0: return False,0
        Cb=C.basis_vectors()
        rows=[]
        for c in Cb:
            for y in Cb:
                vals=[A.comm(A.mul(c,w),y) for w in zb]
                for t in range(d):
                    rows.append([vals[j][t] for j in range(z)])
        ker,_=nullspace(rows,z,p)
        return (len(ker)>0), len(ker)
    out['central_ideals']={'eAe':has_central_ideal(Ae),'fAf':has_central_ideal(Af)}
    # (A)-(D)
    if do_R:
        t0=time.time()
        Re=R_subalgebra(A,Ae); Rf=R_subalgebra(A,Af)
        out['R_dims']={'R(eAe)':Re.dim(),'R(fAf)':Rf.dim()}
        out['R_eq']={'eAe':Re.dim()==Ae.dim(),'fAf':Rf.dim()==Af.dim()}
        if verbose: print("R computation time",time.time()-t0)
    if not do_R:
        out['R_eq']={'eAe':True,'fAf':True}
        out['R_dims']={'R(eAe)':Ae.dim(),'R(fAf)':Af.dim()}
    out['A']=out['R_eq']['eAe'] and out['R_eq']['fAf']
    out['B']=out['R_eq']['eAe'] and out['Z_match']['e']
    out['C']=out['R_eq']['fAf'] and out['Z_match']['f']
    out['D']=out['Z_match']['e'] and out['Z_match']['f'] and (out['cond41']['eAe'] or out['cond41']['fAf'])
    # (1)-(4)
    out['1']=not out['central_ideals']['eAe'][0]
    out['2']=not out['central_ideals']['fAf'][0]
    # (3),(4): check all m0/n0 in M,N (small)
    from itertools import product
    def check3(Msub, reverse=False):
        """(3) with Msub=M, reverse=False: a m0 = m0 b.
        (4) with Msub=N, reverse=True: b n0 = n0 a."""
        Ceb=Ce.basis_vectors(); Cfb=Cf.basis_vectors(); Mb=Msub.basis_vectors()
        ke=len(Ceb); kf=len(Cfb); km=len(Mb)
        nvar=ke+kf
        if p**km>200000: return None
        for coeffs in product(range(p),repeat=km):
            m0=[0]*d
            for c,b in zip(coeffs,Mb):
                if c:
                    for t in range(d): m0[t]=(m0[t]+c*b[t])%p
            m0=tuple(m0)
            rows=[]
            if not reverse:
                valsL=[A.mul(Ceb[i],m0) for i in range(ke)]
                valsR=[A.mul(m0,Cfb[j]) for j in range(kf)]
                for t in range(d):
                    rows.append([valsL[i][t] for i in range(ke)]+[(-valsR[j][t])%p for j in range(kf)])
            else:
                # b m0 - m0 a =0 ; variable order [a coords, b coords]
                valsB=[A.mul(Cfb[j],m0) for j in range(kf)]
                valsA=[A.mul(m0,Ceb[i]) for i in range(ke)]
                for t in range(d):
                    rows.append([(-valsA[i][t])%p for i in range(ke)]+[valsB[j][t] for j in range(kf)])
            ker,_=nullspace(rows,nvar,p)
            ok=True
            for c in ker:
                el=[0]*d
                for cc,bb in zip(c[:ke],Ceb):
                    if cc:
                        for t in range(d): el[t]=(el[t]+cc*bb[t])%p
                for cc,bb in zip(c[ke:],Cfb):
                    if cc:
                        for t in range(d): el[t]=(el[t]+cc*bb[t])%p
                if not ZA.contains(el): ok=False; break
            if ok: return True,m0
        return False,None
    if do_spaces:
        out['3']=check3(M)
        out['4']=check3(N,reverse=True)
    else:
        out['3']=None; out['4']=None
    if verbose:
        print("dims",out['dims'])
        print("cond2",out['cond2'],"Z",out['Z_dims'],"Zproj",out['Z_A_proj_dims'],"match",out['Z_match'])
        print("cond41",out['cond41'],"centideal",out['central_ideals'])
        if do_R: print("R",out['R_dims'],out['R_eq'])
        print("(A)-(D):",out['A'],out['B'],out['C'],out['D'])
        print("(1)-(4):",out['1'],out['2'],out['3'],out['4'])
    return out
