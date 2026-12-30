"""Structured exhaustive F_3 census of bijective strong preservers of I(V,F_3).

For the V-poset A/Z is a direct sum of two 2-dimensional symplectic blocks;
strong quotient maps act by GL_2 on each block (up to the poset swap) and have
3^4 central lifts.  For each of the 186,624 normalized maps the script solves
the exact linear system for an admissible shift alpha and an inner conjugate
of D, checks the inequalities (8)-(9), and reports any counterexample.
"""
import sys,itertools,time
sys.path.insert(0,'research/bd92')
from census_incidence import incidence_algebra
from finite_algebra import *
P=frozenset([(i,i) for i in range(3)]+[(0,1),(0,2)])

def build(p):
 A,idx,r=incidence_algebra(p,P,3); d=A.d
 diag=[idx[(i,i)] for i in range(3)] # 0,3,4
 rad=[idx[(0,1)],idx[(0,2)]] #1,2
 invrel={k:(x,y) for (x,y),k in idx.items()}
 n=3; nv=d*n
 def var(i,z): return i*n+z
 rows=[]
 for i in rad:
  for j in rad:
   if i==j:continue
   u,v=invrel[j]; row=[0]*nv; row[var(i,u)]+=1;row[var(i,v)]-=1;rows.append([x%p for x in row])
 for z in range(n):
  iz=diag[z]
  for j in rad:
   u,v=invrel[j]
   if z not in (u,v):
    row=[0]*nv;row[var(iz,u)]+=1;row[var(iz,v)]-=1;rows.append([x%p for x in row])
 for j in rad:
  u,v=invrel[j];iu=diag[u];iv=diag[v];row=[0]*nv
  row[var(iu,u)]+=1;row[var(iu,v)]-=1;row[var(iv,u)]+=1;row[var(iv,v)]-=1;rows.append([x%p for x in row])
 ker,_=nullspace(rows,nv,p)
 # each len(ker) basis maps standard input s -> diag coords 0..2
 alpha_basis=[]
 for b in ker:
  amap=[[0]*3 for _ in range(d)] # for each input basis index, 3 diag coeffs
  for i in range(d):
   for z in range(3): amap[i][z]=b[var(i,z)]%p
  alpha_basis.append(amap)
 return A,idx,d,diag,rad,alpha_basis

def solve_affine(rows, nvar, p):
    # rows list [coeffs..., rhs], return (particular list, nullspace basis list, possible bool)
    m=len(rows); a=[[x%p for x in r] for r in rows]
    piv=[]; rr=0
    for c in range(nvar):
        pr=None
        for i in range(rr,m):
            if a[i][c]%p: pr=i;break
        if pr is None: continue
        a[rr],a[pr]=a[pr],a[rr]
        iv=pow(a[rr][c],p-2,p)
        a[rr]=[(z*iv)%p for z in a[rr]]
        for i in range(m):
            if i!=rr and a[i][c]%p:
                f=a[i][c]
                a[i]=[(x-f*y)%p for x,y in zip(a[i],a[rr])]
        piv.append(c);rr+=1
    for i in range(rr,m):
        if all(a[i][c]%p==0 for c in range(nvar)) and a[i][nvar]%p!=0:
            return None,None,False
    free=[c for c in range(nvar) if c not in piv]
    part=[0]*nvar
    for i,c in enumerate(piv): part[c]=a[i][nvar]%p
    null=[]
    for f in free:
        v=[0]*nvar;v[f]=1
        for i,c in enumerate(piv): v[c]=(-a[i][f])%p
        null.append(v)
    return part,null,True

def test_phi_fixable(A,idx,d,diag,rad,alpha_basis,p,M1,M2,tau,verbose=False):
    # M1,M2 2x2 lists acting (L,E) -> (L',E')
    # tau = 4 coeff theta for L1,E1,L2,E2 added to t=d0
    # Build quotient transform phi on coordinates: input standard basis vectors
    # canonical coordinates of standard basis input
    def canon(v):
        d0=v[diag[0]]; d1=v[diag[1]]; d2=v[diag[2]]
        L1=(d0-d1)%p; E1=v[rad[0]]; L2=(d0-d2)%p; E2=v[rad[1]]
        return [d0,L1,E1,L2,E2]
    def phi_vec(v):
        t,L1,E1,L2,E2=canon(v)
        L1p=(M1[0][0]*L1+M1[0][1]*E1)%p; E1p=(M1[1][0]*L1+M1[1][1]*E1)%p
        L2p=(M2[0][0]*L2+M2[0][1]*E2)%p; E2p=(M2[1][0]*L2+M2[1][1]*E2)%p
        tp=(t + tau[0]*L1+tau[1]*E1+tau[2]*L2+tau[3]*E2)%p
        out=[0]*d
        out[diag[0]]=tp%p
        out[diag[1]]=(tp-L1p)%p
        out[diag[2]]=(tp-L2p)%p
        out[rad[0]]=E1p%p
        out[rad[1]]=E2p%p
        return tuple(out)
    phi_bas=[phi_vec(A.e(i)) for i in range(d)]
    w=[phi_vec(A.e(i)) for i in diag] # images of standard diagonal basis e0,e1,e2
    # diagonal coordinates of output standard basis: use output d0,d1,d2 via diag indices
    def dcoords(v): return [v[diag[0]],v[diag[1]],v[diag[2]]]
    def jcoords(v): return [v[rad[0]],v[rad[1]]]
    nb=len(alpha_basis) # 9
    # Unknowns: lambda_0..nb-1, mu[i][k] at nb+i*3+k, total nb+9
    nvar=nb+9
    # Precompute E[input basis index or vector?] linear: alpha(w)_z = sum_b lambda_b * sum_s w[s]*alpha_basis[b][s][z]
    def alpha_coeff(wv):
        # return 3 x nb
        res=[[0]*nb for _ in range(3)]
        for bi,amap in enumerate(alpha_basis):
            for s,c in enumerate(wv):
                if c:
                    for z in range(3):
                        res[z][bi]=(res[z][bi]+c*amap[s][z])%p
        return res
    # Loop over target inner conjugate parameters A,B (call them aa,bb) in F_p^2
    # t0=e0 - aa*x - bb*y ; diag (1,0,0), J (-aa,-bb)
    # t1=e1 + aa*x ; diag(0,1,0), J(aa,0)
    # t2=e2 + bb*y ; diag(0,0,1), J(0,bb)
    # For each target, solve union over aa,bb
    c1=M1[1][0]%p; c2=M2[1][0]%p
    aa_vals=[0] if c1==0 else list(range(1,p))
    bb_vals=[0] if c2==0 else list(range(1,p))
    for aa in aa_vals:
      for bb in bb_vals:
        tv=[
          ([1,0,0], [(-aa)%p,(-bb)%p]),
          ([0,1,0], [aa%p,0]),
          ([0,0,1], [0,bb%p])
        ]
        rows=[]
        for i in range(3):
            wi=w[i]; ac=alpha_coeff(wi); dw=dcoords(wi); jw=jcoords(wi)
            # J eq k=0,1: sum_mu mu_ik * tv[k].J? careful sum over target basis k_idx
            for jj in range(2):
                row=[0]*(nvar+1)
                for kidx in range(3):
                    val=tv[kidx][1][jj]
                    if val: row[nb+i*3+kidx]=(row[nb+i*3+kidx]+val)%p
                row[nvar]=jw[jj]%p
                rows.append(row)
            # diag eq z=0..2: alpha(wi)_z - sum mu*t_diag_z = -wi_diag_z
            for z in range(3):
                row=[0]*(nvar+1)
                for bi in range(nb): row[bi]=ac[z][bi]%p
                for kidx in range(3):
                    val=tv[kidx][0][z]
                    if val: row[nb+i*3+kidx]=(row[nb+i*3+kidx]-val)%p
                row[nvar]=(-dw[z])%p
                rows.append(row)
        part,null,ok=solve_affine(rows,nvar,p)
        if not ok: continue
        # Need existence lambda in affine solution satisfying shift inequalities.
        # Define linear functionals on lambda from part+null; but solve currently includes lambda & mu null.
        # Extract lambda functionals:
        # L8_0(alpha(e_diag0)_0 - alpha(...)_1), L8_1(..._2), and alpha(delta)_z for z=0..2
        # alpha(e_diag[k]) = sum_b lambda_b alpha_basis[b][diag[k]][z]
        def form_for_alpha_std(sidx,z):
            coeff=[0]*nb
            for bi,amap in enumerate(alpha_basis): coeff[bi]=amap[sidx][z]
            return coeff
        L8a=[(form_for_alpha_std(diag[0],0)[bi]-form_for_alpha_std(diag[0],1)[bi])%p for bi in range(nb)]
        L8b=[(form_for_alpha_std(diag[0],0)[bi]-form_for_alpha_std(diag[0],2)[bi])%p for bi in range(nb)]
        Ld=[[sum(form_for_alpha_std(diag[ii],z)[bi] for ii in range(3))%p for bi in range(nb)] for z in range(3)]
        # Functionals evaluated on point x(nvar)
        def eval_lin(coeff,x): return sum(coeff[bi]*x[bi] for bi in range(nb))%p
        # build image affine values: point values of 5 forms and nullspace direction values
        forms=[L8a,L8b]+Ld
        F0=[eval_lin(f,part) for f in forms]
        Fdir=[[eval_lin(f,v) for f in forms] for v in null]
        # Need t coefficients c_j (coeffs null basis) such that values satisfy:
        # val0 != p-1 (=-1), val1 != p-1, not(val2==p-1 and val3==p-1 and val4==p-1)
        # We can find by enumerating small dimension of image span; null count might big ~?
        # Instead work row-reduce directions Fdir vectors length5 to basis, dimension <=5, enumerate p^dim <=243.
        # Build subspace basis over F_p of Fdir (vectors length5)
        imgb=[]
        def add_vec(v):
            v=[x%p for x in v]
            for b,piv in imgb:
                if v[piv]:
                    c=v[piv]; v=[(a-c*bb)%p for a,bb in zip(v,b)]
            piv=next((i for i,x in enumerate(v) if x%p),None)
            if piv is not None:
                inv=pow(v[piv],p-2,p); v=[x*inv%p for x in v]
                for idx2,(b,pview) in enumerate(list(imgb)):
                    if b[piv]:
                        c=b[piv]; imgb[idx2]=([(a-c*x)%p for a,x in zip(b,v)],pview)
                imgb.append((v,piv))
        for v in Fdir: add_vec(v)
        dimg=len(imgb)
        good=False
        for coeffs in itertools.product(range(p),repeat=dimg):
            vals=F0[:]
            for c,(bv,piv) in zip(coeffs,imgb):
                if c:
                    for t in range(5): vals[t]=(vals[t]+c*bv[t])%p
            if vals[0]!=p-1 and vals[1]!=p-1 and not (vals[2]==p-1 and vals[3]==p-1 and vals[4]==p-1):
                good=True;break
        if good:
            if verbose: print('fix target aa,bb',aa,bb)
            return True
    return False

for p in [3]:
 A,idx,d,diag,rad,ab=build(p)
 GL2=[]
 for a,b,c,dd in itertools.product(range(p),repeat=4):
  if (a*dd-b*c)%p !=0: GL2.append([[a,b],[c,dd]])
 print('p',p,'GL2',len(GL2),flush=True)
 total=0;fix=0;un=[]
 t0=time.time()
 for M1 in GL2:
  for M2 in GL2:
   for tau in itertools.product(range(p),repeat=4):
    total+=1
    if test_phi_fixable(A,idx,d,diag,rad,ab,p,M1,M2,tau):fix+=1
    else:un.append((M1,M2,tau))
    if total%10000==0: print('progress',total,'fix',fix,'unfix',len(un),'time',time.time()-t0,flush=True)
 print('total',total,'fix',fix,'unfix',len(un),'time',time.time()-t0)
 if un:print('first unfix',un[0])
