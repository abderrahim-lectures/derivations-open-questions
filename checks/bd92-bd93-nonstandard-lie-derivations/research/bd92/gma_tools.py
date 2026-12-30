"""Generalized matrix algebra builder with fixed bimodule actions and unknown pairings.
Associativity equations are homogeneous linear in the pairing parameters; solve by exact nullspace."""
from finite_algebra import *

KIND_B,KIND_M,KIND_N,KIND_C=0,1,2,3

def build_gma_structure(p, dB, dM, dN, dC, Bmult, Cmult, LBM, RMC, LCN, RNB, beta, gamma):
    """Return mult[i][j][k] for algebra of dim dB+dM+dN+dC in basis order B,M,N,C.
    LBM[b][m][m2] etc. beta[(m*dN+n)*dB+bb], gamma[(n*dM+m)*dC+cc].
    """
    d=dB+dM+dN+dC
    offB=0; offM=dB; offN=dB+dM; offC=dB+dM+dN
    def kind_idx(i):
        if i<dB: return KIND_B,i
        if i<dB+dM: return KIND_M,i-dB
        if i<dB+dM+dN: return KIND_N,i-dB-dM
        return KIND_C,i-dB-dM-dN
    mt=[[[0]*d for _ in range(d)] for _ in range(d)]
    def put(i,j,k,val):
        mt[i][j][k]=(mt[i][j][k]+val)%p
    for x in range(d):
        kx,ix=kind_idx(x)
        for y in range(d):
            ky,iy=kind_idx(y)
            if kx==0 and ky==0:
                for k in range(dB):
                    if Bmult[ix][iy][k]: put(x,y,offB+k,Bmult[ix][iy][k])
            elif kx==0 and ky==1:
                for m2 in range(dM):
                    if LBM[ix][iy][m2]: put(x,y,offM+m2,LBM[ix][iy][m2])
            elif kx==0 and ky==2: pass # B*N=0
            elif kx==0 and ky==3: pass # B*C=0
            elif kx==1 and ky==0: pass # M*B=0
            elif kx==1 and ky==1: pass # M*M=0
            elif kx==1 and ky==2:
                for bb in range(dB):
                    val=beta[(ix*dN+iy)*dB+bb]
                    if val: put(x,y,offB+bb,val)
            elif kx==1 and ky==3:
                for m2 in range(dM):
                    if RMC[ix][iy][m2]: put(x,y,offM+m2,RMC[ix][iy][m2])
            elif kx==2 and ky==0:
                for n2 in range(dN):
                    if RNB[ix][iy][n2]: put(x,y,offN+n2,RNB[ix][iy][n2])
            elif kx==2 and ky==1:
                for cc in range(dC):
                    val=gamma[(ix*dM+iy)*dC+cc]  # gamma[n=ix][m=iy]
                    if val: put(x,y,offC+cc,val)
            elif kx==2 and ky==2: pass
            elif kx==2 and ky==3: pass
            elif kx==3 and ky==0: pass
            elif kx==3 and ky==1: pass
            elif kx==3 and ky==2:
                for n2 in range(dN):
                    if LCN[ix][iy][n2]: put(x,y,offN+n2,LCN[ix][iy][n2])
            elif kx==3 and ky==3:
                for k in range(dC):
                    if Cmult[ix][iy][k]: put(x,y,offC+k,Cmult[ix][iy][k])
    return mt

def assoc_linear_system(p,dB,dM,dN,dC,Bmult,Cmult,LBM,RMC,LCN,RNB):
    d=dB+dM+dN+dC
    nbeta=dM*dN*dB; ngamma=dN*dM*dC; nvar=nbeta+ngamma
    zero_beta=[0]*nbeta; zero_gamma=[0]*ngamma
    # helper multiply numeric tables (use Algebra)
    # compute residual vectors for unit params on the fly
    # precompute all unit param tables
    unit_tables=[]
    for v in range(nvar):
        beta=[0]*nbeta; gamma=[0]*ngamma
        if v<nbeta: beta[v]=1
        else: gamma[v-nbeta]=1
        unit_tables.append(build_gma_structure(p,dB,dM,dN,dC,Bmult,Cmult,LBM,RMC,LCN,RNB,beta,gamma))
    base=build_gma_structure(p,dB,dM,dN,dC,Bmult,Cmult,LBM,RMC,LCN,RNB,zero_beta,zero_gamma)
    rows=[]
    for i in range(d):
        for j in range(d):
            for k in range(d):
                for v,mt in enumerate(unit_tables):
                    ij=mt[i][j]
                    left=[0]*d
                    for a,ca in enumerate(ij):
                        if ca:
                            ak=mt[a][k]
                            for l in range(d):
                                if ak[l]: left[l]=(left[l]+ca*ak[l])%p
                    jk=mt[j][k]
                    right=[0]*d
                    for a,ca in enumerate(jk):
                        if ca:
                            ia=mt[i][a]
                            for l in range(d):
                                if ia[l]: right[l]=(right[l]+ca*ia[l])%p
                    for l in range(d):
                        val=(left[l]-right[l])%p
                        if val:
                            rows.append((l,i,j,k,v,val))
    # assemble matrix rows: group by (i,j,k,l)
    from collections import defaultdict
    eqs=defaultdict(dict)
    for l,i,j,k,v,val in rows:
        eqs[(i,j,k,l)][v]=(eqs[(i,j,k,l)].get(v,0)+val)%p
    mat=[]
    for key,dic in eqs.items():
        row=[0]*nvar
        for v,val in dic.items(): row[v]=val%p
        if any(row): mat.append(row)
    return nvar, mat

def idempotent_basis(p,dB,dM,dN,dC):
    # unit of A is sum of units of B and C; assume unit of B basis index 0? We'll pass actual later.
    pass

def module_actions_from_matrices(p, dim, gens, mats):
    """gens list of generator basis indices in S whose action matrices (dim x dim) given; not used."""
    pass
