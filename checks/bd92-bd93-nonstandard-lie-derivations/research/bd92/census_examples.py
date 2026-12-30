#!/usr/bin/env python3
"""Exact comparison table for representative algebras tested for BD-92/BD-93."""
import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from finite_algebra import *
from families import *
from gma_tools import build_gma_structure
from spaces import is_associative, singular_jordan, ab_c_dims, vec_of_mat
from analyze_algebra import analyze
from verify_a10 import build_A10, R_linear_subspace

def summarize(A, e, name, dimsR=None):
    p=A.p; d=A.d
    out=analyze(A,e,do_R=True,do_spaces=True,verbose=False)
    der=derivations(A,'der'); jor=derivations(A,'jordan'); sing=singular_jordan(A,e)
    lie=derivations(A,'lie'); lt=derivations(A,'lietrip')
    Z=center_of(A); c1=comm_subspace(A); c2=second_comm_subspace(A)
    cm1=central_maps(A,c1,Z); cm2=central_maps(A,c2,Z)
    S_lie=mat_space(A,der+cm1); S_lt=mat_space(A,der+sing+cm2)
    c3=out['3'][0] if out['3'] is not None else None
    c4=out['4'][0] if out['4'] is not None else None
    i_flag=out['R_eq']['eAe'] or out['Z_match']['f']
    ii_flag=out['R_eq']['fAf'] or out['Z_match']['e']
    print(f"=== {name} ===")
    print("dim A =",d,"  Peirce dims [eAe,eAf,fAe,fAf] =",[out['dims'][k] for k in ['eAe','eAf','fAe','fAf']])
    print("cond(2) =",out['cond2'],
          " A,B,C,D =",out['A'],out['B'],out['C'],out['D'],
          " (1),(2),(3),(4) =",out['1'],out['2'],c3,c4,
          " (i),(ii) =",i_flag,ii_flag)
    print("Z dims [Z(eAe),Z(fAf),Z(A),Z(A)e,Z(A)f] =",
          out['Z_dims']['Z(eAe)'],out['Z_dims']['Z(fAf)'],out['Z_dims']['Z(A)'],
          out['Z_A_proj_dims']['Z(A)e'],out['Z_A_proj_dims']['Z(A)f'],
          " R dims =",out['R_dims'])
    print("F_p-linear dims: Der",len(der),"Jordan",len(jor),"Sing",len(sing),
          "LieDer",len(lie),"LT",len(lt),
          "CentComm",len(cm1),"CentSecond",len(cm2),
          "S_Lie",S_lie.dim(),"S_LT",S_lt.dim(),
          " LT_all_std",all(S_lt.contains(vec_of_mat(M)) for M in lt),
          " Lie_all_std",all(S_lie.contains(vec_of_mat(M)) for M in lie))
    if dimsR is not None:
        print("R-linear dims:",dimsR)

def alg_A6(p):
    d=6
    mt=[[[0]*d for _ in range(d)] for _ in range(d)]
    def put(i,j,k): mt[i][j][k]=(mt[i][j][k]+1)%p
    # basis p=0,q=1,u=2,r=3,s=4,v=5
    put(0,0,0); put(1,1,1); put(0,2,2); put(2,1,2)
    put(3,3,3); put(4,4,4); put(3,5,5); put(5,4,5)
    unit=tuple(1 if i in (0,1,3,4) else 0 for i in range(d))
    return Algebra(p,d,mt,['p','q','u','r','s','v'],unit=unit)

def alg_GMA12(p):
    # corners F_p^3 diagonal, M=M11+M22+M33, N=N11+N32+N23, pairing only M11,N11
    dB=dC=3; dM=dN=3
    Bmult=[[[0]*3 for _ in range(3)] for _ in range(3)]
    Cmult=[[[0]*3 for _ in range(3)] for _ in range(3)]
    for i in range(3): Bmult[i][i][i]=1; Cmult[i][i][i]=1
    LBM=[[[0]*dM for _ in range(dM)] for _ in range(3)]
    RMC=[[[0]*dM for _ in range(dC)] for _ in range(dM)]
    for i in range(3): LBM[i][i][i]=1; RMC[i][i][i]=1
    LCN=[[[0]*dN for _ in range(dN)] for _ in range(3)]
    RNB=[[[0]*dN for _ in range(3)] for _ in range(dN)]
    # N0=n11(D1,C1), N1=n32(D3,C2), N2=n23(D2,C3)
    LCN[0][0][0]=1; LCN[2][1][1]=1; LCN[1][2][2]=1
    RNB[0][0][0]=1; RNB[1][1][1]=1; RNB[2][2][2]=1
    beta=[0]*(dM*dN*dB); gamma=[0]*(dN*dM*dC)
    beta[(0*dN+0)*dB+0]=1
    gamma[(0*dM+0)*dC+0]=1
    mt=build_gma_structure(p,dB,dM,dN,dC,Bmult,Cmult,LBM,RMC,LCN,RNB,beta,gamma)
    unit=tuple(1 if i in (0,1,2,9,10,11) else 0 for i in range(12))
    return Algebra(p,12,mt,['p1','p2','p3','m11','m22','m33','n11','n32','n23','q1','q2','q3'],unit=unit)

def main():
    p=3
    # Example 2.3
    A=alg_example23(p); e=A.e(0); summarize(A,e,"Example 2.3 over F3")
    # A6
    A=alg_A6(p); e=tuple(1 if i in (0,4) else 0 for i in range(6)); summarize(A,e,"A6 = T2 x T2 hypothesis-separation model over F3")
    # Example 3.8
    A=alg_example38(p); e=tuple([1,0]+[0]*8); summarize(A,e,"Example 3.8 over F3")
    # A10 F3-algebra
    A,e,names=build_A10(p); summarize(A,e,"A10 over F3 (base ring F3)")
    # A10 R-algebra dims (compute R-linear dims quickly)
    d=A.d
    der=derivations(A,'der'); jor=derivations(A,'jordan'); sing=singular_jordan(A,e)
    lie=derivations(A,'lie'); lt=derivations(A,'lietrip')
    Z=center_of(A); c1=comm_subspace(A); c2=second_comm_subspace(A)
    cm1=central_maps(A,c1,Z); cm2=central_maps(A,c2,Z)
    zx=tuple(1 if i in (1,8) else 0 for i in range(d)); zy=tuple(1 if i in (2,9) else 0 for i in range(d))
    rg=[zx,zy]
    derR=R_linear_subspace(A,der,rg); jorR=R_linear_subspace(A,jor,rg); singR=R_linear_subspace(A,sing,rg)
    lieR=R_linear_subspace(A,lie,rg); ltR=R_linear_subspace(A,lt,rg)
    cm1R=R_linear_subspace(A,cm1,rg); cm2R=R_linear_subspace(A,cm2,rg)
    SlieR=mat_space(A,derR+cm1R); SltR=mat_space(A,derR+singR+cm2R)
    dimsR={'Der':len(derR),'Jordan':len(jorR),'Sing':len(singR),'LieDer':len(lieR),'LT':len(ltR),
           'Cent1':len(cm1R),'Cent2':len(cm2R),'S_Lie':SlieR.dim(),'S_LT':SltR.dim()}
    summarize(A,e,"A10 over R=F3[x,y]/(x,y)^2 (same basis; all A-D hold as R-algebra)",dimsR=dimsR)
    # GMA12
    A12=alg_GMA12(p); e12=tuple([1,1,1]+[0]*9); summarize(A12,e12,"GMA12 over F3 (A holds, (1)-(4) fail, all standard)")

if __name__=='__main__': main()
