"""Constructors of small finite-dimensional unital algebras over F_p."""
from finite_algebra import Algebra, Space, nullspace

def alg_field(p): return Algebra(p,1,[[[1]]],['1'])

def alg_m2(p):
    # basis 0=E11,1=E12,2=E21,3=E22 ; unit 0+3
    d=4
    mult=[[[0]*d for _ in range(d)] for _ in range(d)]
    E={0:(0,0),1:(0,1),2:(1,0),3:(1,1)}
    idx={v:k for k,v in E.items()}
    for i,(a,b) in E.items():
        for j,(c,dd) in E.items():
            if b==c:
                mult[i][j][idx[(a,dd)]]=1
    return Algebra(p,d,mult,['E11','E12','E21','E22'],unit=(1,0,0,1))

def alg_T2(p):
    d=3
    mult=[[[0]*d for _ in range(d)] for _ in range(d)]
    mult[0][0][0]=1; mult[2][2][2]=1; mult[0][1][1]=1; mult[1][2][1]=1
    return Algebra(p,d,mult,['E11','E12','E22'],unit=(1,0,1))

def alg_direct(p, A1, A2):
    d1,d2=A1.d,A2.d; d=d1+d2
    mult=[[[0]*d for _ in range(d)] for _ in range(d)]
    for i in range(d1):
        for j in range(d1):
            for k in range(d1):
                mult[i][j][k]=A1.mult[i][j][k]
    for i in range(d2):
        for j in range(d2):
            for k in range(d2):
                mult[d1+i][d1+j][d1+k]=A2.mult[i][j][k]
    names=[f"A:{n}" for n in A1.names]+[f"B:{n}" for n in A2.names]
    u1=A1.unit(); u2=A2.unit()
    return Algebra(p,d,mult,names,unit=tuple(list(u1)+list(u2)))

def mult_table(p,d,prods):
    mult=[[[0]*d for _ in range(d)] for _ in range(d)]
    for i,j,k,c in prods:
        mult[i][j][k]=(mult[i][j][k]+c)%p
    return mult

def alg_exterior(p):
    d=4
    mult=[[[0]*d for _ in range(d)] for _ in range(d)]
    mult[0][0][0]=1
    for i in [1,2,3]:
        mult[0][i][i]=1; mult[i][0][i]=1
    mult[1][2][3]=1
    mult[2][1][3]=p-1
    return Algebra(p,d,mult,['1','x','y','xy'])

def alg_dual(p):
    # basis 0=1,1=eps, eps^2=0
    mt=[[[0]*2 for _ in range(2)] for _ in range(2)]
    mt[0][0][0]=1; mt[0][1][1]=1; mt[1][0][1]=1
    return Algebra(p,2,mt,['1','eps'])

def alg_Sxy(p):
    # S = k[x,y]/(x,y)^2, basis 0=1,1=x,2=y
    mt=[[[0]*3 for _ in range(3)] for _ in range(3)]
    mt[0][0][0]=1
    mt[0][1][1]=1; mt[1][0][1]=1
    mt[0][2][2]=1; mt[2][0][2]=1
    return Algebra(p,3,mt,['1','x','y'])

def alg_example23(p):
    prods=[(0,0,0,1),(0,1,1,1),(1,3,1,1),(2,0,2,1),(3,2,2,1),(3,3,3,1)]
    return Algebra(p,4,mult_table(p,4,prods),['e','m','n','f'],unit=(1,0,0,1))

def alg_example38(p):
    d=10
    mult=[[[0]*d for _ in range(d)] for _ in range(d)]
    def embA1(v): return (v[0],v[1],0)
    def embA2(v): return (v[0],0,v[1])
    def mulA(u,v):
        return (u[0]*v[0]%p, (u[0]*v[1]+u[1]*v[0])%p, (u[0]*v[2]+u[2]*v[0])%p)
    def mulA1(u,v):
        return (u[0]*v[0]%p, (u[0]*v[1]+u[1]*v[0])%p)
    def mulA2(u,v):
        return (u[0]*v[0]%p, (u[0]*v[1]+u[1]*v[0])%p)
    A1_basis=[(1,0),(0,1)]
    A_basis=[(1,0,0),(0,1,0),(0,0,1)]
    A2_basis=[(1,0),(0,1)]
    comps=[]
    for i in range(2):
        v=[(0,0),(0,0,0),(0,0,0),(0,0)]; v[0]=A1_basis[i]; comps.append(v)
    for i in range(3):
        v=[(0,0),(0,0,0),(0,0,0),(0,0)]; v[1]=A_basis[i]; comps.append(v)
    for i in range(3):
        v=[(0,0),(0,0,0),(0,0,0),(0,0)]; v[2]=A_basis[i]; comps.append(v)
    for i in range(2):
        v=[(0,0),(0,0,0),(0,0,0),(0,0)]; v[3]=A2_basis[i]; comps.append(v)
    for i in range(d):
        for j in range(d):
            a,b,c,dd=comps[i]; a2,b2,c2,d2=comps[j]
            r0=mulA1(a,a2)
            t1=mulA(embA1(a), b2)
            t2=mulA(b, embA2(d2))
            r1=tuple((t1[k]+t2[k])%p for k in range(3))
            s1=mulA(c, embA1(a2))
            s2=mulA(embA2(dd), c2)
            r2=tuple((s1[k]+s2[k])%p for k in range(3))
            r3=mulA2(dd,d2)
            for k in range(2): mult[i][j][k]=r0[k]%p
            for k in range(3): mult[i][j][2+k]=r1[k]%p
            for k in range(3): mult[i][j][5+k]=r2[k]%p
            for k in range(2): mult[i][j][8+k]=r3[k]%p
    names=['A1_1','A1_X','B_1','B_X','B_Y','C_1','C_X','C_Y','D1_1','D1_Y']
    return Algebra(p,d,mult,names,unit=(1,0,0,0,0,0,0,0,1,0))
