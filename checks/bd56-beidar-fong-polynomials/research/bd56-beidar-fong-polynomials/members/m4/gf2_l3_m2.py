#!/usr/bin/env python3
"""Exact GF(2) exhaustive solver for left 3-freeness of M_2(F_2).

Reduced functional equation for all x,y,z in A=M_2(F_2):
  P(z)[y,x] + S(y)[z,x] + T(x)[z,y]
    + c z y x + b y z x + a x z y = 0,
with P(1)=S(1)=a, T(1)=b, a+b+c=0.
Here [u,v]=uv-vu (minus=plus over F_2).
The unknowns are arbitrary set maps P,S,T:A->A and a,b,c in A.
A nonzero solution gives a nonzero one-sided 3-variable functional identity
  F_1(y,z)x+F_2(x,z)y+F_3(x,y)z=0,
and conversely every identity gives such data.

Exact arithmetic only: bitset Gaussian elimination over GF(2).
"""
from itertools import product

# Matrices are 2x2 tuples (a00,a01,a10,a11) over F_2.
def madd(A,B): return tuple(a^b for a,b in zip(A,B))
def mmul(A,B):
    a00,a01,a10,a11=A; b00,b01,b10,b11=B
    return ((a00&b00)^(a01&b10),
            (a00&b01)^(a01&b11),
            (a10&b00)^(a11&b10),
            (a10&b01)^(a11&b11))
def mcomm(A,B): return madd(mmul(A,B),mmul(B,A))
ZERO=(0,0,0,0); ONE=(1,0,0,1)
ELEMS=[(a,b,c,d) for a in (0,1) for b in (0,1) for c in (0,1) for d in (0,1)]
IDX={e:i for i,e in enumerate(ELEMS)}

def left_basis_products(M):
    """Return [(B_k*M) for k=0..3] where B_k are the four matrix units."""
    out=[]
    for k in range(4):
        B=tuple(1 if j==k else 0 for j in range(4))
        out.append(mmul(B,M))
    return out

def vars_layout():
    n=0
    P=[[None]*4 for _ in ELEMS]
    for zi in range(len(ELEMS)):
        for k in range(4):
            P[zi][k]=n; n+=1
    S=[[None]*4 for _ in ELEMS]
    for yi in range(len(ELEMS)):
        for k in range(4):
            S[yi][k]=n; n+=1
    T=[[None]*4 for _ in ELEMS]
    for xi in range(len(ELEMS)):
        for k in range(4):
            T[xi][k]=n; n+=1
    const={}
    for name in ('a','b','c'):
        const[name]=list(range(n,n+4)); n+=4
    return n,P,S,T,const

def nullspace_one_gf2(rows,n):
    basis={}
    for r in rows:
        x=r
        while x:
            c=x.bit_length()-1
            if c in basis:
                x ^= basis[c]
            else:
                basis[c]=x
                break
    free=[j for j in range(n) if j not in basis]
    if not free:
        return len(basis),[],None
    sol=[0]*n
    f=free[0]
    sol[f]=1
    # basis[c] has top bit c; solve in increasing c
    for c in sorted(basis.keys()):
        row=basis[c] & ((1<<c)-1)
        val=0
        y=row
        while y:
            b=y.bit_length()-1
            if sol[b]: val^=1
            y ^= (1<<b)
        sol[c]=val
    return len(basis),free,sol

def main():
    n,P,S,T,const=vars_layout()
    rows=[]
    one_idx=IDX[ONE]
    def add_eq(terms):
        mask=0
        for vi,coef in terms:
            if coef&1: mask ^= (1<<vi)
        rows.append(mask)
    # boundary constraints
    for k in range(4):
        add_eq([(P[one_idx][k],1),(const['a'][k],1)])
        add_eq([(S[one_idx][k],1),(const['a'][k],1)])
        add_eq([(T[one_idx][k],1),(const['b'][k],1)])
        add_eq([(const['a'][k],1),(const['b'][k],1),(const['c'][k],1)])
    # reduced equation for every x,y,z and each output comp
    checks=0
    for x in ELEMS:
        xi=IDX[x]
        for y in ELEMS:
            yi=IDX[y]
            yxc=mcomm(y,x)
            prodP_left=left_basis_products(yxc)
            for z in ELEMS:
                zi=IDX[z]
                zxc=mcomm(z,x)
                zyc=mcomm(z,y)
                prodS_left=left_basis_products(zxc)
                prodT_left=left_basis_products(zyc)
                # constant products c*(z*y*x), b*(y*z*x), a*(x*z*y)
                prodc=left_basis_products(mmul(mmul(z,y),x))
                prodb=left_basis_products(mmul(mmul(y,z),x))
                proda=left_basis_products(mmul(mmul(x,z),y))
                for outcomp in range(4):
                    terms=[]
                    for k in range(4):
                        if prodP_left[k][outcomp]: terms.append((P[zi][k],1))
                        if prodS_left[k][outcomp]: terms.append((S[yi][k],1))
                        if prodT_left[k][outcomp]: terms.append((T[xi][k],1))
                        if prodc[k][outcomp]: terms.append((const['c'][k],1))
                        if prodb[k][outcomp]: terms.append((const['b'][k],1))
                        if proda[k][outcomp]: terms.append((const['a'][k],1))
                    add_eq(terms)
                checks+=1
    print(f"variables={n}, scalar equations={len(rows)} (tuple checks={checks})")
    rank,free,sol=nullspace_one_gf2(rows,n)
    print(f"rank={rank}, nullity={n-rank}, free_cols_count={len(free)}")
    if sol is None:
        print("UNIQUE_ZERO: M_2(F_2) is left-3-free (m<=2 proved separately)")
        return
    def decode(sol):
        mat=lambda ids: tuple(sol[i] for i in ids)
        Pv=[mat(P[i]) for i in range(len(ELEMS))]
        Sv=[mat(S[i]) for i in range(len(ELEMS))]
        Tv=[mat(T[i]) for i in range(len(ELEMS))]
        aa=mat(const['a']); bb=mat(const['b']); cc=mat(const['c'])
        return Pv,Sv,Tv,aa,bb,cc
    Pv,Sv,Tv,aa,bb,cc=decode(sol)
    print("NONZERO SOLUTION FOUND")
    print("a,b,c=",aa,bb,cc)
    print("nonzero P count",sum(x!=ZERO for x in Pv),
          "S",sum(x!=ZERO for x in Sv),"T",sum(x!=ZERO for x in Tv))
    # verify reduced equation
    ok=True
    for z in ELEMS:
      for y in ELEMS:
       for x in ELEMS:
        L=mmul(Pv[IDX[z]],mcomm(y,x))
        L=madd(L,mmul(Sv[IDX[y]],mcomm(z,x)))
        L=madd(L,mmul(Tv[IDX[x]],mcomm(z,y)))
        L=madd(L,mmul(cc,mmul(mmul(z,y),x)))
        L=madd(L,mmul(bb,mmul(mmul(y,z),x)))
        L=madd(L,mmul(aa,mmul(mmul(x,z),y)))
        if L!=ZERO: ok=False; print("reduced failed",x,y,z,L); break
       if not ok: break
      if not ok: break
    print("reduced verification:",ok)
    # reconstruct F_i using signs=same over F2
    F1={}; F2={}; F3={}
    for y in ELEMS:
        for z in ELEMS:
            Qz=madd(Pv[IDX[z]],mmul(cc,z))
            Ry=madd(Sv[IDX[y]],mmul(bb,y))
            F1[(y,z)]=madd(mmul(Qz,y),mmul(Ry,z))
    for x in ELEMS:
        for z in ELEMS:
            Ux=madd(Tv[IDX[x]],mmul(aa,x))
            F2[(x,z)]=madd(mmul(Pv[IDX[z]],x),mmul(Ux,z))
    for x in ELEMS:
        for y in ELEMS:
            F3[(x,y)]=madd(mmul(Sv[IDX[y]],x),mmul(Tv[IDX[x]],y))
    ok2=True
    for x in ELEMS:
      for y in ELEMS:
       for z in ELEMS:
        lhs=madd(madd(mmul(F1[(y,z)],x),mmul(F2[(x,z)],y)),mmul(F3[(x,y)],z))
        if lhs!=ZERO: ok2=False; break
       if not ok2: break
      if not ok2: break
    print("original identity verification:",ok2)
    print("nonzero F counts:",sum(v!=ZERO for v in F1.values()),
          sum(v!=ZERO for v in F2.values()),sum(v!=ZERO for v in F3.values()))
    if ok and ok2:
        print("COUNTEREXAMPLE_LEFT_3_FREE (found nonzero identity)")

if __name__=="__main__":
    main()
