#!/usr/bin/env python3
"""Exact classification of (Z) maps T: M_2(F_q) -> M_2(F_q) for q=3,5
using the proved reduction (I)-(VI)."""
import itertools, sys
from collections import Counter

def make_m2(q):
    # matrices as tuples (a,b,c,d) = [[a,b],[c,d]]
    els=[(a,b,c,d) for a in range(q) for b in range(q) for c in range(q) for d in range(q)]
    idx={m:i for i,m in enumerate(els)}
    def mul(x,y):
        a,b,c,d=x; e,f,g,h=y
        return ((a*e+b*g)%q,(a*f+b*h)%q,(c*e+d*g)%q,(c*f+d*h)%q)
    def add(x,y): return tuple((x[i]+y[i])%q for i in range(4))
    def scal(s,x): return tuple((s*x[i])%q for i in range(4))
    return els,idx,mul,add,scal

def solve(q):
    els,idx,mul,add,scal=make_m2(q)
    n=len(els)
    zero=(0,0,0,0)
    # precompute tables
    M=[[idx[mul(x,y)] for y in els] for x in els]
    ADD=[[idx[add(x,y)] for y in els] for x in els]
    SC=[[idx[scal(s,x)] for x in els] for s in range(q)]
    jp=[[idx[add(mul(x,y),mul(y,x))] for y in els] for x in els]
    sq=[idx[mul(x,x)] for x in els]
    # square roots map
    roots={}
    for i in range(n):
        roots.setdefault(sq[i],[]).append(i)
    # square-zero elements
    sq0=[i for i in range(n) if sq[i]==idx[zero]]
    # identify I,H,E,F coordinates to recover T
    # I=(1,0,0,1), H=(1,0,0,-1), E=(0,1,0,0), F=(0,0,1,0)
    I=(1,0,0,1); H=(1,0,0,q-1); E=(0,1,0,0); F=(0,0,1,0)
    Ivec=idx[I]; Hvec=idx[H]; Evec=idx[E]; Fvec=idx[F]
    solutions=[] # list (t0,A1,A2,A3) element ids
    def anticomm_zero(a2,a1):
        return (ADD[M[a1][a2]][M[a2][a1]]==idx[zero])
    for a2 in sq0:
        for a3 in sq0:
            # A2^2=A3^2=0 automatic
            # compute candidate A1 satisfying anticomm with a2,a3 and A1^2 = {A2,A3}
            rr=ADD[M[a2][a3]][M[a3][a2]]  # {A2,A3}
            for a1 in range(n):
                if sq[a1]!=rr: continue
                if not anticomm_zero(a2,a1): continue
                if not anticomm_zero(a3,a1): continue
                # condition V holds by sq[a1]==rr
                for t0 in roots.get(sq[a1],[]):
                    solutions.append((t0,a1,a2,a3))
    return els,idx,mul,add,scal,solutions,Ivec,Hvec,Evec,Fvec

def matrix_from_T(q,els,idx,scal,sol,Iv,Hv,Ev,Fv):
    pass

if __name__=='__main__':
    for q in [3,5]:
        els,idx,mul,add,scal,sols,Iv,Hv,Ev,Fv=solve(q)
        print(f"q={q}: #solutions (t0,A1,A2,A3) = {len(sols)}")
        zero=idx[(0,0,0,0)]
        central=[i for i,x in enumerate(els) if x[1]==0 and x[2]==0 and x[0]==x[3]]
        # rank function
        def rank(ids):
            M=[list(els[i]) for i in ids]; nr=len(M); nc=4; rk=0
            for c in range(nc):
                piv=None
                for i in range(rk,nr):
                    if M[i][c]%q: piv=i; break
                if piv is None: continue
                M[rk],M[piv]=M[piv],M[rk]
                inv=pow(M[rk][c]%q,-1,q)
                M[rk]=[(x*inv)%q for x in M[rk]]
                for i in range(nr):
                    if i!=rk and M[i][c]%q:
                        f=M[i][c]%q
                        M[i]=[(M[i][j]-f*M[rk][j])%q for j in range(nc)]
                rk+=1
            return rk
        surj=[s for s in sols if rank([s[0],s[1],s[2],s[3]])==4]
        print("  surjective solutions:",len(surj))
        if surj:
            print("  c central among surj:",sum(1 for s in surj if s[0] in central))
            print("  c invertible among surj:",sum(1 for s in surj if __import__('math').gcd(1,1)==1 and (lambda x: (x[0]*x[3]-x[1]*x[2])%q!=0)(els[s[0]])))
            print("  c values on surj:",Counter(els[s[0]] for s in surj).most_common(12))
            print("  first surj:", [(els[t],els[a1],els[a2],els[a3]) for t,a1,a2,a3 in surj[:6]])
        # count by degeneracy
        print("  c=0:",sum(1 for s in sols if s[0]==zero), " A1=A2=A3=0:",sum(1 for s in sols if s[1]==zero and s[2]==zero and s[3]==zero))
