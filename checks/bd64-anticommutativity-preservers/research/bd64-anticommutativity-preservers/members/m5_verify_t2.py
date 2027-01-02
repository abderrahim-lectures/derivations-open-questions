#!/usr/bin/env python3
"""Exact-arithmetic checks for zero-Jordan-product preservers on T_2(F_p).

No floating point, no randomness.  Coordinates (a,b,c) mean
    [[a,c],[0,b]]  in upper-triangular 2x2 matrices.
"""
from collections import Counter

def add(x,y,p): return ((x[0]+y[0])%p,(x[1]+y[1])%p,(x[2]+y[2])%p)
def sub(x,y,p): return ((x[0]-y[0])%p,(x[1]-y[1])%p,(x[2]-y[2])%p)
def mul(x,y,p):  # associative product in T2
    a,c = x[0],x[2]; b=x[1]
    ap,cp= y[0],y[2]; bp=y[1]
    return ((a*ap)%p, (b*bp)%p, (a*cp + c*bp)%p)
def jp(x,y,p):   # Jordan product x o y = xy + yx
    u=mul(x,y,p); v=mul(y,x,p)
    return add(u,v,p)
def iszero(x): return x==(0,0,0)

def all_elts(p):
    return [(a,b,c) for a in range(p) for b in range(p) for c in range(p)]

def rank3cols(A,B,C,p):
    mat=[[A[i],B[i],C[i]] for i in range(3)]
    mat=[[v%p for v in row] for row in mat]
    r=0
    for col in range(3):
        piv=None
        for i in range(r,3):
            if mat[i][col]%p:
                piv=i; break
        if piv is None: continue
        mat[r],mat[piv]=mat[piv],mat[r]
        inv=pow(mat[r][col],-1,p)
        mat[r]=[(v*inv)%p for v in mat[r]]
        for i in range(3):
            if i!=r and mat[i][col]%p:
                f=mat[i][col]
                mat[i]=[(mat[i][j]-f*mat[r][j])%p for j in range(3)]
        r+=1
    return r

def image(coeff, A,B,C,p):
    # coeff=(a,b,c); field prime, so additive image is linear combination
    return tuple((coeff[0]*A[i]+coeff[1]*B[i]+coeff[2]*C[i])%p for i in range(3))

def triple_condition(A,B,C,p):
    # proven necessary and sufficient conditions for prime fields, all p:
    # A o B = 0, C o C = 0, (A-B) o C = 0.
    return (iszero(jp(A,B,p)) and iszero(jp(C,C,p))
            and iszero(jp(sub(A,B,p),C,p)))

_CACHE={}
def prepare(p):
    if p in _CACHE: return _CACHE[p]
    els=all_elts(p); idx={x:i for i,x in enumerate(els)}
    zp=[(i,j) for i,x in enumerate(els) for j,y in enumerate(els) if iszero(jp(x,y,p))]
    _CACHE[p]=(els,zp)
    return _CACHE[p]

def preserve(A,B,C,p):
    els,zp=prepare(p)
    imgs=[tuple((x[0]*A[t]+x[1]*B[t]+x[2]*C[t])%p for t in range(3)) for x in els]
    for i,j in zp:
        if not iszero(jp(imgs[i],imgs[j],p)):
            return False
    return True

def enumerate_maps(p):
    els=prepare(p)[0]
    cnt=0; ranks=Counter(); by_cond=0; cond_ranks=Counter()
    for A in els:
        for B in els:
            for C in els:
                cond=triple_condition(A,B,C,p)
                if cond:
                    by_cond+=1; cond_ranks[rank3cols(A,B,C,p)]+=1
                if p in (2,3):
                    if preserve(A,B,C,p):
                        cnt+=1; ranks[rank3cols(A,B,C,p)]+=1
    return cnt,ranks,by_cond,cond_ranks

def classify_char2_F2():
    """Compare exhaustive preservers over F2 with the exact char-2 criterion:
       alpha(I) is scalar, OR rank(L)<=1 where L(x)=(trace_out(alpha x), off(alpha x)).
    """
    p=2; els=all_elts(p)
    I=(1,1,0)
    exhaustive=set(); criterion=set()
    for A in els:
      for B in els:
        for C in els:
          if preserve(A,B,C,p):
            exhaustive.add((A,B,C))
          # alpha(I)=A+B (char2)
          AI=add(A,B,p)
          scalar = (AI[0]==AI[1] and AI[2]==0)
          if scalar:
            criterion.add((A,B,C)); continue
          # L is determined by its values on E,F,N:
          # output trace y1+y2, output off y3
          cols=[]
          for V in (A,B,C):
              tup=((V[0]+V[1])%2, V[2]%2)
              cols.append(tup)
          # rank of 3x2 matrix over F2 <=1 iff all columns lie in one 1D subspace
          # (or zero). Since F2 has 3 nonzero vectors, check pairwise determinant zero.
          rank_le1=True
          for i in range(3):
            for j in range(i+1,3):
              u,v=cols[i],cols[j]
              if (u[0]*v[1]-v[0]*u[1])%2 != 0:
                rank_le1=False
          if rank_le1: criterion.add((A,B,C))
    return len(exhaustive),len(criterion),exhaustive==criterion

def product_preserve(A,B,C,p):
    """Check alpha(x o y) = alpha(x) o alpha(y) for all x,y.
    This is the product-preserving definition of Jordan homomorphism.
    """
    els=prepare(p)[0]
    imgs={x:image(x,A,B,C,p) for x in els}
    for x in els:
        for y in els:
            if imgs[jp(x,y,p)] != jp(imgs[x],imgs[y],p):
                return False
    return True

def explicit_char2_counterexample():
    p=2
    E,F,N=(1,0,0),(0,1,0),(0,0,1)
    A=add(E,N,p); B=add(F,N,p); C=F  # alpha(E)=E+N, alpha(F)=F+N, alpha(N)=F
    preserves=preserve(A,B,C,p)
    rk=rank3cols(A,B,C,p)
    I=add(E,F,p)
    AI=image(I,A,B,C,p)
    # Test product-preserving Jordan witness: E o N = N.
    lhs=image(jp(E,N,p),A,B,C,p)          # alpha(E o N)=alpha(N)
    rhs=jp(image(E,A,B,C,p),image(N,A,B,C,p),p)  # alpha(E) o alpha(N)
    return dict(images={'E':A,'F':B,'N':C}, preserves_zero_Jordan=preserves,
                rank=rk, alpha_I=AI, alpha_EoN=lhs, alphaE_o_alphaN=rhs,
                product_preserving_holds=(lhs==rhs),
                product_preserve_all_pairs=product_preserve(A,B,C,p))

def degenerate_counterexample():
    # over F3: alpha(aE+bF+cN)=c*N, a rank-one map into K*N.
    p=3
    A=(0,0,0); B=(0,0,0); C=(0,0,1)  # N=(0,0,1)
    return dict(p=p, preserves=preserve(A,B,C,p),
                images={'E':A,'F':B,'N':C}, condition=triple_condition(A,B,C,p))

def product_Jordan_counts_F2():
    """Among all F2 preservers, count those that preserve the Jordan product
    (the product-preserving definition of Jordan homomorphism), and the same
    for the invertible (rank-3) preservers.
    """
    p=2; els=prepare(p)[0]
    total_std=rank3_std=rank3_total=0
    for A in els:
      for B in els:
        for C in els:
          if not preserve(A,B,C,p): continue
          rk=rank3cols(A,B,C,p)
          if rk==3: rank3_total+=1
          if product_preserve(A,B,C,p):
            total_std+=1
            if rk==3: rank3_std+=1
    return dict(all_preservers=224, all_preserve_product=total_std,
                rank3_total=rank3_total,
                rank3_preserve_product=rank3_std,
                rank3_nonstandard=rank3_total-rank3_std)

if __name__=='__main__':
    print("== exhaustive T2(F_p) linear maps (p=2,3) vs 3-relator criterion ==")
    for p in (2,3):
        cnt,ranks,cond,cond_ranks=enumerate_maps(p)
        print(f"p={p}: exhaustive preservers={cnt}, rank distribution={dict(sorted(ranks.items()))}")
        print(f"       three-relator triples={cond}, rank distribution={dict(sorted(cond_ranks.items()))}")
        print(f"       equal counts and ranks? {cnt==cond and ranks==cond_ranks}")
    print("\n== p=2 char-2 criterion vs exhaustive ==")
    print(classify_char2_F2())
    print("\n== F2 preservers that preserve the Jordan product (product definition) ==")
    print(product_Jordan_counts_F2())
    print("\n== explicit char-2 counterexample on T2(F2) ==")
    print(explicit_char2_counterexample())
    print("\n== explicit degenerate char!=2 counterexample on T2(F3) ==")
    print(degenerate_counterexample())
