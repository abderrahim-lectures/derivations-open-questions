"""Exact finite-field checks for functional identities on small associative algebras.
All arithmetic is exact modulo a prime p. No randomized or floating-point steps.
"""
from __future__ import annotations
from .modlin import rank_mod, rref_mod

def is_associative(M, p):
    d=len(M)
    for i in range(d):
      for j in range(d):
        for k in range(d):
            lhs=[0]*d; rhs=[0]*d
            for r in range(d):
                c=M[i][j][r]
                if c:
                    for t in range(d): lhs[t]=(lhs[t]+c*M[r][k][t])%p
            for r in range(d):
                c=M[j][k][r]
                if c:
                    for t in range(d): rhs[t]=(rhs[t]+c*M[i][r][t])%p
            if lhs!=rhs: return False,(i,j,k,lhs,rhs)
    return True,None

def commutator_constants(M,p):
    d=len(M)
    C=[[[0]*d for _ in range(d)] for _ in range(d)]
    for i in range(d):
      for j in range(d):
        for k in range(d):
            C[i][j][k]=(M[i][j][k]-M[j][i][k])%p
    return C

def fi_a_data(M,p,c_idx=0):
    """Exact FI(a) check: symmetric B:AxA->A with [B(x,x),x]=0; conclusion
    B(x,x)=lambda x^2 + mu(x)x + sigma(x,x)c, where c_idx is the basis
    vector playing the role of the identity/central constant (c_idx=0 for a
    unital algebra with basis element 0 = 1; for a nonunital algebra with
    centre containing a basis vector c, pass its index). Requires char != 2.
    Returns dict with dim_sol, dim_rep, dim_intersection, holds, nvars, basis."""
    d=len(M)
    pairs=[(i,j) for i in range(d) for j in range(i,d)]
    pidx={pr:id for id,pr in enumerate(pairs)}
    def vid(pr,k): return pidx[pr]*d+k
    nvars=len(pairs)*d
    monoms=[(i,j,k) for i in range(d) for j in range(i,d) for k in range(j,d)]
    rows=[]
    for (i,j,k) in monoms:
      for out in range(d):
        row={}
        for a in range(d):
          for b in range(a,d):
            for c in range(d):
              if tuple(sorted((a,b,c)))!=(i,j,k): continue
              coef = 1 if a==b else 2
              for r in range(d):
                val=M[r][c][out]
                if val:
                  col=vid((a,b),r); row[col]=row.get(col,0)+coef*val
                val=M[c][r][out]
                if val:
                  col=vid((a,b),r); row[col]=row.get(col,0)-coef*val
        row={cc:v%p for cc,v in row.items() if v%p}
        if row: rows.append(row)
    basis=rref_mod(rows,nvars,p); piv=[pc for pc,_ in basis]
    free=[c for c in range(nvars) if c not in piv]
    null=[]
    for f in free:
        vec={f:1}
        for pc,br in basis:
            if pc!=f and br.get(f,0): vec[pc]=(-br[f])%p
        null.append(vec)
    inv2=pow(2,p-2,p)
    cols=[]
    # lambda column: (xy+yx)/2
    vec={}
    for (a,b) in pairs:
      for out in range(d):
        val=(M[a][b][out]+M[b][a][out])*inv2 % p
        if val: vec[vid((a,b),out)]=vec.get(vid((a,b),out),0)+val
    cols.append(vec)
    # mu_r column: (x_r y + y_r x)/2
    for r in range(d):
      vec={}
      for (a,b) in pairs:
        for out in range(d):
          val=0
          if a==r: val+= (1 if b==out else 0)
          if b==r: val+= (1 if a==out else 0)
          val=val*inv2%p
          if val: vec[vid((a,b),out)]=vec.get(vid((a,b),out),0)+val
      cols.append({k:v%p for k,v in vec.items() if v%p})
    # sigma symmetric scalar bilinear -> basis pair gives c_idx
    for (a,b) in pairs:
      vec={vid((a,b),c_idx):1}
      cols.append(vec)
    rrep=rank_mod(cols,nvars,p)
    rcomb=rank_mod(cols+null,nvars,p)
    return dict(dim_sol=len(null),dim_rep=rrep,dim_combined=rcomb,nvars=nvars,
                holds=(rcomb==rrep),null=null,cols=cols)

def fi_b_data(M,p,c_idx=0):
    """Exact FI(b) check: skew B:AxA->A satisfying the cyclic identity; conclusion
    B(x,y)=lam[x,y]+mu(x)y-mu(y)x+nu(x,y)c, where c_idx is the central constant
    (c_idx=0 for basis element 0 = identity of a unital algebra). Returns dict
    with dim_sol, dim_rep, dim_combined, holds, nvars, null, cols."""
    d=len(M)
    pairs=[(i,j) for i in range(d) for j in range(i,d) if i!=j]
    pidx={pr:id for id,pr in enumerate(pairs)}
    def vid(pr,k): return pidx[pr]*d+k
    nvars=len(pairs)*d
    C=commutator_constants(M,p)
    rows=[]
    for x in range(d):
      for y in range(d):
        for z in range(d):
          for out in range(d):
            row={}
            for (i,j,w) in [(x,y,z),(z,x,y),(y,z,x)]:
                if i==j: continue
                if i<j: sign=1; pid=(i,j)
                else: sign=-1; pid=(j,i)
                for k in range(d):
                    val=C[k][w][out]*sign % p
                    if val:
                        col=vid(pid,k); row[col]=row.get(col,0)+val
            row={cc:v%p for cc,v in row.items() if v%p}
            if row: rows.append(row)
    basis=rref_mod(rows,nvars,p); piv=[pc for pc,_ in basis]
    free=[c for c in range(nvars) if c not in piv]
    null=[]
    for f in free:
        vec={f:1}
        for pc,br in basis:
            if pc!=f and br.get(f,0): vec[pc]=(-br[f])%p
        null.append(vec)
    cols=[]
    vec={}
    for (a,b) in pairs:
      for out in range(d):
        val=C[a][b][out]
        if val: vec[vid((a,b),out)]=val%p
    cols.append(vec)
    for r in range(d):
      vec={}
      for (a,b) in pairs:
        if a==r:
            vec[vid((a,b),b)]=(vec.get(vid((a,b),b),0)+1)%p
        if b==r:
            vec[vid((a,b),a)]=(vec.get(vid((a,b),a),0)-1)%p
      cols.append({k:v%p for k,v in vec.items() if v%p})
    for (a,b) in pairs:
      vec={vid((a,b),c_idx):1}
      cols.append(vec)
    rrep=rank_mod(cols,nvars,p)
    rcomb=rank_mod(cols+null,nvars,p)
    return dict(dim_sol=len(null),dim_rep=rrep,dim_combined=rcomb,nvars=nvars,
                holds=(rcomb==rrep),null=null,cols=cols)
