"""General exact test of Bresar Theorem 4.2(ii) on M_k(F_p) for any prime p and n.

Works with unique reduced polynomial functions on F_p^{k^2}: exponents 0..p-1,
x^e reduces to x^{1+(e-1 mod p-1)} for e>=1 (and x^0=1).

Ambient space W_n: traces of n-additive maps M_k(F_p)->M_k(F_p), whose function
space is spanned by reduced monomials alpha != 0 with |alpha|<=n and
|alpha| == n (mod p-1). (For p>n this is the homogeneous degree-n space.)
"""
import sys, itertools, json, time
sys.path.insert(0,'research/p2')
from finite_lie_utils import rank
from sparse_gf import sparse_rank

def compositions_le(total,d):
    """all tuples length d nonneg sum <= total"""
    if d==1:
        for i in range(total+1): yield (i,)
        return
    for i in range(total+1):
        for rest in compositions_le(total-i,d-1):
            yield (i,)+rest

def reduce_exp(e,p):
    if p==2:
        return tuple(1 if x>0 else 0 for x in e)
    out=[]
    for x in e:
        if x==0: out.append(0)
        else: out.append(1+((x-1)%(p-1)))
    return tuple(out)

def monomial_set(n,d,p):
    """Reduced monomials that can appear as trace of an n-additive map."""
    res=[]
    for alpha in compositions_le(min(n, d*(p-1)), d):
        if all(x==0 for x in alpha): continue
        if all(x<=p-1 for x in alpha) and sum(alpha)<=n and ((sum(alpha)-n)%(p-1)==0):
            res.append(alpha)
    # compositions already each<=p-1 ensured; for p large n<... generate many but fine
    return res

# More efficient generate directly bounded exponents
def monomial_set_fast(n,d,p):
    maxe=min(p-1,n)
    res=[]
    def rec(i,rem,cur):
        if i==d:
            s=sum(cur)
            if s>0 and s<=n and (s-n)%(p-1)==0:
                res.append(tuple(cur))
            return
        for e in range(0, min(maxe,rem)+1):
            cur.append(e); rec(i+1,rem-e,cur); cur.pop()
    rec(0,n,[])
    return res

def poly_mul_reduced(P,Q,p,d):
    R={}
    for ea,ca in P.items():
        for eb,cb in Q.items():
            e=reduce_exp(tuple(a+b for a,b in zip(ea,eb)),p)
            R[e]=(R.get(e,0)+ca*cb)%p
    return {e:c for e,c in R.items() if c%p}

def poly_add(P,Q,p):
    R=dict(P)
    for e,c in Q.items(): R[e]=(R.get(e,0)+c)%p
    return {e:c for e,c in R.items() if c%p}

def mat_powers_reduced(k,p,n):
    d=k*k; zero=(0,)*d
    powers=[]
    P0=[[{} for _ in range(k)] for _ in range(k)]
    for i in range(k): P0[i][i]={zero:1}
    powers.append(P0)
    if n>=1:
        P1=[[{} for _ in range(k)] for _ in range(k)]
        for i in range(k):
            for j in range(k):
                e=[0]*d; e[i*k+j]=1; P1[i][j]={tuple(e):1}
        powers.append(P1)
    for m in range(2,n+1):
        prev=powers[-1]; Pm=[[{} for _ in range(k)] for _ in range(k)]
        for i in range(k):
            for j in range(k):
                acc={}
                for t in range(k):
                    acc=poly_add(acc,poly_mul_reduced(prev[i][t],powers[1][t][j],p,d),p)
                Pm[i][j]=acc
        powers.append(Pm)
    return powers

def build_constraints_reduced(k,p,n):
    d=k*k
    A=monomial_set_fast(n,d,p)
    Aidx={a:i for i,a in enumerate(A)}
    numvars=len(A)*d
    rows={}  # (monomial beta reduced, output entry r*k+s) -> dict var->coeff
    # precompute reduction of alpha + e_var for each alpha, variable entry index
    for ai,alpha in enumerate(A):
        for i in range(k):
            for j in range(k):
                var=ai*d+(i*k+j)
                # tX: output (i,s), monomial alpha + e_{j,s}
                for s in range(k):
                    beta=list(alpha); beta[j*k+s]+=1; beta=reduce_exp(tuple(beta),p)
                    key=(beta,i*k+s)
                    row=rows.setdefault(key,{})
                    row[var]=(row.get(var,0)+1)%p
                # Xt: output (r,j), minus monomial e_{r,i}+alpha
                for r in range(k):
                    beta=list(alpha); beta[r*k+i]+=1; beta=reduce_exp(tuple(beta),p)
                    key=(beta,r*k+j)
                    row=rows.setdefault(key,{})
                    row[var]=(row.get(var,0)-1)%p
    # B monomial set for indexing? We only need rows as list dicts; but variables indexed; rows dict values sparse
    rowlist=[]
    for row in rows.values():
        rr={v:c%p for v,c in row.items() if c%p}
        if rr: rowlist.append(rr)
    return rowlist, numvars, A, Aidx

def build_decomposition_basis_reduced(k,p,n):
    d=k*k
    A=monomial_set_fast(n,d,p); Aidx={a:i for i,a in enumerate(A)}
    powers=mat_powers_reduced(k,p,n)
    def term_vector(lam_poly, matpoly):
        vec=[0]*(len(A)*d)
        for r in range(k):
            for s in range(k):
                prod=poly_mul_reduced(lam_poly,matpoly[r][s],p,d)
                for alpha,c in prod.items():
                    if alpha not in Aidx:
                        raise Exception(f'product monomial {alpha} not in W_{n}')
                    ai=Aidx[alpha]
                    vec[ai*d+(r*k+s)]=(vec[ai*d+(r*k+s)]+c)%p
        return vec
    basis=[]
    # i=0: lambda_0 constant
    basis.append(term_vector({(0,)*d:1}, powers[n]))
    # i=1..n: lambda_i in scalar trace space W_i
    for i in range(1,n+1):
        scalar_mons=monomial_set_fast(i,d,p)
        for mon in scalar_mons:
            basis.append(term_vector({mon:1}, powers[n-i]))
    # dedupe
    seen=set(); out=[]
    for v in basis:
        tv=tuple(v)
        if any(tv) and tv not in seen:
            seen.add(tv); out.append(v)
    return out

def test(k,p,n,verbose=True):
    rows,numvars,A,Aidx=build_constraints_reduced(k,p,n)
    rk_con=sparse_rank(rows,numvars,p)
    dimC=numvars-rk_con
    dec=build_decomposition_basis_reduced(k,p,n)
    dimS=rank(dec,p)
    # verify S subset C: apply each constraint row dot each dec vector =0
    sub=True
    # Transpose constraints? Use sparse rows: check for each dec vector sum row[v]*vec[v]==0 mod p
    # dec count up to ~220; rows up to ~5000; 1M ops fine
    for v in dec:
        for row in rows:
            s=0
            for col,c in row.items():
                s=(s+c*v[col])%p
            if s!=0:
                sub=False; break
        if not sub: break
    # also check dimension sum: if sub then C=S iff dimC==dimS
    res=dict(k=k,p=p,n=n,num_monomials=len(A),ambient_dim=numvars,num_constraints=len(rows),
             dim_commuting=dimC,dim_decomposition=dimS,S_subset_C=sub,
             all_commuting_decompose=(sub and dimC==dimS),
             counterexample_exists=(not (sub and dimC==dimS)))
    if verbose:
        print(json.dumps(res))
    return res, rows, numvars, A, dec

if __name__=='__main__':
    tests=[(2,2,2),(2,2,3),(2,3,2),(2,3,3),(2,5,2),(2,5,3),
           (3,2,2),(3,2,3),(3,3,2),(3,3,3),(3,5,2),(3,5,3)]
    for k,p,n in tests:
        t0=time.time(); r,_,_,_,_=test(k,p,n); #print('time',time.time()-t0)
