from collections import defaultdict
import itertools, math

def add_weight(d, w, c):
    if c: d[w]=d.get(w,0)+c

def convolve(A,B):
    C=defaultdict(int)
    for wa,ca in A.items():
        for wb,cb in B.items():
            w=tuple(wa[i]+wb[i] for i in range(len(wa)))
            C[w]+=ca*cb
    return {w:c for w,c in C.items() if c}

def sign_perm(perm):
    inv=0
    n=len(perm)
    for i in range(n):
        for j in range(i+1,n):
            if perm[i]>perm[j]: inv+=1
    return -1 if inv%2 else 1

def weyl_denominator(m):
    # rho_int = (m-1, m-3, ..., 1-m), sum 0; D = sum_w sgn(w) e^{w rho_int}
    rho=tuple(m-1-2*i for i in range(m))
    D=defaultdict(int)
    for perm in itertools.permutations(range(m)):
        s=sign_perm(perm)
        w=tuple(rho[perm[i]] for i in range(m))
        D[w]+=s
    return {w:c for w,c in D.items() if c}

def chi_Q_doubled(m):
    # Q=M_m as sl_m module: weights e_i-e_j for all i,j (i=j gives m copies of weight 0). Doubled weights.
    chi=defaultdict(int)
    for i in range(m):
        for j in range(m):
            if i==j:
                chi[tuple([0]*m)]+=1
            else:
                w=[0]*m; w[i]=2; w[j]=-2
                chi[tuple(w)]+=1
    return {w:c for w,c in chi.items() if c}

def hom_dim(m,n):
    # dim Hom_sl(Q^{⊗n},Q) = dim invariants in Q^{⊗(n+1)} = multiplicity of trivial in chi_Q^{n+1}
    chi=chi_Q_doubled(m)
    total={tuple([0]*m):1}
    for _ in range(n+1):
        total=convolve(total,chi)
    D=weyl_denominator(m)
    prod=convolve(total,D)
    target=tuple(m-1-2*i for i in range(m))
    return prod.get(target,0)

if __name__=='__main__':
    for m in [2,3,4,5,6]:
        for n in [1,2,3]:
            print(f"m={m} n={n}: Hom_GL(Q^n,Q) dim = {hom_dim(m,n)}", flush=True)
