#!/usr/bin/env python3
"""Deterministic exact checks for d5 commutator functional identities.
Pure integer arithmetic over prime fields; no randomness, no floats.
"""
from itertools import product

# ---------- generic matrices over F_p ----------
def mat_add(A, B, p):
    return tuple((a+b) % p for a,b in zip(A,B))

def mat_sub(A, B, p):
    return tuple((a-b) % p for a,b in zip(A,B))

def mat_scale(c, A, p):
    return tuple((c*a) % p for a in A)

def mat_mul(A, B, n, p):
    C = [0]*(n*n)
    for i in range(n):
        for k in range(n):
            aik = A[i*n+k]
            if aik:
                for j in range(n):
                    C[i*n+j] = (C[i*n+j] + aik*B[k*n+j]) % p
    return tuple(C)

def comm(A, B, n, p):
    return mat_sub(mat_mul(A,B,n,p), mat_mul(B,A,n,p), p)

def identity(n, p):
    I = [0]*(n*n)
    for i in range(n): I[i*n+i] = 1%p
    return tuple(I)

def mat_unit(i,j,n,p):
    E=[0]*(n*n); E[i*n+j]=1%p; return tuple(E)

# ---------- 1. exhaustive census M_2(F_2) ----------
def census_M2F2():
    p=2; n=2
    # Encode 2x2 matrix row-major as bits (a00 bit0, a01 bit1, a10 bit2, a11 bit3)
    def enc(A): return sum(A[k]<<k for k in range(4))
    def dec(x): return tuple((x>>k)&1 for k in range(4))
    def mulbits(a,b): return enc(mat_mul(dec(a),dec(b),2,2))
    def commbits(a,b):
        return mulbits(a,b)^mulbits(b,a)  # char 2 subtraction=addition
    cm=[[commbits(a,b) for b in range(16)] for a in range(16)]
    I=identity(2,2); Ibits=enc(I)
    # basis: I, E12, E21, E11
    basis=[enc(I),enc(mat_unit(0,1,2,2)),enc(mat_unit(1,0,2,2)),enc(mat_unit(0,0,2,2))]
    rhs=[[cm[basis[i]][basis[j]] for j in range(4)] for i in range(4)]
    total_pairs=0; good_f=[]; onto_f_count=0
    for code in range(1<<16):
        f=[(code>>(4*i))&15 for i in range(4)]
        allowed_cols=[]
        ok=True
        for j in range(4):
            allowed=[v for v in range(16) if all(cm[f[i]][v]==rhs[i][j] for i in range(4))]
            if not allowed: ok=False; break
            allowed_cols.append(allowed)
        if not ok: continue
        # verify each f[i] standard: f(E_i)=E_i or E_i+I
        if not all(f[i] in (basis[i], basis[i]^Ibits) for i in range(4)):
            raise AssertionError(("nonstandard f",f,allowed_cols))
        # verify each allowed g-column is standard: g(E_j)=E_j or E_j+I
        for j in range(4):
            if set(allowed_cols[j]) != {basis[j], basis[j]^Ibits}:
                raise AssertionError(("nonstandard g col",j,allowed_cols[j]))
        good_f.append((f,allowed_cols))
        cnt=1
        for a in allowed_cols: cnt*=len(a)
        total_pairs += cnt
        # f is onto iff f(I)=I, i.e. f[0]==I (since kernel, if any, lies in center)
        if f[0]==Ibits: onto_f_count += 1
    assert len(good_f)==16
    assert total_pairs==256
    assert onto_f_count==8
    return len(good_f), total_pairs, onto_f_count

# ---------- 2. M_2(F_3): all claimed standard pairs and non-onto example ----------
def build_linear_map_from_basis(images, n, p):
    # return function on matrices; images list for basis [I,E12,E21,E11]
    # express arbitrary A in that basis over F_p, p prime
    # For n=2 specifically use formulas:
    # A = a00 E11 + a01 E12 + a10 E21 + a11 E22, E22=I-E11
    #   = a11 I + a01 E12 + a10 E21 + (a00-a11)E11
    # works p=3
    if n!=2: raise NotImplementedError
    def f(A):
        a00,a01,a10,a11=A
        coeff=[a11, a01, a10, (a00-a11)%p]  # basis I,E12,E21,E11
        out=[0,0,0,0]
        for c,img in zip(coeff,images):
            for k in range(4): out[k]=(out[k]+c*img[k])%p
        return tuple(out)
    return f

def M2F3_standard_check():
    p=3; n=2
    basis=[identity(2,3), mat_unit(0,1,2,3), mat_unit(1,0,2,3), mat_unit(0,0,2,3)]
    count=0; single_count=0
    for lam in (1,2):
        if (lam*lam)%3 != 1: continue
        invlam=lam  # 1,2 self-inverse mod3
        # additive/F3-linear functionals encoded by 4 values in F3 on basis
        for eta_vals in product(range(3), repeat=4):
            f_imgs=[]
            for i in range(4):
                val=list(mat_scale(invlam,basis[i],3))
                # eta(basis_i) I
                eI=mat_scale(eta_vals[i], identity(2,3), 3)
                f_imgs.append(mat_add(tuple(val),eI,3))
            f=build_linear_map_from_basis(f_imgs,2,3)
            for xi_vals in product(range(3), repeat=4):
                g_imgs=[]
                for j in range(4):
                    val=list(mat_scale(lam,basis[j],3))
                    xI=mat_scale(xi_vals[j], identity(2,3), 3)
                    g_imgs.append(mat_add(tuple(val),xI,3))
                g=build_linear_map_from_basis(g_imgs,2,3)
                # check only 4x4 basis pairs; biadditivity covers all
                for a in basis:
                    fa=f(a)
                    for b in basis:
                        gb=g(b)
                        if comm(fa,gb,2,3)!=comm(a,b,2,3):
                            raise AssertionError(("standard pair failed",lam,eta_vals,xi_vals,a,b))
                count += 1
                # f=g is checked directly on the four basis values
                if f_imgs == g_imgs:
                    single_count += 1
    assert count == 2*3**8 == 13122, count
    assert single_count == 2*3**4 == 162, single_count
    eta2=(-1)%3  # 2
    # functional values on basis: x00 of basis I,E12,E21,E11 is 1,0,0,1
    eta_vals=tuple((eta2*v)%3 for v in (1,0,0,1)) # (2,0,0,2)
    f_imgs=[]
    for i in range(4):
        f_imgs.append(mat_add(basis[i], mat_scale(eta_vals[i],identity(2,3),3),3))
    f=build_linear_map_from_basis(f_imgs,2,3)
    g=lambda A: A  # xi=0, lam=1
    # verify f(I)=0 => nononto
    assert f(identity(2,3)) == (0,0,0,0)
    for a in basis:
        for b in basis:
            assert comm(f(a),g(b),2,3)==comm(a,b,2,3)
    return count, single_count

# ---------- 2b. M_3(F_2): all standard single/pair forms checked ----------
def M3F2_standard_check():
    p=2; n=3
    # Encode 3x3 matrix row-major as 9 bits, bit (3*i+j) is entry (i,j).
    def mul3(a,b):
        c=0
        for i in range(3):
            for j in range(3):
                v=0
                for k in range(3):
                    v ^= ((a>>(3*i+k))&1) & ((b>>(3*k+j))&1)
                if v:
                    c |= 1<<(3*i+j)
        return c
    # In characteristic 2 the commutator is symmetric, so fill half the table.
    commt=[[0]*512 for _ in range(512)]
    for a in range(512):
        for b in range(a,512):
            c=mul3(a,b)^mul3(b,a)
            commt[a][b]=c; commt[b][a]=c
    basis=[1<<(3*i+j) for i in range(3) for j in range(3)]
    Ibits=basis[0]^basis[4]^basis[8]
    assert Ibits == (1|(1<<4)|(1<<8))
    rhs=[[commt[basis[i]][basis[j]] for j in range(9)] for i in range(9)]
    # F_val[code][i] = f_code(basis[i]) = basis[i] + eta(basis[i]) I
    F_val=[]
    onto_single=0
    for code in range(512):
        vals=[]
        for i in range(9):
            vals.append(basis[i] ^ (Ibits if ((code>>i)&1) else 0))
        F_val.append(vals)
        # For q=p=2, f(x)=x+eta(x)I is onto iff eta(I)=0 (equiv eta(I)!=1).
        eta_I=((code>>0)&1)^((code>>4)&1)^((code>>8)&1)
        if eta_I==0:
            onto_single += 1
    # Check every one of the 512 single maps f on all 9x9 basis pairs.
    for eta in range(512):
        fv=F_val[eta]
        for i in range(9):
            row=commt[fv[i]]
            for j in range(9):
                if row[fv[j]] != rhs[i][j]:
                    raise AssertionError(("M3F2 single failed",eta,i,j))
    # Check every ordered pair (f_eta,g_xi), 512^2=262144 pairs, on all
    # 9x9 basis pairs.  This directly certifies the pair count 262144.
    pair_count=0
    for eta in range(512):
        fv=F_val[eta]
        for xi in range(512):
            gv=F_val[xi]
            for i in range(9):
                row=commt[fv[i]]
                for j in range(9):
                    if row[gv[j]] != rhs[i][j]:
                        raise AssertionError(("M3F2 pair failed",eta,xi,i,j))
            pair_count += 1
    assert pair_count == 512*512 == 262144
    assert onto_single == 256
    return 512, pair_count, onto_single

# ---------- 3. M_3(F_3): [D,X]=I and central-commutator example ----------
def M3F3_central_example():
    p=3; n=3
    # X = multiplication by x on F3[x]/(x^3), D = formal derivative
    X=(0,0,0,
       1,0,0,
       0,1,0)
    D=(0,1,0,
       0,0,2,
       0,0,0)
    C=comm(D,X,3,3)
    I=identity(3,3)
    assert C==I, (C,I)
    # additive rank-one-image maps: f(x)=x00 D, g(y)=y00 X
    def f_m(A):
        c=A[0]%3
        return mat_scale(c,D,3)
    def g_m(B):
        c=B[0]%3
        return mat_scale(c,X,3)
    # verify on all 3^? Actually bilinearity and scalar entry; check basis pairs of 9-dim algebra
    basis=[mat_unit(i,j,3,3) for i in range(3) for j in range(3)]
    noncentral_seen=False
    for a in basis:
        for b in basis:
            val=comm(f_m(a),g_m(b),3,3)
            # val must be scalar multiple of I
            assert val in [mat_scale(c,I,3) for c in range(3)]
            if val==I: noncentral_seen=True
    assert noncentral_seen
    return C

# ---------- 4. zero-commutator nonstandard example on M_2(F_2) ----------
def M2F2_zero_example():
    p=2; n=2
    E11=mat_unit(0,0,2,2); E12=mat_unit(0,1,2,2); E21=mat_unit(1,0,2,2)
    # f(A)=a00 E11, g(B)=b00 E11; both images noncentral, commute
    f=lambda A: mat_scale(A[0],E11,2)
    g=lambda B: mat_scale(B[0],E11,2)
    basis=[mat_unit(i,j,2,2) for i in range(2) for j in range(2)]
    for a in basis:
        for b in basis:
            assert comm(f(a),g(b),2,2)==(0,0,0,0)
    assert f(E11)==E11 and E11 not in [identity(2,2)] # noncentral check E11 != 0,I
    # central commutator nonzero example on M2F2
    fc=lambda A: mat_scale(A[2],E12,2) # A_{21}? index2 = row1 col0
    gc=lambda B: mat_scale(B[1],E21,2) # B_{12}: index1
    # [E12,E21]=I; check
    assert comm(E12,E21,2,2)==identity(2,2)
    assert comm(fc(mat_unit(1,0,2,2)), gc(mat_unit(0,1,2,2)),2,2)==identity(2,2)
    return True

# ---------- 5. triangular algebra T_2(F_3): genuinely nonstandard SCP pair ----------
def T2F3_nonstandard_example():
    p=3
    # represent upper triangular [[a,b],[0,c]] as (a,b,c)
    def mul(A,B):
        a,b,c=A; d,e,f=B
        return ((a*d)%p,(a*e+b*f)%p,(c*f)%p)
    def commT(A,B):
        U=mul(A,B); V=mul(B,A)
        return tuple((x-y)%p for x,y in zip(U,V))
    def pi(A): return ((A[0]-A[2])%p, A[1])
    def lift(v): return (v[0]%p, v[1]%p, 0)
    # M=diag(1,2), N=diag(2,1) satisfies M^T J N = J over F_3, J=[[0,1],[-1,0]]
    M=((1,0),(0,2)); N=((2,0),(0,1))
    def mv(M,v):
        return ((M[0][0]*v[0]+M[0][1]*v[1])%p,
                (M[1][0]*v[0]+M[1][1]*v[1])%p)
    f=lambda A: lift(mv(M,pi(A)))
    g=lambda B: lift(mv(N,pi(B)))
    basis=[(1,0,0),(0,0,1),(0,1,0)]  # E11,E22,E12; center I=(1,0,1)
    # Certify that J=F_3 E12 is a nonzero two-sided ideal with J^2=0.
    e12=(0,1,0)
    def in_J(x): return x[0]==0 and x[2]==0
    assert e12 != (0,0,0)
    assert mul(e12,e12) == (0,0,0)
    for a in basis:
        assert in_J(mul(a,e12)) and in_J(mul(e12,a))
    for a in basis:
        for b in basis:
            assert commT(f(a),g(b))==commT(a,b)
    # Full three-basis-image certificate in the order E11,E12,E22.
    target=(f((1,0,0)), f((0,1,0)), f((0,0,1)))
    assert target == ((1,0,0),(0,2,0),(2,0,0))
    # Exclude all 2*3^3=54 standard F_3-linear maps
    # f_std(x)=lambda^{-1}x+mu(x)I on the three basis elements.
    order=[(1,0,0),(0,1,0),(0,0,1)]
    I=(1,0,1)
    def smul(c,A): return tuple((c*x)%p for x in A)
    def add(A,B): return tuple((A[k]+B[k])%p for k in range(3))
    matches=0
    for lam in (1,2):
        invlam=lam  # both nonzero elements of F_3 are self-inverse
        for mu_vals in product(range(p),repeat=3):
            cand=[]
            for j in range(3):
                cand.append(add(smul(invlam,order[j]), smul(mu_vals[j],I)))
            if tuple(cand)==target:
                matches += 1
    assert matches == 0, ("standard map matched nonstandard target",matches)
    return target

if __name__=='__main__':
    print("M2(F2) exhaustive: #f with solution, #pairs, #onto_f =", census_M2F2())
    print("M2(F3) standard-pair count and single-SCP count =", M2F3_standard_check())
    print("M3(F2) standard single/pair/onto-single counts =", M3F2_standard_check())
    print("M3(F3) [D,X] =", M3F3_central_example())
    print("M2(F2) zero and central examples certified =", M2F2_zero_example())
    print("T2(F3) nonstandard SCP witness f(E11),f(E12),f(E22) =", T2F3_nonstandard_example())
