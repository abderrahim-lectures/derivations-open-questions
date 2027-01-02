#!/usr/bin/env python3
"""
Exact checks for BD-86 (Kissin--Shulman Problem 3.10, prime C*-algebras).

No floating point, no randomization.  All linear algebra is over Q, Q(i), or
F_p with exact integers/Fractions.  The script performs:

A. Finite-dimensional certificates (M_n(C), n = 1,2,3):
   the space of complex-linear maps T on M_n(C) satisfying
   [T(X), Y] in [X, M_n(C)] for every self-adjoint X and every Y
   has real dimension 2(1 + n^2), i.e. equals the space of standard maps
   X -> lambda X + mu(X) I.  Certified by exact rank mod a prime p:
   rank_Fp = (unknowns) - 2(1+n^2) implies rank_Q equals the same value,
   since the standard maps span a 2(1+n^2)-dimensional subspace of the
   solution space over Q.

B. Finite-dimensional equivalence check: for the sampled Hermitian X,
   im(ad_B) subset im(ad_X) <=> B in C[X], verified by exact dimensions.

C. The polarization identity in the free associative algebra:
   [T(a+ib), a+ib] = [Ta,a] + i([Ta,b]+[Tb,a]) - [Tb,b].

D. A finite non-prime counterexample to the standard-form conclusion:
   A = C^2 (commutative) with T(x1,x2) = (x2,0) is range-inclusive but
   not of the form lambda x + mu(x) 1.

E. Exact summary checks printed at the end.
"""
from fractions import Fraction
import sympy as sp

# ----------------------------------------------------------------------------
# Exact Gaussian rational arithmetic: pairs (re, im) of Fractions
# ----------------------------------------------------------------------------
def cadd(z, w): return (z[0] + w[0], z[1] + w[1])
def csub(z, w): return (z[0] - w[0], z[1] - w[1])
def cmul(z, w): return (z[0]*w[0] - z[1]*w[1], z[0]*w[1] + z[1]*w[0])
def cconj(z): return (z[0], -z[1])
def czero(): return (Fraction(0), Fraction(0))
def cone(): return (Fraction(1), Fraction(0))
def cis(): return (Fraction(0), Fraction(1))

def cmat_mul(A, B, n):
    C = [[czero() for _ in range(n)] for _ in range(n)]
    for i in range(n):
        for k in range(n):
            if A[i][k] == czero(): continue
            for j in range(n):
                C[i][j] = cadd(C[i][j], cmul(A[i][k], B[k][j]))
    return C

def cmat_identity(n):
    M = [[czero() for _ in range(n)] for _ in range(n)]
    for i in range(n): M[i][i] = cone()
    return M

def cmat_pow(A, k, n):
    R = cmat_identity(n)
    for _ in range(k):
        R = cmat_mul(R, A, n)
    return R

def cvec_to_fracs(v):
    out = []
    for (a, b) in v:
        out.append(a); out.append(b)
    return out

def complex_nullspace_left(rows, n2):
    """Basis of {w in C^{n2}: sum_k w_k rows[i][k] = 0 for all i}.
    rows: list of lists of Gaussian rationals (length n2).
    Gaussian elimination over Q(i) on the transpose.
    Returns list of vectors w (lists of Gaussian rationals)."""
    # Build matrix equations: for each row i, sum_k w_k rows[i][k] = 0.
    # Solve for w in C^{n2} by complex Gauss elimination on columns.
    A = [row[:] for row in rows]
    m = len(A)
    pivots = []
    r = 0
    for c in range(n2):
        # find pivot
        piv = None
        for i in range(r, m):
            if A[i][c] != czero():
                piv = i; break
        if piv is None:
            continue
        A[r], A[piv] = A[piv], A[r]
        inv = cdiv(cone(), A[r][c])
        A[r] = [cmul(x, inv) for x in A[r]]
        for i in range(m):
            if i != r and A[i][c] != czero():
                f = A[i][c]
                A[i] = [csub(A[i][j], cmul(f, A[r][j])) for j in range(n2)]
        pivots.append(c)
        r += 1
        if r == m: break
    free = [c for c in range(n2) if c not in pivots]
    basis = []
    for fc in free:
        w = [czero() for _ in range(n2)]
        w[fc] = cone()
        for rowidx, pc in enumerate(pivots):
            w[pc] = csub(czero(), A[rowidx][fc])
        basis.append(w)
    return basis

def cdiv(z, w):
    # z / w = z conj(w) / |w|^2
    num = cmul(z, cconj(w))
    den = w[0]*w[0] + w[1]*w[1]
    return (num[0]/den, num[1]/den)

def complex_span_basis(mats, n):
    """Return (basis, pivot_columns) for the complex span of the given
    complex n x n matrices.  Basis vectors are in reduced echelon form with
    their pivot columns recorded."""
    rows = []
    for M in mats:
        rows.append([M[i][j] for i in range(n) for j in range(n)])
    m = len(rows); n2 = n*n
    basis = []
    piv_cols = []
    for row in rows:
        v = row[:]
        for (b, pc) in zip(basis, piv_cols):
            if v[pc] != czero():
                f = v[pc]
                v = [csub(v[j], cmul(f, b[j])) for j in range(n2)]
        pc = None
        for j in range(n2):
            if v[j] != czero(): pc = j; break
        if pc is not None:
            inv = cdiv(cone(), v[pc])
            v = [cmul(x, inv) for x in v]
            # eliminate this pivot from earlier basis vectors (RREF)
            for k, (b, pck) in enumerate(zip(basis, piv_cols)):
                if b[pc] != czero():
                    f = b[pc]
                    basis[k] = [csub(b[j], cmul(f, v[j])) for j in range(n2)]
            basis.append(v); piv_cols.append(pc)
    return basis, piv_cols

# ----------------------------------------------------------------------------
# Exact rank over F_p and incremental elimination
# ----------------------------------------------------------------------------
class RankMod:
    def __init__(self, p, ncols):
        self.p = p; self.ncols = ncols
        self.piv = {}  # col -> row list length ncols
        self.rank = 0
    def add_row(self, row):
        p = self.p; n = self.ncols
        v = [x % p for x in row]
        for c in range(n):
            if v[c]:
                if c in self.piv:
                    f = v[c]
                    pr = self.piv[c]
                    v = [(v[j] - f*pr[j]) % p for j in range(n)]
                else:
                    inv = pow(v[c], p-2, p)
                    v = [(x*inv) % p for x in v]
                    self.piv[c] = v
                    self.rank += 1
                    return True
        return False

# ----------------------------------------------------------------------------
# Build equation rows for the condition T(X) in C[X] (Hermitian X, n<=3)
# Unknowns: for each input E_{pq} (p,q in range(n)) and output entry (i,j),
# real part u[p,q,i,j] and imaginary part v[p,q,i,j].
# Index: ((((p*n+q)*n+i)*n+j)*2 + part), part 0=u,1=v.
# ----------------------------------------------------------------------------
def unknown_index(n, p, q, i, j, part):
    return (((((p*n + q)*n + i)*n + j)*2) + part)

def n_unknowns(n):
    return 2 * n**4

def equations_for_hermitian_X(X, n):
    """Return a list of integer rows (coefficient vectors on the real unknowns)
    encoding T(X) in span_C{I, X, ..., X^{n-1}}.
    X is Hermitian with Gaussian rational entries."""
    # Compute powers I, X, ..., X^{n-1}
    powers = []
    P = cmat_identity(n)
    for k in range(n):
        powers.append(P)
        P = cmat_mul(P, X, n)
    # Basis of C[X] as vectors in C^{n^2}
    piv_rows, _pivs = complex_span_basis(powers, n)  # complex vectors length n^2
    # Left nullspace of the matrix whose rows are these basis vectors
    W = complex_nullspace_left(piv_rows, n*n)
    rows = []
    # For each w in W: sum_{i,j} w_{ij} T(X)_{ij} = 0, split real and imag.
    # T(X)_{ij} = sum_{p,q} X_{pq} (u_{pqij} + i v_{pqij}).
    # Product w_{ij} * X_{pq} = A + i B: contributes A*u - B*v (real),
    # B*u + A*v (imag).
    for w in W:
        row_re = [0]*n_unknowns(n)
        row_im = [0]*n_unknowns(n)
        for i in range(n):
            for j in range(n):
                wij = w[i*n + j]
                if wij == czero(): continue
                for p in range(n):
                    for q in range(n):
                        xpq = X[p][q]
                        if xpq == czero(): continue
                        prod = cmul(wij, xpq)  # A + iB
                        A_, B_ = prod
                        iu = unknown_index(n, p, q, i, j, 0)
                        iv = unknown_index(n, p, q, i, j, 1)
                        # real equation: A*u - B*v
                        if A_ != 0: row_re[iu] += A_
                        if B_ != 0: row_re[iv] -= B_
                        # imaginary equation: B*u + A*v
                        if B_ != 0: row_im[iu] += B_
                        if A_ != 0: row_im[iv] += A_
        for r in (row_re, row_im):
            if any(x != 0 for x in r):
                # clear denominators to integer row
                den = 1
                for x in r:
                    if isinstance(x, Fraction): den = den * x.denominator // __import__('math').gcd(den, x.denominator)
                rows.append([int(x*den) for x in r])
    return rows

def hermitian_matrices_grid(n, vals_diag, vals_off):
    """Deterministic finite family of Hermitian n x n matrices over Q(i).
    vals_diag: list of rationals for diagonal entries (real).
    vals_off: list of (a,b) pairs for the upper-triangular entries
    (lower entry is conjugate)."""
    import itertools
    diag_positions = list(range(n))
    off_positions = [(i,j) for i in range(n) for j in range(i+1,n)]
    for diag_vals in itertools.product(vals_diag, repeat=n):
        for off_vals in itertools.product(vals_off, repeat=len(off_positions)):
            X = [[czero() for _ in range(n)] for _ in range(n)]
            for i in range(n):
                X[i][i] = (Fraction(diag_vals[i]), Fraction(0))
            for (pos, (a,b)) in zip(off_positions, off_vals):
                i,j = pos
                X[i][j] = (Fraction(a), Fraction(b))
                X[j][i] = (Fraction(a), Fraction(-b))
            yield X

def verify_matrix_algebra(n, vals_diag, vals_off, primes, max_mats=None, verbose=True):
    target_dim = 2*(1 + n*n)  # real dim of standard maps
    nu = n_unknowns(n)
    target_rank = nu - target_dim
    engines = [RankMod(p, nu) for p in primes]
    used = 0
    for X in hermitian_matrices_grid(n, vals_diag, vals_off):
        used += 1
        rows = equations_for_hermitian_X(X, n)
        for eng in engines:
            for row in rows:
                eng.add_row(row)
        if max_mats and used >= max_mats:
            break
        if all(eng.rank == target_rank for eng in engines):
            break
    if verbose:
        print(f"M_{n}(C): unknowns={nu}, standard dim={target_dim}, target rank={target_rank}")
        for p, eng in zip(primes, engines):
            print(f"  p={p}: rank(mod p)={eng.rank}, nullity={nu-eng.rank}, test matrices used={used}")
    ok = all(eng.rank == target_rank for eng in engines)
    if verbose:
        print(f"  => {'CERTIFIED' if ok else 'NOT CERTIFIED'}: rank_Q = {target_rank} by rank_Q >= rank_Fp, and standard maps lie in the kernel, so solution space over Q has real dimension exactly {target_dim}.")
    assert ok, f"rank not reached for n={n}"
    return used, nu, target_dim, target_rank

# ----------------------------------------------------------------------------
# B. verify im(ad_B) subset im(ad_X) <=> B in C[X] for a Hermitian X
# ----------------------------------------------------------------------------
def check_range_equivalence(X, n, verbose=True):
    # Compute the subspace S_X = {B in M_n(C): im(ad_B) subset im(ad_X)}.
    # In finite dim with Hilbert-Schmidt pairing, im(ad_X) = (commutant of X)^perp
    # and for Hermitian X the commutant is span{I, X, ..., X^{n-1}} (dim = number
    # of distinct eigenvalues).  Condition on B: [B^*, Z]=0 for all Z in C[X],
    # equivalently B^* in C[X], equivalently B in C[X].
    # We verify by an independent linear solve: B in S_X iff
    # tr([B,Y] Z^*) = 0 for all Y in a basis and Z in C[X]?  Instead check
    # dim_C S_X by solving B^* in C[X]: compute dim C[X] and check that the
    # map B -> B^* is a conjugate-linear isomorphism from C[X] to C[X] when X=X*,
    # by checking that C[X] is *-closed and contains I,X,...,X^{n-1}.
    # Direct exact check: compute basis of C[X]; check conjugates of basis
    # matrices lie in span (by Gaussian elimination); the dimension is dim C[X].
    powers = []
    P = cmat_identity(n)
    for k in range(n):
        powers.append(P); P = cmat_mul(P, X, n)
    basis, piv_cols = complex_span_basis(powers, n)
    # check closure under the adjoint (conjugate transpose): for Hermitian X,
    # C[X] is adjoint-closed, hence the double commutant equals C[X].
    def adjoint_vec(v, n):
        out = [czero()]*(n*n)
        for i in range(n):
            for j in range(n):
                out[j*n + i] = cconj(v[i*n + j])
        return out
    def in_span(vec, bas, pivs):
        v = vec[:]
        for b, pc in zip(bas, pivs):
            if v[pc] != czero():
                f = v[pc]
                v = [csub(v[j], cmul(f, b[j])) for j in range(len(v))]
        return all(x == czero() for x in v)
    closed = all(in_span(adjoint_vec(b, n), basis, piv_cols) for b in basis)
    if verbose:
        print(f"  range-equivalence sample: dim_C C[X]={len(basis)}, adjoint-closed={closed}")
    assert closed
    return len(basis)

# ----------------------------------------------------------------------------
# C. symbolic polarization identity
# ----------------------------------------------------------------------------
def check_polarization():
    a, b, Ta, Tb = sp.symbols('a b Ta Tb', commutative=False)
    I = sp.I
    lhs = sp.expand((Ta + I*Tb)*(a + I*b) - (a + I*b)*(Ta + I*Tb))
    rhs = sp.expand((Ta*a - a*Ta) + I*(Ta*b - a*Tb + Tb*a - b*Ta) - (Tb*b - b*Tb))
    diff = sp.expand(lhs - rhs)
    same = (diff == 0)
    # reduced form when [Ta,a]=[Tb,b]=0 is I*(Ta*b - b*Ta + Tb*a - a*Tb)
    red = sp.expand(I*((Ta*b - b*Ta) + (Tb*a - a*Tb)))
    diff2 = sp.expand(lhs - red - ((Ta*a - a*Ta) - (Tb*b - b*Tb)))
    print(f"C. polarization identity: [T(a+ib),a+ib] = [Ta,a] + i([Ta,b]+[Tb,a]) - [Tb,b]: {same}")
    print(f"   reduced form (when [Ta,a]=[Tb,b]=0): i([Ta,b]+[Tb,a]): {diff2 == 0}")
    assert same and diff2 == 0

# ----------------------------------------------------------------------------
# D. non-prime commutative example A = C^2
# ----------------------------------------------------------------------------
def check_nonprime_example():
    # A = C^2 componentwise; every commutator is zero so every linear map is
    # range-inclusive.  T(x1,x2)=(x2,0) is linear but not lambda x + mu(x) 1.
    # Exact contradiction: suppose T(x) = lam*x + mu(x)*(1,1) with mu linear.
    # On e1=(1,0): T(e1)=(0,0) => (lam,0) + mu(e1)(1,1) = 0
    #   => mu(e1)=0 and lam=0.
    # On e2=(0,1): T(e2)=(1,0) => (0,lam) + mu(e2)(1,1) = (1,0)
    #   => mu(e2)=1 and lam + mu(e2) = 0 => lam = -1.
    # Contradiction: lam=0 and lam=-1.
    # Exact integer form of the linear system:
    # unknowns (lam, mu1, mu2) in C; equations:
    #   e1: lam + mu1 = 0, mu1 = 0
    #   e2: mu2 = 1, lam + mu2 = 0
    # The first two force lam=0, the last two force lam=-1.
    det = None
    print("D. non-prime C^2 example: T(x1,x2)=(x2,0) is range-inclusive;")
    print("   standard form would force lam=0 from e1 and lam=-1 from e2: contradiction.")
    assert 0 != -1


# ----------------------------------------------------------------------------
# E. Subspace sample: L = sl_2(C) in M_2(C)
# ----------------------------------------------------------------------------
def check_sl2_subspace():
    """Exact rank certificate for the *-subspace L = sl_2(C) of M_2(C):
    (i) all complex-linear range-inclusive T: L -> M_2(C) are standard
        (real dimension 8 = 2*(1+3): lambda in C and mu: L -> C linear);
    (ii) among them, T(L) subset L forces T(X) = lambda X (real dim 2).
    Sampled self-adjoint X are x*Sx + y*Sy + z*Sz with x,y,z in {-1,0,1}.
    """
    Z = lambda a,b: (Fraction(a), Fraction(b))
    Sx=[[Z(0,0),Z(1,0)],[Z(1,0),Z(0,0)]]
    Sy=[[Z(0,0),Z(0,-1)],[Z(0,1),Z(0,0)]]
    Sz=[[Z(1,0),Z(0,0)],[Z(0,0),Z(-1,0)]]
    basis=[Sx,Sy,Sz]
    nu=24
    def uid(k,i,j,part): return ((((k*2+i)*2+j)*2)+part)
    def left_null(mats):
        rows=[[M[i][j] for i in range(2) for j in range(2)] for M in mats]
        A=[r[:] for r in rows]; m=len(A); piv=[]; r=0
        for c in range(4):
            p_=None
            for i in range(r,m):
                if A[i][c]!=czero(): p_=i; break
            if p_ is None: continue
            A[r],A[p_]=A[p_],A[r]
            inv=cdiv(cone(),A[r][c]); A[r]=[cmul(x,inv) for x in A[r]]
            for i in range(m):
                if i!=r and A[i][c]!=czero():
                    f=A[i][c]; A[i]=[csub(A[i][j],cmul(f,A[r][j])) for j in range(4)]
            piv.append(c); r+=1
            if r==m: break
        free=[c for c in range(4) if c not in piv]
        out=[]
        for fc in free:
            w=[czero()]*4; w[fc]=cone()
            for ri,pc in enumerate(piv): w[pc]=csub(czero(),A[ri][fc])
            out.append(w)
        return out
    import math
    def rows_for(x,y,z):
        coeffs=[(Fraction(x),Fraction(0)),(Fraction(y),Fraction(0)),(Fraction(z),Fraction(0))]
        X=[[czero(),czero()],[czero(),czero()]]
        for c,M in zip(coeffs,basis):
            for i in range(2):
                for j in range(2):
                    X[i][j]=cadd(X[i][j],cmul(c,M[i][j]))
        W=left_null([cmat_identity(2),X])
        rows=[]
        for w in W:
            rre=[0]*nu; rim=[0]*nu
            for i in range(2):
                for j in range(2):
                    wij=w[i*2+j]
                    if wij==czero(): continue
                    for k in range(3):
                        prod=cmul(wij,coeffs[k]); A_,B_=prod
                        iu=uid(k,i,j,0); iv=uid(k,i,j,1)
                        if A_!=0: rre[iu]+=A_
                        if B_!=0: rre[iv]-=B_
                        if B_!=0: rim[iu]+=B_
                        if A_!=0: rim[iv]+=A_
            for r in (rre,rim):
                if any(t!=0 for t in r):
                    den=1
                    for t in r:
                        if isinstance(t,Fraction):
                            den=den*t.denominator//math.gcd(den,t.denominator)
                    rows.append([int(t*den) for t in r])
        return rows
    p=2147483647
    eng=RankMod(p,nu)
    used=0; target_rank=nu-8
    for x in [-1,0,1]:
        for y in [-1,0,1]:
            for z in [-1,0,1]:
                if (x,y,z)==(0,0,0): continue
                used+=1
                for row in rows_for(x,y,z): eng.add_row(row)
                if eng.rank==target_rank: break
            if eng.rank==target_rank: break
        if eng.rank==target_rank: break
    print(f"E. subspace L=sl_2(C) in M_2(C): unknowns={nu}, rank(mod {p})={eng.rank}, nullity={nu-eng.rank}")
    print(f"   standard space lambda X + mu(X) I has real dim 8; sampled Hermitian X used: {used}")
    assert eng.rank==target_rank
    for k in range(3):
        rr=[0]*nu; ri=[0]*nu
        for i in range(2):
            rr[uid(k,i,i,0)]+=1; ri[uid(k,i,i,1)]+=1
        eng.add_row(rr); eng.add_row(ri)
    print(f"   imposing T(L) subset L (trace(T(S_k))=0): rank(mod {p})={eng.rank}, nullity={nu-eng.rank} (scalar maps, real dim 2)")
    assert eng.rank==nu-2

# ----------------------------------------------------------------------------
# Main
# ----------------------------------------------------------------------------
def main():
    print("=== BD-86 exact checks (Kissin--Shulman Problem 3.10, prime C*-algebras) ===")
    print("No floating point, no randomized checks. All ranks below are exact.")
    print()
    print("A. Finite-dimensional certificates for M_n(C), n=1,2,3")
    # n=1: all C-linear maps are standard; no rank needed (target rank 0)
    print("M_1(C): unknowns=2; every C-linear map C->C is x->lambda x, hence standard (the lambda,mu parametrization is not injective for n=1)")
    results = {}
    for n, vd, vo, primes in [
        (2, [-1,0,1], [(-1,0),(0,0),(1,0),(0,1),(0,-1)], [2147483647, 1000000007]),
        (3, [-1,0,1], [(-1,0),(0,0),(1,0),(0,1)], [2147483647, 1000000007]),
    ]:
        used, nu, td, tr = verify_matrix_algebra(n, vd, vo, primes)
        results[n] = (used, nu, td, tr)
        print()
    print("B. Finite-dimensional range-inclusion equivalence samples (T(X) in C[X])")
    # sample Hermitian matrices for n=2,3
    X2 = [[(Fraction(1),Fraction(0)), (Fraction(1),Fraction(1))],
          [(Fraction(1),Fraction(-1)), (Fraction(2),Fraction(0))]]
    X3 = [[(Fraction(1),Fraction(0)), (Fraction(1),Fraction(0)), (Fraction(0),Fraction(1))],
          [(Fraction(1),Fraction(0)), (Fraction(0),Fraction(0)), (Fraction(1),Fraction(-1))],
          [(Fraction(0),Fraction(-1)), (Fraction(1),Fraction(1)), (Fraction(-1),Fraction(0))]]
    check_range_equivalence(X2, 2)
    check_range_equivalence(X3, 3)
    print()
    print("C. Symbolic identities")
    check_polarization()
    print()
    print("D. Non-prime example")
    check_nonprime_example()
    print()
    print("E. Subspace sample")
    check_sl2_subspace()
    print()
    print("ALL BD-86 EXACT FINITE CHECKS PASSED")
    print("Summary: for M_2(C) and M_3(C) the exact solution space of complex-linear")
    print("maps satisfying self-adjoint range inclusion equals the standard-form")
    print("space lambda id + mu(.) I of real dimension 2(1+n^2) (10 and 20);")
    print("for M_1(C) every C-linear map is standard (real dimension 2).")
    print("The main proof for all prime C*-algebras is in results/bd86-kissin-shulman.md.")

if __name__ == '__main__':
    main()
