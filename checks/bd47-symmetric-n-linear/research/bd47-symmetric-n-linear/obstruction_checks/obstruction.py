"""Exact obstruction-module computations for BD-47 in characteristic zero.

Conventions
-----------
A is a commutative associative unital K-algebra of finite dimension d with
basis e_0,...,e_{d-1}.  Sym^n(A) has monomial basis e_alpha indexed by
nondecreasing tuples alpha = (a_1 <= ... <= a_n); e_alpha means
e_{a_1} odot ... odot e_{a_n}.  The multiplication map is
    m_n : Sym^n(A) -> A,  m_n(e_alpha) = e_{a_1} ... e_{a_n}.
A symmetric n-linear form phi is a row functional on Sym^n(A) via
phi(e_{a_1},...,e_{a_n}) = <phi, e_alpha>.

For 1 <= k <= n-1 let
    Z^(k) = {(x_1,...,x_n) in A^n : x_i x_j = 0 for i<=k<j}.
Let W^(k) be the span in Sym^n(A) of x_1 odot ... odot x_n over Z^(k),
and W = sum_k W^(k).  A form satisfies C_k iff it vanishes on W^(k);
it satisfies (9.5) iff it vanishes on W.

In char 0, P determines phi and P=tau(x^n) iff phi vanishes on ker m_n.
Hence C_k implies (9.2) for every form iff ker m_n subset W^(k), and
(9.5) implies (9.2) for every form iff ker m_n subset W.
The obstruction modules are
    Z_n^(k)(A) = ker m_n / (ker m_n cap W^(k)),
    Z_n(A)     = ker m_n / (ker m_n cap W).
We compute their dimensions and test inclusion exactly.
"""
from itertools import combinations_with_replacement, combinations
import sympy as sp

def sym_basis(d, n):
    return list(combinations_with_replacement(range(d), n))

def rank_rows(rows):
    if not rows:
        return 0
    M = sp.Matrix(rows)
    return M.rank()

def rref_nullspace(rows, ncols):
    """Return basis (as row vectors) of {v in Q^ncols : rows*v=0}."""
    if not rows:
        return [[sp.Integer(1) if i==j else sp.Integer(0) for j in range(ncols)] for i in range(ncols)]
    M = sp.Matrix(rows)
    ns = M.nullspace()
    return [[sp.simplify(v[i]) for i in range(ncols)] for v in ns]

def mult_matrix_km(m, n, basis):
    """m_n: Sym^n(K^m) -> K^m.  e_i e_j = delta_ij e_i, so a monomial
    tensor with all indices equal i maps to e_i, and every mixed monomial
    maps to 0."""
    mat = sp.zeros(m, len(basis))
    for j, alpha in enumerate(basis):
        if all(a == alpha[0] for a in alpha):
            mat[alpha[0], j] = 1
    return mat

def mult_matrix_trunc(m, n, basis):
    """m_n: Sym^n(Q[t]/(t^m)) -> Q[t]/(t^m), rows = basis images."""
    d = m
    mat = sp.zeros(d, len(basis))
    for j, alpha in enumerate(basis):
        s = sum(alpha)
        if s < m:
            mat[s, j] = 1
    return mat

def W_rows_km(m, n, k, basis):
    """Coordinate generators of W^(k) for A=K^m.
    A monomial tensor e_alpha lies in W^(k) iff the multiset alpha can be
    split into k occurrences and n-k occurrences using a partition S | S^c
    of the coordinate set, i.e. iff some subset of the multiplicities sums
    to k."""
    rows = []
    for j, alpha in enumerate(basis):
        counts = {}
        for a in alpha:
            counts[a] = counts.get(a,0)+1
        vals = list(counts.values())
        possible = {0}
        for c in vals:
            possible |= {p+c for p in list(possible)}
        if k in possible:
            row = [0]*len(basis)
            row[j] = 1
            rows.append(row)
    return rows

def W_rows_trunc(m, n, k, basis):
    """Coordinate generators of W^(k) for A=Q[t]/(t^m).
    Basis indices 0..m-1 are t^0..t^{m-1}.  For elements of a truncated
    DVR, xy=0 iff val(x)+val(y)>=m.  Thus the span of tuples with all cross
    products zero is sum_{a=0}^m M_a^{odot k} odot M_{m-a}^{odot n-k},
    M_a = span{t^a,...,t^{m-1}}.  A monomial tensor e_alpha lies in this sum
    iff for some a the multiset alpha can be partitioned into k indices >=a
    and n-k indices >=m-a."""
    rows = []
    for j, alpha in enumerate(basis):
        ok = False
        for a in range(m+1):
            for pos in combinations(range(n), k):
                pos = set(pos)
                good = True
                for s in range(n):
                    r = alpha[s]
                    if s in pos:
                        if r < a:
                            good = False; break
                    else:
                        if r < m-a:
                            good = False; break
                if good:
                    ok = True; break
            if ok:
                break
        if ok:
            row = [0]*len(basis)
            row[j] = 1
            rows.append(row)
    return rows

def analyze(mat_mn, Wrows_list, name):
    d, N = mat_mn.shape
    R = [list(map(int, mat_mn.row(i))) for i in range(d) if any(mat_mn.row(i))]
    ker = rref_nullspace(R, N)
    ker_dim = len(ker)
    Wrows = [list(map(sp.simplify, r)) for r in Wrows_list]
    W_dim = rank_rows(Wrows)
    both = Wrows + ker
    both_dim = rank_rows(both)
    inter_dim = ker_dim + W_dim - both_dim
    obst_dim = ker_dim - inter_dim
    included = (obst_dim == 0)
    print(f"{name}: N={N}, dim ker m_n={ker_dim}, dim W={W_dim}, "
          f"dim(ker+W)={both_dim}, dim(ker∩W)={inter_dim}, "
          f"dim obstruction={obst_dim}, ker⊆W? {included}")
    return dict(N=N, ker_dim=ker_dim, W_dim=W_dim, both_dim=both_dim,
                inter_dim=inter_dim, obst_dim=obst_dim, included=included,
                ker=ker, Wrows=Wrows)

if __name__ == "__main__":
    for n in (3,4):
        for m in (1,2,3,4,5):
            basis = sym_basis(m, n)
            mat = mult_matrix_km(m, n, basis)
            allW = []
            for k in range(1,n):
                allW += W_rows_km(m, n, k, basis)
            analyze(mat, allW, f"K^{m}, n={n}, (9.5)")
            if n == 4:
                for k in range(1,n):
                    analyze(mat, W_rows_km(m,n,k,basis), f"K^{m}, n=4, C_{k}")
    print("="*70)
    for n in (3,4):
        for m in (1,2,3,4,5,6):
            basis = sym_basis(m, n)
            mat = mult_matrix_trunc(m, n, basis)
            allW = []
            for k in range(1,n):
                allW += W_rows_trunc(m, n, k, basis)
            analyze(mat, allW, f"Q[t]/(t^{m}), n={n}, (9.5)")
            if n == 4:
                for k in range(1,n):
                    analyze(mat, W_rows_trunc(m,n,k,basis), f"Q[t]/(t^{m}), n=4, C_{k}")
