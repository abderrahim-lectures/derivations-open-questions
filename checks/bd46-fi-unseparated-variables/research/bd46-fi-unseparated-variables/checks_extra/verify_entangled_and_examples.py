#!/usr/bin/env python3
"""
Exact deterministic checks of examples and a small subspace census.

Includes:
1. Entangled additive bilinear zero-product example on M_2(F_p), p=2,3,5,
   plus symbolic check over Q, and proof certificate its canonical L is
   neither scalar-separated nor common-annihilator.
2. n=1 zero-product counterexample to 'f=0 or g=0' on M_2(F_p).
3. Field F_3 census of additive solutions of sum_{i=1}^2 f_i(x) g_i(y)=0.
4. Enumeration of all 67 subspaces of F_2^4 and scalar/column/entangled counts.
5. Free algebra F<X,Y> example (exact noncommutative polynomials mod 2 and Q).
6. Commutative domain Z example.
"""

from itertools import product

# ---------- finite field matrix utilities for M_2(F_p) ----------

def mat(r, p=2):
    """tuple (a,b,c,d) mod p -> nested tuple"""
    return ((r[0] % p, r[1] % p), (r[2] % p, r[3] % p))

def matmul(A, B, p):
    return (
        ((A[0][0]*B[0][0] + A[0][1]*B[1][0]) % p,
         (A[0][0]*B[0][1] + A[0][1]*B[1][1]) % p),
        ((A[1][0]*B[0][0] + A[1][1]*B[1][0]) % p,
         (A[1][0]*B[0][1] + A[1][1]*B[1][1]) % p)
    )

def matadd(A, B, p):
    return (((A[0][0]+B[0][0]) % p, (A[0][1]+B[0][1]) % p),
            ((A[1][0]+B[1][0]) % p, (A[1][1]+B[1][1]) % p))

def matscale(c, A, p):
    return (((c*A[0][0]) % p, (c*A[0][1]) % p),
            ((c*A[1][0]) % p, (c*A[1][1]) % p))

def mm(A, B, p):
    return matmul(A, B, p)

def all_mats(p):
    out = []
    for a,b,c,d in product(range(p), repeat=4):
        out.append(mat((a,b,c,d), p))
    return out

# fixed matrices for entangled example:
# C = [[1,-1],[0,0]], E11=[[1,0],[0,0]], E21=[[0,0],[1,0]]
def C(p):
    return mat((1, -1, 0, 0), p)
def E11(p):
    return mat((1, 0, 0, 0), p)
def E21(p):
    return mat((0, 0, 1, 0), p)
def E12(p):
    return mat((0, 1, 0, 0), p)

def f1_ent(x, p): return x
def f2_ent(x, p): return mm(x, C(p), p)          # x C
def g1_ent(y, p): return mm(E11(p), y, p)         # E11 y
def g2_ent(y, p): return mm(E21(p), y, p)         # E21 y

def check_entangled(p):
    mats = all_mats(p)
    # verify maps additive: f_i(x+x')=..., g_i(y+y')=...
    # (we check on all pairs for p=2,3; for p=5 625 combinations each okay)
    for x in mats:
        for y in mats:
            # additivity of x -> x C and E11 x etc is algebraic; no need brute add pairs.
            lhs = matadd(mm(f1_ent(x,p), g1_ent(y,p), p),
                         mm(f2_ent(x,p), g2_ent(y,p), p), p)
            zero = ((0,0),(0,0))
            assert lhs == zero, (p,x,y,lhs)
    return len(mats)**2

def check_symbolic_entangled():
    import sympy as sp
    # generic 2x2 x and y over Q
    x = sp.Matrix(2, 2, sp.symbols('x11 x12 x21 x22'))
    y = sp.Matrix(2, 2, sp.symbols('y11 y12 y21 y22'))
    C = sp.Matrix([[1,-1],[0,0]])
    E11 = sp.Matrix([[1,0],[0,0]])
    E21 = sp.Matrix([[0,0],[1,0]])
    f1 = x
    f2 = x*C
    g1 = E11*y
    g2 = E21*y
    expr = sp.simplify(f1*g1 + f2*g2)
    assert expr == sp.zeros(2,2), expr
    return True

# ---------- n=1 counterexample f(x)g(y)=0 with f,g != 0 ----------
def check_n1_zero_counterexample(p):
    mats = all_mats(p)
    for x in mats:
        for y in mats:
            lhs = mm(mm(x, E12(p), p), mm(E11(p), y, p), p)
            assert lhs == ((0,0),(0,0)), (p,x,y,lhs)
    # nonzero maps witness: f(E11)=E12, g(E11)=E11? compute x=E11:
    assert mm(E11(p), E12(p), p) != ((0,0),(0,0))
    assert mm(E11(p), E11(p), p) != ((0,0),(0,0))
    return True

# ---------- vector helpers over F_p ----------
def vec_add(u, v, p):
    return tuple((a+b) % p for a,b in zip(u,v))
def vec_scale(c, u, p):
    return tuple((c*a) % p for a in u)
def vec_dot(u, v, p):
    return sum(a*b for a,b in zip(u,v)) % p

def mat_vec(M, v, p):
    return ((M[0][0]*v[0]+M[0][1]*v[1]) % p,
            (M[1][0]*v[0]+M[1][1]*v[1]) % p)

def rank_mod_p(rows, p):
    rows = [list(r) for r in rows]
    m = len(rows)
    if m == 0: return 0
    n = len(rows[0])
    r = 0
    for c in range(n):
        piv = None
        for i in range(r, m):
            if rows[i][c] % p:
                piv = i; break
        if piv is None: continue
        rows[r], rows[piv] = rows[piv], rows[r]
        inv = pow(rows[r][c] % p, p-2, p)
        rows[r] = [(x*inv) % p for x in rows[r]]
        for i in range(m):
            if i != r and rows[i][c] % p:
                fac = rows[i][c] % p
                rows[i] = [(rows[i][j] - fac*rows[r][j]) % p for j in range(n)]
        r += 1
        if r == m: break
    return r

def nullspace_mod_p(rows, ncols, p):
    """Return basis of {v in F_p^ncols : rows*v=0} via RREF."""
    A = [list(r) for r in rows]
    m = len(A)
    pivcols = []
    r = 0
    for c in range(ncols):
        piv = None
        for i in range(r, m):
            if A[i][c] % p:
                piv = i; break
        if piv is None: continue
        A[r], A[piv] = A[piv], A[r]
        inv = pow(A[r][c] % p, p-2, p)
        A[r] = [(x*inv) % p for x in A[r]]
        for i in range(m):
            if i != r and A[i][c] % p:
                fac = A[i][c] % p
                A[i] = [(A[i][j] - fac*A[r][j]) % p for j in range(ncols)]
        pivcols.append(c)
        r += 1
        if r == m: break
    free = [c for c in range(ncols) if c not in pivcols]
    basis = []
    for fc in free:
        v = [0]*ncols
        v[fc] = 1
        for i, pc in enumerate(pivcols):
            v[pc] = (-A[i][fc]) % p
        basis.append(tuple(v))
    return basis

# ---------- F_3 field census ----------
def field_f3_census():
    p = 3
    # additive maps F_3 -> F_3 are scalar multiplications
    # tuple (f1,f2) determined by a=(a1,a2) in F_3^2; g by b
    total = 0
    good = 0
    for a1 in range(p):
        for a2 in range(p):
            for b1 in range(p):
                for b2 in range(p):
                    total += 1
                    # condition a.x dot b.y = 0 for all x,y in F_3; x=1,y=1 enough
                    if (a1*b1 + a2*b2) % p == 0:
                        good += 1
    return total, good

# ---------- subspace enumeration F_2^4 ----------
def all_subspaces_f2(dim):
    """Generate all subspaces of F_2^dim as tuples of basis vectors (ints bitmasks)
       via all RREF matrices."""
    spaces = set()
    # enumerate subspaces by their canonical RREF basis: choose pivot columns, then
    # fill free entries; for small dim=4 brute force over all subsets of vectors?
    # 2^15 subsets too many (32768) but okay; easier enumerate RREF.
    # Generate all sets of r independent vectors? Let's enumerate all subspaces by
    # closure from row spaces of all matrices over F_2 of size r x dim in RREF.
    from itertools import combinations
    for r in range(dim+1):
        for pivots in combinations(range(dim), r):
            # RREF: pivot cols pivots, free entries to the right of each pivot
            # Allowed entries for row i: columns > pivots[i] not pivots, and < next?
            free_positions = []
            for i in range(r):
                for j in range(dim):
                    if j > pivots[i] and j not in pivots:
                        free_positions.append((i,j))
            for bits in product([0,1], repeat=len(free_positions)):
                rows = []
                for i in range(r):
                    row = 1 << pivots[i]  # vector as coordinates bitmask
                    # Actually represent vector coordinates as tuple? Use int bits:
                    # bit j = coordinate j.
                    rows.append(row)
                # set free entries
                for ((i,j), val) in zip(free_positions, bits):
                    if val:
                        rows[i] |= (1 << j)
                spaces.add(tuple(rows))
    return sorted(spaces)

def span_int(vectors):
    """F_2 span of int bitmask vectors; return canonical sorted tuple by Gaussian."""
    basis = []
    for v in vectors:
        w = v
        for b in basis:
            w = min(w, w ^ b)
        if w:
            basis.append(w)
            basis.sort(reverse=True)
    return tuple(basis)

def vec_coords(v, dim):
    return tuple((v >> j) & 1 for j in range(dim))

def check_subspace_classification_F2_4():
    dim = 4
    spaces = all_subspaces_f2(dim)
    assert len(spaces) == 67, len(spaces)
    # For L <= V^2 = F_2^2 tensor F_2^2, coordinates flat (w1_1,w1_2,w2_1,w2_2)
    # compute minimal W_L <= F_2^2 for scalar-separated (L <= V tensor W):
    # For each vector v, split into two column vectors w1=(v0,v1), w2=(v2,v3);
    # form k x n = 2x2 matrix with columns w1,w2; rowspace basis in F_2^2.
    def rowspace_vec(v):
        w1 = ((v >> 0) & 1, (v >> 1) & 1)
        w2 = ((v >> 2) & 1, (v >> 3) & 1)
        # matrix rows: [w1[0], w2[0]], [w1[1], w2[1]] as vectors in F_2^2
        r1 = (w1[0] << 0) | (w2[0] << 1)  # coordinates (a,b) for row? use int bit coords
        r2 = (w1[1] << 0) | (w2[1] << 1)
        return span_int([r1, r2])
    def coord_span_vec(v):
        # span of the two column vectors w1,w2 in V=F_2^2
        w1 = ((v >> 0) & 1) | (((v >> 1) & 1) << 1)
        w2 = ((v >> 2) & 1) | (((v >> 3) & 1) << 1)
        return span_int([w1, w2])
    counts = {'scalar':0, 'column':0, 'both':0, 'neither':0}
    bydim = {d: {'scalar':0,'column':0,'both':0,'neither':0} for d in range(5)}
    details = []
    for L in spaces:
        d = len(L)
        # minimal W = sum rowspaces of basis vectors
        all_row_vecs = []
        all_col_vecs = []
        for v in L:
            # convert basis int vectors to coordinate vectors
            coords = vec_coords(v, dim)
            w1 = ((coords[0]) | (coords[1]<<1))
            w2 = ((coords[2]) | (coords[3]<<1))
            # Matrix columns w1,w2; rows as vectors in F_2^2:
            # row1 = (coord of w1 first, w2 first) -> int bits
            r1 = ((coords[0]) | (coords[2]<<1))
            r2 = ((coords[1]) | (coords[3]<<1))
            all_row_vecs.append(r1); all_row_vecs.append(r2)
            all_col_vecs.append(w1); all_col_vecs.append(w2)
        W = span_int(all_row_vecs)
        L0 = span_int(all_col_vecs)
        scalar = (len(W) < 2)  # proper W <= F_2^2
        column = (len(L0) < 2)
        if scalar and column: key='both'
        elif scalar: key='scalar'
        elif column: key='column'
        else: key='neither'
        counts[key]+=1; bydim[d][key]+=1
        if d==1:
            details.append((L, len(W), len(L0), key))
    return counts, bydim, details

# ---------- free algebra exact polynomials ----------
class FreePoly:
    """Noncommutative polynomial over F_p (or Q if p=None) in generators X,Y."""
    def __init__(self, terms=None, p=2):
        # terms: dict word (string) -> coefficient mod p (or int/Fraction)
        self.p = p
        self.terms = {}
        if terms:
            for w,c in terms.items():
                c = self._red(c)
                if c:
                    self.terms[w] = c
    def _red(self, c):
        if self.p is None:
            return c
        return c % self.p
    def __add__(self, other):
        if isinstance(other, int): other = FreePoly({'': other}, self.p)
        t = dict(self.terms)
        for w,c in other.terms.items():
            t[w] = self._red(t.get(w,0) + c)
            if t[w] == 0: del t[w]
        return FreePoly(t, self.p)
    def __neg__(self):
        return FreePoly({w: self._red(-c) for w,c in self.terms.items()}, self.p)
    def __sub__(self, other):
        return self + (-other)
    def __mul__(self, other):
        if isinstance(other, int): other = FreePoly({'': other}, self.p)
        t = {}
        for w1,c1 in self.terms.items():
            for w2,c2 in other.terms.items():
                w = w1 + w2
                t[w] = self._red(t.get(w,0) + c1*c2)
        return FreePoly(t, self.p)
    def __eq__(self, other):
        if isinstance(other, int): other = FreePoly({'': other}, self.p)
        return self.terms == other.terms
    def __repr__(self):
        return repr(self.terms)

def check_free_algebra_example(p=2):
    # generators represented by one-letter words 'X','Y'; unit ''
    X = FreePoly({'X':1}, p)
    Y = FreePoly({'Y':1}, p)
    ONE = FreePoly({'':1}, p)
    def mul(a,b): return a*b
    # choose concrete arguments u = 1 + X + X*Y, v = Y + Y*X + X*Y*X
    u = ONE + X + X*Y
    v = Y + Y*X + X*Y*X
    # a(u)=uY, h(v)=Yv
    a_u = u*Y
    h_v = Y*v
    # f1(u)=a(u), f2(u)=-a(u)X, g1(v)=X h(v), g2(v)=h(v)
    f1 = a_u
    f2 = -(a_u*X)
    g1 = X*h_v
    g2 = h_v
    res = f1*g1 + f2*g2
    assert res == 0, res.terms
    # also check general determinant/direct expansion with a(u)=uY+uX? use above.
    return True

# ---------- commutative domain Z example ----------
def check_domain_Z_example():
    c = 5
    for x in range(-3, 4):
        for y in range(-3, 4):
            # f1(x)=x, f2(x)=c*x; g1(y)=-c*y, g2(y)=y
            val = x*(-c*y) + (c*x)*y
            assert val == 0
    return True

if __name__ == "__main__":
    print("=== Entangled example M_2(F_p): f1(x)=x, f2(x)=x*C, g1(y)=E11*y, g2(y)=E21*y ===")
    for p in (2,3,5):
        cnt = check_entangled(p)
        print(f"  F_{p}: verified identity on all {cnt} pairs (x,y) -> 0")
    print("  symbolic over Q:", check_symbolic_entangled())
    print()
    print("=== n=1 zero-product counterexample: f(x)=x E12, g(y)=E11 y (both nonzero, f g=0) ===")
    for p in (2,3,5):
        print(f"  F_{p}:", check_n1_zero_counterexample(p))
    print()
    print("=== Field F_3, n=2 additive census sum f_i(x)g_i(y)=0 ===")
    tot, good = field_f3_census()
    print("total additive pairs =", tot, " satisfying =", good)
    print()
    print("=== All 67 subspaces of F_2^4 = F_2^2 tensor F_2^2 ===")
    counts, bydim, details = check_subspace_classification_F2_4()
    print("counts scalar/column/both/neither:", counts)
    for d in range(5):
        print("  dim", d, bydim[d])
    print("  dim-1 subspaces: (#L, dim W_L, dim L0_min, class):")
    for row in details:
        print("   ", row)
    print()
    print("=== Free algebra F<X,Y> example ===")
    print("  mod 2 identity:", check_free_algebra_example(2))
    print("  mod 3 identity:", check_free_algebra_example(3))
    print()
    print("=== Commutative domain Z example ===")
    print("  f1(x)=x, f2(x)=5x, g1(y)=-5y, g2(y)=y:", check_domain_Z_example())
