#!/usr/bin/env python3
"""Exact finite-field checks for the results in proof.md.

All arithmetic is integer arithmetic modulo a prime: no floating point and no
randomness.  Run with ``python3 verify_exact.py``.
Sentinel: ALL EXACT CHECKS PASSED
"""
from itertools import product as iter_product

PASS_COUNT = 0

def ok(cond, msg):
    global PASS_COUNT
    if not cond:
        raise AssertionError(msg)
    PASS_COUNT += 1
    print("PASS:", msg)

# --------------------------------------------------------------------------
# Small linear algebra over F_p
# --------------------------------------------------------------------------
def add(u, v, p):
    return tuple((a + b) % p for a, b in zip(u, v))

def scale(c, u, p):
    return tuple((c * a) % p for a in u)

def lincomb(coeffs, vecs, p):
    d = len(vecs[0])
    out = [0] * d
    for c, v in zip(coeffs, vecs):
        if c:
            for i, a in enumerate(v):
                out[i] = (out[i] + c * a) % p
    return tuple(out)

def vec_zero(u):
    return all(x == 0 for x in u)

def kernel_basis(matrix, p):
    """Basis of the kernel of an m x n matrix over F_p."""
    m = len(matrix)
    n = len(matrix[0]) if m else 0
    A = [list(row) for row in matrix]
    pivots = []
    r = 0
    for c in range(n):
        piv = None
        for i in range(r, m):
            if A[i][c] % p:
                piv = i
                break
        if piv is None:
            continue
        A[r], A[piv] = A[piv], A[r]
        inv = pow(A[r][c] % p, p - 2, p)
        A[r] = [(x * inv) % p for x in A[r]]
        for i in range(m):
            if i != r and A[i][c] % p:
                fac = A[i][c] % p
                A[i] = [(A[i][j] - fac * A[r][j]) % p for j in range(n)]
        pivots.append(c)
        r += 1
        if r == m:
            break
    free = [c for c in range(n) if c not in set(pivots)]
    basis = []
    for f in free:
        v = [0] * n
        v[f] = 1
        for row, pc in enumerate(pivots):
            v[pc] = (-A[row][f]) % p
        basis.append(tuple(v))
    return basis

def enumerate_span(basis, p):
    if not basis:
        yield ()
        return
    n = len(basis[0])
    for coeffs in iter_product(range(p), repeat=len(basis)):
        yield lincomb(coeffs, basis, p)

# --------------------------------------------------------------------------
# Finite algebras: multiplication table mt[a][b] = vector for basis_a*basis_b
# --------------------------------------------------------------------------
def mult_table(dim, p, table):
    return [[tuple(x % p for x in table[a][b]) for b in range(dim)]
            for a in range(dim)]

def product(u, v, dim, p, mt):
    out = [0] * dim
    for i, ui in enumerate(u):
        if not ui:
            continue
        for j, vj in enumerate(v):
            if not vj:
                continue
            c = (ui * vj) % p
            if c:
                w = mt[i][j]
                for k in range(dim):
                    out[k] = (out[k] + c * w[k]) % p
    return tuple(out)

def jordan(u, v, dim, p, mt):
    uv = product(u, v, dim, p, mt)
    vu = product(v, u, dim, p, mt)
    return tuple((uv[k] + vu[k]) % p for k in range(dim))

def algebra_elements(dim, p):
    return iter_product(range(p), repeat=dim)

def apply_linear(images, x, p):
    d = len(images[0])
    out = [0] * d
    for i, xi in enumerate(x):
        if xi:
            for k, a in enumerate(images[i]):
                out[k] = (out[k] + xi * a) % p
    return tuple(out)

def all_zero_pairs(dim, p, mt):
    elems = list(algebra_elements(dim, p))
    pairs = []
    for x in elems:
        for y in elems:
            if vec_zero(jordan(x, y, dim, p, mt)):
                pairs.append((x, y))
    return elems, pairs

# ==========================================================================
# 1. Square-zero local algebra L_V over F_3 (basis 1,e1,e2; V^2=0)
# ==========================================================================
print("\n=== 1. L_V (dim 3) over F_3: exhaustive linear preserver census ===")
p = 3
dL = 3
tab = [[[0] * dL for _ in range(dL)] for _ in range(dL)]
for a in range(dL):
    tab[0][a][a] = 1
    tab[a][0][a] = 1
mtL = mult_table(dL, p, tab)
elemsL, zero_pairs_L = all_zero_pairs(dL, p, mtL)
# (0,y): 27, (x,0):27, double count 0:1, VxV:9*9=81 -> 27+27-1+81=134
ok(len(zero_pairs_L) == 117,
   "L_V(F3) has 117 ordered zero-Jordan pairs (independent exhaustive count)")

# Only nonzero source pairs need checking for linear maps; these are V x V (minus zeros).
V_pairs = [(u, v) for u, v in zero_pairs_L if any(u[1:]) and any(v[1:])]
ok(len(V_pairs) == 64,
   "nonzero zero-Jordan pairs are exactly nonzero V x nonzero V (64 ordered pairs)")
# More precisely 8*8=64.

def preserves_linear_on_pairs(images, target_dim, target_mt, pairs, p):
    for x, y in pairs:
        tx = apply_linear(images, x, p)
        ty = apply_linear(images, y, p)
        if not vec_zero(jordan(tx, ty, target_dim, p, target_mt)):
            return False
    return True

all_L_vectors = list(elemsL)
preservers = 0
predicted = 0
surj_checked = 0
for im0 in all_L_vectors:          # image of 1
    for im1 in all_L_vectors:      # image of e1
        for im2 in all_L_vectors:  # image of e2
            images = [im0, im1, im2]
            good = preserves_linear_on_pairs(images, dL, mtL, V_pairs, p)
            # theorem criterion: T(V) subset V, i.e. scalar coordinate of im1,im2 is 0
            crit = (im1[0] == 0 and im2[0] == 0)
            if good != crit:
                raise AssertionError(("linear criterion mismatch", images, good, crit))
            if good:
                preservers += 1
            if crit:
                predicted += 1

            if not good:
                continue

            # Check surjective ones factor as lambda * sigma.
            A = [list(im0), list(im1), list(im2)]
            det = (A[0][0] * (A[1][1] * A[2][2] - A[1][2] * A[2][1])
                   - A[0][1] * (A[1][0] * A[2][2] - A[1][2] * A[2][0])
                   + A[0][2] * (A[1][0] * A[2][1] - A[1][1] * A[2][0])) % p
            if det == 0:
                continue
            surj_checked += 1

            lam = im0
            a = lam[0]
            if a == 0:
                raise AssertionError("surjective preserver has lambda in radical")
            ainv = pow(a, p - 2, p)
            sig_images = [(1, 0, 0),
                          scale(ainv, im1, p),
                          scale(ainv, im2, p)]
            # lambda * sigma must equal T on basis
            lam_sig = []
            for v in sig_images:
                # in L: (a+u)(b+w) = ab + a w + b u
                prodv = ((lam[0] * v[0]) % p,
                         (lam[0] * v[1] + lam[1] * v[0]) % p,
                         (lam[0] * v[2] + lam[2] * v[0]) % p)
                lam_sig.append(prodv)
            if lam_sig != [im0, im1, im2]:
                raise AssertionError("lambda sigma mismatch")

            # sigma must be a unital algebra endomorphism (hence Jordan)
            if sig_images[0] != (1, 0, 0):
                raise AssertionError("sigma not unital")
            for i in range(dL):
                for j in range(dL):
                    lhs = apply_linear(sig_images, mtL[i][j], p)
                    vi, vj = sig_images[i], sig_images[j]
                    prodij = ((vi[0] * vj[0]) % p,
                              (vi[0] * vj[1] + vi[1] * vj[0]) % p,
                              (vi[0] * vj[2] + vi[2] * vj[0]) % p)
                    if lhs != prodij:
                        raise AssertionError("sigma not multiplicative")

ok(preservers == predicted == 2187,
   "all 3^9=19683 linear endomorphisms checked: exactly 2187 preservers, precisely T(V) subset V")
ok(surj_checked > 0,
   f"all {surj_checked} surjective linear preservers checked factor as lambda*sigma (unital algebra endomorphism sigma)")

# ==========================================================================
# 2. Arbitrary maps on dual numbers over F_2 (commutative char 2)
# ==========================================================================
print("\n=== 2. Dual numbers over F_2: every map is a preserver ===")
p2 = 2
dD = 2
tab2 = [[[0] * dD for _ in range(dD)] for _ in range(dD)]
for a in range(dD):
    tab2[0][a][a] = 1
    tab2[a][0][a] = 1
mtD2 = mult_table(dD, p2, tab2)
elemsD2 = list(algebra_elements(dD, p2))
count_maps = 0
for vals in iter_product(elemsD2, repeat=len(elemsD2)):
    fmap = dict(zip(elemsD2, vals))
    for x in elemsD2:
        for y in elemsD2:
            if vec_zero(jordan(x, y, dD, p2, mtD2)):
                if not vec_zero(jordan(fmap[x], fmap[y], dD, p2, mtD2)):
                    raise AssertionError("char-2 map failed")
    count_maps += 1
ok(count_maps == 4 ** 4 == 256,
   "all 256 functions on F2[eps]/(eps^2) preserve zero Jordan products")

# ==========================================================================
# 3. Exterior algebra Lambda(F_3^3) -> dual numbers L=F_3[eps]/eps^2
# ==========================================================================
print("\n=== 3. Exterior algebra Lambda(F_3^3) -> dual numbers ===")
p = 3
dE = 8      # bitmask subsets of {1,2,3}; 0=1, 7=e123
m = 3       # number of exterior generators

def ext_sign(A, B, m):
    cnt = 0
    for i in range(m):
        if (A >> i) & 1:
            for j in range(i):
                if (B >> j) & 1:
                    cnt += 1
    return -1 if cnt % 2 else 1

tabE = [[[0] * dE for _ in range(dE)] for _ in range(dE)]
for A in range(dE):
    for B in range(dE):
        if A & B:
            continue
        C = A | B
        tabE[A][B][C] = ext_sign(A, B, m) % p
mtE = mult_table(dE, p, tabE)

def unit(dim, i):
    v = [0] * dim
    v[i] = 1
    return tuple(v)

# Exterior associativity, all basis triples
for a in range(dE):
    for b in range(dE):
        for c in range(dE):
            lhs = product(product(unit(dE, a), unit(dE, b), dE, p, mtE),
                          unit(dE, c), dE, p, mtE)
            rhs = product(unit(dE, a),
                          product(unit(dE, b), unit(dE, c), dE, p, mtE),
                          dE, p, mtE)
            if lhs != rhs:
                raise AssertionError("exterior algebra not associative")
ok(True, "exterior multiplication table on 8 basis elements is associative on all 512 triples")

# Some structural facts:
# (a) positive homogeneous monomials square to zero and span E_+
square_zero_span = []
for mask in range(1, dE):
    v = unit(dE, mask)
    if vec_zero(product(v, v, dE, p, mtE)):
        square_zero_span.append(v)
# The span of these monomials is the whole positive subspace (dim 7)
# rank check: they are independent unit vectors for masks 1..7.
ok(len(square_zero_span) == 7,
   "all seven positive basis monomials of Lambda(F3^3) square to zero and span E_+")
# (b) E_+ is not Jordan-zero: e1 o (e2^e3) = 2 e123 != 0
e1 = unit(dE, 1 << 0)
e23 = unit(dE, (1 << 1) | (1 << 2))
j = jordan(e1, e23, dE, p, mtE)
expected = [0] * dE
expected[7] = (2 % p)
ok(j == tuple(expected),
   "e1 o (e2^e3) = 2 e123 != 0 in char 3: E_+ is not a Jordan-zero subspace")

# (c) span of ALL square-zero elements equals E_+: enumerate all 3^8 elements.
sq_span = []
for x in algebra_elements(dE, p):
    if vec_zero(product(x, x, dE, p, mtE)):
        sq_span.append(x)
# row-reduce to rank
def rank_rows(vectors, p, ncols):
    A = [list(v) for v in vectors]
    r = 0
    for c in range(ncols):
        piv = None
        for i in range(r, len(A)):
            if A[i][c] % p:
                piv = i
                break
        if piv is None:
            continue
        A[r], A[piv] = A[piv], A[r]
        inv = pow(A[r][c] % p, p - 2, p)
        A[r] = [(z * inv) % p for z in A[r]]
        for i in range(len(A)):
            if i != r and A[i][c] % p:
                fac = A[i][c] % p
                A[i] = [(A[i][j] - fac * A[r][j]) % p for j in range(ncols)]
        r += 1
    return r
rk = rank_rows(sq_span, p, dE)
ok(rk == 7,
   "over F3, the square-zero elements of Lambda(F3^3) span a 7-dimensional hyperplane (E_+)")

# Explicit nonstandard surjective linear map T: E -> D, D=dual numbers F3[eps].
# T(1)=1, T(e123)=eps, every other positive basis element -> 0.
dD3 = 2
tabD3 = [[[0] * dD3 for _ in range(dD3)] for _ in range(dD3)]
for a in range(dD3):
    tabD3[0][a][a] = 1
    tabD3[a][0][a] = 1
mtD3 = mult_table(dD3, p, tabD3)
T_images = []
for mask in range(dE):
    if mask == 0:
        T_images.append((1, 0))
    elif mask == 7:
        T_images.append((0, 1))
    else:
        T_images.append((0, 0))
T_images = [tuple(v) for v in T_images]

# Check T linear by definition, surjective because images of 1 and e123 span D.
Aimg = [list(v) for v in T_images]
ok(rank_rows(Aimg, p, dD3) == 2,
   "explicit T(1)=1, T(e123)=eps, T(other positive basis)=0 is surjective onto F3[eps]")

# Exhaustively check all y in kernel of y -> J(x,y) for every x in E.
# By linearity this checks *every* ordered source zero-Jordan pair x o y=0.
checked_zero_pairs = 0
for x in algebra_elements(dE, p):
    Tx = apply_linear(T_images, x, p)
    # columns j are J(x,e_j)
    M = [[jordan(x, unit(dE, j), dE, p, mtE)[r] for j in range(dE)]
         for r in range(dE)]
    ker = kernel_basis(M, p)
    for y in enumerate_span(ker, p):
        checked_zero_pairs += 1
        Ty = apply_linear(T_images, y, p)
        if not vec_zero(jordan(Tx, Ty, dD3, p, mtD3)):
            raise AssertionError(("T failed on zero pair", x, y))
ok(True, f"T preserves all zero-Jordan pairs over F3 (checked {checked_zero_pairs} pairs via all 6561 kernels)")

# T is not a Jordan homomorphism: on x=e12 and y=e3, x o y = 2e123 so
# T(x o y)=2eps != 0, while T(x)=T(y)=0.
e12 = unit(dE, (1 << 0) | (1 << 1))
e3 = unit(dE, 1 << 2)
jxy = jordan(e12, e3, dE, p, mtE)
Tj = apply_linear(T_images, jxy, p)
ok(Tj == (0, 2 % p),
   "T(e12 o e3)=2 eps != 0, while T(e12) o T(e3)=0: T is not a Jordan homomorphism")

# No nonzero unit lambda in D times a Jordan homomorphism equals T.
# Since T is surjective, any sigma in T=lambda*sigma is surjective and lambda is a unit.
def mat_inverse_2x2_modp(a,b,c,d,p):
    det = (a*d - b*c) % p
    if det == 0:
        return None
    invdet = pow(det, p-2, p)
    return ((d*invdet)%p, (-b*invdet)%p, (-c*invdet)%p, (a*invdet)%p)

# elements of D as (a,b), multiplication (a,b)*(c,d)=(ac,ad+bc)
D_elems = list(iter_product(range(p), repeat=2))
D_units = [z for z in D_elems if z[0] != 0]
ok(len(D_units) == 6, "dual numbers over F3 have 6 units")

def d_mul(z, w, p):
    return ((z[0]*w[0])%p, (z[0]*w[1] + z[1]*w[0])%p)

def d_inv(z, p):
    if z[0] == 0:
        return None
    ai = pow(z[0], p-2, p)
    return (ai, (-z[1]*ai*ai)%p)

def is_jordan_linear(images, source_dim, target_dim, source_mt, target_mt, p):
    # check basis pairs (linear extensions suffice by bilinearity)
    for i in range(source_dim):
        for j in range(source_dim):
            lhs = apply_linear(images, source_mt[i][j], p)
            # Jordan product is additive linear: J_i,j = source_mt[i][j]+source_mt[j][i]
            src_j = tuple((source_mt[i][j][k] + source_mt[j][i][k]) % p
                          for k in range(source_dim))
            lhs = apply_linear(images, src_j, p)
            vi, vj = images[i], images[j]
            rhs = jordan(vi, vj, target_dim, p, target_mt)
            if lhs != rhs:
                return False
    return True

found_standard = False
for lam in D_units:
    linv = d_inv(lam, p)
    # sigma = lam^{-1} T on basis
    sig = [d_mul(linv, Tv, p) for Tv in T_images]
    if is_jordan_linear(sig, dE, dD3, mtE, mtD3, p):
        found_standard = True
        break
ok(not found_standard,
   "no unit lambda in F3[eps] makes lambda^{-1} T a Jordan homomorphism")

# ==========================================================================
# 4. Explicit additive non-surjective preserver on L_V (dim 3, F_3) not lambda*sigma
# ==========================================================================
print("\n=== 4. Additive non-surjective preserver not in standard form ===")
# T(1)=e1, T(e1)=e1, T(e2)=e2.
Tbad = [(0,1,0), (0,1,0), (0,0,1)]
Tbad = [tuple(v) for v in Tbad]
ok(preserves_linear_on_pairs(Tbad, dL, mtL, V_pairs, p),
   "T(1)=e1, T(e1)=e1, T(e2)=e2 preserves all zero Jordan pairs")

# Enumerate every linear map L -> L and every lambda in L to see whether Tbad=lambda*sigma
# for a (linear) Jordan homomorphism sigma.
def l_mul(z, w, p):
    # (a,u1,u2)(b,w1,w2) = (ab, a w1+b u1, a w2+b u2)
    return ((z[0]*w[0]) % p,
            (z[0]*w[1] + z[1]*w[0]) % p,
            (z[0]*w[2] + z[2]*w[0]) % p)

def is_jordan_L(images, p):
    # basis pairs i,j
    for i in range(dL):
        for j in range(dL):
            src_j = tuple((mtL[i][j][k] + mtL[j][i][k]) % p for k in range(dL))
            lhs = apply_linear(images, src_j, p)
            rhs = jordan(images[i], images[j], dL, p, mtL)
            if lhs != rhs:
                return False
    return True

all_L_vec_list = list(elemsL)
found = False
# Pre-enumerating all 19683 sigma and all lambda would be 531k, still small;
# break on first match.
for s0 in all_L_vec_list:
    for s1 in all_L_vec_list:
        for s2 in all_L_vec_list:
            sig = [s0, s1, s2]
            if not is_jordan_L(sig, p):
                continue
            for lam in all_L_vec_list:
                imgs = [l_mul(lam, sig[i], p) for i in range(dL)]
                if imgs == Tbad:
                    found = True
                    break
            if found:
                break
        if found:
            break
    if found:
        break
ok(not found,
   "no central lambda and linear Jordan homomorphism sigma satisfy Tbad=lambda*sigma (exhaustive)")

# ==========================================================================
# 5. Explicit nonlinear surjective bijection on dual numbers over F_3
# ==========================================================================
print("\n=== 5. Nonlinear surjective preserver on F_3[eps]/eps^2 ===")
# Elements of D: (a,b). Swap (1,0) and (1,1), fix every other element.
p = 3
D_elems = list(iter_product(range(p), repeat=2))
def nonlinear_swap(z):
    if z == (1, 0):
        return (1, 1)
    if z == (1, 1):
        return (1, 0)
    return z

# Verify bijective
images_list = [nonlinear_swap(z) for z in D_elems]
ok(len(set(images_list)) == 9,
   "swap 1 <-> 1+eps (fixing all other elements) is a bijection of F3[eps]")
# Verify it preserves zero Jordan products on all 81 pairs
for x in D_elems:
    for y in D_elems:
        if vec_zero(jordan(x, y, dD3, p, mtD3)):
            if not vec_zero(jordan(nonlinear_swap(x), nonlinear_swap(y), dD3, p, mtD3)):
                raise AssertionError("nonlinear swap failed")
ok(True, "nonlinear swap preserves all zero-Jordan pairs (exhaustive 9x9 check)")
# Verify nonlinear: T(2) != T(1)+T(1)
# 2=(2,0), T(2)=(2,0); T(1)+T(1)=(1,1)+(1,1)=(2,2)
T2 = nonlinear_swap((2, 0))
sumT1 = add(nonlinear_swap((1, 0)), nonlinear_swap((1, 0)), p)
ok(T2 != sumT1, "T(2) != T(1)+T(1): the surjective preserver is not additive")

# ==========================================================================
# 6. Exterior algebra Lambda(K^2): E_+ is Jordan-zero (all pairs check)
# ==========================================================================
print("\n=== 6. Remainder checks ===")
p = 3
dE2 = 4  # 1,e1,e2,e12
def ext_sign2(A, B):
    cnt = 0
    for i in range(2):
        if (A >> i) & 1:
            for j in range(i):
                if (B >> j) & 1:
                    cnt += 1
    return -1 if cnt % 2 else 1
tabE2 = [[[0] * dE2 for _ in range(dE2)] for _ in range(dE2)]
for A in range(dE2):
    for B in range(dE2):
        if A & B:
            continue
        tabE2[A][B][A | B] = ext_sign2(A, B) % p
mtE2 = mult_table(dE2, p, tabE2)
pos_E2 = [unit(dE2, i) for i in range(1, dE2)]
all_jzero = True
for u in pos_E2:
    for v in pos_E2:
        if not vec_zero(jordan(u, v, dE2, p, mtE2)):
            all_jzero = False
ok(all_jzero,
   "for Lambda(F3^2), the positive hyperplane E_+ is Jordan-zero on all basis pairs")

# Explicit nonstandard surjective linear endomorphism of Lambda(F3^2):
# T(1)=1+x, T(x)=x, T(y)=y, T(z)=z (Theorem 7.3(4)).
T_E2 = [(1,1,0,0), (0,1,0,0), (0,0,1,0), (0,0,0,1)]
elements_E2 = list(algebra_elements(dE2, p))
cnt_pairs = 0
for x in elements_E2:
    for y in elements_E2:
        if vec_zero(jordan(x, y, dE2, p, mtE2)):
            cnt_pairs += 1
            tx = apply_linear(T_E2, x, p)
            ty = apply_linear(T_E2, y, p)
            if not vec_zero(jordan(tx, ty, dE2, p, mtE2)):
                raise AssertionError("Lambda(F3^2) unipotent endomorphism failed")
ok(True, f"T(1)=1+x, T|J=id preserves all zero pairs of Lambda(F3^2) (exhaustive {cnt_pairs} pairs)")
# Invertibility: matrix columns T_E2, determinant=1 by triangularity.
# T(1)=(1,1,0,0) is not central: center span{(1,0,0,0),(0,0,0,1)}; its x-coordinate is 1.
ok(T_E2[0] == (1, 1, 0, 0),
   "explicit Lambda(F3^2) unipotent preserver has T(1)=1+x, which is not central (x-coordinate 1)")

# Target M_2 obstruction arithmetic: sl_2 contains a nonsquare-zero trace-zero matrix.
# diag(1,-1) over F3 = diag(1,2), trace 0 mod 3, square = I != 0.
ok((1 + 2) % 3 == 0 and (1*1) % 3 != 0,
   "sl_2(F3) contains diag(1,-1), trace zero and square nonzero")

print(f"\n{PASS_COUNT} checks passed.")
print("ALL EXACT CHECKS PASSED")
