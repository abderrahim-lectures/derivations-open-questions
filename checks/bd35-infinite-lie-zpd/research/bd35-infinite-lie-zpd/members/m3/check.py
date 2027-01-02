#!/usr/bin/env python3
"""
Exact checker for member m3's BD-35 contribution.

All arithmetic is exact: rational numbers (Fraction) or prime fields F_p.
No floating point and no randomized steps.

It constructs the two-step nilpotent Lie algebras L_K from Section 5 of
proof.md for the explicitly listed subspaces K of Lambda^2(F^4), verifies
the restricted Pluecker polynomial q|_K, the span of decomposables D(K),
the dimensions of M'_L and span K'_L, the center, and the explicit
non-zpd certificates (lambda, phi, omega).  It runs the every-field
families K1,K2,K3 over Q, F_2, F_3, and the anisotropic families K2',K3'
over Q.
"""

from fractions import Fraction


class Field:
    def __init__(self, p=0):
        self.p = p  # p == 0 means Q, otherwise F_p

    def el(self, x):
        if self.p == 0:
            return Fraction(x)
        return int(x) % self.p

    def zero(self):
        return Fraction(0) if self.p == 0 else 0

    def one(self):
        return Fraction(1) if self.p == 0 else 1

    def is_zero(self, x):
        return x == 0

    def add(self, a, b):
        if self.p == 0:
            return a + b
        return (a + b) % self.p

    def sub(self, a, b):
        if self.p == 0:
            return a - b
        return (a - b) % self.p

    def neg(self, a):
        if self.p == 0:
            return -a
        return (-a) % self.p

    def mul(self, a, b):
        if self.p == 0:
            return a * b
        return (a * b) % self.p

    def inv(self, a):
        if self.p == 0:
            if a == 0:
                raise ZeroDivisionError
            return Fraction(1, 1) / a
        if a % self.p == 0:
            raise ZeroDivisionError
        return pow(a % self.p, self.p - 2, self.p)

    def name(self):
        return "Q" if self.p == 0 else f"F_{self.p}"


def rref(mat, field):
    A = [row[:] for row in mat]
    if not A:
        return [], []
    nrows = len(A)
    ncols = len(A[0])
    pivots = []
    r = 0
    for c in range(ncols):
        pr = None
        for i in range(r, nrows):
            if not field.is_zero(A[i][c]):
                pr = i
                break
        if pr is None:
            continue
        A[r], A[pr] = A[pr], A[r]
        inv = field.inv(A[r][c])
        A[r] = [field.mul(x, inv) for x in A[r]]
        for i in range(nrows):
            if i != r and not field.is_zero(A[i][c]):
                fac = A[i][c]
                A[i] = [field.sub(A[i][j], field.mul(fac, A[r][j]))
                        for j in range(ncols)]
        pivots.append(c)
        r += 1
        if r == nrows:
            break
    return A[:r], pivots


def rank(rows, field):
    if not rows:
        return 0
    R, piv = rref(rows, field)
    return len(piv)


def nullspace(mat, ncols, field):
    """Basis of {x in F^ncols : mat x = 0}."""
    A, piv = rref(mat, field)
    pivset = set(piv)
    free = [c for c in range(ncols) if c not in pivset]
    basis = []
    for fc in free:
        x = [field.zero()] * ncols
        x[fc] = field.one()
        # back substitution using RREF rows (k == pivot order)
        for row, pc in zip(A, piv):
            s = field.zero()
            for j in free:
                s = field.add(s, field.mul(row[j], x[j]))
            # row[pc] = 1 and other pivot columns are zero
            x[pc] = field.neg(s)
        basis.append(x)
    # Internal sanity checks: every returned vector is actually in the kernel,
    # and dim ker + rank = number of columns.
    for x in basis:
        for row in mat:
            val = field.zero()
            for j in range(ncols):
                val = field.add(val, field.mul(row[j], x[j]))
            assert field.is_zero(val), "nullspace: returned vector not in kernel"
    assert len(piv) + len(basis) == ncols, "nullspace: dimension count failed"
    return basis


def dot(u, v, field):
    s = field.zero()
    for a, b in zip(u, v):
        s = field.add(s, field.mul(a, b))
    return s


def vadd(u, v, field):
    return [field.add(a, b) for a, b in zip(u, v)]


def vscale(a, v, field):
    return [field.mul(a, b) for b in v]


# Lambda^2(F^4) coordinates in the order e12,e13,e14,e23,e24,e34.
PAIR4 = [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)]
PAIR4_INDEX = {p: i for i, p in enumerate(PAIR4)}


def qvec(v, field):
    """Pluecker q(v) = v12*v34 - v13*v24 + v14*v23."""
    a12, a13, a14, a23, a24, a34 = v
    return field.add(
        field.sub(field.mul(a12, a34), field.mul(a13, a24)),
        field.mul(a14, a23),
    )


def q_polynomial(kbasis, field):
    """Return dict (i,j) -> coeff of q(sum_i t_i kbasis[i]), as a polynomial."""
    k = len(kbasis)
    poly = {}
    for i in range(k):
        val = qvec(kbasis[i], field)
        if not field.is_zero(val):
            poly[(i, i)] = field.add(poly.get((i, i), field.zero()), val)
    for i in range(k):
        for j in range(i + 1, k):
            s = vadd(kbasis[i], kbasis[j], field)
            val = field.sub(
                field.sub(qvec(s, field), qvec(kbasis[i], field)),
                qvec(kbasis[j], field),
            )
            if not field.is_zero(val):
                poly[(i, j)] = field.add(poly.get((i, j), field.zero()), val)
    return poly


def expected_poly(entries, field):
    out = {}
    for key, coeff in entries.items():
        val = field.el(coeff)
        if not field.is_zero(val):
            out[key] = val
    return out


def is_positive_diagonal_sum_squares(poly, k, field):
    """Over Q: q|_K = sum_i t_i^2 exactly (coefficients 1)."""
    if field.p != 0:
        return False
    expected = {(i, i): Fraction(1) for i in range(k)}
    return poly == expected


class QuotientMap:
    """Canonical projection Lambda^2(F^4) -> Lambda^2(F^4)/K."""

    def __init__(self, kbasis, field):
        self.field = field
        self.kbasis = kbasis
        self.R, self.piv = rref(kbasis, field)
        pivset = set(self.piv)
        self.nonpiv = [c for c in range(6) if c not in pivset]
        # sanity: dimension of quotient is 6-dimK
        assert len(self.nonpiv) == 6 - len(kbasis)

    def reduce(self, x):
        f = self.field
        y = x[:]
        for row, p in zip(self.R, self.piv):
            coeff = y[p]
            if not f.is_zero(coeff):
                y = [f.sub(y[j], f.mul(coeff, row[j])) for j in range(6)]
        for p in self.piv:
            assert f.is_zero(y[p])
        return [y[j] for j in self.nonpiv]


def build_LK(kbasis, field):
    """Construct structure constants of L_K = (Lambda^2 V / K) + V."""
    f = field
    w = 6 - len(kbasis)
    n = w + 4
    qmap = QuotientMap(kbasis, field)
    bidx = {p: i for i, p in enumerate(PAIR4)}

    # bracket[a][b] = vector in L (length n) for basis elements a,b of L.
    bracket = [[[f.zero()] * n for _ in range(n)] for _ in range(n)]

    def set_br(a, b, vec):
        bracket[a][b] = vec
        bracket[b][a] = [f.neg(x) for x in vec]

    # V basis indices are w, w+1, w+2, w+3.
    for i in range(4):
        for j in range(i + 1, 4):
            x = [f.zero()] * 6
            x[bidx[(i, j)]] = f.one()
            red = qmap.reduce(x)
            vec = [f.zero()] * n
            for p, val in enumerate(red):
                vec[p] = val
            set_br(w + i, w + j, vec)
    # Brackets with a W basis element are zero (initialized).
    return n, w, bracket, qmap


def wedge_pairs(n):
    pairs = [(a, b) for a in range(n) for b in range(a + 1, n)]
    idx = {p: i for i, p in enumerate(pairs)}
    return pairs, idx


def vector_from_wedges(coeffs, pairs, n):
    v = [0] * (n * (n - 1) // 2)
    for val, pos in coeffs:
        v[pos] = val
    return v


def embed_L2V(v6, w, n, pairs, pidx, field):
    """Embed a 2-vector on V (the last 4 basis elements) into Lambda^2 L."""
    out = [field.zero()] * (n * (n - 1) // 2)
    for idx, (i, j) in enumerate(PAIR4):
        out[pidx[(w + i, w + j)]] = v6[idx]
    return out


def analyze_example(name, kbasis_vecs, expected_q_entries, d_indices,
                    lam_vec, omega_vec, field, anisotropic_sum_squares=False):
    f = field
    kbasis = [[f.el(x) for x in v] for v in kbasis_vecs]
    k = len(kbasis)

    poly = q_polynomial(kbasis, f)
    exp = expected_poly(expected_q_entries, f)
    assert poly == exp, f"{name} over {f.name()}: q|K mismatch: {poly} != {exp}"

    if anisotropic_sum_squares:
        assert is_positive_diagonal_sum_squares(poly, k, f), \
            f"{name}: expected positive-definite sum of squares over Q"
        d_basis = []
    else:
        d_basis = [kbasis[i] for i in d_indices]

    # Every d-basis vector must be decomposable.
    for dv in d_basis:
        assert f.is_zero(qvec(dv, f)), f"{name}: D(K) generator not isotropic"

    n, w, bracket, qmap = build_LK(kbasis, f)
    pairs, pidx = wedge_pairs(n)
    nw = len(pairs)

    # Verify L_K is two-step nilpotent: W central and brackets lie in W.
    for a in range(w):
        for b in range(n):
            assert all(f.is_zero(x) for x in bracket[a][b]), \
                f"{name}: W not central"
    for a in range(n):
        for b in range(n):
            for coord in range(w, n):
                assert f.is_zero(bracket[a][b][coord]), \
                    f"{name}: bracket not in W"

    # Center: find v in V with [v,V]=0.  The full center is W plus this kernel.
    # Equations in 4 unknowns: for each j in 0..3 and each W coordinate p,
    # sum_i (v_i coeff) * bracket[w+i][w+j][p] = 0.
    center_mat = []
    for j in range(4):
        for pcoord in range(w):
            row = [f.zero()] * 4
            for i in range(4):
                row[i] = bracket[w + i][w + j][pcoord]
            center_mat.append(row)
    center_extra = nullspace(center_mat, 4, f)
    assert len(center_extra) == 0, f"{name}: unexpected center beyond W"
    center_dim = w

    # M'_L = kernel of the bracket map Lambda^2 L -> L.
    bmat = [[f.zero()] * nw for _ in range(n)]
    for col, (a, b) in enumerate(pairs):
        br = bracket[a][b]
        for row in range(n):
            bmat[row][col] = br[row]
    M_basis = nullspace(bmat, nw, f)
    M_dim = len(M_basis)

    # S = W wedge L + span D(K).  By Lemma 5.1, S = span K'_L.
    S_gens = []
    for wi in range(w):
        for l in range(n):
            if wi == l:
                continue
            a, b = (wi, l) if wi < l else (l, wi)
            vec = [f.zero()] * nw
            vec[pidx[(a, b)]] = f.one()
            S_gens.append(vec)
    for dv in d_basis:
        S_gens.append(embed_L2V(dv, w, n, pairs, pidx, f))
    S_dim = rank(S_gens, f)

    # Every S generator lies in M' (it is a commuting wedge).
    for vec in S_gens:
        # compute bracket of vec by linear combination
        out = [f.zero()] * n
        for col, coeff in enumerate(vec):
            if not f.is_zero(coeff):
                a, b = pairs[col]
                for row in range(n):
                    out[row] = f.add(out[row], f.mul(coeff, bracket[a][b][row]))
        assert all(f.is_zero(x) for x in out), f"{name}: S generator not in M'"
    assert S_dim <= M_dim

    # Explicit certificate lambda, omega, phi.
    lam = [f.el(x) for x in lam_vec]
    omega = [f.el(x) for x in omega_vec]
    assert all(f.is_zero(x) for x in qmap.reduce(omega)), \
        f"{name}: omega not in K"
    assert not f.is_zero(dot(lam, omega, f)), f"{name}: lambda(omega)=0"
    for dv in d_basis:
        assert f.is_zero(dot(lam, dv, f)), f"{name}: lambda not vanish on D(K)"

    # phi on Lambda^2 L: nonzero only on V-V wedges, given by lambda.
    phi = [f.zero()] * nw
    for idx, (i, j) in enumerate(PAIR4):
        phi[pidx[(w + i, w + j)]] = lam[idx]
    for vec in S_gens:
        assert f.is_zero(dot(phi, vec, f)), f"{name}: phi not vanish on S"
    omega_L = embed_L2V(omega, w, n, pairs, pidx, f)
    assert f.is_zero(dot(phi, omega_L, f)) is False, f"{name}: phi(omega)=0"
    # omega is in M' (bracket zero)
    out = [f.zero()] * n
    for col, coeff in enumerate(omega_L):
        if not f.is_zero(coeff):
            a, b = pairs[col]
            for row in range(n):
                out[row] = f.add(out[row], f.mul(coeff, bracket[a][b][row]))
    assert all(f.is_zero(x) for x in out), f"{name}: omega not in M'"

    return {
        "name": name,
        "field": f.name(),
        "dim_L": n,
        "dim_W": w,
        "center_dim": center_dim,
        "M_dim": M_dim,
        "S_dim": S_dim,
        "defect": M_dim - S_dim,
        "dim_K": k,
        "spanD_dim": len(d_basis),
    }


def main():
    # Self-test of the nullspace routine on the augmented equation x+y=0.
    for p in [0, 2, 3]:
        ftest = Field(p)
        ns_test = nullspace([[ftest.one(), ftest.one()]], 2, ftest)
        assert len(ns_test) == 1

    # Coordinate helpers for vectors in Lambda^2(F^4): order 12,13,14,23,24,34.
    # Indices i,j here are the classical labels 1..4.
    def e(i, j):
        v = [0] * 6
        a, b = sorted((i, j))
        v[PAIR4_INDEX[(a - 1, b - 1)]] = 1
        return v

    def addv(*vs):
        out = [0] * 6
        for v in vs:
            out = [a + b for a, b in zip(out, v)]
        return out

    def negv(v):
        return [-a for a in v]

    # K1 = span{e12+e34}
    K1 = [addv(e(1, 2), e(3, 4))]
    # K2 = span{e12, e13+e24}
    K2 = [e(1, 2), addv(e(1, 3), e(2, 4))]
    # K3 = span{e12, e13, e14+e23}
    K3 = [e(1, 2), e(1, 3), addv(e(1, 4), e(2, 3))]
    # K2' = span{e12+e34, e13-e24}
    K2p = [addv(e(1, 2), e(3, 4)), addv(e(1, 3), negv(e(2, 4)))]
    # K3' = span{e12+e34, e14+e23, e13-e24}
    K3p = [addv(e(1, 2), e(3, 4)), addv(e(1, 4), e(2, 3)),
           addv(e(1, 3), negv(e(2, 4)))]

    # lambda vectors (coordinates 12,13,14,23,24,34)
    lam1 = [1, 0, 0, 0, 0, 0]
    lam2 = [0, 1, 0, 0, 0, 0]
    lam3 = [0, 0, 1, 0, 0, 0]
    lam2p = [1, 0, 0, 0, 0, 0]
    lam3p = [1, 0, 0, 0, 0, 0]

    omega1 = K1[0]
    omega2 = K2[1]
    omega3 = K3[2]
    omega2p = K2p[0]
    omega3p = K3p[0]

    results = []
    for p in [0, 2, 3]:
        f = Field(p)
        # K1: q = a^2 ; D(K1)=0
        results.append(analyze_example(
            "K1", K1, {(0, 0): 1}, [], lam1, omega1, f))
        # K2: q = -b^2 ; D(K2)=span{k0}
        results.append(analyze_example(
            "K2", K2, {(1, 1): -1}, [0], lam2, omega2, f))
        # K3: q = c^2 ; D(K3)=span{k0,k1}
        results.append(analyze_example(
            "K3", K3, {(2, 2): 1}, [0, 1], lam3, omega3, f))

    f = Field(0)  # Q
    # K2': q = a^2+b^2 anisotropic over Q ; D=0
    results.append(analyze_example(
        "K2p", K2p, {(0, 0): 1, (1, 1): 1}, [], lam2p, omega2p, f,
        anisotropic_sum_squares=True))
    # K3': q = a^2+b^2+c^2 anisotropic over Q ; D=0
    results.append(analyze_example(
        "K3p", K3p, {(0, 0): 1, (1, 1): 1, (2, 2): 1}, [], lam3p, omega3p, f,
        anisotropic_sum_squares=True))

    print("Exact certificates for L_K (all non-zpd):")
    print(f"{'K':>4} {'field':>5} {'dimL':>5} {'dimW':>5} {'dimZ':>5} "
          f"{'dimM':>5} {'dimS':>5} {'defect':>6} {'dimK':>5} {'spanD':>5}")
    for r in results:
        print(f"{r['name']:>4} {r['field']:>5} {r['dim_L']:>5} "
              f"{r['dim_W']:>5} {r['center_dim']:>5} {r['M_dim']:>5} "
              f"{r['S_dim']:>5} {r['defect']:>6} {r['dim_K']:>5} "
              f"{r['spanD_dim']:>5}")
        assert r["dim_L"] == 10 - r["dim_K"]
        assert r["center_dim"] == r["dim_W"]
        assert r["defect"] == r["M_dim"] - r["S_dim"]
        assert r["defect"] == r["dim_K"] - r["spanD_dim"]
        assert r["defect"] > 0
        assert r["spanD_dim"] == r["S_dim"] - (r["dim_L"] * r["dim_W"] -
              r["dim_W"] * (r["dim_W"] + 1) // 2)

    print("\nAll exact certificate checks passed.")


if __name__ == "__main__":
    main()
