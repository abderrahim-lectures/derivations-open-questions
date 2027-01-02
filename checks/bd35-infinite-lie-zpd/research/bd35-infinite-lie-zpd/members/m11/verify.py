#!/usr/bin/env python3
"""Independent exact checker for the BD-35 m11 field-dependent example.

Run from this directory:
    python3 verify.py

Only integer arithmetic in prime subfields and explicitly constructed fields
F_(2^m) is used.  There is no floating point, randomness, or third-party
import.  The mathematical proof is in proof.md; this script checks the Lie
identity, the exhaustive F_2 certificate, the root-forcing argument on all
relevant F_4 projective commuting pairs, an exhaustive F_8 negative scan,
and the positive spanning certificates over F_4 and F_16.
"""
from itertools import product
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
CERT = json.loads((HERE / "certificate.json").read_text())
N = 5
WEDGES = [tuple(w) for w in CERT["wedge_order"]]
WINDEX = {w: i for i, w in enumerate(WEDGES)}


class GF2m:
    """F_(2^m) = F_2[t]/(modulus), with polynomial-basis integer encoding."""
    def __init__(self, m, modulus):
        self.m = m
        self.q = 1 << m
        self.modulus = modulus
        self.mask = self.q - 1
        assert modulus & self.q

    def zero(self): return 0
    def one(self): return 1
    def add(self, a, b): return a ^ b
    def sub(self, a, b): return a ^ b
    def neg(self, a): return a
    def mul(self, a, b):
        result = 0
        while b:
            if b & 1:
                result ^= a
            b >>= 1
            a <<= 1
            if a & self.q:
                a ^= self.modulus
        return result & self.mask
    def pow(self, a, e):
        result = 1
        while e:
            if e & 1:
                result = self.mul(result, a)
            a = self.mul(a, a)
            e >>= 1
        return result
    def inv(self, a):
        assert a != 0
        return self.pow(a, self.q - 2)
    def div(self, a, b): return self.mul(a, self.inv(b))
    def is_zero(self, a): return a == 0
    def elements(self): return range(self.q)


FIELDS = {
    2: GF2m(1, 0b11),       # t+1
    4: GF2m(2, 0b111),      # t^2+t+1
    8: GF2m(3, 0b1011),     # t^3+t+1
    16: GF2m(4, 0b10011),   # t^4+t+1
}


def add(F, *values):
    out = 0
    for value in values:
        out = F.add(out, value)
    return out


def vadd(F, u, v): return [F.add(a, b) for a, b in zip(u, v)]
def vscale(F, a, u): return [F.mul(a, b) for b in u]
def dot(F, u, v): return add(F, *[F.mul(a, b) for a, b in zip(u, v)])


def rref(F, rows, ncols):
    A = [list(row) for row in rows]
    pivots = []
    r = 0
    for c in range(ncols):
        if r == len(A):
            break
        pivot = next((i for i in range(r, len(A)) if A[i][c]), None)
        if pivot is None:
            continue
        A[r], A[pivot] = A[pivot], A[r]
        inv = F.inv(A[r][c])
        A[r] = [F.mul(inv, a) for a in A[r]]
        for i in range(len(A)):
            if i != r and A[i][c]:
                factor = A[i][c]
                A[i] = [F.sub(a, F.mul(factor, b)) for a, b in zip(A[i], A[r])]
        pivots.append(c)
        r += 1
    return A, pivots


def rank(F, rows, ncols): return len(rref(F, rows, ncols)[1])


def nullspace(F, rows, ncols):
    A, pivots = rref(F, rows, ncols)
    pivot_set = set(pivots)
    result = []
    for free in (c for c in range(ncols) if c not in pivot_set):
        v = [0] * ncols
        v[free] = 1
        for i, pivot in enumerate(pivots):
            v[pivot] = F.neg(A[i][free])
        result.append(v)
    return result


def span(F, rows, ncols):
    A, pivots = rref(F, rows, ncols)
    return A[:len(pivots)]


def member(F, v, basis, ncols):
    return rank(F, basis, ncols) == rank(F, basis + [v], ncols)


def unit(i, n=N):
    return [1 if j == i else 0 for j in range(n)]


def wedge_unit(pair):
    v = [0] * len(WEDGES)
    v[WINDEX[tuple(pair)]] = 1
    return v


class Lie:
    def __init__(self, F):
        self.F = F
        self.B = [[[0] * N for _ in range(N)] for _ in range(N)]
        for rec in CERT["nonzero_brackets"]:
            i, j = rec["pair"]
            value = list(rec["value"])
            self.B[i][j] = value
            self.B[j][i] = value  # minus equals plus in characteristic 2
        self.wedge_bracket = [[0] * len(WEDGES) for _ in range(N)]
        for j, (i, k) in enumerate(WEDGES):
            for ell in range(N):
                self.wedge_bracket[ell][j] = self.B[i][k][ell]

    def bracket(self, x, y):
        F = self.F
        out = [0] * N
        for i in range(N):
            for j in range(N):
                coeff = F.mul(x[i], y[j])
                if coeff:
                    for k in range(N):
                        out[k] = F.add(out[k], F.mul(coeff, self.B[i][j][k]))
        return out

    def bracket_formula(self, x, y):
        """The coordinate formula proved in proof.md."""
        F = self.F
        a, b, c, d = x[:4]
        e, f, g, h = y[:4]
        B0 = add(F, F.mul(a, F.add(g, h)), F.mul(e, F.add(c, d)),
                 F.mul(b, h), F.mul(d, f))
        B1 = add(F, F.mul(a, h), F.mul(d, e), F.mul(b, g), F.mul(c, f))
        B4 = add(F, F.mul(c, h), F.mul(d, g))
        return [B0, B1, 0, 0, B4]

    def wedge(self, x, y):
        F = self.F
        return [F.sub(F.mul(x[i], y[j]), F.mul(x[j], y[i])) for i, j in WEDGES]

    def ad_matrix(self, x):
        columns = [self.bracket(x, unit(j)) for j in range(N)]
        return [[columns[j][i] for j in range(N)] for i in range(N)]

    def M_basis(self):
        return nullspace(self.F, self.wedge_bracket, len(WEDGES))

    def check_lie(self):
        for i in range(N):
            assert not any(self.B[i][i]), ("nonalternating", i)
            for j in range(N):
                assert self.B[i][j] == self.B[j][i], ("antisymmetry", i, j)
        basis = [unit(i) for i in range(N)]
        for i in range(N):
            for j in range(N):
                for k in range(N):
                    terms = [self.bracket(self.bracket(basis[i], basis[j]), basis[k]),
                             self.bracket(self.bracket(basis[k], basis[i]), basis[j]),
                             self.bracket(self.bracket(basis[j], basis[k]), basis[i])]
                    total = [add(self.F, terms[0][ell], terms[1][ell], terms[2][ell])
                             for ell in range(N)]
                    assert not any(total), ("Jacobi", i, j, k, total)
        # Both sides are bilinear, so basis-pair equality proves the formula.
        for i in range(N):
            for j in range(N):
                assert self.bracket(basis[i], basis[j]) == self.bracket_formula(basis[i], basis[j])

    def bracket_span(self, U, V):
        return span(self.F, [self.bracket(u, v) for u in U for v in V], N)


def phi_value(F, x, y):
    return F.add(F.mul(x[0], y[2]), F.mul(x[2], y[0]))


def projective_points(F, n=N):
    """Canonical nonzero vectors: first nonzero coordinate normalized to 1."""
    for i in range(n):
        for tail in product(F.elements(), repeat=n - i - 1):
            yield [0] * i + [1] + list(tail)


def find_root(F):
    return next((r for r in F.elements() if add(F, F.mul(r, r), r, 1) == 0), None)


def forced_root(F, x, y):
    """The root constructed in the two cases of the negative proof."""
    assert phi_value(F, x, y) != 0
    c = x[2]
    if c:
        r = F.div(x[3], c)
    else:
        assert x[0] != 0 and y[2] != 0 and x[3] == 0
        r = F.div(x[1], x[0])
    assert add(F, F.mul(r, r), r, 1) == 0, (x, y, r)
    return r


def scan_projective_commuting(L, check_negative=False, check_forced_root=False):
    """Scan every commuting pair up to a nonzero scalar in the first argument.

    For fixed x, every y commuting with x is a linear combination of the
    returned kernel basis.  phi(x,y) is linear in y.  Normalizing x changes
    phi only by a nonzero scalar, so this scan is exhaustive for vanishing.
    """
    F = L.F
    points = kernel_pairs = nonzero_phi = 0
    for x in projective_points(F):
        points += 1
        kernel = nullspace(F, L.ad_matrix(x), N)
        for y in kernel:
            assert not any(L.bracket(x, y))
            kernel_pairs += 1
            value = phi_value(F, x, y)
            if value:
                nonzero_phi += 1
                if check_forced_root:
                    forced_root(F, x, y)
            if check_negative:
                assert value == 0, ("negative certificate fails", x, y, value)
    return points, kernel_pairs, nonzero_phi


def positive_certificate(L):
    """Verify the seven-wedge spanning certificate when a root exists."""
    F = L.F
    r = find_root(F)
    assert r is not None
    rp = F.add(r, 1)
    assert F.mul(r, rp) == 1 and F.mul(rp, rp) == r
    xu = [0, 0, 1, r, 0]
    yu = [rp, 1, 0, 0, 0]
    xv = [0, 0, 1, rp, 0]
    yv = [r, 1, 0, 0, 0]
    assert not any(L.bracket(xu, yu)), "u pair does not commute"
    assert not any(L.bracket(xv, yv)), "v pair does not commute"
    u = L.wedge(xu, yu)
    v = L.wedge(xv, yv)
    expected_u = [0] * 10
    expected_v = [0] * 10
    for pair, value in [((0, 2), rp), ((0, 3), 1), ((1, 2), 1), ((1, 3), r)]:
        expected_u[WINDEX[pair]] = value
    for pair, value in [((0, 2), r), ((0, 3), 1), ((1, 2), 1), ((1, 3), rp)]:
        expected_v[WINDEX[pair]] = value
    assert u == expected_u and v == expected_v

    eta = vadd(F, u, v)
    expected_eta = vadd(F, wedge_unit((0, 2)), wedge_unit((1, 3)))
    assert eta == expected_eta
    omega = vadd(F, u, vscale(F, r, eta))
    assert omega == CERT["negative_certificate"]["omega"]
    # Equivalent decomposition directly in the two commuting wedges u,v.
    assert omega == vadd(F, vscale(F, rp, u), vscale(F, r, v))

    coordinate_pairs = [tuple(p) for p in CERT["positive_certificate"]["coordinate_commuting_wedges"]]
    coordinate = []
    for i, j in coordinate_pairs:
        assert not any(L.bracket(unit(i), unit(j)))
        coordinate.append(wedge_unit((i, j)))
    w01 = wedge_unit((0, 1))
    assert not any(L.bracket(unit(0), unit(1)))
    # These are themselves seven independent commuting wedges.
    actual = [coordinate[1], coordinate[2], coordinate[3], coordinate[4], u, v, w01]
    assert rank(F, actual, 10) == 7
    # Equivalently, display a basis of M' explicitly contained in span K'.
    kernel_basis = coordinate + [eta, omega]
    assert len(kernel_basis) == 7 and rank(F, kernel_basis, 10) == 7
    for w in kernel_basis:
        assert not any(dot(F, row, w) for row in L.wedge_bracket)
    assert len(L.M_basis()) == 7

    if F.q == 4:
        pos = CERT["positive_certificate"]
        assert xu == pos["u_pair_gf4"]["x"] and yu == pos["u_pair_gf4"]["y"]
        assert xv == pos["v_pair_gf4"]["x"] and yv == pos["v_pair_gf4"]["y"]
        assert u == pos["u_pair_gf4"]["wedge"]
        assert v == pos["v_pair_gf4"]["wedge"]
    return r, len(L.M_basis()), rank(F, actual, 10)


def structural_checks(L):
    F = L.F
    identity = [unit(i) for i in range(N)]
    derived = L.bracket_span(identity, identity)
    assert len(derived) == 3
    assert not L.bracket_span(derived, derived), "not solvable"
    lower_dims = []
    U = identity
    for _ in range(2, 8):
        U = L.bracket_span(identity, U)
        lower_dims.append(len(U))
        assert member(F, unit(0), U, N), "e0 dropped out of lower central series"
    assert lower_dims == [3, 2, 2, 2, 2, 2]
    center_rows = []
    for j in range(N):
        for k in range(N):
            center_rows.append([L.B[i][j][k] for i in range(N)])
    center = nullspace(F, center_rows, N)
    assert center == [unit(4)]
    return len(derived), lower_dims, len(center)


def main():
    algebras = {q: Lie(F) for q, F in FIELDS.items()}
    for q, L in algebras.items():
        L.check_lie()
    print("Lie/alternating/Jacobi and bracket formula: passed over F2, F4, F8, F16")

    L2 = algebras[2]
    derived_dim, lower_dims, center_dim = structural_checks(L2)
    print("structure: derived dim", derived_dim, "lower central dims", lower_dims,
          "center dim", center_dim, "(solvable, non-nilpotent)")

    phi = CERT["negative_certificate"]["phi"]
    omega = CERT["negative_certificate"]["omega"]
    assert phi == [0, 1, 0, 0, 0, 0, 0, 0, 0, 0]
    assert dot(FIELDS[2], phi, omega) == 1
    assert not any(dot(FIELDS[2], row, omega) for row in L2.wedge_bracket)
    commuting_rows = []
    ordered = commuting = 0
    for x in product(FIELDS[2].elements(), repeat=N):
        for y in product(FIELDS[2].elements(), repeat=N):
            ordered += 1
            assert L2.bracket(x, y) == L2.bracket_formula(x, y)
            if not any(L2.bracket(x, y)):
                commuting += 1
                assert phi_value(FIELDS[2], x, y) == 0, (x, y)
                commuting_rows.append(L2.wedge(x, y))
    assert ordered == CERT["negative_certificate"]["F2_ordered_pairs_exhaustively_checked"]
    assert commuting == CERT["negative_certificate"]["F2_commuting_ordered_pairs"]
    dim_M2 = len(L2.M_basis())
    dim_K2 = rank(FIELDS[2], commuting_rows, 10)
    assert (dim_M2, dim_K2) == (7, 5)
    print("F2 negative certificate: ordered pairs", ordered, "commuting", commuting,
          "dim M'", dim_M2, "dim span K'", dim_K2, "phi(omega)=1")

    # Over F4 every nonzero phi value on a commuting pair constructs a root,
    # exactly as in the two-case algebraic proof.
    p4, k4, nz4 = scan_projective_commuting(algebras[4], check_forced_root=True)
    expected4 = CERT["exact_spot_checks"]["F4"]
    assert (p4, k4, nz4) == (expected4["projective_points"],
                             expected4["commuting_kernel_basis_pairs"],
                             expected4["phi_nonzero_commuting_pairs"])
    print("F4 root-forcing scan: projective points", p4, "kernel basis pairs", k4,
          "nonzero phi pairs", nz4, "; every nonzero case gave r^2+r+1=0")

    # F8 has no root; the scan covers all commuting pairs up to scalar in x.
    assert find_root(FIELDS[8]) is None
    p8, k8, nz8 = scan_projective_commuting(algebras[8], check_negative=True)
    expected8 = CERT["exact_spot_checks"]["F8"]
    assert (p8, k8, nz8) == (expected8["projective_points"],
                             expected8["commuting_kernel_basis_pairs"], 0)
    print("F8 negative scan: projective points", p8, "kernel basis pairs", k8,
          "nonzero phi pairs", nz8)

    for q in (4, 16):
        r, dim_M, positive_rank = positive_certificate(algebras[q])
        assert (dim_M, positive_rank) == (7, 7)
        print(f"F{q} positive certificate: root encoding {r}, dim M'={dim_M}, "
              f"independent commuting wedges={positive_rank}")

    assert find_root(FIELDS[2]) is None and find_root(FIELDS[4]) is not None
    assert find_root(FIELDS[8]) is None and find_root(FIELDS[16]) is not None
    print("ALL EXACT CHECKS PASSED")


if __name__ == "__main__":
    main()
