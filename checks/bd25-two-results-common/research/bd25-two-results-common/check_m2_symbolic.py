"""Symbolic certificate for the pencil theorem on M_2(F), char(F) != 2.

We consider additive f: M_2(F) -> M_2(F) and d = ad_a for a non-scalar a.
The condition is

    (P_t)   [f(x), d(x)] + t [d(f(x)), x] = 0   for all x in M_2(F).

Step 1 (additive-to-linear reduction, checked separately in check_bd25.py):
over any field F with char(F) != 2, any additive solution of (P_t) splits as
f = L + mu, where L is F-linear, L satisfies (P_t), and mu is an additive map
into the center F*I.  Thus it suffices to classify F-linear solutions.

Step 2 (companion normal form): every non-scalar a in M_2(F), char(F) != 2,
is similar either to E_12 (non-scalar nilpotent) or to the companion matrix
a_kappa = [[0, kappa], [1, 0]] with kappa != 0.  Similarity conjugates f and
preserves solution dimensions.

Step 3 (evaluation reduction): each entry of (P_t) is a homogeneous quadratic
form in the four entries of x.  A homogeneous quadratic form vanishes on all
of F^4 iff it vanishes at the four basis matrices and at the six sums
E_i + E_j (i < j).  This gives 40 linear equations in the 16 unknown entries
of f(E_ij), valid in every characteristic.

Step 4 (four explicit minors in the companion case, three in the nilpotent
case): the script computes the determinants exactly with SymPy and checks
their factorizations.  Nonzero minors force rank >= 12 (nullity <= 4) for
t not in {0,1}, and rank >= 11 (nullity <= 5) for t = 0 and t = 1.  Central
additive maps have dimension 4 (or 2 over F_p? no: for F-linear maps, the
space of maps x -> phi(x) I, phi linear functional, has dimension 4), and the
5-dimensional standard spaces span{d}+central and span{id}+central are always
contained in the kernel, so equality of dimensions gives the classification.

For the nilpotent case a = E_12 the matrix entries are integers; the minors
below are nonzero constants (up to powers of 2) for t = 0, 1, and nonzero
polynomials in t for t not in {0,1}, so every characteristic != 2 works.
"""

import sympy as sp

kappa, t = sp.symbols('kappa t')
CS = sp.symbols('c0:16')


def matmul(A, B):
    return [[sum(A[i][m] * B[m][j] for m in range(2)) for j in range(2)] for i in range(2)]


def msub(A, B):
    return [[A[i][j] - B[i][j] for j in range(2)] for i in range(2)]


def comm(A, B):
    return msub(matmul(A, B), matmul(B, A))


def build_matrix(t_spec, a):
    """Return the 40 x 16 equation matrix for a given 2x2 matrix a.

    Row index = point_index * 4 + entry_index, where points are
    e0,e1,e2,e3,e0+e1,e0+e2,e0+e3,e1+e2,e1+e3,e2+e3 and entries are
    11,12,21,22.  Column index k*4 + r*2 + s is the (r,s) entry of f(e_k).
    """
    pts = []
    for k in range(4):
        v = [0] * 4
        v[k] = 1
        pts.append(v)
    for i in range(4):
        for j in range(i + 1, 4):
            v = [0] * 4
            v[i] = 1
            v[j] = 1
            pts.append(v)
    rows = []
    for xv in pts:
        X = [[xv[0], xv[1]], [xv[2], xv[3]]]
        DX = comm(a, X)
        FX = [[0, 0], [0, 0]]
        idx = 0
        for k in range(4):
            F = [[CS[idx], CS[idx + 1]], [CS[idx + 2], CS[idx + 3]]]
            idx += 4
            if xv[k]:
                for i in range(2):
                    for j in range(2):
                        FX[i][j] += xv[k] * F[i][j]
        DFX = comm(a, FX)
        expr = comm(FX, DX)
        if t_spec is not None:
            e2 = comm(DFX, X)
            expr = [[expr[i][j] + t_spec * e2[i][j] for j in range(2)] for i in range(2)]
        for i in range(2):
            for j in range(2):
                rows.append([sp.expand(sp.diff(expr[i][j], CS[l])) for l in range(16)])
    return rows


def minor(rows, rlist, clist):
    M = sp.Matrix([[rows[i][j] for j in clist] for i in rlist])
    return sp.factor(M.det())


def main():
    print("BD-25 symbolic certificate for M_2(F), char(F) != 2")
    print("Step 1: additive reduction checked in check_bd25.py (m12 lemma).")
    print("Step 2-3: similarity to companion/nilpotent and 40x16 homogeneous quadratic system.")
    print()

    # Non-nilpotent companion matrix [[0,kappa],[1,0]], kappa != 0.
    a_comp = [[0, kappa], [1, 0]]
    rows = build_matrix(t, a_comp)
    rows0 = build_matrix(sp.Integer(0), a_comp)
    rows1 = build_matrix(sp.Integer(1), a_comp)

    G1_ROWS = [1, 0, 17, 4, 5, 6, 8, 9, 10, 13, 12, 33]
    G2_ROWS = [1, 0, 18, 4, 5, 6, 8, 9, 10, 13, 12, 34]
    G_COLS = [0, 1, 2, 4, 5, 6, 8, 9, 10, 12, 13, 14]
    T0_ROWS = [1, 0, 17, 21, 5, 6, 33, 9, 10, 13, 12]
    T0_COLS = [0, 1, 2, 4, 5, 6, 8, 9, 10, 12, 13]
    T1_ROWS = [16, 3, 17, 4, 20, 5, 8, 9, 32, 12, 33]
    T1_COLS = [0, 1, 2, 4, 5, 6, 8, 9, 10, 13, 14]

    d_g1 = minor(rows, G1_ROWS, G_COLS)
    d_g2 = minor(rows, G2_ROWS, G_COLS)
    d_t0 = minor(rows0, T0_ROWS, T0_COLS)
    d_t1 = minor(rows1, T1_ROWS, T1_COLS)
    print("Companion a=[[0,kappa],[1,0]], kappa != 0:")
    print("  G1 determinant:", d_g1)
    print("  G2 determinant:", d_g2)
    print("  t=0 determinant:", d_t0)
    print("  t=1 determinant:", d_t1)
    assert sp.expand(d_g1 - 64 * kappa**7 * t**2 * (t - 1)**4 * (2 * t - 1)**2) == 0
    assert sp.expand(d_g2 - 64 * kappa**5 * t**2 * (t - 1)**4) == 0
    assert sp.expand(d_t0 + 32 * kappa**7) == 0
    assert sp.expand(d_t1 - 16 * kappa**6) == 0
    print("  all four identities verified exactly over Z[kappa,t]")
    print()

    # Nilpotent matrix E_12.
    a_nil = [[0, 1], [0, 0]]
    rows = build_matrix(t, a_nil)
    rows0 = build_matrix(sp.Integer(0), a_nil)
    rows1 = build_matrix(sp.Integer(1), a_nil)

    N1_ROWS = [1, 21, 3, 17, 29, 5, 8, 9, 10, 13, 37, 12]
    N_COLS = [0, 1, 2, 4, 5, 6, 8, 9, 10, 12, 13, 14]
    N0_ROWS = [1, 21, 3, 17, 29, 16, 37, 9, 10, 13, 12]
    N0_COLS = [0, 1, 2, 4, 5, 6, 8, 9, 10, 12, 14]
    NN_ROWS = [20, 21, 3, 28, 29, 5, 8, 9, 36, 37, 12]
    NN_COLS = [0, 1, 2, 4, 5, 6, 8, 9, 10, 13, 14]

    d_n1 = minor(rows, N1_ROWS, N_COLS)
    d_n0 = minor(rows0, N0_ROWS, N0_COLS)
    d_nn = minor(rows1, NN_ROWS, NN_COLS)
    print("Nilpotent a=E_12:")
    print("  generic t determinant:", d_n1)
    print("  t=0 determinant:", d_n0)
    print("  t=1 determinant:", d_nn)
    assert sp.expand(d_n1 + 64 * t**2 * (t - 1)**4) == 0
    assert sp.expand(d_n0 + 16) == 0
    assert sp.expand(d_nn - 32) == 0
    print("  all three identities verified exactly over Z[t]")
    print()

    print("Conclusion over any field F, char(F) != 2, and every non-scalar a in M_2(F):")
    print("  central F-linear maps x -> phi(x) I form a 4-dimensional solution space.")
    print("  t=0: rank >= 11 by the minors -32*kappa^7 (kappa != 0) or -16 (nilpotent),")
    print("       so nullity <= 5; span{d} + central maps has dimension 5 and lies in")
    print("       the kernel; hence the F-linear kernel is exactly span{d} + central maps.")
    print("  t=1: rank >= 11 by 16*kappa^6 (kappa != 0) or 32 (nilpotent); the")
    print("       5-dimensional space span{id} + central maps lies in the kernel; equality.")
    print("  t not in {0,1}: rank >= 12 by G1/G2 (kappa != 0; at t=1/2 use G2,")
    print("       which equals kappa^5 at t=1/2) or by -64*t^2*(t-1)^4 (nilpotent);")
    print("       nullity <= 4; the 4-dimensional central space is in the kernel; equality.")
    print("BD-25 M2 SYMBOLIC CERTIFICATE PASSED")


if __name__ == "__main__":
    main()
