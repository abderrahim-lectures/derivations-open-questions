"""Exact finite checks for BD-25 (pure Python integer arithmetic mod p).

Run:  python3 research/bd25-two-results-common/check_bd25.py

No floating point and no randomness are used.  Over a prime field F_p, every
additive map is F_p-linear, so the unknown maps are parametrized by their
images of a basis.  The evaluation reduction for homogeneous quadratic
conditions is checked against exhaustive enumeration on M_2(F_3).
"""

import itertools
from bd25_core import (
    mat_alg, tri_alg, derivations, applyD, ad_matrix, comm, vec_add, vec_sub,
    homogeneous_quadratic_points, condition_matrix, nullspace, nullity,
    cond_dim, eval_map, rref_mod,
)

PASS = []


def ok(name):
    PASS.append(name)
    print("OK:", name)


def rank_of(vectors, ncols, p):
    return rref_mod(vectors, ncols, p)[0]


def in_span(v, basis, ncols, p):
    return rank_of(list(basis) + [v], ncols, p) == rank_of(basis, ncols, p)


def in_kernel(rows, v, p):
    return all(sum(row[j] * v[j] for j in range(len(v))) % p == 0 for row in rows)


def central_basis(n, p):
    """Basis of F_p-linear maps x -> phi(x) I, phi in A^* (dim N=n^2)."""
    N = n * n
    diag_indices = [r * n + r for r in range(n)]
    out = []
    for k in range(N):
        v = [0] * (N * N)
        for r in diag_indices:
            v[k * N + r] = 1 % p
        out.append(v)
    return out


def derivation_vector(a, N, mult, p):
    D = ad_matrix(a, N, mult, p)
    v = [0] * (N * N)
    for k in range(N):
        for r in range(N):
            v[k * N + r] = D[r][k] % p
    return v


def identity_vector(N, p):
    v = [0] * (N * N)
    for k in range(N):
        v[k * N + k] = 1 % p
    return v


def solve_pencil(N, mult, p, a, t, points=None):
    D = ad_matrix(a, N, mult, p)

    def d(x):
        return applyD(D, x, p, N)

    def cond(x, Ys, pp, NN):
        t1 = comm(Ys[0], d(x), mult, pp, NN)
        t2 = comm(d(Ys[0]), x, mult, pp, NN)
        return [(t1[i] + t * t2[i]) % pp for i in range(NN)]

    rows, ncols = condition_matrix(N, mult, p, cond, 1, points)
    ns = nullspace(rows, ncols, p)
    return rows, ncols, ns


def check_table_entry(name, n, N, mult, p, a, expect_dims):
    for t in range(p):
        rows, ncols, ns = solve_pencil(N, mult, p, a, t)
        dim = len(ns)
        exp = expect_dims.get(t, N)
        assert dim == exp, (name, p, a, t, dim, exp)
        central = central_basis(n, p)
        if t == 0:
            std = central + [derivation_vector(a, N, mult, p)]
        elif t == 1:
            std = central + [identity_vector(N, p)]
        else:
            std = central
        assert rank_of(std, ncols, p) == dim
        for v in std:
            assert in_kernel(rows, v, p), (name, "standard not in kernel")
        for v in ns:
            assert in_span(v, std, ncols, p)
    ok(f"{name} F_{p}: pencil dimensions and exact solution spaces for a={a}")


def check_point_reduction():
    """Compare 11 homogeneous-quadratic points with all 81 elements of M_2(F_3)."""
    N, mult = mat_alg(2, 3)
    p = 3
    a = [0, 1, 0, 0]
    pts = homogeneous_quadratic_points(N, p)
    full = [list(v) for v in itertools.product(range(p), repeat=N)]
    for t in range(p):
        _, _, ns_pts = solve_pencil(N, mult, p, a, t, pts)
        _, _, ns_full = solve_pencil(N, mult, p, a, t, full)
        assert len(ns_pts) == len(ns_full)
        assert rank_of(ns_pts + ns_full, N * N, p) == len(ns_full)
    ok("homogeneous quadratic evaluation reduction (11 points) equals exhaustive evaluation on M_2(F_3), all t")


def check_m2_fp():
    for p in [3, 5, 7]:
        N, mult = mat_alg(2, p)
        reps = [
            [0, 1, 0, 0],        # nilpotent Jordan block E12
            [1, 0, 0, 0],        # split diagonal
        ]
        if p in [3, 5, 7]:
            reps.append([0, 2 % p, 1, 0])   # companion; for p=3 this is non-split
        for a in reps:
            D = ad_matrix(a, N, mult, p)
            assert any(any(r) for r in D)
            check_table_entry("M_2", 2, N, mult, p, a, {0: N + 1, 1: N + 1})


def check_m3_fp():
    for p in [3, 5, 7]:
        N, mult = mat_alg(3, p)
        reps = [
            [0, 1, 0, 0, 0, 0, 0, 0, 0],        # E12, Jordan type (2,1)
            [0, 1, 0, 0, 0, 1, 0, 0, 0],        # E12+E23, Jordan block J3
            [0, 0, 0, 0, 1, 0, 0, 0, 1],        # diag(0,1,1)
            [0, 0, 0, 0, 1, 0, 0, 0, 2 % p],    # diag(0,1,2)
            [0, 1, 0, 0, 0, 0, 0, 0, 1],        # J2(0) + [1]
        ]
        for a in reps:
            D = ad_matrix(a, N, mult, p)
            assert any(any(r) for r in D)
            check_table_entry("M_3", 3, N, mult, p, a, {0: N + 1, 1: N + 1})


def check_char2_witness():
    """Explicit counterexample to both original theorems in M_2(F_2)."""
    N, mult = mat_alg(2, 2)
    p = 2
    a = [0, 1, 0, 0]            # E12
    D = ad_matrix(a, N, mult, p)

    def d(x):
        return applyD(D, x, p, N)

    # f(x) = coeff_{E11}(x) * E12: images f(E11)=E12, others 0.
    # coefficient block k*N + r : f(e_k) = sum_r coeff * e_r
    f = [0] * (N * N)
    f[0 * N + 1] = 1            # f(e0=E11)=e1=E12

    def fval(x):
        return eval_map(f, x, p, N)

    all_x = [list(v) for v in itertools.product(range(p), repeat=N)]
    for x in all_x:
        fx = fval(x)
        assert comm(fx, d(x), mult, p, N) == [0] * N
        assert d(comm(fx, x, mult, p, N)) == [0] * N
    x0 = [1, 0, 0, 0]           # E11
    c0 = comm(fval(x0), x0, mult, p, N)
    assert c0 == [0, 1, 0, 0], c0
    # f not in span{d} + central maps: evaluate at E22 and E11.
    # If f = lambda d + mu, at E22: 0 = lambda E12 + mu(E22) I forces lambda=0
    # and mu(E22)=0; at E11: E12 = mu(E11) I, impossible.
    # Exact linear-algebra check too:
    central = central_basis(2, 2)
    dvec = derivation_vector(a, N, mult, p)
    ivec = identity_vector(N, p)
    assert not in_span(f, central + [dvec], N * N, p)
    # f not commuting (already shown by c0 != 0); also not in span{id}+central.
    assert not in_span(f, central + [ivec], N * N, p)
    ok("characteristic 2 witness: M_2(F_2), d=ad_E12, f(x)=x_11 E12 satisfies both hypotheses and fails both conclusions")


def check_coupled_u1():
    """Coupled identity [g(x),x]+[f(x),d(x)]=0 on M_2(F_p), p=3,5,7."""
    for p in [3, 5, 7]:
        N, mult = mat_alg(2, p)
        a = [0, 1, 0, 0]
        D = ad_matrix(a, N, mult, p)

        def d(x):
            return applyD(D, x, p, N)

        def cond_u(x, Ys, pp, NN):
            return vec_add(comm(Ys[1], x, mult, pp, NN), comm(Ys[0], d(x), mult, pp, NN), pp)

        rows, ncols = condition_matrix(N, mult, p, cond_u, 2)
        ns = nullspace(rows, ncols, p)
        assert len(ns) == 2 * N + 3 == 11, (p, len(ns))
        central = central_basis(2, p)
        dvec = derivation_vector(a, N, mult, p)
        ivec = identity_vector(N, p)
        zero = [0] * (N * N)
        family = ([v + zero for v in central] + [zero + v for v in central] +
                  [dvec + zero, zero + ivec, ivec + dvec])
        assert rank_of(family, ncols, p) == 11
        for v in family:
            assert in_kernel(rows, v, p)
        for v in ns:
            assert in_span(v, family, ncols, p)
    ok("coupled identity U1 on M_2(F_3,F_5,F_7): exact solution space = universal 2N+3 = 11 family")

    # Explicit non-decomposable pair on M_2(F_3):
    p = 3
    N, mult = mat_alg(2, p)
    a = [0, 1, 0, 0]
    D = ad_matrix(a, N, mult, p)

    def d(x):
        return applyD(D, x, p, N)

    # f(x)=[[a-d,b],[c,0]], g(x)=[[-c,d-a],[0,0]] for x=[[a,b],[c,d]] over F_3.
    f = [0] * (N * N)
    g = [0] * (N * N)
    f[0 * N + 0] = 1      # f(E11)=E11
    f[1 * N + 1] = 1      # f(E12)=E12
    f[2 * N + 2] = 1      # f(E21)=E21
    f[3 * N + 0] = 2      # f(E22)=-E11
    g[0 * N + 1] = 2      # g(E11)=-E12
    g[2 * N + 0] = 2      # g(E21)=-E11
    g[3 * N + 1] = 1      # g(E22)=E12
    all_x = [list(v) for v in itertools.product(range(p), repeat=N)]
    for x in all_x:
        fx = eval_map(f, x, p, N)
        gx = eval_map(g, x, p, N)
        lhs = [(comm(gx, x, mult, p, N)[i] + comm(fx, d(x), mult, p, N)[i]) % p for i in range(N)]
        assert lhs == [0] * N, (x, lhs)
    f_is_t0 = all(all(v == 0 for v in comm(eval_map(f, x, p, N), d(x), mult, p, N)) for x in all_x)
    g_is_commuting = all(all(v == 0 for v in comm(eval_map(g, x, p, N), x, mult, p, N)) for x in all_x)
    assert not f_is_t0 and not g_is_commuting
    ok("U1 witness: f(E11)=E11, f(E12)=E12, f(E21)=E21, f(E22)=-E11; g(E11)=-E12, g(E21)=-E11, g(E22)=E12")
    ok("U1 witness is neither an uncoupled t=0 solution nor a commuting map")


def check_coupled_m3_f3():
    N, mult = mat_alg(3, 3)
    p = 3
    a = [0, 1, 0, 0, 0, 0, 0, 0, 0]
    D = ad_matrix(a, N, mult, p)

    def d(x):
        return applyD(D, x, p, N)

    def cond_u(x, Ys, pp, NN):
        return vec_add(comm(Ys[1], x, mult, pp, NN), comm(Ys[0], d(x), mult, pp, NN), pp)
    rows, ncols = condition_matrix(N, mult, p, cond_u, 2)
    ns = nullspace(rows, ncols, p)
    assert len(ns) == 2 * N + 3 == 21
    central = central_basis(3, p)
    dvec = derivation_vector(a, N, mult, p)
    ivec = identity_vector(N, p)
    zero = [0] * (N * N)
    family = ([v + zero for v in central] + [zero + v for v in central] +
              [dvec + zero, zero + ivec, ivec + dvec])
    assert rank_of(family, ncols, p) == 21
    for v in ns:
        assert in_span(v, family, ncols, p)
    ok("coupled identity U1 on M_3(F_3): exact solution space equals the 2N+3 = 21 family")


def check_modulo_k_counterexample():
    """The broad 'commuting modulo K' phenomenon fails: f=d^2, K=ker d."""
    N, mult = mat_alg(2, 3)
    p = 3
    a = [0, 1, 0, 0]
    D = ad_matrix(a, N, mult, p)
    # f = d^2 as a linear map: f(e_k)=D^2(e_k)
    f = [0] * (N * N)
    for k in range(N):
        ek = [0] * N
        ek[k] = 1
        d2k = applyD(D, applyD(D, ek, p, N), p, N)
        for r in range(N):
            f[k * N + r] = d2k[r]
    all_x = [list(v) for v in itertools.product(range(p), repeat=N)]
    for x in all_x:
        fx = eval_map(f, x, p, N)
        # d([f(x),d(x)]) = 0
        inner = comm(fx, applyD(D, x, p, N), mult, p, N)
        assert applyD(D, inner, p, N) == [0] * N
    central = central_basis(2, p)
    dvec = derivation_vector(a, N, mult, p)
    assert not in_span(f, central + [dvec], N * N, p)
    # d^3 = 0 on M_2(F_3) for a=E_12 (checked on the basis)
    for k in range(N):
        ek = [0] * N
        ek[k] = 1
        assert applyD(D, applyD(D, applyD(D, ek, p, N), p, N), p, N) == [0] * N
    ok("modulo-ker counterexample: f=d^2 on M_2(F_3) has [f(x),d(x)] in ker d but f is not lambda d + central")


def check_generalized_derivations():
    """Commutator rigidity of g_c(x)=d(x)+c x on M_2(F_p) and M_3(F_3)."""
    for name, n, p, a in [
        ("M_2", 2, 3, [0, 1, 0, 0]), ("M_2", 2, 5, [0, 1, 0, 0]),
        ("M_2", 2, 7, [0, 1, 0, 0]), ("M_3", 3, 3, [0, 1, 0, 0, 0, 0, 0, 0, 0]),
    ]:
        N, mult = mat_alg(n, p)
        D = ad_matrix(a, N, mult, p)

        def d(x):
            return applyD(D, x, p, N)

        pts = homogeneous_quadratic_points(N, p)
        for c in range(p):
            def gc(x, c=c):
                dx = d(x)
                return [(dx[i] + c * x[i]) % p for i in range(N)]

            def cond(x, Ys, pp, NN, gc=gc):
                return comm(Ys[0], gc(x), mult, pp, NN)

            dim = cond_dim(N, mult, p, cond, 1, pts)
            assert dim == N + 1, (name, p, c, dim)
    ok("generalized-derivation family g_c=d+c*id: solution dimension N+1 for all c on M_2(F_3,F_5,F_7) and M_3(F_3)")



def f9_mul(a, b):
    """Multiplication in F_9 = F_3[u]/(u^2+1); a=(a0,a1) means a0+a1*u."""
    a0, a1 = a
    b0, b1 = b
    return ((a0 * b0 - a1 * b1) % 3, (a0 * b1 + a1 * b0) % 3)


def m2_f9_algebra():
    """M_2(F_9) as an F_3-algebra of dimension 8.

    Basis order: (E_ij * u^f), index (i*2+j)*2 + f, f in {0,1}.
    """
    N = 8
    mult = [[[0] * N for _ in range(N)] for _ in range(N)]
    for i in range(2):
        for j in range(2):
            for f in range(2):
                k = (i * 2 + j) * 2 + f
                for a in range(2):
                    for b in range(2):
                        for g in range(2):
                            l = (a * 2 + b) * 2 + g
                            if j == a:
                                # u^f * u^g = u^(f+g)
                                c = (1, 0)
                                if f and g:
                                    c = (2, 0)  # u^2 = -1 = 2
                                elif f or g:
                                    c = (0, 1)
                                idx = (i * 2 + b) * 2
                                mult[k][l][idx + 0] = (mult[k][l][idx + 0] + c[0]) % 3
                                mult[k][l][idx + 1] = (mult[k][l][idx + 1] + c[1]) % 3
    return N, mult


def f9_central_action(t, v):
    """Multiply an element of M_2(F_9) (8 F_3-coordinates) by t in F_9."""
    out = [0] * 8
    for blk in range(4):
        x = (v[2 * blk], v[2 * blk + 1])
        y = f9_mul(t, x)
        out[2 * blk] = y[0]
        out[2 * blk + 1] = y[1]
    return out


def f3_central_action(t, v):
    return [(t * x) % 3 for x in v]


def check_m2_f9_additive():
    """All additive (F_3-linear) maps on M_2(F_9): 64 unknowns, exact check."""
    N, mult = m2_f9_algebra()
    p = 3
    # a = E_12 * 1: index (0*2+1)*2+0 = 2
    a = [0] * N
    a[2] = 1
    D = ad_matrix(a, N, mult, p)
    assert any(any(r) for r in D)

    def d(x):
        return applyD(D, x, p, N)

    pts = homogeneous_quadratic_points(N, p)
    F9 = [(0, 0), (1, 0), (0, 1), (1, 1), (2, 1), (2, 0), (0, 2), (1, 2), (2, 2)]
    # All additive maps are F_3-linear; the condition is homogeneous quadratic
    # over F_3, so the 36-point evaluation (8 basis vectors + 28 sums) is exact.
    for t in F9:
        def cond(x, Ys, pp, NN, t=t):
            t1 = comm(Ys[0], d(x), mult, pp, NN)
            t2 = comm(d(Ys[0]), x, mult, pp, NN)
            tt2 = f9_central_action(t, t2)
            return [(t1[i] + tt2[i]) % 3 for i in range(NN)]
        rows, ncols = condition_matrix(N, mult, p, cond, 1, pts)
        ns = nullspace(rows, ncols, p)
        if t == (0, 0) or t == (1, 0):
            assert len(ns) == 18, (t, len(ns))
        else:
            assert len(ns) == 16, (t, len(ns))
    ok("M_2(F_9) all additive maps (F_3-linear, 64 unknowns, 36 exact points, 288 rows): dims 18 at t=0,1 and 16 for all other t in F_9")


def main():
    print("BD-25 exact finite checks (pure Python, integer arithmetic)")
    check_point_reduction()
    check_m2_fp()
    check_m3_fp()
    check_m2_f9_additive()
    check_char2_witness()
    check_coupled_u1()
    check_coupled_m3_f3()
    check_modulo_k_counterexample()
    check_generalized_derivations()
    print()
    print(f"ALL BD-25 FINITE CHECKS PASSED ({len(PASS)} grouped checks)")


if __name__ == "__main__":
    main()
