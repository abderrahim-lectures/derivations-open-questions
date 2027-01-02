#!/usr/bin/env python3
"""Exact verification script for BD-27 (two-sided zero product determined algebras).

It verifies:
  (A) the exact certificate that F_3[S_3] is zpd but not 2-zpd (defect 1);
  (B) the explicit bilinear form tr(x_0 y_1) on M_2(F_p[eps]/eps^2) for p=2,3;
  (C) a census of all unital associative algebras of dimension 2 over F_2, F_3
      and dimension 3 over F_2;
  (D) the dimension table (dim Z, dim J, dim K, defect) for a list of families
      computed by the exact C++ helper analyze.cpp;
  (E) the algebraic structure theorem in characteristic != 2 on seven examples
      (skew solutions = D / E, standard skew dimension = dim[A,A]).

All arithmetic is exact integer arithmetic modulo p = 2 or 3.
"""
import itertools
import os
import subprocess
import sys
import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from bd27lib import (
    rank_mod, nullspace, mulvec, mats_mu, product_span_dim, J_basis_and_K,
    find_dual_functional, eval_functional, check_functional_vanishes_on_J,
    matrix_algebra, matrix_over, triangular_field, triangular_over,
    direct_product, trunc_poly, local_squarezero, group_S3,
    radical_square_zero, tri_field, is_associative,
)


def all_elements(n, p):
    return list(itertools.product(range(p), repeat=n))


def write_table(path, mult, p):
    n = len(mult)
    with open(path, "w") as f:
        f.write(str(n) + "\n")
        for i in range(n):
            for j in range(n):
                f.write(" ".join(str(mult[i][j][k] % p) for k in range(n)) + "\n")


def safe_name(name):
    return "".join(c if (c.isalnum() or c == "_") else "_" for c in name)


def run_analyze(exe, name, mult, p, scratch):
    path = os.path.join(scratch, safe_name(name) + ".txt")
    write_table(path, mult, p)
    out = subprocess.run([exe, str(p), path], capture_output=True, text=True, check=True)
    vals = [int(x) for x in out.stdout.split()]
    assert len(vals) == 3, out.stdout
    return tuple(vals)


def check_F3_S3():
    p = 3
    mult, elems = group_S3(p)
    n = 6
    assert is_associative(mult, p)
    dimZ = product_span_dim(mult, p, both=False)
    J_rows, K = J_basis_and_K(mult, p)
    dimJ, dimK = len(J_rows), len(K)
    assert dimZ == 30 and n * n - n == 30 and dimJ == 26 and dimK == 27
    # Explicit bilinear form f(e_i, e_j) (rows i, columns j) on the basis
    # of group elements in itertools.permutations order:
    # 0=(012)=e, 1=(021), 2=(102), 3=(120), 4=(201), 5=(210).
    F = [
        [0, 0, 0, 1, 2, 0],
        [0, 0, 2, 0, 0, 1],
        [0, 2, 0, 0, 0, 1],
        [2, 0, 0, 1, 0, 0],
        [0, 0, 0, 0, 0, 0],
        [0, 0, 0, 0, 0, 0],
    ]
    x = [F[i][j] % p for i in range(n) for j in range(n)]
    # 1. f vanishes on the span J of all u tensor v with uv=vu=0.
    assert check_functional_vanishes_on_J(x, J_rows, p)
    # 2. Exhaustive check over all 729^2 pairs (u,v): uv=vu=0 => f(u,v)=0.
    U = np.array(all_elements(n, p), dtype=np.int64)  # shape (729,6)
    M = np.array(mult, dtype=np.int64)                # M[i,j,k] = coeff of e_k in e_i e_j
    zero_pairs = 0
    violations = 0
    Fnp = np.array(F, dtype=np.int64)
    q = p ** n
    chunk = 64
    for start in range(0, q, chunk):
        Uc = U[start:start + chunk]                   # (c,6)
        # uv[k] = sum_{i,j} Uc[a,i] V[b,j] M[i,j,k]
        uv = np.einsum('ai,bj,ijk->abk', Uc, U, M) % p
        vu = np.einsum('ai,bj,jik->abk', Uc, U, M) % p
        mask = np.all(uv == 0, axis=2) & np.all(vu == 0, axis=2)
        zero_pairs += int(mask.sum())
        vals = np.einsum('ai,ij,bj->ab', Uc, Fnp, U) % p
        violations += int(np.count_nonzero(vals[mask]))
    assert violations == 0
    # 3. f is not of the form Phi(xy)+Psi(yx): any such form satisfies
    #    f(x,1)=f(1,x).  Here f(e_3,e_0)=2 but f(e_0,e_3)=1.
    assert F[3][0] == 2 and F[0][3] == 1
    # 4. Tensor witness in K = ker mu cap ker mu^op with f(w) != 0.
    x2, w = find_dual_functional(J_rows, K, p)
    assert w is not None
    assert eval_functional(x, w, p) != 0
    return dimZ, dimJ, dimK, zero_pairs, F


def check_dual_number_matrix(p):
    """Certificate on A = M_2(F_p[eps]/eps^2): f(x,y) = tr(x_0 y_1)."""
    B = trunc_poly(p, 2)
    A = matrix_over(B, 2, p)
    n = 8
    assert n == len(A) and is_associative(A, p)
    dimZ = product_span_dim(A, p, both=False)
    J_rows, K = J_basis_and_K(A, p)
    dimJ, dimK = len(J_rows), len(K)
    assert dimZ == 64 - 8 == 56 and dimJ == 49 and dimK == 50
    # Build F[a][b] = f(e_a, e_b) for f(x,y)=tr(x_0 y_1).
    F = [[0] * n for _ in range(n)]

    def decode(a):
        # basis index a = (i*2+j)*2 + b
        b = a % 2
        a2 = a // 2
        return (a2 // 2, a2 % 2, b)

    for a in range(n):
        ia, ja, ba = decode(a)
        for b in range(n):
            ib, jb, bb = decode(b)
            if ba == 0 and bb == 1:
                # tr(E_{ia,ja} E_{ib,jb}) = delta_{ja,ib} delta_{jb,ia}
                if ja == ib and jb == ia:
                    F[a][b] = 1 % p
    x = [F[i][j] % p for i in range(n) for j in range(n)]
    assert check_functional_vanishes_on_J(x, J_rows, p)
    # Nonstandardness: all Phi(xy)+Psi(yx) satisfy f(x,1)=f(1,x).
    # The identity matrix is e_0 + e_6 (E_00(1) + E_11(1)); eps E_11 is e_7.
    # For x = eps E_11: f(1,x)=tr(I*E_11)=1, f(x,1)=tr(0)=0.
    unit = [0] * n
    unit[0] = 1
    unit[6] = 1
    ex = [0] * n
    ex[7] = 1

    def eval_vec(a, b):
        s = 0
        for i in range(n):
            if a[i]:
                for j in range(n):
                    if b[j]:
                        s += a[i] * b[j] * F[i][j]
        return s % p

    assert eval_vec(unit, ex) == 1 % p and eval_vec(ex, unit) == 0
    # Independent exhaustive check for p=2 (256^2 pairs).
    exhaustive_ok = None
    if p == 2:
        ok = True
        for u in itertools.product(range(p), repeat=n):
            for v in itertools.product(range(p), repeat=n):
                uv = mulvec(A, u, v, p)
                vu = mulvec(A, v, u, p)
                if not any(uv) and not any(vu):
                    val = 0
                    for i in range(n):
                        if u[i]:
                            for j in range(n):
                                if v[j]:
                                    val += u[i] * v[j] * F[i][j]
                    if val % p != 0:
                        ok = False
                        break
            if not ok:
                break
        exhaustive_ok = ok
        assert ok
    return dimZ, dimJ, dimK, exhaustive_ok


def census_unital(n, p):
    """Enumerate all unital associative algebra tables of dimension n over F_p
    (basis e_0=1; products e_i e_j for i,j >= 1 are free)."""
    m = n - 1
    free_slots = m * m * n  # (i,j) with i,j>=1 times n coefficients e_k, k=0..n-1
    total_tables = p ** free_slots
    assoc = 0
    zpd_count = 0
    defect_positive = 0
    defects = []
    for code in range(total_tables):
        t = code
        mult = [[[0] * n for _ in range(n)] for _ in range(n)]
        for a in range(n):
            mult[0][a][a] = 1 % p
            mult[a][0][a] = 1 % p
        for i in range(1, n):
            for j in range(1, n):
                for k in range(n):
                    c = t % p
                    t //= p
                    mult[i][j][k] = c
        if not is_associative(mult, p):
            continue
        assoc += 1
        dimZ = product_span_dim(mult, p, both=False)
        J_rows, K = J_basis_and_K(mult, p)
        isz = (dimZ == n * n - n)
        defect = len(K) - len(J_rows)
        if isz:
            zpd_count += 1
            defects.append(defect)
            if defect > 0:
                defect_positive += 1
    return total_tables, assoc, zpd_count, defect_positive, defects


def derivation_D_dims(mult, p, J_rows):
    """For unital A over F_p, compute:
       dim D = dim{delta: A -> A^* derivation, delta(x)(y)=0 whenever xy=yx=0}
       dim E = dim{delta in D : delta(x)(y)=delta(y)(x) for all x,y}
       dim[A,A] (linear span of commutators)."""
    n = len(mult)
    # Unknowns D[i][j] = delta(e_i)(e_j).
    rows = []
    for i in range(n):
        for j in range(n):
            for k in range(n):
                row = [0] * (n * n)
                for l in range(n):
                    if mult[i][j][l]:
                        row[l * n + k] = (row[l * n + k] + mult[i][j][l]) % p
                    if mult[j][k][l]:
                        row[i * n + l] = (row[i * n + l] - mult[j][k][l]) % p
                    if mult[k][i][l]:
                        row[j * n + l] = (row[j * n + l] - mult[k][i][l]) % p
                rows.append([x % p for x in row])
    # The vanishing condition on all xy=yx=0 is equivalent to orthogonality to J_rows.
    for r in J_rows:
        rows.append([x % p for x in r])
    D = nullspace(rows, p)
    alt_rows = []
    for i in range(n):
        for j in range(n):
            row = [0] * (n * n)
            row[i * n + j] = (row[i * n + j] + 1) % p
            row[j * n + i] = (row[j * n + i] - 1) % p
            alt_rows.append(row)
    DE = nullspace(rows + alt_rows, p)
    # Commautator span.
    comm = []
    for i in range(n):
        for j in range(n):
            ei = [1 if k == i else 0 for k in range(n)]
            ej = [1 if k == j else 0 for k in range(n)]
            u = mulvec(mult, ei, ej, p)
            v = mulvec(mult, ej, ei, p)
            comm.append([(u[k] - v[k]) % p for k in range(n)])
    dimAA = rank_mod(comm, p)
    return len(D), len(DE), dimAA


def incidence_4pt_reps(p):
    """All 16 unlabeled posets on 4 points, returned as incidence algebras."""
    ordpairs = [(i, j) for i in range(4) for j in range(4) if i != j]
    perms = list(itertools.permutations(range(4)))
    reps = {}
    for mask in range(1 << 12):
        leq = [[False] * 4 for _ in range(4)]
        for i in range(4):
            leq[i][i] = True
        for b in range(12):
            if (mask >> b) & 1:
                i, j = ordpairs[b]
                leq[i][j] = True
        for k in range(4):
            for i in range(4):
                for j in range(4):
                    if leq[i][k] and leq[k][j]:
                        leq[i][j] = True
        ok = True
        for i in range(4):
            for j in range(4):
                if i != j and leq[i][j] and leq[j][i]:
                    ok = False
        if not ok:
            continue
        best = None
        for perm in perms:
            key = tuple(int(leq[perm[i]][perm[j]]) for i in range(4) for j in range(4))
            if best is None or key < best:
                best = key
        if best not in reps:
            reps[best] = leq
    algebras = []
    for key in sorted(reps):
        leq = reps[key]
        pairs = [(i, j) for i in range(4) for j in range(4) if leq[i][j]]
        pos = {a: k for k, a in enumerate(pairs)}
        N = len(pairs)
        mult = [[[0] * N for _ in range(N)] for _ in range(N)]
        for (i, j) in pairs:
            for (k, l) in pairs:
                if j == k:
                    mult[pos[(i, j)]][pos[(k, l)]][pos[(i, l)]] = 1 % p
        algebras.append((N, mult))
    return algebras


def main():
    root = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
    scratch = os.path.join(root, ".scratch", "bd27-run")
    os.makedirs(scratch, exist_ok=True)
    analyze = os.environ.get("BD27_ANALYZE", os.path.join(scratch, "analyze"))
    print("=== BD-27 exact checks (exact integer arithmetic, no floating point) ===")

    print("\n[A] Certificate: A = F_3[S_3], dim 6 over F_3")
    dimZ, dimJ, dimK, zero_pairs, F = check_F3_S3()
    print("basis order: 0=(012)=e, 1=(021), 2=(102), 3=(120), 4=(201), 5=(210)")
    print("associative=yes, unital=yes")
    print(f"dim Z (uv=0 tensors) = {dimZ} = 36-6, so A is zpd: yes")
    print(f"dim J (uv=vu=0 tensors) = {dimJ}")
    print(f"dim K = ker mu cap ker mu^op = {dimK}")
    print(f"defect dim K - dim J = {dimK - dimJ}")
    print("explicit bilinear form f(e_i,e_j) (rows i, columns j):")
    for row in F:
        print("  " + " ".join(str(v) for v in row))
    print(f"exhaustive check over all {3**6 * 3**6} pairs: zero-product-both-ways pairs = {zero_pairs}, violations = 0")
    print("non-standard witness: f(e_3,e_0)=2 but f(e_0,e_3)=1 (any Phi(xy)+Psi(yx) has f(x,1)=f(1,x))")
    J_rows, K = J_basis_and_K(group_S3(3)[0], 3)
    xfull = [F[i][j] for i in range(6) for j in range(6)]
    _, w = find_dual_functional(J_rows, K, 3)
    print(f"tensor witness w in K\\J: nonzero coordinates {[(i, w[i]) for i in range(36) if w[i]]}; f(w) = {eval_functional(xfull, w, 3)} != 0")

    print("\n[B] Certificate: A = M_2(F_p[eps]/eps^2), dim 8, f(x,y)=tr(x_0 y_1)")
    for p in (2, 3):
        dimZ, dimJ, dimK, ex = check_dual_number_matrix(p)
        print(f"p={p}: zpd=yes (dim Z={dimZ}=64-8), dim J={dimJ}, dim K={dimK}, defect={dimK-dimJ}")
        print(f"  f vanishes on J (exact spanning set): yes; f(1,eps E11)=1 != f(eps E11,1)=0 mod {p}"
              + (f"; exhaustive check on all 256^2 pairs: {'ok' if ex else 'FAILED'}" if p == 2 else "; exact J-span check (no pair enumeration over 3^16 pairs)"))

    print("\n[C] Census of all unital associative algebra tables")
    for (n, p) in [(2, 2), (2, 3), (3, 2)]:
        total, assoc, zpd_count, defect_pos, defects = census_unital(n, p)
        print(f"dim {n} over F_{p}: tables={total}, associative={assoc}, zpd={zpd_count}, "
              f"zpd with defect>0={defect_pos}, max defect among zpd={max(defects) if defects else 0}")

    print("\n[D] Exact table: dim Z, dim J, dim K, defect, zpd (via analyze.cpp)")
    table = []
    # matrix, triangular, path algebras
    table.append(("M2(F2)", 2, matrix_algebra(2, 2)))
    table.append(("M2(F3)", 3, matrix_algebra(2, 3)))
    table.append(("M3(F2)", 2, matrix_algebra(3, 2)))
    table.append(("M3(F3)", 3, matrix_algebra(3, 3)))
    table.append(("T2(F2)", 2, triangular_field(2, 2)))
    table.append(("T2(F3)", 3, triangular_field(2, 3)))
    table.append(("T3(F2)", 2, triangular_field(3, 2)))
    table.append(("T3(F3)", 3, triangular_field(3, 3)))
    table.append(("kA2(F2)", 2, triangular_field(2, 2)))
    table.append(("kA2(F3)", 3, triangular_field(2, 3)))
    table.append(("kA3(F2)", 2, triangular_field(3, 2)))
    table.append(("kA3(F3)", 3, triangular_field(3, 3)))
    # direct products
    F2 = [[[1]]]
    T2_2 = triangular_field(2, 2)
    M2_2 = matrix_algebra(2, 2)
    table.append(("F x T2 (F2)", 2, direct_product(F2, T2_2, 2)))
    table.append(("T2 x T2 (F2)", 2, direct_product(T2_2, T2_2, 2)))
    table.append(("F x M2 (F2)", 2, direct_product(F2, M2_2, 2)))
    # triangular algebra Tri(F,F^m,F)
    table.append(("Tri(F,F^2,F) (F2)", 2, tri_field(2, 2)))
    table.append(("Tri(F,F^2,F) (F3)", 3, tri_field(2, 3)))
    # radical-square-zero quivers, dim 5
    q_cases = {
        "2v_3a_112": [(0, 1), (0, 1), (0, 1)],
        "2v_3a_121": [(0, 1), (0, 1), (1, 0)],
        "3v_2a_Vout": [(0, 1), (0, 2)],
        "3v_2a_Vin": [(1, 0), (2, 0)],
        "3v_2a_chain": [(0, 1), (1, 2)],
        "3v_2a_cycle2": [(0, 1), (1, 0)],
    }
    for p in (2, 3):
        for name, arrows in q_cases.items():
            if name.startswith("2v"):
                table.append((f"Q_{name}(F{p})", p, radical_square_zero(2, arrows, p)))
            else:
                table.append((f"Q_{name}(F{p})", p, radical_square_zero(3, arrows, p)))
    # group algebras
    S3_2, _ = group_S3(2)
    S3_3, _ = group_S3(3)
    table.append(("F2[S3]", 2, S3_2))
    table.append(("F3[S3]", 3, S3_3))
    # matrices over truncated polynomials / local algebras
    table.append(("M2(F2[x]/x^2)", 2, matrix_over(trunc_poly(2, 2), 2, 2)))
    table.append(("M2(F3[x]/x^2)", 3, matrix_over(trunc_poly(3, 2), 2, 3)))
    table.append(("M2(F2[x]/x^3)", 2, matrix_over(trunc_poly(2, 3), 2, 2)))
    table.append(("M2(F2[x]/x^4)", 2, matrix_over(trunc_poly(2, 4), 2, 2)))
    table.append(("M2(F2[x,y]/(x,y)^2)", 2, matrix_over(local_squarezero(2, 2), 2, 2)))
    table.append(("M2(F3[x,y]/(x,y)^2)", 3, matrix_over(local_squarezero(3, 2), 2, 3)))
    # T2 over dual numbers: not zpd, control row
    table.append(("T2(F2[eps]/eps^2)", 2, triangular_over(trunc_poly(2, 2), 2, 2)))
    table.append(("T2(F3[eps]/eps^2)", 3, triangular_over(trunc_poly(3, 2), 2, 3)))
    results = {}
    for name, p, mult in table:
        dimZ, dimJ, dimK = run_analyze(analyze, name, mult, p, scratch)
        n = len(mult)
        isz = (dimZ == n * n - n)
        defect = dimK - dimJ
        results[name] = (n, p, dimZ, dimJ, dimK, defect, isz)
        print(f"{name:24s} p={p} n={n:2d} dimZ={dimZ:3d} dimJ={dimJ:3d} dimK={dimK:3d} defect={defect} zpd={'yes' if isz else 'no'}")
    # 4-point incidence algebras over F2
    inc = incidence_4pt_reps(2)
    print(f"4-point incidence algebras over F_2: 16 unlabeled posets")
    inc_all_zpd = True
    inc_all_zero = True
    inc_summary = {}
    for idx, (n, mult) in enumerate(inc, 1):
        dimZ, dimJ, dimK = run_analyze(analyze, f"I4_{idx:02d}", mult, 2, scratch)
        isz = (dimZ == n * n - n)
        defect = dimK - dimJ
        inc_summary.setdefault((n, dimZ, dimJ, dimK, defect, isz), 0)
        inc_summary[(n, dimZ, dimJ, dimK, defect, isz)] += 1
        if not isz:
            inc_all_zpd = False
        if defect != 0:
            inc_all_zero = False
        print(f"I4_{idx:02d} n={n:2d} dimZ={dimZ:3d} dimJ={dimJ:3d} dimK={dimK:3d} defect={defect} zpd={'yes' if isz else 'no'}")
    assert inc_all_zpd and inc_all_zero

    print("\n[E] Structure theorem checks in characteristic != 2 (F_3): skew solutions = D/E")
    print("case                 dimA dimAA dimD dimE skewdim defect sym_total Vdim total_ok")
    struct_cases = []
    struct_cases.append(("F3[S3]", group_S3(3)[0]))
    struct_cases.append(("M2(F3)", matrix_algebra(2, 3)))
    struct_cases.append(("T2(F3)", triangular_field(2, 3)))
    struct_cases.append(("T3(F3)", triangular_field(3, 3)))
    struct_cases.append(("kA3(F3)", triangular_field(3, 3)))
    struct_cases.append(("Tri(F,F^2,F)(F3)", tri_field(2, 3)))
    struct_cases.append(("M2(F3[x]/x^2)", matrix_over(trunc_poly(3, 2), 2, 3)))
    all_ok = True
    for name, mult in struct_cases:
        p = 3
        n = len(mult)
        J_rows, K = J_basis_and_K(mult, p)
        dimJ = len(J_rows)
        dimK = len(K)
        defect = dimK - dimJ
        dimD, dimE, dimAA = derivation_D_dims(mult, p, J_rows)
        skewdim = dimD - dimE
        symdim = n
        Vdim = n * n - dimJ
        ok = (skewdim == dimAA + defect) and (symdim + skewdim == Vdim)
        all_ok = all_ok and ok
        print(f"{name:20s} {n:4d} {dimAA:5d} {dimD:4d} {dimE:4d} {skewdim:7d} {defect:6d} {symdim:9d} {Vdim:5d} {'yes' if ok else 'NO'}")
    assert all_ok

    print("\n=== ALL BD-27 CHECKS PASSED ===")


if __name__ == "__main__":
    main()
