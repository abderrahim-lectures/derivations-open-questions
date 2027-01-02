#!/usr/bin/env python3
"""Exact certificates for linear k-supercommuting maps on M_{1,1}(F).

No floating point and no randomization are used. There are two independent
checks: formal polynomial coefficient systems over Q using SymPy, and
exhaustive pure-Python systems over F_2, F_3, and F_5. In every case an
explicit expected solution basis is proved independent and substituted into
the equations. Equality of its dimension with the exact nullity proves that
it spans the full solution space.

Run from this directory: python3 verify.py
"""
from __future__ import annotations

import hashlib
import json
import platform
from itertools import product
from pathlib import Path
import sympy as sp

ROOT = Path(__file__).resolve().parent
DOMAINS = {"A0": (0, 3), "A1": (1, 2), "A": (0, 1, 2, 3)}

# ---------- Symbolic exact linear algebra over Q ----------

def sym_matrices():
    return (
        sp.Matrix([[1, 0], [0, 0]]),
        sp.Matrix([[0, 1], [0, 0]]),
        sp.Matrix([[0, 0], [1, 0]]),
        sp.Matrix([[0, 0], [0, 1]]),
    )


def sym_even(a):
    return sp.diag(a[0, 0], a[1, 1])


def sym_odd(a):
    return a - sym_even(a)


def sym_bracket(a, b):
    """Bilinearly extended supercommutator, directly from the definition."""
    a0, a1 = sym_even(a), sym_odd(a)
    b0, b1 = sym_even(b), sym_odd(b)
    return (a0*b0 - b0*a0 + a0*b1 - b1*a0
            + a1*b0 - b0*a1 + a1*b1 + b1*a1)


def sym_phi(a1, b1):
    """phi(r u+s v, b u+c v) = r c+s b."""
    return sp.expand(a1[0, 1]*b1[1, 0] + a1[1, 0]*b1[0, 1])


def homogeneous_monomials(nvars, degree):
    return [powers for powers in product(range(degree + 1), repeat=nvars)
            if sum(powers) == degree]


def expected_vectors(domain, k, characteristic=0):
    """Explicit solution bases in coordinates c[4*t+i].

    t indexes a domain basis element and i indexes output matrix units in
    the order E11,E12,E21,E22. Central maps send a domain basis element to I.
    """
    dom = DOMAINS[domain]
    nd = len(dom)
    ncols = 4 * nd

    def vector(entries):
        ans = [0] * ncols
        for (t, i), value in entries.items():
            ans[4*t + i] = value
        return tuple(ans)

    central = [vector({(t, 0): 1, (t, 3): 1}) for t in range(nd)]
    if domain == "A0":
        return [vector({(t, i): 1}) for t in range(nd) for i in (0, 3)]
    if domain == "A1":
        if k >= 2:
            return [vector({(t, i): 1}) for t in range(nd) for i in range(4)]
        # Central maps plus x |-> Zx, Z=diag(1,-1).
        return central + [vector({(0, 1): 1, (1, 2): -1})]
    identity = vector({(t, dom[t]): 1 for t in range(nd)})
    if k >= 2 or characteristic == 2:
        return central + [identity]
    return central


def nullspace_from_rref(rref, pivots, ncols):
    free = [j for j in range(ncols) if j not in pivots]
    answer = []
    for f in free:
        vec = [0] * ncols
        vec[f] = 1
        for row, pivot in enumerate(pivots):
            vec[pivot] = -rref[row, f]
        answer.append(tuple(sp.expand(x) for x in vec))
    return answer


def canonical_sym_matrix(matrix):
    return [[str(sp.expand(matrix[i, j])) for j in range(matrix.cols)]
            for i in range(matrix.rows)]


def symbolic_case(domain, k, check_iteration=False, orientation="right"):
    assert orientation in ("right", "left")
    dom = DOMAINS[domain]
    nd = len(dom)
    if domain == "A":
        xs = sp.symbols("a b c d")
    elif domain == "A0":
        xs = sp.symbols("a d")
    else:
        xs = sp.symbols("b c")
    cs = sp.symbols(f"c0:{4 * nd}")
    units = sym_matrices()
    x = sum((xs[t]*units[j] for t, j in enumerate(dom)), sp.zeros(2))
    f = sum((xs[t]*sum((cs[4*t+i]*units[i] for i in range(4)), sp.zeros(2))
             for t in range(nd)), sp.zeros(2))
    q = f
    for _ in range(k):
        q = (sym_bracket(q, x) if orientation == "right"
             else sym_bracket(x, q))

    monomials = homogeneous_monomials(nd, k + 1)
    rows = []
    for expression in q:
        poly = sp.Poly(sp.expand(expression), *xs)
        for powers in monomials:
            monomial = sp.prod(xs[i]**powers[i] for i in range(nd))
            rows.append(sp.expand(poly.coeff_monomial(monomial)))
    matrix, _ = sp.linear_eq_to_matrix(rows, cs)
    rref, pivots = matrix.rref()
    pivots = tuple(pivots)
    nullspace = nullspace_from_rref(rref, pivots, matrix.cols)
    expected = expected_vectors(domain, k, characteristic=0)

    expected_matrix = sp.Matrix([[vec[r] for vec in expected]
                                 for r in range(matrix.cols)])
    assert expected_matrix.rank() == len(expected), (domain, k, "dependent basis")
    for vec in expected:
        assert matrix*sp.Matrix(vec) == sp.zeros(matrix.rows, 1), (
            domain, k, "expected vector is not a solution")
    for vec in nullspace:
        assert matrix*sp.Matrix(vec) == sp.zeros(matrix.rows, 1)
    nullity = matrix.cols - len(pivots)
    assert nullity == len(expected), (domain, k, nullity, len(expected))

    iteration_verified = None
    if check_iteration:
        # Check the normal form and iteration formula used in proof.md.
        z = sp.diag(1, -1)
        eye = sp.eye(2)
        x1, f1 = sym_odd(x), sym_odd(f)
        delta_x = sp.expand(x[0, 0] - x[1, 1])
        delta_f = sp.expand(f[0, 0] - f[1, 1])
        t = sp.expand(delta_f*x1 - delta_x*f1)
        w = sp.expand(z*t)
        lam = sym_phi(f1, x1)
        for n in range(1, k + 1):
            if n > 1:
                lam = sym_phi(w, x1)
                w = sp.expand(-delta_x*z*w)
            closed_w = sp.expand((-delta_x)**(n - 1)*(z**(n % 2))*t)
            assert sp.expand(w - closed_w) == sp.zeros(2), (n, "closed W formula")
            direct = f
            for _ in range(n):
                direct = sym_bracket(direct, x)
            normal = sp.expand(w + lam*eye)
            assert sp.expand(direct - normal) == sp.zeros(2), (n, "iteration")
            left_direct = f
            for _ in range(n):
                left_direct = sym_bracket(x, left_direct)
            assert sp.expand(sym_odd(left_direct) - (-1)**n*sym_odd(direct)) == sp.zeros(2)
            assert sp.expand(sym_even(left_direct) - (-1)**(n-1)*sym_even(direct)) == sp.zeros(2)
        iteration_verified = True

    canonical = canonical_sym_matrix(matrix)
    digest = hashlib.sha256(json.dumps(canonical, separators=(",", ":")).encode()).hexdigest()
    return {
        "domain": domain, "k": k, "orientation": orientation,
        "field": "Q (formal polynomial coefficient system)",
        "equation_rows": matrix.rows, "equation_columns": matrix.cols,
        "rank": matrix.cols - nullity, "nullity": nullity,
        "expected_dimension": len(expected),
        "expected_basis_verified_independent_and_solution": True,
        "rref_pivot_columns_zero_based": list(pivots),
        "nullspace_basis": [[str(x) for x in vec] for vec in nullspace],
        "expected_basis": [list(vec) for vec in expected],
        "equation_matrix_sha256": digest,
        "iteration_normal_form_verified": iteration_verified,
        "left_right_component_signs_verified": iteration_verified,
    }


def check_symbolic_bracket_normal_form():
    alpha, beta, r, s, a, d, b, c = sp.symbols("alpha beta r s a d b c")
    y = sp.Matrix([[alpha, r], [s, beta]])
    x = sp.Matrix([[a, b], [c, d]])
    y1, x1 = sym_odd(y), sym_odd(x)
    normal = sp.expand(
        sp.diag(1, -1)*((alpha - beta)*x1 - (a - d)*y1)
        + sym_phi(y1, x1)*sp.eye(2))
    assert sp.expand(sym_bracket(y, x) - normal) == sp.zeros(2)
    return True

# ---------- Independent pure-Python exhaustive finite-field checks ----------

def f_add(a, b, p):
    return tuple((a[i] + b[i]) % p for i in range(4))


def f_sub(a, b, p):
    return tuple((a[i] - b[i]) % p for i in range(4))


def f_mul(a, b, p):
    a00, a01, a10, a11 = a
    b00, b01, b10, b11 = b
    return ((a00*b00 + a01*b10) % p, (a00*b01 + a01*b11) % p,
            (a10*b00 + a11*b10) % p, (a10*b01 + a11*b11) % p)


def f_even(a):
    return (a[0], 0, 0, a[3])


def f_odd(a):
    return (0, a[1], a[2], 0)


def f_bracket(a, b, p):
    """Direct parity-decomposition definition; independent of SymPy code."""
    a0, a1 = f_even(a), f_odd(a)
    b0, b1 = f_even(b), f_odd(b)
    terms = (f_sub(f_mul(a0, b0, p), f_mul(b0, a0, p), p),
             f_sub(f_mul(a0, b1, p), f_mul(b1, a0, p), p),
             f_sub(f_mul(a1, b0, p), f_mul(b0, a1, p), p),
             f_add(f_mul(a1, b1, p), f_mul(b1, a1, p), p))
    ans = (0, 0, 0, 0)
    for term in terms:
        ans = f_add(ans, term, p)
    return ans


def full_matrix(domain, values):
    ans = [0, 0, 0, 0]
    for t, j in enumerate(DOMAINS[domain]):
        ans[j] = values[t]
    return tuple(ans)


def apply_vector(vec, domain, values, p):
    ans = [0, 0, 0, 0]
    for t in range(len(values)):
        for i in range(4):
            ans[i] = (ans[i] + values[t]*vec[4*t + i]) % p
    return tuple(ans)


def finite_q(k, vec, domain, values, p, orientation="right"):
    x = full_matrix(domain, values)
    ans = apply_vector(vec, domain, values, p)
    for _ in range(k):
        ans = (f_bracket(ans, x, p) if orientation == "right"
               else f_bracket(x, ans, p))
    return ans


def rref_mod(rows, ncols, p):
    """RREF over a prime field, returning dense RREF and pivot columns."""
    dense = [[row.get(j, 0) % p for j in range(ncols)] for row in rows]
    nr = len(dense)
    rank = 0
    pivots = []
    for col in range(ncols):
        pivot = next((i for i in range(rank, nr) if dense[i][col] % p), None)
        if pivot is None:
            continue
        dense[rank], dense[pivot] = dense[pivot], dense[rank]
        inverse = pow(dense[rank][col], -1, p)
        dense[rank] = [(x*inverse) % p for x in dense[rank]]
        for i in range(nr):
            if i != rank and dense[i][col] % p:
                multiplier = dense[i][col] % p
                dense[i] = [(dense[i][j] - multiplier*dense[rank][j]) % p
                            for j in range(ncols)]
        pivots.append(col)
        rank += 1
        if rank == nr:
            break
    return dense, pivots


def nullspace_mod(rref, pivots, ncols, p):
    free = [j for j in range(ncols) if j not in pivots]
    answer = []
    for f in free:
        vec = [0] * ncols
        vec[f] = 1
        for row, pivot in enumerate(pivots):
            vec[pivot] = (-rref[row][f]) % p
        answer.append(tuple(vec))
    return answer


def finite_case(domain, k, p, orientation="right"):
    assert orientation in ("right", "left")
    nd = len(DOMAINS[domain])
    ncols = 4 * nd
    points = list(product(range(p), repeat=nd))
    rows = []
    for values in points:
        basis_q = []
        for t in range(nd):
            for i in range(4):
                vec = [0] * ncols
                vec[4*t + i] = 1
                basis_q.append(finite_q(k, tuple(vec), domain, values, p, orientation))
        for z in range(4):
            rows.append({col: basis_q[col][z] for col in range(ncols)
                         if basis_q[col][z] % p})

    rref, pivots = rref_mod(rows, ncols, p)
    nullity = ncols - len(pivots)
    nullspace = nullspace_mod(rref, pivots, ncols, p)
    expected = [tuple(x % p for x in vec)
                for vec in expected_vectors(domain, k, characteristic=p)]
    expected_rows = [{j: vec[j] for j in range(ncols) if vec[j] % p}
                     for vec in expected]
    _, expected_pivots = rref_mod(expected_rows, ncols, p)
    assert len(expected_pivots) == len(expected), (domain, k, p, "dependent basis")

    # Direct exhaustive verification, not merely substitution into the matrix.
    for vec in expected:
        for values in points:
            assert finite_q(k, vec, domain, values, p, orientation) == (0, 0, 0, 0), (
                domain, k, p, orientation, vec, values, "expected map failed")
    assert nullity == len(expected), (domain, k, p, nullity, len(expected))

    canonical_rows = [[row.get(j, 0) % p for j in range(ncols)] for row in rows]
    digest = hashlib.sha256(json.dumps(canonical_rows, separators=(",", ":")).encode()).hexdigest()
    return {
        "domain": domain, "k": k, "field": f"F_{p}", "orientation": orientation,
        "exhaustive_points": len(points), "equation_rows": len(rows),
        "equation_columns": ncols, "rank": ncols - nullity,
        "nullity": nullity, "expected_dimension": len(expected),
        "expected_basis_verified_independent": True,
        "expected_maps_verified_at_every_point": True,
        "rref_pivot_columns_zero_based": pivots,
        "nullspace_basis": [list(vec) for vec in nullspace],
        "expected_basis": [list(vec) for vec in expected],
        "equation_matrix_sha256": digest,
    }


def main():
    certificates = {
        "scope": "Linear k-supercommuting maps on standard-graded M_{1,1}",
        "arithmetic": "exact SymPy polynomial coefficients over Q and exhaustive pure-Python modular arithmetic",
        "sympy_version": sp.__version__, "python_version": platform.python_version(),
        "symbolic_bracket_normal_form_verified": check_symbolic_bracket_normal_form(),
        "symbolic": [], "finite": [],
    }
    for domain in ("A0", "A1", "A"):
        max_k = 6 if domain == "A" else 4
        for orientation in ("right", "left"):
            for k in range(1, max_k + 1):
                cert = symbolic_case(
                    domain, k,
                    check_iteration=(domain == "A" and orientation == "right"),
                    orientation=orientation)
                certificates["symbolic"].append(cert)
                print(f"Q {orientation} {domain} k={k}: rows={cert['equation_rows']} "
                      f"rank={cert['rank']} nullity={cert['nullity']} "
                      f"expected={cert['expected_dimension']} PASS")
    for p in (2, 3, 5):
        for domain in ("A0", "A1", "A"):
            for orientation in ("right", "left"):
                for k in range(1, 5):
                    cert = finite_case(domain, k, p, orientation)
                    certificates["finite"].append(cert)
                    print(f"F_{p} {orientation} {domain} k={k}: "
                          f"points={cert['exhaustive_points']} "
                          f"rank={cert['rank']} nullity={cert['nullity']} "
                          f"expected={cert['expected_dimension']} PASS")

    certificates["all_checks_passed"] = True
    (ROOT / "certificates.json").write_text(
        json.dumps(certificates, indent=2, sort_keys=True) + "\n")
    lines = [
        "EXACT CERTIFICATES FOR M_{1,1} -- ALL CHECKS PASSED",
        "No floating point and no randomization.",
        "Q systems use every formal polynomial coefficient; finite systems enumerate every point.",
        "",
    ]
    for group in ("symbolic", "finite"):
        lines.append(group.upper())
        for cert in certificates[group]:
            field = "Q" if group == "symbolic" else cert["field"]
            lines.append(
                f"{field:4s} {cert['orientation']:5s} {cert['domain']:2s} k={cert['k']} "
                f"rank={cert['rank']:2d} nullity={cert['nullity']:2d} "
                f"expected_dim={cert['expected_dimension']:2d} "
                f"rows={cert['equation_rows']:4d} "
                f"sha256={cert['equation_matrix_sha256']}")
        lines.append("")
    lines += [
        "All explicit expected bases are independent and consist of solutions.",
        "Equality with the computed nullity proves that each expected basis spans all solutions.",
        "The symbolic full-algebra cases also verify the bracket, iteration, and left/right component-sign formulas used in proof.md.",
    ]
    (ROOT / "exact-output.txt").write_text("\n".join(lines) + "\n")
    print("ALL CHECKS PASSED; wrote certificates.json and exact-output.txt")


if __name__ == "__main__":
    main()
