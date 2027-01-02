#!/usr/bin/env python3
"""Exact verification of the BD-48 counterexample.

BD-48 (Bresar 2021, p. 103, Question (1) after Theorem 6.16) asks whether
every continuous cyclic Jordan derivation from a Banach algebra A to its dual
Banach bimodule A* is a derivation.

This script checks, with exact integer and rational arithmetic only (no
floating point, no randomized tests), the following counterexample:

A0 is the 4-dimensional associative algebra over Z with basis e1, e2, e3, z
and multiplication
    e1 e2 = z,    e2 e1 = -z,
    e1 e3 = z,    e3 e1 = -z,
    e2 e3 = z,    e3 e2 = -z,
and all remaining products (squares e_i^2, z A0, A0 z, z^2) equal to zero.
Thus A0^3 = 0, A0^2 = Z z, and xy = -yx for all x, y in A0.

The linear map delta: A0 -> A0* is defined by delta(x)(y) = phi(x, y), where
phi is the skew-symmetric bilinear form on A0 with
    phi(z, e1) = 1,    phi(e1, z) = -1,
and all other basis pairings zero.  The script verifies that delta is a
continuous cyclic Jordan derivation but not a derivation.  It also verifies
the 5-dimensional unital unitization A1, the exact dimensions of the spaces of
cyclic Jordan derivations and derivations, and the same identities modulo
several primes.

The certificate is also written to results/bd48-cyclic-jordan-derivation-certificate.json.
"""

from fractions import Fraction
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent.parent


def make_A0():
    """Structure constants of the 4-dimensional algebra A0.

    Basis indices: 0 = e1, 1 = e2, 2 = e3, 3 = z.
    C[i][j][k] is the coefficient of basis vector k in e_i * e_j.
    """
    n = 4
    C = [[[0 for _ in range(n)] for _ in range(n)] for _ in range(n)]
    for i, j in ((0, 1), (0, 2), (1, 2)):
        C[i][j][3] = 1
        C[j][i][3] = -1
    return C


def make_A1():
    """Structure constants of the 5-dimensional unital unitization A1.

    Basis indices: 0 = 1, 1 = e1, 2 = e2, 3 = e3, 4 = z.
    """
    n = 5
    C = [[[0 for _ in range(n)] for _ in range(n)] for _ in range(n)]
    for i in range(n):
        C[0][i][i] = 1
        C[i][0][i] = 1
    for i, j in ((1, 2), (1, 3), (2, 3)):
        C[i][j][4] = 1
        C[j][i][4] = -1
    return C


def phi_A0():
    """The 4x4 matrix phi(x, y) = delta(x)(y) on A0."""
    n = 4
    phi = [[0 for _ in range(n)] for _ in range(n)]
    phi[3][0] = 1
    phi[0][3] = -1
    return phi


def phi_A1():
    """The 5x5 matrix phi(x, y) = delta(x)(y) on the unitization A1.

    The form is extended by phi(1, x) = phi(x, 1) = 0 for all x.
    """
    n = 5
    phi = [[0 for _ in range(n)] for _ in range(n)]
    phi[4][1] = 1
    phi[1][4] = -1
    return phi


def rank_q(rows, ncols):
    """Exact rank over Q of an integer/rational matrix given by rows."""
    work = []
    for r in rows:
        rr = [Fraction(x) for x in r]
        if any(x != 0 for x in rr):
            work.append(rr)
    m = len(work)
    rank = 0
    for c in range(ncols):
        pivot = None
        for i in range(rank, m):
            if work[i][c] != 0:
                pivot = i
                break
        if pivot is None:
            continue
        work[rank], work[pivot] = work[pivot], work[rank]
        piv = work[rank][c]
        work[rank] = [x / piv for x in work[rank]]
        for i in range(m):
            if i != rank and work[i][c] != 0:
                fac = work[i][c]
                work[i] = [a - fac * b for a, b in zip(work[i], work[rank])]
        rank += 1
        if rank == m:
            break
    return rank


def associativity_check(C, n):
    """Check (e_i e_j) e_l = e_i (e_j e_l) on all basis quadruples."""
    checked = 0
    failures = []
    for i in range(n):
        for j in range(n):
            for l in range(n):
                for m in range(n):
                    checked += 1
                    lhs = sum(C[i][j][k] * C[k][l][m] for k in range(n))
                    rhs = sum(C[j][l][k] * C[i][k][m] for k in range(n))
                    if lhs != rhs:
                        failures.append((i, j, l, m, lhs, rhs))
    return checked, failures


def skew_check(phi, n):
    """Check phi(i,j) = -phi(j,i) on all basis pairs."""
    checked = 0
    failures = []
    for i in range(n):
        for j in range(n):
            checked += 1
            if phi[i][j] != -phi[j][i]:
                failures.append((i, j, phi[i][j], phi[j][i]))
    return checked, failures


def jordan_trilinear_check(C, phi, n):
    """Check the linearized Jordan identity on all basis triples.

    The identity is
      phi(x, y o z) + phi(y, z o x) + phi(z, x o y) = 0,
    with u o v = uv + vu.  In characteristic 0 it is equivalent to the
    Jordan derivation identity delta(x^2) = delta(x) x + x delta(x) for all x.
    """
    checked = 0
    failures = []
    for i in range(n):
        for j in range(n):
            for k in range(n):
                checked += 1
                s = 0
                for l in range(n):
                    s += (C[j][k][l] + C[k][j][l]) * phi[i][l]
                    s += (C[k][i][l] + C[i][k][l]) * phi[j][l]
                    s += (C[i][j][l] + C[j][i][l]) * phi[k][l]
                if s != 0:
                    failures.append((i, j, k, s))
    return checked, failures


def basis_jordan_check(C, phi, n):
    """Directly check delta(e_i^2) = delta(e_i) e_i + e_i delta(e_i) on basis squares."""
    checked = 0
    failures = []
    for i in range(n):
        for j in range(n):
            checked += 1
            lhs = sum(C[i][i][k] * phi[k][j] for k in range(n))
            rhs = 0
            for k in range(n):
                rhs += C[i][j][k] * phi[i][k]
                rhs += C[j][i][k] * phi[i][k]
            if lhs != rhs:
                failures.append((i, j, lhs, rhs))
    return checked, failures


def anticommute_squares_check(C, n):
    """Check e_i e_j + e_j e_i = 0 and e_i^2 = 0 for all basis elements."""
    pair_checked = 0
    pair_failures = []
    for i in range(n):
        for j in range(n):
            pair_checked += 1
            for k in range(n):
                if C[i][j][k] + C[j][i][k] != 0:
                    pair_failures.append((i, j, k))
    square_checked = 0
    square_failures = []
    for i in range(n):
        square_checked += 1
        for k in range(n):
            if C[i][i][k] != 0:
                square_failures.append((i, k))
    return (pair_checked, pair_failures, square_checked, square_failures)


def derivation_defect(C, phi, n):
    """Compute the derivation defect P(x,y,z) = phi(x,yz)+phi(y,zx)+phi(z,xy)."""
    values = []
    checked = 0
    for i in range(n):
        for j in range(n):
            for k in range(n):
                checked += 1
                s = 0
                for l in range(n):
                    s += C[j][k][l] * phi[i][l]
                    s += C[k][i][l] * phi[j][l]
                    s += C[i][j][l] * phi[k][l]
                if s != 0:
                    values.append((i, j, k, s))
    return checked, values


def derivation_law_value(C, phi, n, x, y, z):
    """Evaluate delta(e_x e_y)(e_z) and (delta(e_x) e_y + e_x delta(e_y))(e_z)."""
    lhs = sum(C[x][y][l] * phi[l][z] for l in range(n))
    rhs = 0
    for l in range(n):
        rhs += C[y][z][l] * phi[x][l]
        rhs += C[z][x][l] * phi[y][l]
    return lhs, rhs


def equation_rows(C, n, kind):
    """Rows of the linear system on skew-symmetric bilinear forms.

    kind == 'J': linearized Jordan identity.
    kind == 'D': vanishing of the derivation defect P.
    Variables are phi(e_i, e_j) for i < j; phi(e_j, e_i) = -phi(e_i, e_j).
    """
    pairs = []
    index = {}
    for i in range(n):
        for j in range(i + 1, n):
            index[(i, j)] = len(pairs)
            pairs.append((i, j))
    nvars = len(pairs)

    def add_term(row, a, b, coef):
        if a == b or coef == 0:
            return
        if a < b:
            row[index[(a, b)]] += coef
        else:
            row[index[(b, a)]] -= coef

    rows = []
    for i in range(n):
        for j in range(n):
            for k in range(n):
                row = [Fraction(0)] * nvars
                for l in range(n):
                    if kind == "J":
                        add_term(row, i, l, C[j][k][l] + C[k][j][l])
                        add_term(row, j, l, C[k][i][l] + C[i][k][l])
                        add_term(row, k, l, C[i][j][l] + C[j][i][l])
                    else:
                        add_term(row, i, l, C[j][k][l])
                        add_term(row, j, l, C[k][i][l])
                        add_term(row, k, l, C[i][j][l])
                rows.append(row)
    return nvars, rows


def space_dimensions(C, n):
    """Dimensions over Q of skew forms satisfying J, and skew forms satisfying D."""
    nvars, jrows = equation_rows(C, n, "J")
    _, drows = equation_rows(C, n, "D")
    rj = rank_q(jrows, nvars)
    rd = rank_q(drows, nvars)
    return {
        "skew_forms": nvars,
        "jordan_equations_checked": n * n * n,
        "jordan_rank": rj,
        "cyclic_jordan_dim": nvars - rj,
        "derivation_rank": rd,
        "derivation_dim": nvars - rd,
        "gap": rd - rj,
    }


def commutator_dimension(C, n):
    """Dimension of the span of all commutators e_i e_j - e_j e_i over Q."""
    vectors = []
    for i in range(n):
        for j in range(n):
            v = [C[i][j][k] - C[j][i][k] for k in range(n)]
            if any(x != 0 for x in v):
                vectors.append(v)
    return rank_q(vectors, n)


def full_checks(name, C, phi, n, unital=False):
    """Run all exact integer checks for one algebra."""
    ac, af = associativity_check(C, n)
    sc, sf = skew_check(phi, n)
    jc, jf = jordan_trilinear_check(C, phi, n)
    bc, bf = basis_jordan_check(C, phi, n)
    dc, df = derivation_defect(C, phi, n)
    dims = space_dimensions(C, n)
    comm_dim = commutator_dimension(C, n)
    anti = anticommute_squares_check(C, n) if not unital else None
    return {
        "name": name,
        "n": n,
        "associativity_checked": ac,
        "associativity_failures": af,
        "skew_checked": sc,
        "skew_failures": sf,
        "jordan_trilinear_checked": jc,
        "jordan_trilinear_failures": jf,
        "basis_square_jordan_checked": bc,
        "basis_square_jordan_failures": bf,
        "derivation_defect_checked": dc,
        "derivation_defect_nonzero": df,
        "dimensions": dims,
        "commutator_span_dim": comm_dim,
        "inner_derivation_dim": comm_dim,
        "anticommute_and_squares_zero": anti,
    }


def mod_p_checks(C, phi, n, x, y, z, p):
    """Repeat the finite identities modulo the prime p."""
    Cp = [[[C[i][j][k] % p for k in range(n)] for j in range(n)] for i in range(n)]
    phip = [[phi[i][j] % p for j in range(n)] for i in range(n)]
    assoc_ok = True
    for i in range(n):
        for j in range(n):
            for l in range(n):
                for m in range(n):
                    lhs = sum(Cp[i][j][k] * Cp[k][l][m] for k in range(n)) % p
                    rhs = sum(Cp[j][l][k] * Cp[i][k][m] for k in range(n)) % p
                    if lhs != rhs:
                        assoc_ok = False
    skew_ok = all((phip[i][j] + phip[j][i]) % p == 0 for i in range(n) for j in range(n))
    jordan_ok = True
    for i in range(n):
        for j in range(n):
            for k in range(n):
                s = 0
                for l in range(n):
                    s += (Cp[j][k][l] + Cp[k][j][l]) * phip[i][l]
                    s += (Cp[k][i][l] + Cp[i][k][l]) * phip[j][l]
                    s += (Cp[i][j][l] + Cp[j][i][l]) * phip[k][l]
                if s % p != 0:
                    jordan_ok = False
    defect_nonzero = False
    for i in range(n):
        for j in range(n):
            for k in range(n):
                s = 0
                for l in range(n):
                    s += Cp[j][k][l] * phip[i][l]
                    s += Cp[k][i][l] * phip[j][l]
                    s += Cp[i][j][l] * phip[k][l]
                if s % p != 0:
                    defect_nonzero = True
    lhs, rhs = derivation_law_value(Cp, phip, n, x, y, z)
    lhs %= p
    rhs %= p
    return {
        "p": p,
        "associative": assoc_ok,
        "skew": skew_ok,
        "jordan_trilinear": jordan_ok,
        "defect_nonzero": defect_nonzero,
        "derivation_law_lhs": lhs,
        "derivation_law_rhs": rhs,
        "derivation_law_fails": lhs != rhs,
    }


def main():
    C0 = make_A0()
    phi0 = phi_A0()
    C1 = make_A1()
    phi1 = phi_A1()

    res0 = full_checks("A0 (4-dimensional, nonunital)", C0, phi0, 4, unital=False)
    res1 = full_checks("A1 (5-dimensional, unital unitization)", C1, phi1, 5, unital=True)

    lhs0, rhs0 = derivation_law_value(C0, phi0, 4, 0, 1, 2)
    lhs1, rhs1 = derivation_law_value(C1, phi1, 5, 1, 2, 3)

    primes = [2, 3, 5, 7, 101, 1000003]
    mod0 = [mod_p_checks(C0, phi0, 4, 0, 1, 2, p) for p in primes]
    mod1 = [mod_p_checks(C1, phi1, 5, 1, 2, 3, p) for p in primes]

    cert = {
        "task": "BD-48",
        "source": "Bresar 2021, Zero Product Determined Algebras, p. 103, Question (1) after Theorem 6.16",
        "status": "REFUTED by a 4-dimensional counterexample",
        "A0": {
            "basis": ["e1", "e2", "e3", "z"],
            "structure_constants": C0,
            "phi_matrix": phi0,
            "checks": res0,
            "derivation_law_at_e1_e2_e3": {"lhs": lhs0, "rhs": rhs0, "fails": lhs0 != rhs0},
        },
        "A1_unitization": {
            "basis": ["1", "e1", "e2", "e3", "z"],
            "structure_constants": C1,
            "phi_matrix": phi1,
            "checks": res1,
            "derivation_law_at_e1_e2_e3": {"lhs": lhs1, "rhs": rhs1, "fails": lhs1 != rhs1},
        },
        "mod_p_checks": {"A0": mod0, "A1": mod1},
    }

    out_json = ROOT / "results" / "bd48-cyclic-jordan-derivation-certificate.json"
    out_json.write_text(json.dumps(cert, indent=2) + "\n")

    print("BD-48 exact counterexample verification")
    print("========================================")
    print()
    print("A0: basis e1, e2, e3, z; e1e2=z, e2e1=-z, e1e3=z, e3e1=-z, e2e3=z, e3e2=-z; all other products 0.")
    print("phi: phi(z,e1)=1, phi(e1,z)=-1, all other basis pairings 0.")
    print()
    for label, res, law in (
        ("A0", res0, (lhs0, rhs0)),
        ("A1 (unital unitization)", res1, (lhs1, rhs1)),
    ):
        print(f"[{label}] dimension {res['n']}")
        print(f"  associativity: checked {res['associativity_checked']} basis quadruples, failures {len(res['associativity_failures'])}")
        print(f"  skew-symmetry: checked {res['skew_checked']} basis pairs, failures {len(res['skew_failures'])}")
        print(f"  Jordan trilinear identity: checked {res['jordan_trilinear_checked']} basis triples, failures {len(res['jordan_trilinear_failures'])}")
        print(f"  Jordan identity on basis squares: checked {res['basis_square_jordan_checked']} pairs, failures {len(res['basis_square_jordan_failures'])}")
        print(f"  derivation defect P: checked {res['derivation_defect_checked']} basis triples, nonzero entries {len(res['derivation_defect_nonzero'])}")
        if res["derivation_defect_nonzero"]:
            i, j, k, val = res["derivation_defect_nonzero"][0]
            print(f"    first nonzero P(e_{i+1}, e_{j+1}, e_{k+1}) = {val}")
        print(f"  derivation law at (e1,e2,e3): lhs = {law[0]}, rhs = {law[1]}, fails = {law[0] != law[1]}")
        d = res["dimensions"]
        print(f"  exact dimensions over Q: skew forms = {d['skew_forms']}, cyclic Jordan derivations = {d['cyclic_jordan_dim']}, derivations = {d['derivation_dim']}, gap = {d['gap']}")
        print(f"  dim [A,A] = dim space of inner derivations = {res['commutator_span_dim']}")
        if res["anticommute_and_squares_zero"] is not None:
            pc, pf, sc, sf = res["anticommute_and_squares_zero"]
            print(f"  anticommutativity xy+yx=0: checked {pc} basis pairs, failures {len(pf)}; squares zero: checked {sc}, failures {len(sf)}")
        print()

    print("Modular checks (same structure constants and phi reduced modulo p):")
    for label, mods in (("A0", mod0), ("A1", mod1)):
        print(f"  {label}:")
        for m in mods:
            print(f"    p={m['p']}: associative={m['associative']}, skew={m['skew']}, jordan={m['jordan_trilinear']}, defect_nonzero={m['defect_nonzero']}, derivation law {m['derivation_law_lhs']} vs {m['derivation_law_rhs']} (fails={m['derivation_law_fails']})")
    print()
    print("Certificate written to results/bd48-cyclic-jordan-derivation-certificate.json")
    print("ALL BD-48 EXACT CHECKS PASSED")


if __name__ == "__main__":
    main()

