#!/usr/bin/env python3
"""Exact certificates for the general-tools note on BD-63.

Only integer/rational symbolic arithmetic and exhaustive finite-field arithmetic
are used.  Run from any directory with:
    python3 check_general_tools.py
The GF(2) witness file is deterministically rewritten next to this script.
"""
from __future__ import annotations

from hashlib import sha256
from itertools import product
from pathlib import Path

import sympy as sp


def rank_mod(a: list[list[int]], q: int) -> int:
    """Row rank by reduced row echelon elimination over the prime field F_q."""
    a = [[x % q for x in row] for row in a]
    m, n = len(a), len(a[0])
    r = 0
    for c in range(n):
        pivot = next((i for i in range(r, m) if a[i][c] % q), None)
        if pivot is None:
            continue
        a[r], a[pivot] = a[pivot], a[r]
        inv = pow(a[r][c], -1, q)
        a[r] = [(x * inv) % q for x in a[r]]
        for i in range(m):
            if i != r and a[i][c] % q:
                z = a[i][c] % q
                a[i] = [(a[i][j] - z * a[r][j]) % q for j in range(n)]
        r += 1
        if r == m:
            break
    return r


def det_mod(a: list[list[int]], q: int) -> int:
    """Determinant by exact row elimination in F_q."""
    a = [[x % q for x in row] for row in a]
    n = len(a)
    ans = 1
    for c in range(n):
        pivot = next((i for i in range(c, n) if a[i][c] % q), None)
        if pivot is None:
            return 0
        if pivot != c:
            a[c], a[pivot] = a[pivot], a[c]
            ans = -ans
        p = a[c][c] % q
        ans = (ans * p) % q
        inv = pow(p, -1, q)
        for i in range(c + 1, n):
            z = (a[i][c] * inv) % q
            for j in range(c + 1, n):
                a[i][j] = (a[i][j] - z * a[c][j]) % q
    return ans % q


def matrix_from_code(code: int, n: int, q: int) -> list[list[int]]:
    a = [[0] * n for _ in range(n)]
    for i in range(n - 1, -1, -1):
        for j in range(n - 1, -1, -1):
            a[i][j] = code % q
            code //= q
    assert code == 0
    return a


def code_from_matrix(a: list[list[int]], q: int) -> int:
    code = 0
    for row in a:
        for x in row:
            code = q * code + x % q
    return code


def xor_span(basis: list[int]) -> list[int]:
    out = [0]
    for b in basis:
        out += [x ^ b for x in out]
    return sorted(out)


def symbolic_tangent_certificate() -> None:
    x, t = sp.symbols("x t")
    a = sp.Matrix([[0, 1, 0], [0, 0, 1], [0, 0, 0]])
    adj_a = sp.Matrix([[0, 0, 1], [0, 0, 0], [0, 0, 0]])
    assert a.adjugate() == adj_a
    assert (x * a).adjugate() == x**2 * adj_a
    neutral = sp.trace((x * a).adjugate() * sp.eye(3))
    line_det = sp.expand((x * a + t * sp.eye(3)).det())
    assert sp.expand(neutral) == 0
    assert line_det == t**3
    print("[tangent filter: necessary, not sufficient]")
    print("A =", a.tolist())
    print("adj(A) =", adj_a.tolist())
    print("tr(adj(x*A)*I) =", neutral)
    print("det(x*A+t*I) =", line_det)


def geometric_descent_counterexample() -> None:
    """RND_bar=V_bar does not imply F_2-pointwise maximality when n=4."""
    a, b, c, d, t = sp.symbols("a b c d t")
    params = (a, b, c, d)
    m = sp.Matrix([[c, d, 0, 0], [0, 0, c, d],
                   [a, 0, b, 0], [0, a, 0, b]])
    assert sp.expand(m.det()) == 0
    adj = m.adjugate()

    # Over the algebraic closure, the rank-3 locus is a nonempty open set.
    # Thus RND is cut out by every parameter coefficient of tr(adj(M)*X).
    # The (i,j) adjugate entry multiplies X_{j,i} in that trace.
    monomial_rows: dict[tuple[int, int, int, int], list[int]] = {}
    for i in range(4):
        for j in range(4):
            p = sp.Poly(sp.expand(adj[i, j]), a, b, c, d, modulus=2)
            for monomial, coefficient in p.terms():
                assert coefficient == 1
                monomial_rows.setdefault(monomial, [0] * 16)[4 * j + i] = 1
    rows = list(monomial_rows.values())
    constraint_rank = rank_mod(rows, 2)
    assert len(rows) == 12 and constraint_rank == 12

    # The four coordinate basis vectors of V satisfy every equation, so the
    # four-dimensional nullspace is exactly V_bar.
    basis_masks = []
    for parameter in params:
        vector = [int(m[i, j].coeff(parameter)) for i in range(4) for j in range(4)]
        assert sum(vector) == 2  # each parameter occurs in two entries of M
        assert all(sum(row[k] * vector[k] for k in range(16)) % 2 == 0
                   for row in rows)
        basis_masks.append(sum(bit << k for k, bit in enumerate(vector)))
    assert len(xor_span(basis_masks)) == 16

    # Independent exhaustive check of the binary nullspace, without Gaussian
    # elimination: exactly its 16 elements are the 16 elements of V.
    row_masks = [sum(bit << k for k, bit in enumerate(row)) for row in rows]
    solutions = [x for x in range(2**16)
                 if all((x & row).bit_count() % 2 == 0 for row in row_masks)]
    assert solutions == xor_span(basis_masks)

    witness = m.subs({a: 0, b: 1, c: 0, d: 1}, simultaneous=True)
    witness_mod = [[int(witness[i, j]) % 2 for j in range(4)] for i in range(4)]
    assert rank_mod(witness_mod, 2) == 3

    outside = sp.Matrix([[0, 0, 0, 0], [0, 1, 0, 0],
                         [0, 1, 0, 0], [0, 0, 0, 0]])
    assert m[1, 1] == 0 and outside[1, 1] == 1  # hence B not in V
    line_det = sp.expand((m + t * outside).det())
    expected = t * b * c * (b + c)
    assert line_det != 0
    assert sp.Poly(line_det - expected, a, b, c, d, t, modulus=2).is_zero
    evaluations = [int(line_det.subs({a: av, b: bv, c: cv, d: dv, t: tv},
                                    simultaneous=True)) % 2
                   for av, bv, cv, dv, tv in product(range(2), repeat=5)]
    assert evaluations == [0] * 32

    adj_mod = adj.applyfunc(lambda e: sp.Poly(sp.expand(e), a, b, c, d,
                                              modulus=2).as_expr())
    print("\n[geometric maximality does not descend to F_2-pointwise maximality]")
    print("M =", m.tolist())
    print("det M = 0; rank-3 witness M(0,1,0,1) verified")
    print("adj(M) mod 2 =", adj_mod.tolist())
    print("adjugate coefficient forms = 12; rank = 12; RND_bar dimension = 4")
    print("independent exhaustive nullspace check: 16 of 65536 matrices, exactly V")
    print("all four V basis vectors lie in RND_bar, hence RND_bar = V_bar")
    print("B outside V: yes; det(M+tB) mod 2 = t*b*c*(b+c)")
    print("all 32 F_2^5 line evaluations = 0, so V+F_2*B is singular and strictly larger")


def diagonal_family_certificate() -> None:
    s, t = sp.symbols("s t")
    print("\n[Draisma diagonal family: pointwise singular, not geometrically singular]")
    for q in (2, 3, 5):
        n = q + 1
        aa = sp.diag(*([1] * q + [0]))
        bb = sp.diag(*(list(range(q)) + [1]))
        p = sp.expand((s * aa + t * bb).det())
        assert p != 0
        values = [p.subs({s: u, t: v}, simultaneous=True) % q
                  for u, v in product(range(q), repeat=2)]
        assert values == [0] * (q * q)
        print(f"q={q}, n={n}, det(s*A+t*B) = {sp.factor(p)}")
        print(f"  nonzero polynomial: yes; all {q*q} F_{q}^2 evaluations: 0")


def finite_field_maximal_certificate() -> None:
    """A dimension-five maximal singular space over F_2 and 480 witnesses."""
    # Row-major 9-bit codes: E11=0o400, E12=0o200, ..., E33=0o001.
    # W = <E11+E22, E21, E22+E33, E31, E32>.
    basis = [0o400 | 0o020, 0o040, 0o020 | 0o001, 0o004, 0o002]
    w = xor_span(basis)
    assert len(basis) == 5 and len(w) == 32
    assert all(det_mod(matrix_from_code(x, 3, 2), 2) == 0 for x in w)
    # Independent determinant implementation: integer SymPy determinant mod 2.
    assert all(int(sp.Matrix(matrix_from_code(x, 3, 2)).det()) % 2 == 0 for x in w)

    x, y, z, u, v = sp.symbols("x y z u v")
    mats = [sp.Matrix(matrix_from_code(b, 3, 2)) for b in basis]
    generic = sum((c * m for c, m in zip((x, y, z, u, v), mats)), sp.zeros(3))
    p = sp.expand(generic.det())
    assert generic == sp.Matrix([[x, 0, 0], [y, x + z, 0], [u, v, z]])
    assert p == x**2 * z + x * z**2
    assert sp.factor(p) == x * z * (x + z)
    a, b, c, d, e = sp.symbols("a b c d e")
    published_j = sp.Matrix([[a, 0, 0], [c, b, 0], [d, e, a + b]])
    identification = {a: x, b: x + z, c: y, d: u, e: v}
    identified = published_j.subs(identification, simultaneous=True)
    difference = sp.expand(identified - generic)
    assert all(sp.Poly(difference[i, j], x, y, z, u, v, modulus=2).is_zero
               for i in range(3) for j in range(3))

    rank_counts = {r: 0 for r in range(4)}
    for code in w:
        rank_counts[rank_mod(matrix_from_code(code, 3, 2), 2)] += 1
    assert rank_counts == {0: 1, 1: 5, 2: 26, 3: 0}

    # For each x outside W, give an invertible w in W + <x>.  Hence no
    # one-dimensional extension W+<x> is singular; this settles maximality.
    outside = [xcode for xcode in range(2**9) if xcode not in set(w)]
    assert len(outside) == 480
    witnesses: list[tuple[int, int]] = []
    wset = set(w)
    for xcode in outside:
        witness = next((xcode ^ a for a in w
                        if det_mod(matrix_from_code(xcode ^ a, 3, 2), 2) == 1), None)
        assert witness is not None
        # The witness is xcode+a for a in W, hence lies in W+<xcode>.
        assert witness ^ xcode in wset
        witnesses.append((xcode, witness))

    lines = [
        "# BD-63 exact GF(2) maximality witnesses",
        "# W=<E11+E22,E21,E22+E33,E31,E32>; matrices are row-major 9-bit octal codes.",
        "# For every x outside W, witness y=x+a (a in W) has det(y)=1 in F_2.",
        "# Columns: x y (three octal digits each). 480 records, sorted by x.",
    ]
    lines += [f"{xcode:03o} {witness:03o}" for xcode, witness in witnesses]
    data = "\n".join(lines) + "\n"
    path = Path(__file__).with_name("bd63-f2-maximal-witnesses.txt")
    path.write_text(data, encoding="utf-8")
    digest = sha256(data.encode("utf-8")).hexdigest()

    # Independently parse and check every published record.
    records = []
    for line in data.splitlines():
        if line.startswith("#"):
            continue
        xcode, witness = (int(token, 8) for token in line.split())
        assert xcode not in wset
        assert witness ^ xcode in wset
        witness_matrix = matrix_from_code(witness, 3, 2)
        assert det_mod(witness_matrix, 2) == 1
        # Independent determinant implementation for every published witness.
        assert int(sp.Matrix(witness_matrix).det()) % 2 == 1
        records.append(xcode)
    assert records == outside

    print("\n[exceptional J_3(F_2): maximal but not geometrically singular]")
    print("basis octal =", [f"{b:03o}" for b in basis])
    print("generic matrix =", generic.tolist())
    print("published J_3 identification: a=x, b=x+z, c=y, d=u, e=v (verified modulo 2)")
    print("det =", p, "=", sp.factor(p), "(nonzero polynomial)")
    print("dimension = 5; rank counts {0:1, 1:5, 2:26, 3:0}")
    print("outside matrices checked = 480; each has an invertible extension witness")
    print("all 32 singular determinants and all 480 witness determinants verified by two implementations")
    print("witness records = 480; nontrivial witnesses =", sum(xcode != ycode for xcode, ycode in witnesses))
    print("witness file =", path.name)
    print("witness sha256 =", digest)


def extraction_lemma_certificate() -> None:
    """Finite exact checks of the extraction lemma used in the dimension proof."""
    print("\n[extraction lemma: rank(A),rank(A+E_nn)<n implies rank(K)<n-1]")
    for n, q in ((2, 2), (2, 3), (3, 2), (3, 3), (4, 2)):
        tested = 0
        for code in range(q ** (n * n)):
            a = matrix_from_code(code, n, q)
            if rank_mod(a, q) >= n:
                continue
            a[n - 1][n - 1] = (a[n - 1][n - 1] + 1) % q
            if rank_mod(a, q) >= n:
                continue
            a[n - 1][n - 1] = (a[n - 1][n - 1] - 1) % q
            k = [row[:n - 1] for row in a[:n - 1]]
            assert rank_mod(k, q) < n - 1
            tested += 1
        print(f"n={n}, q={q}: {tested} matrices tested, no exception")


def maximal_dimension_spaces_certificate() -> None:
    print("\n[maximum-dimensional common-kernel/common-image spaces]")
    for n in (2, 3, 4):
        # Exact coordinate bases: first column zero for K, first row zero for H.
        kbasis = [sp.Matrix([[int(i == r and j == c) for j in range(n)]
                             for i in range(n)])
                  for r in range(n) for c in range(1, n)]
        hbasis = [sp.Matrix([[int(i == r and j == c) for j in range(n)]
                             for i in range(n)])
                  for r in range(1, n) for c in range(n)]
        assert len(kbasis) == len(hbasis) == n * (n - 1)

        # A common-kernel vector lies in the kernel of every basis matrix.
        k_constraints = sp.Matrix.vstack(*kbasis)
        h_constraints = sp.Matrix.vstack(*hbasis)
        k_null = k_constraints.nullspace()
        h_null = h_constraints.nullspace()
        assert len(k_null) == 1 and k_null[0] == sp.Matrix([1] + [0] * (n - 1))
        assert len(h_null) == 0

        # Generic matrices have a zero column/row, hence identically zero det.
        kvars = sp.symbols(f"k0:{n*(n-1)}")
        hvars = sp.symbols(f"h0:{n*(n-1)}")
        kgeneric = sum((x * a for x, a in zip(kvars, kbasis)), sp.zeros(n))
        hgeneric = sum((x * a for x, a in zip(hvars, hbasis)), sp.zeros(n))
        assert kgeneric.det() == 0 and hgeneric.det() == 0
        witness = sp.diag(*([0] + [1] * (n - 1)))
        assert witness.rank() == n - 1
        print(f"n={n}: dim={len(kbasis)}, generic rank={n-1}; "
              f"computed common-kernel dimensions K:{len(k_null)}, H:{len(h_null)}; "
              "left-right inequivalent")


def main() -> None:
    print("BD-63 general-tools exact certificates")
    print("Arithmetic: SymPy integer polynomials and prime-field integer elimination only")
    symbolic_tangent_certificate()
    geometric_descent_counterexample()
    diagonal_family_certificate()
    finite_field_maximal_certificate()
    extraction_lemma_certificate()
    maximal_dimension_spaces_certificate()
    print("\nALL CERTIFICATES PASSED")


if __name__ == "__main__":
    main()
