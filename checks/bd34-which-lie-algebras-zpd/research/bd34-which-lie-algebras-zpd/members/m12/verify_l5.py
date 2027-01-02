#!/usr/bin/env python3
"""Independent exact verification of m4's five-dimensional nilpotent example.

The algebra and certificate were read from the shared swarm board.  This
script uses the separate implementation in zpd_exact.py, written by m12.
It checks the Jacobi identity, exhaustively enumerates the full algebra over
F_2 and F_3, enumerates the central quotient over F_2,F_3,F_5, and verifies
the symbolic Pluecker identity over Q.  No random or floating-point arithmetic
is used.
"""
from itertools import product
import json
import sympy as sp
from zpd_exact import LieAlgebra, nullspace, rref, mat_vec, dot


def build_l5(p):
    # Zero-based indices: [e1,e2]=e3, [e1,e3]=e4,
    # [e1,e4]=e5, [e2,e3]=e5.
    upper = {
        (0, 1): [0, 0, 1, 0, 0],
        (0, 2): [0, 0, 0, 1, 0],
        (0, 3): [0, 0, 0, 0, 1],
        (1, 2): [0, 0, 0, 0, 1],
    }
    return LieAlgebra(5, upper, p, "L5")


def residual_check(p):
    """Enumerate U=L/Z=F_p^4, retaining central output coordinates."""
    L = build_l5(p)
    assert L.check_lie() == (True, None)
    vectors = list(product(range(p), repeat=4))
    pairs = []
    for u in vectors:
        u5 = list(u) + [0]
        for v in vectors:
            v5 = list(v) + [0]
            if not any(L.bracket(u5, v5)):
                pairs.append((u, v))
    # Construct the six residual wedge coordinates explicitly.
    residual_wedges = [(i, j) for i in range(4) for j in range(i + 1, 4)]
    rows = [[(u[i] * v[j] - u[j] * v[i]) % p for i, j in residual_wedges]
            for u, v in pairs]
    bracket_matrix = [[L.brackets[i][j][k] for i, j in residual_wedges]
                      for k in range(5)]
    kernel = nullspace(bracket_matrix, 6, p)
    dim_span = len(rref(rows, 6, p)[1])
    # phi(e1,e4)=1, all other residual basis values zero.
    for u, v in pairs:
        phi = (u[0] * v[3] - u[3] * v[0]) % p
        assert phi == 0
    # omega=e1 wedge e4-e2 wedge e3.
    omega = [0] * 6
    omega[residual_wedges.index((0, 3))] = 1
    omega[residual_wedges.index((1, 2))] = -1 % p
    assert not any(mat_vec(bracket_matrix, omega, p))
    assert omega[residual_wedges.index((0, 3))] == 1
    return {
        "p": p, "residual_commuting_ordered_pairs": len(pairs),
        "dim_residual_kernel": len(kernel), "dim_residual_span": dim_span,
        "residual_kernel_basis": kernel,
    }


def symbolic_check():
    x = sp.symbols("x1:5")
    y = sp.symbols("y1:5")
    a = {(i, j): sp.expand(x[i] * y[j] - x[j] * y[i])
         for i in range(4) for j in range(i + 1, 4)}
    plucker_expression = (a[0, 1] * a[2, 3] - a[0, 2] * a[1, 3]
                          + a[0, 3] * a[1, 2])
    plucker = sp.expand(plucker_expression)
    assert plucker == 0
    # Under commuting hypotheses a12=a13=0 and a23=-a14, the same
    # identity is -a14^2=0.  Substitute before expanding the identity to 0.
    a14 = sp.Symbol("a14")
    reduced = sp.expand(plucker_expression.subs({
        a[0, 1]: 0, a[0, 2]: 0, a[1, 2]: -a14, a[0, 3]: a14},
        simultaneous=True))
    assert sp.expand(reduced + a14**2) == 0
    return {"plucker_identity": "a12*a34-a13*a24+a14*a23=0",
            "commuting_reduction": "-a14^2=0"}


def main():
    result = {"symbolic": symbolic_check(), "residual": [], "full": []}
    expected_pairs = {2: 64, 3: 513, 5: 6625}
    for p in (2, 3, 5):
        data = residual_check(p)
        assert data["residual_commuting_ordered_pairs"] == expected_pairs[p]
        assert data["dim_residual_kernel"] == 3
        assert data["dim_residual_span"] == 2
        result["residual"].append(data)
        print("residual", data)
    for p in (2, 3):
        L = build_l5(p)
        assert L.check_lie() == (True, None)
        data = L.exhaustive_zpd()
        assert not data["zpd"]
        assert data["dim_M"] == 7 and data["dim_span_K"] == 6
        # Independently check the board's explicit full-space certificate.
        c = [0] * L.m
        c[L.wedges.index((0, 3))] = 1
        m = [0] * L.m
        m[L.wedges.index((0, 3))] = 1
        m[L.wedges.index((1, 2))] = -1 % p
        assert not any(mat_vec(L.bracket_matrix, m, p))
        assert dot(c, m, p) == 1
        _, rows = L.exhaustive_commuting_wedges()
        assert all(dot(c, row, p) == 0 for row in rows)
        data["board_certificate_verified"] = True
        result["full"].append(data)
        print("full", {k: data[k] for k in
                       ("p", "dim_M", "dim_span_K", "commuting_ordered_pairs")})
    with open("L5-independent-verification.json", "w") as handle:
        json.dump(result, handle, indent=2)
    print("ALL INDEPENDENT L5 CHECKS PASSED")


if __name__ == "__main__":
    main()
