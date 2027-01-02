#!/usr/bin/env python3
"""Exact reproduction of m12's seven-dimensional two-step example."""
from itertools import product
import json
import sympy as sp
from zpd_exact import LieAlgebra, nullspace, rref, mat_vec, dot


def build_l7(p):
    # [e2,e3]=z1, [e3,e4]=z2, [e1,e3]=z3, [e2,e4]=-z3.
    upper = {
        (1, 2): [0, 0, 0, 0, 1, 0, 0],
        (2, 3): [0, 0, 0, 0, 0, 1, 0],
        (0, 2): [0, 0, 0, 0, 0, 0, 1],
        (1, 3): [0, 0, 0, 0, 0, 0, -1],
    }
    return LieAlgebra(7, upper, p, "L7-two-step")


def residual_check(p):
    L = build_l7(p)
    assert L.check_lie() == (True, None)
    wedges = [(i, j) for i in range(4) for j in range(i + 1, 4)]
    bracket_matrix = [[L.brackets[i][j][k] for i, j in wedges]
                      for k in range(7)]
    kernel = nullspace(bracket_matrix, 6, p)
    vectors = list(product(range(p), repeat=4))
    pairs = []
    rows = []
    for u in vectors:
        for v in vectors:
            bracket = [sum(L.brackets[i][j][k] *
                           (u[i] * v[j] - u[j] * v[i])
                           for i, j in wedges) % p for k in range(7)]
            if not any(bracket):
                pairs.append((u, v))
                rows.append([(u[i] * v[j] - u[j] * v[i]) % p
                             for i, j in wedges])
    assert len(kernel) == 3
    assert len(rref(rows, 6, p)[1]) == 2
    for u, v in pairs:
        assert (u[0] * v[2] - u[2] * v[0]) % p == 0
    omega = [0] * 6
    omega[wedges.index((0, 2))] = 1
    omega[wedges.index((1, 3))] = 1
    assert not any(mat_vec(bracket_matrix, omega, p))
    assert omega[wedges.index((0, 2))] == 1
    return {"p": p, "commuting_pairs": len(pairs),
            "dim_kernel": len(kernel), "dim_span": 2}


def symbolic_check():
    x = sp.symbols("x1:5")
    y = sp.symbols("y1:5")
    a = {(i, j): sp.expand(x[i] * y[j] - x[j] * y[i])
         for i in range(4) for j in range(i + 1, 4)}
    expression = (a[0, 1] * a[2, 3] - a[0, 2] * a[1, 3]
                  + a[0, 3] * a[1, 2])
    assert sp.expand(expression) == 0
    # The commuting equations are d=a23=0, f=a34=0, and b=a13=a24.
    A, B, C, D, E, F = sp.symbols("A B C D E F")
    q = A * F - B * E + C * D
    assert sp.expand(q.subs({D: 0, F: 0, E: B})) == -B**2
    return {"plucker": "af-be+cd=0", "on_commuting_kernel": "-b^2=0"}


def main():
    result = {"symbolic": symbolic_check(), "residual": [], "full": None}
    expected = {2: 64, 3: 513, 5: 6625}
    for p in (2, 3, 5):
        data = residual_check(p)
        assert data["commuting_pairs"] == expected[p]
        result["residual"].append(data)
        print("residual", data)
    L = build_l7(2)
    assert L.check_lie() == (True, None)
    full = L.exhaustive_zpd()
    assert not full["zpd"]
    assert full["dim_M"] == 18 and full["dim_span_K"] == 17
    assert full["commuting_ordered_pairs"] == 4096
    c = [0] * L.m
    c[L.wedges.index((0, 2))] = 1
    m = [0] * L.m
    m[L.wedges.index((0, 2))] = 1
    m[L.wedges.index((1, 3))] = 1
    assert not any(mat_vec(L.bracket_matrix, m, 2))
    assert dot(c, m, 2) == 1
    _, rows = L.exhaustive_commuting_wedges()
    assert all(dot(c, row, 2) == 0 for row in rows)
    full["explicit_certificate_verified"] = True
    result["full"] = full
    with open("L7-independent-verification.json", "w") as handle:
        json.dump(result, handle, indent=2)
    print("full", {k: full[k] for k in
                   ("p", "dim_M", "dim_span_K", "commuting_ordered_pairs")})
    print("ALL L7 CHECKS PASSED")


if __name__ == "__main__":
    main()
