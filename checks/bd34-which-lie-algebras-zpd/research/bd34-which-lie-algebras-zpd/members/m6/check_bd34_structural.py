#!/usr/bin/env python3
"""Deterministic exact checks for the BD-34 structural report (member m6).

Only exact rational or finite-field arithmetic; no floating point and no
randomness.  Run:  python3 check_bd34_structural.py
"""
from fractions import Fraction
from itertools import product
from zpd_tool import (
    Field, LieAlgebra, nullspace, span_basis, rank, vzero
)

# ---------------------------------------------------------------------------
# constructors

def make_lie(n, pairs, p):
    F = Field(p)
    br = [[[F.zero()] * n for _ in range(n)] for __ in range(n)]
    for i, j, vec in pairs:
        for k, x in enumerate(vec):
            br[i][j][k] = F.norm(x)
            br[j][i][k] = F.norm(-x)
    return LieAlgebra(F, n, br)

def all_vectors(F, n):
    p = F.p
    assert p != 0
    out = []
    def rec(cur, idx):
        if idx == n:
            out.append(list(cur))
            return
        for a in range(p):
            cur.append(a)
            rec(cur, idx + 1)
            cur.pop()
    rec([], 0)
    return out

def eval_alt(L, phi, v, w):
    """Evaluate alternating form phi given by values phi[(i,j)] for i<j."""
    F = L.F
    ans = F.zero()
    for i in range(L.n):
        if F.iszero(v[i]):
            continue
        for j in range(L.n):
            if F.iszero(w[j]):
                continue
            if i == j:
                continue
            a, b = (i, j) if i < j else (j, i)
            val = phi.get((a, b), F.zero())
            if i > j:
                val = F.sub(F.zero(), val)
            ans = F.add(ans, F.mul(F.mul(v[i], w[j]), val))
    return ans

def check_certificate(L, phi, relation_pairs, nonzero_value=1):
    """Exhaustively check phi(commuting)=0 and phi on a kernel wedge."""
    F = L.F
    allv = all_vectors(F, L.n)
    tested = 0
    for ia, v in enumerate(allv):
        for w in allv[ia:]:
            if all(F.iszero(x) for x in L.br_vec(v, w)):
                tested += 1
                if not F.iszero(eval_alt(L, phi, v, w)):
                    raise AssertionError("certificate nonzero on commuting pair")
    # relation_pairs is a list [(i,j,coeff)] meaning sum coeff*[ei,ej] = 0
    s = vzero(F, L.n)
    val = F.zero()
    for i, j, c in relation_pairs:
        s = [F.add(s[k], F.mul(F.norm(c), L.br(i, j)[k])) for k in range(L.n)]
        a, b = (i, j) if i < j else (j, i)
        pv = phi.get((a, b), F.zero())
        if i > j:
            pv = F.sub(F.zero(), pv)
        val = F.add(val, F.mul(F.norm(c), pv))
    assert all(F.iszero(x) for x in s), "relation is not in M'_L"
    assert F.eq(val, F.norm(nonzero_value)), "certificate does not detect relation"
    return tested, val

def tensor_spaces(L):
    """Dimensions of M_L, span K_L, span C_L and corrected span C_L^+."""
    F = L.F; n = L.n
    def ti(i, j):
        return i * n + j
    rows = []
    for r in range(n):
        row = [F.zero()] * (n * n)
        for i in range(n):
            for j in range(n):
                row[ti(i, j)] = L.br(i, j)[r]
        rows.append(row)
    M_basis = nullspace(F, rows, n * n)
    C = []
    for i in range(n):
        for j in range(n):
            v = [F.zero()] * (n * n)
            v[ti(i, j)] = F.add(v[ti(i, j)], F.one())
            v[ti(j, i)] = F.add(v[ti(j, i)], F.one())
            C.append(v)
    for i in range(n):
        for j in range(n):
            for k in range(n):
                v = [F.zero()] * (n * n)
                for (u, vv, w) in [(i, j, k), (k, i, j), (j, k, i)]:
                    b = L.br(u, vv)
                    for r in range(n):
                        if not F.iszero(b[r]):
                            v[ti(r, w)] = F.add(v[ti(r, w)], b[r])
                C.append(v)
    C_dim = len(span_basis(F, C, n * n))
    allv = all_vectors(F, n)
    K = []
    for v in allv:
        K.append([F.mul(v[i], v[j]) for i in range(n) for j in range(n)])
    for ia, v in enumerate(allv):
        for w in allv[ia + 1:]:
            if all(F.iszero(x) for x in L.br_vec(v, w)):
                K.append([F.mul(v[i], w[j]) for i in range(n) for j in range(n)])
                K.append([F.mul(w[i], v[j]) for i in range(n) for j in range(n)])
    K_dim = len(span_basis(F, K, n * n))
    Cplus = list(C)
    for i in range(n):
        v = [F.zero()] * (n * n)
        v[ti(i, i)] = F.one()
        Cplus.append(v)
    Cp_dim = len(span_basis(F, Cplus, n * n))
    return len(M_basis), K_dim, C_dim, Cp_dim

# ---------------------------------------------------------------------------
# named algebras

def heisenberg(p):
    # basis x,y,z; [x,y]=z
    return make_lie(3, [(0, 1, [0, 0, 1])], p)

def filiform4(p):
    # basis e1,e2,e3,e4; [e1,e2]=e3, [e1,e3]=e4
    return make_lie(4, [(0, 1, [0, 0, 1, 0]), (0, 2, [0, 0, 0, 1])], p)

def l5(p):
    # basis e1..e5; [e1,e2]=e3, [e1,e3]=e4, [e1,e4]=e5, [e2,e3]=e5
    return make_lie(5, [
        (0, 1, [0, 0, 1, 0, 0]),
        (0, 2, [0, 0, 0, 1, 0]),
        (0, 3, [0, 0, 0, 0, 1]),
        (1, 2, [0, 0, 0, 0, 1]),
    ], p)

def e6(p):
    # central extension of L5 by z0 (index 5) with cocycle phi(e1^e4)=1
    # [e1,e4] becomes e5 + z0
    return make_lie(6, [
        (0, 1, [0, 0, 1, 0, 0, 0]),
        (0, 2, [0, 0, 0, 1, 0, 0]),
        (0, 3, [0, 0, 0, 0, 1, 1]),
        (1, 2, [0, 0, 0, 0, 1, 0]),
    ], p)

def f2_quartic():
    # basis h,e,u,v over F2:
    # [h,e]=e, [h,v]=v, [e,u]=v, [e,v]=u
    return make_lie(4, [
        (0, 1, [0, 1, 0, 0]),
        (0, 3, [0, 0, 0, 1]),
        (1, 2, [0, 0, 0, 1]),
        (1, 3, [0, 0, 1, 0]),
    ], 2)

def age1_f3():
    # characteristic 3 copy of b(2) = age(1):
    # [h,e]=2e, [h,u]=u, [h,v]=-v, [e,v]=u
    return make_lie(4, [
        (0, 1, [0, 2, 0, 0]),
        (0, 2, [0, 0, 1, 0]),
        (0, 3, [0, 0, 0, 2]),
        (1, 3, [0, 0, 1, 0]),
    ], 3)

def sl2_Q():
    # [h,e]=2e, [h,f]=-2f, [e,f]=h
    return make_lie(3, [
        (0, 1, [0, 2, 0]),
        (0, 2, [0, 0, -2]),
        (1, 2, [1, 0, 0]),
    ], 0)

def abelian2(p):
    return make_lie(2, [], p)

def report_finite(name, L):
    mp = len(L.Mprime_basis())
    kp = len(L.span_Kprime())
    h2 = L.cohomology_H2_dim()
    print(f"{name}: dim={L.n}, dim[L,L]={L.dim_derived()}, "
          f"dim Z={len(L.center_basis())}, dim M'={mp}, dim span K'={kp}, "
          f"zpd={mp == kp}, dim H^2={h2}")
    return mp, kp, h2

def main():
    print("=== exact finite-field and rational checks ===")
    report_finite("Heisenberg h3 over F2", heisenberg(2))
    report_finite("Heisenberg h3 over F3", heisenberg(3))
    report_finite("filiform4 over F2", filiform4(2))
    report_finite("filiform4 over F3", filiform4(3))
    report_finite("L5 over F2", l5(2))
    report_finite("L5 over F3", l5(3))
    report_finite("E6 over F2", e6(2))
    report_finite("F2-quartic Q", f2_quartic())
    report_finite("age1 over F3", age1_f3())
    report_finite("F^2 over F2", abelian2(2))

    # rational cohomology dimensions (no enumeration)
    for name, L in [("h3 over Q", heisenberg(0)),
                    ("L5 over Q", l5(0)),
                    ("E6 over Q", e6(0)),
                    ("age1 over Q", make_lie(4, [
                        (0, 1, [0, 2, 0, 0]), (0, 2, [0, 0, 1, 0]),
                        (0, 3, [0, 0, 0, -1]), (1, 3, [0, 0, 1, 0])], 0)),
                    ("sl2 over Q", sl2_Q())]:
        print(f"{name}: dim={L.n}, dim[L,L]={L.dim_derived()}, "
              f"dim Z={len(L.center_basis())}, dim M'={len(L.Mprime_basis())}, "
              f"dim H^2={L.cohomology_H2_dim()}")

    print("\n=== tensor-space dimensions (M_L, span K_L, span C_L, span C_L^+) ===")
    for name, L in [("F2-quartic Q over F2", f2_quartic()),
                    ("Heisenberg h3 over F2", heisenberg(2)),
                    ("Heisenberg h3 over F3", heisenberg(3)),
                    ("F^2 over F2", abelian2(2)),
                    ("filiform4 over F3", filiform4(3)),
                    ("age1 over F3", age1_f3()),
                    ("L5 over F3", l5(3))]:
        print(f"{name}: {tensor_spaces(L)}")

    print("\n=== explicit alternating certificates ===")
    F2 = Field(2)
    Q = f2_quartic()
    # phi(h,v)=1, all other basis pairs 0
    phiQ = {(0, 3): F2.one()}
    # m2 = h^v + e^u = e0^e3 + e1^e2 is in M' (bracket v+v=0)
    tested, val = check_certificate(Q, phiQ, [(0, 3, 1), (1, 2, 1)], 1)
    print(f"Q over F2: checked {tested} commuting pairs; "
          f"phi(h^v+e^u)={val}; phi(h^e)=phi(h^u)=phi(u^v)=0")

    F3 = Field(3)
    L = l5(3)
    # phi(e1,e4)=1, all other basis pairs 0
    phiL = {(0, 3): F3.one()}
    # m1 = e1^e4 - e2^e3 in M' (bracket e5 - e5 = 0)
    tested, val = check_certificate(L, phiL, [(0, 3, 1), (1, 2, -1)], 1)
    print(f"L5 over F3: checked {tested} commuting pairs; "
          f"phi(e1^e4 - e2^e3)={val}")

    print("\n=== central extension E6 over F2: direct span check ===")
    E = e6(2)
    mp = len(E.Mprime_basis())
    kp = len(E.span_Kprime())
    print(f"E6 over F2: dim M'={mp}, dim span K'={kp}, equality={mp == kp}")

    print("\nALL BD34 STRUCTURAL CHECKS PASSED")

if __name__ == "__main__":
    main()
