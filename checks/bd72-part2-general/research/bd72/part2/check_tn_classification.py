#!/usr/bin/env python3
"""Exact certificates for the degree-3 classification on T_n(K), n >= 3.

Run from any directory through reproduce.sh, or from the repository root with
    PYTHONDONTWRITEBYTECODE=1 python3 research/bd72/part2/check_tn_classification.py
Only integer arithmetic modulo primes and exact SymPy expressions are used.
"""
from __future__ import annotations

import gc
from pathlib import Path
import sys
import time

import numpy as np
import sympy as sp

sys.path.insert(0, str(Path(__file__).resolve().parents[3]))
sys.path.insert(0, str(Path(__file__).resolve().parent))

from research.bd72.algebras import upper_triangular
from research.bd72.exact_linear import in_span, span_basis
from research.bd72.run_all import ORDER3, check_f_derivation_tuples
from research.bd72.scan_t2_d3 import coeff_vectors
from fast_scan import CachedDegree3, rref_np


def symbolic_substitution_table():
    """Check the 18 two-radical/one-diagonal equations over Z(r,s,t,u,v)."""
    r, s, t, u, v = sp.symbols("r s t u v")
    lam, a0, a1, a2 = sp.symbols("lambda a0 a1 a2")
    w = -r - s - t - u - v
    co = [r, s, t, u, v, w]
    X, Y, Z = r + t + u, u + v + w, r + s + v
    a = [a0, a1, a2]

    def e(i, j):
        m = sp.zeros(3)
        m[i, j] = 1
        return m

    def comm(x, y):
        return x * y - y * x

    m, n = e(0, 1), e(1, 2)
    diagonals = [e(i, i) for i in range(3)]
    orders = [
        (0, 1, 2), (0, 2, 1), (1, 0, 2),
        (1, 2, 0), (2, 0, 1), (2, 1, 0),
    ]

    def f(x, y, z):
        args = (x, y, z)
        return sum((c * args[sig[0]] * args[sig[1]] * args[sig[2]]
                    for c, sig in zip(co, ORDER3)), sp.zeros(3))

    # Each entry is 2*lambda*f - S_h, in the six orders above.
    expected = [
        [2*lam*r-a0*X, 2*lam*s+a0*X,
         2*lam*t+a0*Y, 2*lam*v-a0*Z,
         2*lam*u-a0*Y, 2*lam*w+a0*Z],
        [2*lam*t-a1*X, 2*lam*v+a1*X,
         2*lam*r+a1*Y, 2*lam*s-a1*Z,
         2*lam*w-a1*Y, 2*lam*u+a1*Z],
        [2*lam*u-a2*X, 2*lam*w+a2*X,
         2*lam*s+a2*Y, 2*lam*r-a2*Z,
         2*lam*v-a2*Y, 2*lam*t+a2*Z],
    ]
    for k, d in enumerate(diagonals):
        objects = (d, m, n)
        for j, order in enumerate(orders):
            x, y, z = (objects[q] for q in order)
            fval = sp.expand(f(x, y, z)[0, 2])
            if order[0] == 0:
                sh = a[k] * X * comm(y, z)
            elif order[1] == 0:
                sh = a[k] * Y * comm(z, x)
            else:
                sh = a[k] * Z * comm(x, y)
            direct = sp.expand(2 * lam * fval - sh[0, 2])
            assert sp.expand(direct - expected[k][j]) == 0, (k, order, direct, expected[k][j])
    print("symbolic 18-equation substitution table: PASS")


def check_uniform_alternating_witness():
    """Basis-triple checks for D(X)=X_11 E_1n on small n, over Z/3."""
    vec = [1, -1, -1, 1, 1, -1]
    for n in (2, 3, 4, 5):
        p = 3
        al = upper_triangular(n, p)
        co = {ORDER3[i]: vec[i] % p for i in range(6)}
        d = al.dim
        D = [0] * (d * d)
        D[n - 1] = 1                 # input E_11, output E_1n
        tuples = list(__import__("itertools").product(al.basis(), repeat=3))
        ok, bad, lhs, rhs = check_f_derivation_tuples(al, D, co, 3, tuples)
        assert ok, (n, bad, lhs, rhs)
        der = al.derivation_space_vectors()
        allgamma = al.center_valued_gamma_space(co, 3, False)
        allstd = span_basis(der + allgamma, p, d * d)
        assert in_span(D, span_basis(al.f_derivation_space(co, 3), p, d*d), p, d*d)
        assert not in_span(D, allstd, p, d * d)
        print(f"alternating witness T_{n}: {len(tuples)} basis triples; outside Der+all central maps: PASS")


def crosscheck_fast_solver():
    """Compare the cached integer solver with the project's original solver."""
    al = upper_triangular(3, 3)
    fast = CachedDegree3(al)
    for co in coeff_vectors(3, 3):
        rows, _ = fast.rows(co)
        original = al.f_derivation_coeff_rows(co, 3)
        a, _ = rref_np(rows, 3, al.dim ** 2)
        b, _ = rref_np(np.asarray(original, dtype=np.int64), 3, al.dim ** 2)
        assert np.array_equal(a, b)
        v0 = al.f_derivation_space(co, 3)
        v1 = fast.compute(co)["V"]
        b0 = span_basis(v0, 3, al.dim ** 2)
        b1 = span_basis(v1, 3, al.dim ** 2)
        assert all(in_span(x, b1, 3, al.dim ** 2) for x in v0)
        assert all(in_span(x, b0, 3, al.dim ** 2) for x in v1)
    print("cached solver vs original solver, all 121 T_3(F_3) forms: PASS")


def exhaustive_classification(n, p):
    al = upper_triangular(n, p)
    cached = CachedDegree3(al)
    polys = coeff_vectors(p, 3)
    counts = {"case2": 0, "alternating": 0, "derivation": 0}
    t0 = time.time()
    for co in polys:
        result = cached.compute(co)
        r, s, t, u, v, w = [co[sig] % p for sig in ORDER3]
        X, Y, Z = (r+t+u) % p, (u+v+w) % p, (r+s+v) % p
        # Projective alternating test: (r,s,t,u,v,w)=q^{-1}(1,-1,-1,1,1,-1).
        alt = any((r*q-1) % p == 0 and (s*q+1) % p == 0 and (t*q+1) % p == 0
                  and (u*q-1) % p == 0 and (v*q-1) % p == 0 and (w*q+1) % p == 0
                  for q in range(1, p))
        if X == Y == Z == 0:
            counts["case2"] += 1
            assert result["vin"] and result["sin"]
            assert len(result["V"]) == len(result["std"])
        elif alt:
            counts["alternating"] += 1
            assert not result["vin"]
            D = [0] * (al.dim * al.dim)
            D[n - 1] = 1
            assert in_span(D, result["Vr"], p, al.dim ** 2)
            allgamma = al.center_valued_gamma_space(co, 3, False)
            allstd = span_basis(cached.der + allgamma, p, al.dim ** 2)
            assert not in_span(D, allstd, p, al.dim ** 2)
        else:
            counts["derivation"] += 1
            assert len(result["V"]) == len(cached.der)
            assert all(in_span(x, result["Vr"], p, al.dim ** 2) for x in cached.der)
            assert result["vin"]
    assert counts["case2"] == p + 1
    assert counts["alternating"] == 1
    assert counts["derivation"] == len(polys) - p - 2
    print(f"T_{n}(F_{p}): {len(polys)} projective forms; derivation-only={counts['derivation']}, "
          f"Case-2 equality={counts['case2']}, alternating failure=1; "
          f"elapsed={time.time()-t0:.1f}s: PASS")
    del cached
    gc.collect()


def main():
    t0 = time.time()
    symbolic_substitution_table()
    check_uniform_alternating_witness()
    crosscheck_fast_solver()
    for n, p in [(3, 3), (3, 5), (3, 7), (4, 3), (4, 5)]:
        exhaustive_classification(n, p)
    print(f"ALL m9 EXACT CHECKS PASSED in {time.time()-t0:.1f}s")


if __name__ == "__main__":
    main()
