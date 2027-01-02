#!/usr/bin/env python3
"""Direct exhaustive degree-3 scans on scalar block-upper algebras.

Checks the closed criterion
    V_f <= Std_f  <=>  Q != 0 or (X=Y=Z and f is not alternating)
over F_3 for A = [[F_3, F_3^m],[0,F_3]], m=1,2,3 (dims 3,4,5), and checks
the predicted dimensions dim V_f, dim Std_f, dim(V_f+Std_f), dim(V_f cap Std_f).
Uses only exact rational row reduction over F_3.
"""
from itertools import combinations, permutations, product
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[3]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))
from research.bd72.exact_linear import (span_basis, span_dimension, in_span,
                                        standard_space)
from research.bd72.algebras import block_upper
from research.bd72.scan_t2_d3 import coeff_vectors

def main():
    p = 3
    forms = coeff_vectors(p, 3)  # projective nonzero, alpha=0
    print(f"Direct block-upper F_3 scans: {len(forms)} projective degree-3 forms")
    for m in [1, 2, 3]:
        al = block_upper(m, p)
        d = al.dim
        der = al.derivation_space_vectors()
        stats = {}
        for co in forms:
            # recover coefficients in order 123,132,213,231,312,321
            order = [(0,1,2),(0,2,1),(1,0,2),(1,2,0),(2,0,1),(2,1,0)]
            c = [co.get(sig, 0) % p for sig in order]
            c1, c2, c3, c4, c5, c6 = c
            X = (c1 + c3 + c4) % p
            Y = (c4 + c5 + c6) % p
            Z = (c1 + c2 + c5) % p
            Q = (c1*c2 + c1*c3 + c1*c4 + c1*c5 + c2*c2 + c2*c3 + c2*c4 +
                 c2*c5 + c3*c3 + c3*c4 + c3*c5 + c4*c5) % p
            alt = all((c[i] - [1, -1, -1, 1, 1, -1][i]) % p == 0 for i in range(6))
            pred = (Q != 0) or (X == Y == Z and not alt)
            V = al.f_derivation_space(co, 3)
            gam = al.center_valued_gamma_space(co, 3, True)
            std = span_basis(der + gam, p, d*d)
            Vb = span_basis(V, p, d*d)
            actual = all(in_span(v, std, p, d*d) for v in V)
            assert actual == pred, (m, co, actual, pred)
            # dimension predictions
            r = 1 if alt else (2 if X == Y == Z == 0 else (3 if X == Y == Z else (4 if Q != 0 else 3)))
            t = 0 if X == Y == Z == 0 else (1 if X == Y == Z else 2)
            dimV_pred = 6 - r if not alt else 6
            # Der(A) for scalar block-upper dim m+2: dim = m + m^2
            dimDer = len(der)
            dimStd_pred = dimDer + 2
            if not alt:
                dimV_pred = dimDer + 4 - r
                dimInt_pred = dimDer + (2 - t)
                dimSum_pred = dimDer + 4 - r + t
            else:
                dimV_pred = dimDer + 7 - r  # r=1, alt: +2m? check below per algebra
                dimInt_pred = dimDer + 1  # 4-t -2? use formula 4-t for nonalt; alt separately
                dimSum_pred = dimV_pred + dimStd_pred - dimInt_pred
            if alt:
                # T2 m=1: dimDer=2, dimV=6, dimStd=4, int=3, sum=7
                # general V dimension m: V_alt dim = m^2+2m+3 = dimDer + m + 3? dimDer=m^2+m
                dimV_pred = dimDer + m + 3
                dimInt_pred = dimDer + 1
                dimSum_pred = dimV_pred + dimStd_pred - dimInt_pred
            assert len(std) == dimStd_pred, (m, len(std), dimStd_pred)
            assert len(Vb) == dimV_pred, (m, co, len(Vb), dimV_pred)
            int_dim = span_dimension(list(Vb) + std, p, d*d)  # not needed
            actual_int = len(Vb) + len(std) - span_dimension(list(Vb) + std, p, d*d)
            assert actual_int == dimInt_pred, (m, co, actual_int, dimInt_pred)
            assert span_dimension(list(Vb) + std, p, d*d) == dimSum_pred, (m, co)
            key = (actual, len(Vb), len(std), dimInt_pred, dimSum_pred)
            stats[key] = stats.get(key, 0) + 1
        print(f"  block_upper(m={m},F_3): dim={d}, dimDer={len(der)}")
        for key, cnt in sorted(stats.items()):
            print(f"    count={cnt}: V<=Std={key[0]}, dimV={key[1]}, dimStd={key[2]}, "
                  f"dimInt={key[3]}, dimSum={key[4]}")
    print("ALL BLOCK-UPPER DIRECT F_3 SCANS PASSED")

if __name__ == "__main__":
    main()
