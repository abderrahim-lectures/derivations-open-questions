#!/usr/bin/env python3
"""Exact finite census: no Lie subalgebra of M_2(F_p) or T_2(F_p), p=2,3, is 3-free.

For p=3 the necessary conditions (centralizer = center and degree >= 3, BCM Lemma 3.3)
already kill every Lie subspace.  For p=2 the same filters leave 20 (M_2) and 3 (T_2)
survivors; for each survivor the arbitrary-map linear-algebra checker finds a
non-standard basic functional identity at m=1 or m=2.  All arithmetic is exact over F_p.
"""
import time
from m2t2_enum import matrix_algebra, span, describe, rref, min_degree
from m2t2_check import get_survivors, check_m
from m2t2_enum import all_subspaces, is_lie

def run_config(p, n, triangular):
    t0 = time.time()
    A, survivors, lie_count = get_survivors(p, n, triangular)
    tag = ("T" if triangular else "M") + str(n) + "(F%d)" % p
    print("\n### %s: Lie subspaces=%d, necessary survivors=%d" % (tag, lie_count, len(survivors)))
    if p == 3:
        assert len(survivors) == 0
        print("    all Lie subspaces excluded by necessary conditions (centralizer/degree)")
        print("    elapsed %.3fs" % (time.time() - t0))
        return
    # p == 2: every survivor must fail with an explicit arbitrary-map witness
    for idx, b in enumerate(survivors):
        R = span(b, p)
        desc = describe(A, b)
        found = None
        for m in (1, 2):
            failures = check_m(A, R, m, witness=True, verbose=False)
            if failures:
                kind, mm, I, J, data = failures[0]
                found = (kind, mm, I, J, data)
                break
        assert found is not None, ("survivor not refuted", tag, desc)
        kind, mm, I, J, data = found
        wn = len(data.get('witness', {}))
        print("    survivor %2d dim=%d %-46s refuted at m=%d kind=%s I=%s J=%s witness_nnz=%d"
              % (idx, len(b), str(desc), mm, kind, str(I), str(J), wn))
    print("    elapsed %.3fs" % (time.time() - t0))

if __name__ == '__main__':
    print("=== BD-16 exact census of Lie subalgebras of M_2(F_p), T_2(F_p) for p=2,3 ===")
    for p in (2, 3):
        for triangular in (0, 1):
            run_config(p, 2, bool(triangular))
    print("NO 3-FREE LIE SUBALGEBRA EXISTS IN M_2(F_p) OR T_2(F_p) FOR p=2,3")
