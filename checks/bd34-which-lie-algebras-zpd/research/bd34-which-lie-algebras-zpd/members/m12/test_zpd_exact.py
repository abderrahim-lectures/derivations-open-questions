#!/usr/bin/env python3
"""Smoke tests for the exact checker, including both certificate branches."""
from zpd_exact import LieAlgebra, exhaustive_two_step_census

for p in (2, 3):
    H = LieAlgebra(3, {(0, 1): [0, 0, 1]}, p, "Heisenberg3")
    assert H.check_lie() == (True, None)
    result = H.exhaustive_zpd()
    assert result["zpd"]
    assert result["dim_M"] == result["dim_span_K"] == 2
    assert len(result["zpd_certificate"]) == 2
    assert not result["zpd_certificate_truncated"]
    print(f"Heisenberg F_{p}: zpd certificate passed")

census = exhaustive_two_step_census(3, 2, 2)
assert census["total"] == 64
assert census["counts"] == {"zpd": 64, "non_zpd": 0}
print("Two-step (v,w)=(3,2) over F_2: all 64 bracket maps passed")
print("ALL CHECKER SMOKE TESTS PASSED")
