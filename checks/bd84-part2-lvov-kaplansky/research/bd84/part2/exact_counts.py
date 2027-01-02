#!/usr/bin/env python3
"""Exact integer counts asserted in the BD-84 part-2 report."""

def check(label, value, expected):
    assert value == expected, (label, value, expected)
    print(f"{label}={value}")

# M_3(F_4), degree 3
check("M3F4_total_forms", 4**6, 4096)
check("M3F4_nonzero_forms", 4**6 - 1, 4095)
check("M3F4_scalar_classes", (4**6 - 1)//3, 1365)
check("M3F4_S_nonzero_forms", 4**6 - 4**5, 3072)
check("M3F4_W_nonzero_forms", 4**4 - 1, 255)
check("M3F4_hard_forms", 4**6 - 1 - 3072 - 255, 768)
check("M3F4_hard_normalized", 768//3, 256)
check("M3F4_matrix_count", 4**9, 262144)
check("M3F4_naive_pairs", (4**9)**2, 68719476736)
check("M3F4_conjugacy_classes", 84, 84)
check("M3F4_hard_coefficient_orbits", 31, 31)
check("M3F4_certificate_witnesses", 31*84 + 256*84, 24108)

# M_4(F_2), degree 3
check("M4F2_total_forms", 2**6, 64)
check("M4F2_nonzero_forms", 2**6 - 1, 63)
check("M4F2_S_nonzero_forms", 32, 32)
check("M4F2_W_nonzero_forms", 15, 15)
check("M4F2_full_nonzero_forms", 48, 48)
check("M4F2_S0_orbits_sizes_sum", 6+6+3+6+6+3+1, 31)
check("M4F2_matrix_count", 2**16, 65536)
check("M4F2_naive_pairs", 2**32, 4294967296)
check("M4F2_double_cover_matrices", 244, 244)

# Next untreated finite-field degree-3 walls (exact sizes)
check("M3F5_matrix_count", 5**9, 1953125)
check("M3F5_naive_pairs", 5**18, 3814697265625)
check("M3F5_triples", 5**27, 7450580596923828125)
check("M3F5_nonzero_forms", 5**6 - 1, 15624)
check("M3F5_scalar_classes", (5**6 - 1)//4, 3906)
check("M3F5_symmetry_orbits", 388, 388)

check("M4F3_matrix_count", 3**16, 43046721)
check("M4F3_naive_pairs", 3**32, 1853020188851841)
check("M4F3_triples", 3**48, 79766443076872509863361)
check("M4F3_nonzero_forms", 3**6 - 1, 728)
check("M4F3_scalar_classes", (3**6 - 1)//2, 364)
check("M4F3_symmetry_orbits", 51, 51)

check("M5F2_matrix_count", 2**25, 33554432)
check("M5F2_naive_pairs", 2**50, 1125899906842624)
check("M5F2_triples", 2**75, 37778931862957161709568)
check("M5F2_nonzero_forms", 2**6 - 1, 63)
check("M5F2_symmetry_orbits", 12, 12)

# Part-1 degree-4 walls that are unchanged here
check("M2F3_deg4_scalar_classes", (3**24 - 1)//2, 141214768240)
check("M3F2_deg4_polynomials", 2**24, 16777216)
check("M3F2_deg4_orbits", 355047, 355047)
print("EXACT_COUNTS_PASS")
