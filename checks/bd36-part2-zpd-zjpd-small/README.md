# BD-36 part 2: Exact censuses settle the three part-2 finite zpd/zJpd questions: no unital F_2 separation in dims 4-6, a certified dim-13 example (so 7<=d_min<=13), and complete dim-3 results over F_2, F_3, F_5; dims 7-12 and full nonunital dim-4 remain open.

Register item **BD-36 part 2**, status after local verification: **partly settled** (2027-01-02).

## Main verified claims

- **Unital F_2 dims <=6.** Every unital F_2 zpd algebra of dimension <=6 is zJpd; the structural radical/quiver reduction lists all candidates (raw 12/42/187, distinct tables 11/41/186) and all pass, giving minimal unital F_2 dimension >=7. Verification: Proof read; small_unital_f2.py ran in reproduce.sh and passed. Exhaustiveness rests on the report's structural reduction, not a separate automated classification.
- **Dimension-13 counterexample.** A 13-dimensional unital F_2 algebra with H=[1,2,132,136,16] is zpd (U/ker=156/156) and not zJpd=zLpd (U/ker=157/158; rank beta=11, dim ker beta=67, dim D=66). Verification: verify_dim13.py exact check passed; dim13_certificate_checked.json matches OMM.
- **F_2 dimension-3 census.** 1688 labelled associative tables form 28 GL_3(F_2) orbits: 18 both, 10 zJpd-not-zpd, 0 zpd-only, 0 neither. Verification: enum_dim3_all and analyze_dim3_census ran in reproduce.sh and passed; census_dim3_f2.json matches OMM.
- **F_3 dimension-3 census.** 40873 labelled associative tables form 30 GL_3(F_3) orbits: 13 both, 7 zpd-only, 10 neither, 0 zJpd-not-zpd. Verification: Exact census ran in reproduce.sh and passed; census_dim3_f3.json matches OMM.
- **F_5 dimension-3 classification.** 31 source-certified classes from Bekbaev-Rakhimov Theorem 2: 15 both, 7 zpd-only, 9 neither, 0 zJpd-not-zpd; As19~As22(1) certified by a det-2 matrix. Verification: f5_census.py passed; census_dim3_f5.json matches OMM. Completeness relies on cited arXiv:2508.04104v7 Theorem 2, not independent enumeration.
- **Char-2 boundary dims <=3.** Over F_2 in dims <=3, zpd implies zLpd; 12 classes (2 dim-2, 10 dim-3) are zLpd but not zpd; no zpd-only class occurs. Verification: F_2 dim-2 and dim-3 censuses and boundary table ran and passed.
- **Rank-3 kernel census.** All 7,451,476 RREF subspaces of F_2^9 tested; first rank<=2-span failure at codimension 5 (5733/3,309,747), first H=[1,2,132,136,16] (dim 13); none below dim 13 in this mechanism. Verification: rank3_census.cpp compiled and passed in reproduce.sh.
- **Unitization correction.** A 12-dimensional nonunital F_2 algebra I with I^2=I and 65 idempotents is not zpd (131/132) while its unitization I# is zpd (156/156); zpd(A#) does not imply zpd(A). Verification: verify_unitization.py passed; unitization13-certificate.json matches OMM.

## Reproduction

```bash
bash run_checks.sh
```

Verified command: `bash research/bd36/part2/reproduce.sh (run from /tmp/verify-g8-bd36 with research/ tree)`. Local run: exit code 0, about 39 s, outputs match the Open Math OS run: True.

Notes: Prints 9 CHECK PASS lines and ALL BD36 PART2 CHECKS PASSED. Exact output and all 7 JSON certificates match OMM byte-for-byte. All 27 files (~0.17 MB) are small; none skipped.

## Files

This directory holds the checker scripts, data and captured outputs exactly as
verified locally. `SHA256SUMS` fixes their bytes; `bash run_checks.sh` checks the
hashes and reruns the checker.
