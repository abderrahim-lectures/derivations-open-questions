# BD-42: BD-42 refuted as stated: 2-dimensional commutative zpd algebra gives nonstandard orthogonally additive n-homogeneous polynomials for every n >= 3

Register item **BD-42**, status after local verification: **refuted** (2027-01-02).

## Main verified claims

- **theorem1_2dim_counterexample.** For any field, A = F a + F b with a^2=b, ab=ba=b^2=0 is a commutative associative nonunital Banach algebra (l^1 norm), A^3=0, zpd, with no approximate identity. Its orthogonally additive n-homogeneous polynomials are exactly c u^n (n>=2); for n>=3, P_n(ua+vb)=u^n is nonzero, P_n(a)=1, x^n=0 for all x, so P_n != T(x^n). Verification: Proof read in report section 2 (polynomial coefficient comparison). verify_counterexamples.py and verify_2dim_classification.py ran inside reproduce.sh (exit 0); output matches OMM exact output.
- **theorem2_N3_counterexample.** N_3(F) (strictly upper triangular 3x3 matrices, basis u=E12, v=E23, w=E13, uv=w) is zpd with no approximate identity; for every n>=3, P_n(au+bv+cw)=a^{n-1}b is a nonzero orthogonally additive n-homogeneous polynomial with P_n(u+v)=1 while x^n=0, so P_n != T(x^n). Verification: Proof read in report section 3 (symmetric polar form and binomial identity modulo <ae,db>). verify_counterexamples.py ran (exit 0); log shows ALL COUNTEREXAMPLE CHECKS PASSED.
- **minimality_and_unitization.** Dimension 2 is minimal (all 1-dimensional algebras are positive). Unitizing either counterexample destroys zpd: Phi((lambda,x),(mu,y)) = lambda*l(y) vanishes on all zero products but is not of the form tau(XY). Verification: Proofs read in report sections 2 and 4; verify_2dim_classification.py ran (exit 0) covering the classification of 2-dimensional associative zpd algebras and the non-zpd dual-numbers/C-over-R witnesses.
- **positive_boundary_and_exact_checks.** Positive boundary: n=2 (zpd with BAI, or unital char != 2), commutative unital n=3, commutative unital algebras with dense idempotent span in all n, and listed literature classes. Exact positive checks: T_2(Q) all orthogonally additive n-homogeneous polynomials standard for n=2..8 (dimension 3), T_3(Q) at n=4 (rank 120 of 126, nullity 6, standard subspace dimension 6). Verification: verify_T2_positive.py and t3_n4_rank.cpp ran (exit 0): output shows T_2 dimension 3 = 3 all standard for n=2..8, and T_3(Q) n=4 final rank 120 of 126, nullity 6, standard subspace dimension 6.
- **remaining_wall.** The strengthened questions remain open: unital zpd Banach algebras for n>=3, zpd Banach algebras with bounded approximate identity for n>=3, and BD-43 (commutative unital, n>=4). The 7-dimensional block algebra over F_5 is finite-field evidence only. Verification: Report section 6 explicitly states these as open and records the exact obstructions; no unital counterexample is claimed or found.
- **literature_no_resolution.** No published resolution of BD-42 or BD-43 was found; the Alaminos-Bresar-Spenko-Villena 2016 Remark 2.3 records the commutative property B case as open for arbitrary n, and Bresar 2021 p. 163 states the problem. Verification: Specific locators (book pages, DOIs, zbMATH IDs) are printed in results/bd42-literature.md; I did not re-query or open external full texts.

## Reproduction

```bash
bash run_checks.sh
```

Verified command: `cd /tmp/verify-g10-bd42 && timeout 540 bash research/bd42-orthogonally-additive/reproduce.sh`. Local run: exit code 0, about 178 s, outputs match the Open Math OS run: True.

Notes: Ran via /usr/bin/time (wall 178.29 s). All 105 stdout lines are identical to OMM bd42-orthogonally-additive-exact-output.txt (diff 0 after excluding the /usr/bin/time stderr line). Sentinels present: ALL COUNTEREXAMPLE CHECKS PASSED, ALL EXACT CHECKS PASSED (x2), ALL T2 POSITIVE CHECKS PASSED, ALL T3 N4 CHECKS PASSED, ALL BD42 CHECKS PASSED.

## Files

This directory holds the checker scripts, data and captured outputs exactly as
verified locally. `SHA256SUMS` fixes their bytes; `bash run_checks.sh` checks the
hashes and reruns the checker.
