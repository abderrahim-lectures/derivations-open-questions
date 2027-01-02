# BD-56: BD-56: arbitrary-polynomial Beidar-Fong theorems proved for three map classes with exact finite certificates; literal general methodological direction remains open.

Register item **BD-56**, status after local verification: **partly settled** (2027-01-02).

## Main verified claims

- **Register item and located source.** BD-56 asks whether the Beidar-Fong ideas extend to arbitrary polynomials; register row state is open (direction); source p. 188 cites Beidar-Fong 1999 [34] and Benkovic-Eremita 2004 [47]. Verification: Read report sections 1 and register row ledger/projects/bresar-derivations/conjectures.md:70; source citations include DOI and Zbl locators.
- **Lemmas 3.1 and 4.1 polarization and normalization.** A division-free multidegree finite-difference polarization of an arbitrary polynomial yields a nonzero multilinear component g_r with inherited integer coefficients; permutation normalization produces a coefficient-1 multilinear h under injectivity conditions. Verification: Read proofs in report sections 3-4; verify_polarization.py runs 226 symbolic checks over Z and F_2, F_3, F_5, F_7, and its reproduced output matched OMM.
- **Theorems A-C arbitrary-polynomial master theorems.** Under visibility of a componentwise maximal multidegree with total degree D>=2 and (2D)-freeness/BE-1, arbitrary-polynomial f-homomorphisms, occurrence-wise f-derivations (with (D-1)lambda=0), and left f-centralizers have the stated standard forms. Verification: Read proofs in report section 4; arguments reduce to multilinear theorems ML-H (book Thm 6.30), ML-D (book Thm 6.32), and ML-LC (Benkovic-Eremita Thm 3.2). Conditional on those cited theorems and freeness hypotheses; not independently formalized.
- **Corollary 4.4 multilinear Jordan and biderivation results.** Member m1 classifies multilinear f-Jordan maps and f-biderivations; for f=XY+YX the space of f-biderivations on M_2(F_p) has dimension 11 for p=2 and dimension 1 for p=3,5. Verification: Report cites member m1 solution and checkers; reproduce.sh ran m1 checkers with exit 0. We did not independently audit the full m1 proof.
- **Exact finite certificates.** Exact checks cover T_2(F_2) (512 maps), T_2(F_3) (19683), M_2(F_2) (65536), finite fields F_4/F_8/F_16/F_9/F_27, an M_4(F_2) visibility counterexample over all 40320 automorphisms/anti-automorphisms, and the M_2(F_2) sharpness census (136 f-homomorphisms, 112 standard). Verification: reproduce.sh ran all coordinator and member checkers with exit 0; after replacing time=<...>s timing fields with a placeholder, the 209-line output matches the OMM exact-output file byte for byte.
- **Remaining wall.** The literal methodological conjecture beyond the three map classes (and beyond multilinear f-Jordan/biderivations) remains unproved; sharpness of 2D-freeness, PI/non-d-free exceptions, recovery converse, non-field centers, and proper-Lie-subalgebra d0>1 cases are open. Verification: Report section 8 explicitly lists these walls; literature search in section 7 is limited to zbMATH/OpenAlex and explicitly not exhaustive.

## Reproduction

```bash
bash run_checks.sh
```

Verified command: `cd /tmp/verify-g15-bd56-beidar-fong-polynomials/root && bash research/bd56-beidar-fong-polynomials/reproduce.sh`. Local run: exit code 0, about 140 s, outputs match the Open Math OS run: True.

Notes: Downloaded top-level scripts, all member checkers/proofs, and refs (~0.7 MB total; skipped only literature/zbmath-queries.txt, not needed to run). Full run compiled m4 gf_analyze.cpp with g++ and executed all checks: exit 0, 140 s. After normalizing the 16 time=<decimal>s fields, the 209-line output matches /tmp/omm-loop-derivations-open-questions/bd56-beidar-fong-polynomials-exact-output.txt exactly (diff exit 0). No files over 40 MB.

## Files

This directory holds the checker scripts, data and captured outputs exactly as
verified locally. `SHA256SUMS` fixes their bytes; `bash run_checks.sh` checks the
hashes and reruns the checker.
