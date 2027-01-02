# BD-34: BD-34 (register row open direction): settles dimension 4, low-dimensional nilpotent, semidirect, classical matrix, and Witt/Virasoro classes; general classification open.

Register item **BD-34**, status after local verification: **partly settled** (2027-01-02).

## Main verified claims

- **Theorem A (decision method).** For finite-dimensional L, zpd iff the grid sum over S^n of x wedge ker(ad x) equals M'_L, with S of size n+1 (or F if |F|<=n); yields explicit zpd or non-zpd certificates. Verification: Proof read in report §2 (polynomial interpolation); zpd_core.py ran successfully as part of reproduce.sh.
- **Theorem B (dimension 4) and F2 census.** Over algebraically closed K, non-zpd 4-dimensional algebras are N2 and N3(xi) in char !=2, and N3(xi), W2, N5 in char 2; over F2 the 34,336 Jacobi tables form 23 orbits (20 zpd, 3 non-zpd). Verification: symbolic_checks.py, dim4_analysis.py and f2_census.cpp/f2_census_analysis.py reproduced exact outputs and census JSON; certificates checked.
- **Nilpotent results (4.2-4.3).** All nilpotent Lie algebras of dim<=4 are zpd; L5 is the unique non-zpd 5-dimensional nilpotent class over every field; two-step nilpotent of dim<=6 is zpd except possibly non-perfect char 2, sharp at dim 7. Verification: Proofs read in report §4 (some steps cited to members/m12/bd34_nilpotent.md); member checks ran exit 0.
- **Semidirect, matrix and structural results.** Almost abelian algebras are zpd; b_kappa⋉V satisfies K=U criterion; suffix upper triangular L(q) are zpd; trace-zero Borel b_n^0 is non-zpd exactly at (n,char)=(3,3); Prop 7.1 links zpd/central closedness and H^2. Verification: Proofs/sketches in report §§5-7; m1,m2,m6,m10 member checkers ran exit 0.
- **Infinite-dimensional results (8.1-8.5).** Generalized Witt W_Gamma and its infinite-dimensional subalgebras are non-zpd; central extensions of Witt with finite-dimensional kernel, including Virasoro, are non-zpd in char 0. Verification: Proofs read in report §8; m7 and m9 member checkers ran exit 0.
- **Wall.** General classification of all zpd Lie algebras remains open. Verification: Report §11 lists exact obstructions; no full classification claimed or verified.

## Reproduction

```bash
bash run_checks.sh
```

Verified command: `bash research/bd34-which-lie-algebras-zpd/reproduce.sh`. Local run: exit code 0, about 170 s, outputs match the Open Math OS run: True.

Notes: Downloaded coordinator scripts and all member .py/.sh/.json/.txt/.cpp files; skipped __pycache__, m8/codim2_f2 binary and m7 dotfile. Ran 170 s, exit 0; stdout identical to OMM exact-output.txt and census JSON identical (SHA-256 add045... and 7493bf..., matching report).

## Files

This directory holds the checker scripts, data and captured outputs exactly as
verified locally. `SHA256SUMS` fixes their bytes; `bash run_checks.sh` checks the
hashes and reruns the checker.
