# BD-74: Partial answer: truncated polynomials classified over all fields, F[x,y]/(x^2,y^2) fails over all fields, unital dim <= 3 classified; the general Larson question remains open.

Register item **BD-74**, status after local verification: **partly settled** (2027-01-02).

## Main verified claims

- **source-Hadwin-Li-2004.** Register question is Larson's reflexivity question attributed to Hadwin–Li 2004, p. 703; the verified theorem (Theorem 2.15) says bounded derivations of alg(L) are reflexive for CDCSL and J-subspace lattices, i.e. bounded local derivations are derivations. Verification: Source-located: Hadwin–Li, J. Math. Anal. Appl. 290 (2004) 702–714, Zbl 1044.46040, DOI 10.1016/j.jmaa.2003.10.015; abstract and zbMATH review verified; report states p. 703 sentence was not retrieved (Cloudflare).
- **Theorem-A-truncated-polynomials.** Over any field F, Der(F[x]/(x^n)) is reflexive iff n <= 2 or (n = 3 and char F = 2); otherwise T(a_0 + a_1 x + ...) = a_1 x is a local non-derivation. Verification: Proof read: derivations are d_q(p) = p'q with q in Q_n; T is local because p' is a unit when a_1 != 0; T is not a derivation for n >= 3 except (n, char) = (3, 2); remaining reflexivity cases checked. Exact checker finite-field dimensions and Q symbolic identity PASS.
- **Theorem-B-four-dimensional.** For A = F[x,y]/(x^2,y^2) over any field, Der(A) is not reflexive: dim(Der, Ref) = (4,5) if char F != 2 and (8,11) if char F = 2, witnessed by T(w) = w. Verification: Proof read and checked (derivation parameterization, locality case analysis, Ref dimensions); exact checker reproduces dimensions over F_2, F_3, F_5 and Q upper enclosure 4 vs 5; all PASS.
- **Theorem-C-dim-at-most-3.** For unital associative F-algebras of dimension <= 3, reflexivity fails exactly for F[x]/(x^3) when char F != 2 and for purely inseparable cubic field extensions in char 3. Verification: Proof read through lemmas C1–C6 (products, 2-dimensional algebras, T_2, square-zero algebras, field extensions, Artin–Wedderburn classification); checker enumerates finite-field classes over F_2, F_3, F_5 and checks the inseparable cubic over F_3(u); all PASS.
- **exact-checker.** Output has 125 PASS lines and 0 failures; tables cover F_2, F_3, F_5 truncated n = 1..6, the 4-dimensional family, dim <= 3, group algebras, and Q symbolic checks. Verification: Executed reproduce.sh: exit 0, wall 15.17 s; output matches the OMM file after removing the 'Total elapsed' timing line (1-byte size difference only).

## Reproduction

```bash
bash run_checks.sh
```

Verified command: `cd /tmp/verify-g18-bd74-larson-reflexive && timeout 540 bash research/bd74-larson-reflexive/reproduce.sh`. Local run: exit code 0, about 15 s, outputs match the Open Math OS run: True.

Notes: Staged under /tmp/verify-g18-bd74-larson-reflexive; reproduce.sh prints '=== ALL BD-74 EXACT CHECKS PASSED ==='; 125 PASS lines, 0 FAIL; SymPy 1.14.0 used for symbolic checks. Diff against OMM exact-output file is empty after stripping timing lines; raw difference is only the 'Total elapsed' line.

## Files

This directory holds the checker scripts, data and captured outputs exactly as
verified locally. `SHA256SUMS` fixes their bytes; `bash run_checks.sh` checks the
hashes and reruns the checker.
