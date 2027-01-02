# BD-35: Extends zpd Lie algebra theory with new infinite-dimensional classes, a complete positive-characteristic Witt classification, field-dependent examples, and counterexamples; the full classification remains open.

Register item **BD-35**, status after local verification: **partly settled** (2027-01-02).

## Main verified claims

- **Theorems 2.1-2.2.** Finite-cover unions, directed unions, and filtered colimits (even with non-injective Lie homomorphisms) of zpd Lie algebras are zpd over every field. Verification: Proof read; complete argument with no gap stated. Finite building-block and colimit checks m1/m12 ran in reproduce.sh and passed.
- **Corollaries 2.4, 2.6, 2.7.** Finitary gl/sl, row-suffix, trace-zero Borel, locally matrix, and filtered reductive colimits are zpd over every field (reductive colimits over algebraically closed char 0). Verification: Proofs read, using source-located matrix input (Bresar 2021 p.41; Bresar-Grasic-Sanchez Ortega 2009 Cor. 4.2) and Brice-Huang arXiv:1110.5848 Thm 4.2. Finite blocks passed.
- **Theorems 3.3-3.4.** Over characteristic p>0, Der F[t] and tF[t]d/dt are zpd iff p=2 or 3; for p>=5, omega_p=3e_p^e_1+e_2^e_{p-1} is a kernel wedge with phi(omega_p)=3. Verification: Proof read; exact certificates checked for p=5,7,11,13 and commuting-pair boxes by m10 verify_witt_charp.py; passed.
- **Theorem 4.1.** For the 5-dimensional char-2 algebra L_K, L_K is zpd iff r^2+r+1=0 has a root in K; over F_{2^m} iff m is even; the minimal F_2 dimension with field-dependent status is 5. Verification: Proof read; m11 exact check over F_2,F_4,F_8,F_16 passed. Minimality uses the cited BD-34 F_2 dimension-4 census (not rerun here).
- **Theorems 5.6, 5.6B, 5.7.** Every 4-space of Lambda^2(F^4) is spanned by q-isotropic vectors over every field; every Lie algebra with dim[L,L]<=2 is zpd in arbitrary dimension over every field; every two-step nilpotent Lie algebra of dimension <=6 is zpd over every field. Verification: Proofs read; m3/m8 checkers passed. Report says a reviewer exhaustively checked the Plucker theorem on 651 F_2 and 11011 F_3 four-spaces (not rerun here).
- **Theorem 5.8 and new classes.** Codimension-4 criterion via the Plucker form q; new non-zpd two-step classes L_{K1}, L_{K2}, L_{K3}, L_{K2'}, L_{K3'} in dimensions 9,8,7 over every field (K2',K3' conclusions over R/Q). Verification: Proof read; m3/check.py exact tables passed: K1 dim9 M'31 S30, K2 dim8 24/23, K3 dim7 18/17; K2' Q 24/22, K3' Q 18/15.
- **Theorems 6.1, 6.4.** Semidirect criterion: L semidirect V is zpd iff L is zpd and C(L,V)=ker mu_V; G_m (dim m+3) and G_infinity are non-zpd over every field. Verification: Proof read; m4 check_non_zpd.py exact Jacobi, certificate, and finite-grid commuting-pair checks passed.
- **Theorem 7.1.** The non-unital extension of the current-algebra lemma fails: over F_2 a 10-dimensional commutative associative non-unital A gives a 30-dimensional non-zpd h tensor A. Verification: Proof read; m5 check_certificate.py passed (64 product fibres, rank gap 6 vs 3<4, omega value 1).

## Reproduction

```bash
bash run_checks.sh
```

Verified command: `bash research/bd35-infinite-lie-zpd/reproduce.sh (run from /tmp/verify-g8-bd35 with research/ tree)`. Local run: exit code 0, about 125 s, outputs match the Open Math OS run: True.

Notes: All 12 checker sections passed and printed ALL BD-35 CHECKS PASSED. Reproduced output matches OMM results/bd35-infinite-lie-zpd-exact-output.txt except the OMM file's extra trailing 'EXIT:0' line. Member JSON certificates (m10, m11) and exact outputs (m1, m2, m3, m6, m8, m10) also match OMM. No file exceeded 40 MB; skipped member proof drafts, m2/work, and precompiled binaries.

## Files

This directory holds the checker scripts, data and captured outputs exactly as
verified locally. `SHA256SUMS` fixes their bytes; `bash run_checks.sh` checks the
hashes and reruns the checker.
