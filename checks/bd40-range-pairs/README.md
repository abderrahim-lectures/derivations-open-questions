# BD-40: Complete classifications for commutative complex Banach algebras, finite-dimensional complex algebras, B(X), and invertible b; located C*-algebra and socle results; counterexamples to natural guesses; general semisimple noncommutative and nonunital walls remain.

Register item **BD-40**, status after local verification: **partly settled** (2027-01-02).

## Main verified claims

- **Theorems 3.2–3.3 (radical reduction, invertible b).** Modulo the Jacobson radical, a≼b is unchanged; for invertible b and u=ab⁻¹, a≼b iff [u,A]⊂rad(A) and r(u)≤1. Also basic preorder, ideal compatibility, power inequalities, and zero class = radical. Verification: Proofs read; general theorems not machine-checked.
- **Theorems 4.2–4.4 and Corollary 4.5 (finite-dimensional).** Unital and nonunital finite-dimensional complex algebras satisfy a≼b iff there is c∈A with a−cb∈J, [c,A]⊂J, r(c)≤1; also explicit rules for triangular, incidence, and acyclic path algebras. Verification: Proofs read; check_bd40.py computes radicals by Dickson's trace form and verifies exact certificates and witnesses (24 positive, 17 negative pairs) with exit 0 matching OMM.
- **Theorem 5.2 (commutative complex Banach algebras).** For every commutative complex Banach algebra, unital or not, a≼b iff |â(φ)|≤|b̂(φ)| on the Shilov boundary ∂Δ_A. Verification: Proof read; uses Araujo–Font 1997 density of strong boundary points and Lemma 5.1 localization. Not machine-checked.
- **Theorem 6.1 (full operator algebras).** For any nonzero complex Banach space X and a,b∈B(X), a≼b iff a=λb with |λ|≤1. Verification: Proof read (rank-one operators and Hahn–Banach).
- **Located classes and counterexamples (§§7–8).** Unital C*-algebras (Alaminos et al. Thm 3.6), prime C*-algebras (Brešar–Špenko Thm 3.7), and prime semisimple algebras with nonzero socle (Schulz–Brits Thm 2.9) are settled; counterexamples show failure of central multipliers, ideal membership, commutation, scalar bound, and antisymmetry. Verification: Citations are specific and located; finite counterexamples checked by check_bd40.py and independent_check.py; disc-algebra and C[-1,1] arguments read as proofs.

## Reproduction

```bash
bash run_checks.sh
```

Verified command: `cd /tmp/verify-g9-bd40/proj && timeout 540 bash research/bd40-range-pairs/reproduce.sh`. Local run: exit code 0, about 8 s, outputs match the Open Math OS run: True.

Notes: Two exact rational/SymPy checkers (check_bd40.py and independent_check.py); deterministic output 120 lines, ends with ALL BD40 EXACT CHECKS PASSED and ALL EXACT CHECKS PASSED. Lines labelled FAIL/[FAIL] are expected negative-witness tests, not assertion errors. Diff against OMM bd40-range-pairs-exact-output.txt is empty.

## Files

This directory holds the checker scripts, data and captured outputs exactly as
verified locally. `SHA256SUMS` fixes their bytes; `bash run_checks.sh` checks the
hashes and reruns the checker.
