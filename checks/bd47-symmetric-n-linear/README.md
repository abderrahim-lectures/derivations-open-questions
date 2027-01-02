# BD-47: BD-47 partly settled: exact power-relation and polarization criteria, orthosymmetry theorem, sharp counterexamples and finite-field tables; the general property-B condition (9.5) for n>=4 stays open.

Register item **BD-47**, status after local verification: **partly settled** (2027-01-02).

## Main verified claims

- **Theorem 1.1 (power-relation criterion).** A symmetric n-linear phi has diagonal P_phi(x)=tau(x^n) iff the power relations sum c_i x_i^n=0 force sum c_i P_phi(x_i)=0, i.e. iff x^n -> phi(x,...,x) is a well-defined linear functional on span{x^n}. Verification: Proof read in report and complete (elementary, all fields/algebras; continuous refinement noted).
- **Theorem 1.3 (polarization, n! invertible).** When n! is invertible in F, P_phi has form (9.2) iff phi(x_1,...,x_n)=(1/n!) sum_sigma tau(x_sigma(1)...x_sigma(n)); on commutative A this is phi=tau(product). Verification: Proof read in report and complete; finite-field/rational instances exercised by verify_bd47.py.
- **Theorem 3.1 (orthosymmetry).** On a commutative unital zpd F-algebra, a symmetric n-linear form is orthosymmetric iff phi(x_1,...,x_n)=tau(x_1...x_n); the zpd hypothesis is necessary (F_3[t]/(t^3) example). Verification: Induction proof read in report and complete; zpd-sharpness example and symmetry checks rerun via verify_bd47.py.
- **Theorem 3.3/Corollary 3.6 (p.167 family and minimal counterexample).** The p.167 form phi_omega satisfies (9.6) and has diagonal 3 omega(x^2,x^2); it has form (9.2) iff omega(x,y)=omega(1,xy). On C^2 (or F_5^2) the witness gives P=6x_1^2x_2^2, not tau(x^4); on C[0,1] a kernel example gives P(f)=1/27525120. Verification: Proofs read in report; exact rational/F_5/C[0,1] certificates ran and matched (390625 F_5 tuples, 16641 (9.6) tuples, 1/27525120 rational value).
- **Theorem 3.4 (M_2(K) (9.6) classification).** Every symmetric 4-linear form satisfying (9.6) on M_2(K), char 0 or p>=5, is alpha Phi_det + beta Psi_tr; dimension 2, good subspace dimension 1; explicit char 3 and char 2 examples classified. Verification: Exact certificate m2_certificate.py rerun: 80x35 constraint matrix, minors 962280, 192456, -87480 (gcd 17496), modular ranks 33, char 3/2 checks pass; matched OMM.
- **Theorem 3.5/3.8 (finite-dimensional zpd algebras and finite-field tables).** Finite-dimensional commutative unital zpd algebras are F^r; on F^r orthosymmetry, (9.5) and product form coincide, and (9.6) fails for n=4 exactly when char not in {2,3} and r>=2 (and for other n by multinomial coefficients). Verification: 24-row exact finite-field table and census scripts rerun and matched. Proof of Theorem 3.5(3) is only a sketch in the report; Theorem 3.8 proof is complete.
- **Partly settled status.** Six open walls remain, notably property-B (zpd) Banach algebras without property A for n>=4 and non-integral continuous forms on C(K). Verification: Report Section 7 admits the walls; literature search failed to locate a published general answer (negative search).

## Reproduction

```bash
bash run_checks.sh
```

Verified command: `cd /tmp/verify-g12-bd47 && bash research/bd47-symmetric-n-linear/reproduce.sh`. Local run: exit code 0, about 78 s, outputs match the Open Math OS run: True.

Notes: Full script ran under timeout 540 (78 s wall). Captured stdout is byte-identical to bd47-symmetric-n-linear-exact-output.txt (465 lines); regenerated counterexample_certificate.json and m2_certificate_data.json are byte-identical to OMM copies. reproduce.sh sets OUT but never writes the exact-output file (verified by comparing captured stdout). Skipped lit/ (342 KB).

## Files

This directory holds the checker scripts, data and captured outputs exactly as
verified locally. `SHA256SUMS` fixes their bytes; `bash run_checks.sh` checks the
hashes and reruns the checker.
