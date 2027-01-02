# BD-24: Proved a center/supercenter reduction, complete two-sided functional-identity classification with boundary counterexamples, exact linear k-supercommuting tables on M_{1,1}, and the prime Clifford-field classification; the full BD-24 programme stays open.

Register item **BD-24**, status after local verification: **partly settled** (2027-01-02).

## Main verified claims

- **Theorem 1 (centers and supercenters).** For a unital graded-prime associative superalgebra A: if 2·1_A≠0 then Z_s(A)=Z(A)∩A_0 and has no nonzero odd element; if 2·1_A=0 then Z_s(A)=Z(A); always Z_s(A)_0=Z(A)_0 and trivial grading gives Z_s=Z. Verification: Proof read: parity separation makes centers graded; for odd z, za=(-1)^|a|az gives 2z^2=0 and z^2 central; graded ideals I=AcA, J=Az^2A with IJ=0 and K=AzA with K^2=0 force z=0. Complete.
- **Theorem 4 (two-sided generalized identities).** For char≠2, solutions of E(x)yF(z)∈Z_s(A) are standard except when A is commutative with A_1=0 (where every pair solves), for homogeneous-valued E,F on graded-prime A or arbitrary E,F on ungraded-prime A; E(x)yF(z)=0 has only standard solutions in every characteristic in those settings; char 2 ungraded-prime cases are classified. Verification: Proof read: central-annihilator dichotomy Lemma 4.0 gives regularity of c=ay_0b and c^2, forces commutativity or A_1=0; exact Fraction certificates ran via reproduce.sh. Complete.
- **Theorem 5 (boundary counterexamples).** Q(n), dual numbers, F_2[t] and trivial grading show every hypothesis is needed: nonhomogeneous central idempotents in Q(n) defeat graded primeness plus large odd dimension; dual numbers fail graded primeness; F_2[t] shows char 2; Q shows the commutative exception. Verification: Proof read; exact certificates in two_sided_fi/verify.py passed via reproduce.sh.
- **Theorem 6 (linear k-supercommuting maps on M_{1,1}).** Exact solution spaces and dimensions for [f(x),x]_k=0 on domains A_0, A_1, A of standard-graded M_{1,1} over characteristic-zero fields and F_2,F_3,F_5 in the certified k-ranges (k≤6 over char 0 for A, k≤4 otherwise). Verification: Proof read; exact formal-polynomial systems over Q and exhaustive F_p linear systems ran via reproduce.sh; rank/nullity table identical to OMM exact-output.
- **Proposition 7 (prime Clifford field).** For F char≠2 and d nonsquare in F^×, A=F[t]/(t^2-d) graded by A_0=F, A_1=Ft: 1-supercommuting linear maps are exactly those with image in Z_s(A)=F, and every linear map is k-supercommuting for k≥2. Over Q with d=2, A is not 3-superfree (review-relative). Verification: Proof read; SymPy symbolic bracket expansion and DomainMatrix ranks over Q, F_2, Q(√2), F_2(u) passed via reproduce.sh.
- **Full BD-24 programme open.** General d-superfree classification, arbitrary maps on graded-prime algebras, sharpness of Wang's 2d+1 and 4d+5 bounds, larger matrix superalgebras, and full characteristic-2 theory remain open; Wang 2013 primary text was unavailable. Verification: Report status, Section 5 walls, and literature record inspected.

## Reproduction

```bash
bash run_checks.sh
```

Verified command: `bash research/bd24-superalgebras-fi/reproduce.sh`. Local run: exit code 0, about 37 s, outputs match the Open Math OS run: True.

Notes: Executed as cd /tmp/verify-g4-bd24/repo/research/bd24-superalgebras-fi && timeout 540 bash reproduce.sh. Main exact-output byte-identical to OMM; matrix_m11 exact-output identical; centers verification-output identical; certificates.json identical except python_version metadata (3.12.14 vs 3.14.4).

## Files

This directory holds the checker scripts, data and captured outputs exactly as
verified locally. `SHA256SUMS` fixes their bytes; `bash run_checks.sh` checks the
hashes and reruns the checker.
