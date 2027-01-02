# BD-44: BD-44 (open direction): literal question settled - (a) at d=1 iff unital; unital rings with no d>=2 exist (product M_n(F)); classification at fixed d>=2 remains open.

Register item **BD-44**, status after local verification: **settled** (2027-01-02).

## Main verified claims

- **Theorem 1.** For a ring A (possibly the zero ring), condition (a) at d=1 holds iff A has a two-sided identity; hence A admits some d in N iff A is unital, and then 1 is in D(A). Verification: Proof in report section 2 and proof.md; checker exhaustively verifies F_2 for m<=3 over all set-theoretic functions: 29 shapes, 101 solutions, all standard.
- **Theorem 2.** Every nonzero commutative unital ring fails (a) at d=2, and T_n(S) with n>=2 and S nonzero commutative unital fails at d=2; hence D={1} and ad=1. Verification: Proof in report section 3/proof.md; checker F_2/F_3 commutative pairs (4,9) and T_2(F_2)/T_2(F_3) pairs (64,729) all pass; noncommutative-S regression confirms e_{1n}X fails.
- **Theorem 3.** M_n(F) fails (a) at d=n+1 for every field F and n>=1 via an explicit Cayley-Hamilton multilinear FI with J empty and |I|=r+1<=n+1; explicit degree-3 certificate for n=2. Verification: Proof in report section 4/proof.md; checker 64 integer basis triples, 4096 F_2 triples, 531441 F_3 triples all pass; E_1(e_12,I)=(0,-1,0,0) nonzero.
- **Lemma 4 and Theorem 5.** Failure of (a) at d lifts from a direct factor to any direct product; A=product_{n>=1} M_n(F) is unital semiprime and has D(A)={1}, failing every d>=2, so unital rings need not have any d>=2. Verification: Proof in report section 5/proof.md; checker verifies the lift to M_2(F_2) x F_2 on 32768 triples.
- **Exact spectra.** M_n(Z) has D={1,...,n} (Bresar 2003 Thm 3.5); simple unital A has D={d: d^2<=dim_Z A} (Thm 3.6); free algebras have all d (Bresar 2023 Cor 3.29); M_d(S) has ad>=d (Thm 3.32). Verification: Report sections 4 and 6 cite local source file line ranges; these are audited literature statements, not recomputed.
- **Literature correction.** Bresar 2023 Example 3.33's certificate E(X)=e_{1n}X is valid for commutative S but fails for noncommutative S; the report supplies T_2(M_2(F_2)) witness. Verification: Exact regression check in checker: S=M_2(F_2), X=diag(0,E12), Y=diag(0,E21), e_12[X,Y] nonzero entries [(0,2),(1,3)]; source text not re-fetched here.
- **Open classification at d>=2.** Classification of rings with (a) at fixed d>=2, converse of direct-product lifting, prime/semiprime equivalence, and noncommutative T_n(S) at d=2 remain open. Verification: Report section 8; not resolved.

## Reproduction

```bash
bash run_checks.sh
```

Verified command: `cd /tmp/verify-g11-bd44 && timeout 540 bash research/bd44-d-condition-general-ring/reproduce.sh`. Local run: exit code 0, about 1 s, outputs match the Open Math OS run: True.

Notes: Exact integer/F_p Python checker; wall 0.88 s; output byte-identical to /tmp/omm-loop-derivations-open-questions/bd44-d-condition-general-ring-exact-output.txt (diff exit 0); checker SHA-256 b315956f... and output SHA-256 0506bb88... match report claims; ends ALL BD44 CHECKS PASSED. Downloaded 5 of 6 research-dir files (~39 KB); skipped .ledger.sha256 (65 B).

## Files

This directory holds the checker scripts, data and captured outputs exactly as
verified locally. `SHA256SUMS` fixes their bytes; `bash run_checks.sh` checks the
hashes and reruns the checker.
