# BD-50: BD-50 refuted: separable complex zpd Banach algebra has a commutator in the closed but not algebraic square-zero span; three exact checkers pass.

Register item **BD-50**, status after local verification: **refuted** (2027-01-02).

## Main verified claims

- **Refutation of BD-50.** There is a separable complex zpd Banach algebra A (c0-direct sum of complete acyclic path algebras B_n) with norm-one two-sided bounded approximate identity and algebraic A^2=A, containing a commutator C=[X,Y] in the closure of span S(A) but not in span S(A). Verification: Construction and proofs in report sections 2-6; finite components certified by checkers; reproduce.sh ran exit 0 with all three checkers passed and output matched OMM exactly.
- **Shift-graph lemma.** For B_n = C Q_n (complete acyclic quiver on n vertices), the minimum number of square-zero elements summing to the all-arrow element x_n equals chi(G_n) = ceil(log2 n). Verification: Proved in Lemmas 3.1-3.2; checkers verify binary coloring and colour-class decompositions through n=33 and exact chromatic number through n=8; output matched.
- **Commutator witness.** C_n = n^{-8} x_n arises as [X,Y] with X=(n^{-4}D_n), Y=(n^{-4}R_n) and [D_n,R_n]=x_n; the coordinate n=2^L+1 forces any finite square-zero sum to need at least L+1 terms. Verification: Exact rational identity and norm bounds checked for n<=9; coordinate n=2^L+1 obstruction checked for 0<=L<=6; output matched.
- **Positive boundary additions.** Theorem 7.1: every commutator in M_n(B) over any associative B is a sum of at most 22 square-zero elements (12 for even n); Theorems 7.2-7.3 cover compact group algebras with finite Fourier support and discrete finite-subgroup/locally finite finitely supported cases. Verification: Proofs in report section 7.1; verify_identities_m12.py checks commutator formulas, six square-zero identities and generic idempotent decompositions for M_2 through M_7; output matched.
- **Remaining wall.** For general C*-algebras [A,A]=N(A) (Robert Question 2.5; Gardella-Thiel Question 4.1) remains open; the counterexample is not a C*-algebra since it is not semiprime. Verification: Report section 7; bounded literature search section 9; not independently verified.

## Reproduction

```bash
bash run_checks.sh
```

Verified command: `cd /tmp/verify-g13-bd50 && bash research/bd50-span-square-zero-method/reproduce.sh`. Local run: exit code 0, about 10 s, outputs match the Open Math OS run: True.

Notes: Ran in 9.7 s; exit 0; three checkers all PASSED; stdout SHA-256 ab80e4f1dc5b04aa56ee6a380b24c601a61fb0f53f437c8af533f104a09f2cec identical to OMM exact-output (331 lines).

## Files

This directory holds the checker scripts, data and captured outputs exactly as
verified locally. `SHA256SUMS` fixes their bytes; `bash run_checks.sh` checks the
hashes and reruns the checker.
