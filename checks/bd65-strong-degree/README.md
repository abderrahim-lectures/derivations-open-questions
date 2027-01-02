# BD-65: Strong degree computed for semilocal/finite-dimensional algebras, subsets and classical classes; primitive-quotient minimax obstruction stays open; reproduction exits 0 and output matches OMM byte-identically.

Register item **BD-65**, status after local verification: **partly settled** (2027-01-02).

## Main verified claims

- **Thm 1.3 / Thm 1.10.** Primitive-quotient formula s-deg_Q(t) = inf_P s-deg_{Q/P}(t+P), and exact degree-one criterion s-deg_Q(t)=1 iff t+P is central in Q/P for some primitive P. Verification: Proofs in report sections 1.2 and 1.4; no separate checker for these general algebra statements. Not independently formalized in Lean.
- **Thm 2.3 / Cor 2.4.** For semilocal and finite-dimensional algebras over any field, s-deg(A)=s-deg(units)=min_i n_i d_i; nilpotent value min_i n_i; idempotent value 1 or 2; center and proper ideals have value 1. In particular s-deg([A,A])=s-deg(A) when division factors are finite-dimensional over their centers. Verification: Proofs in report sections 2.2-2.3; exact finite tables in reproduce.sh output (e.g. M_3(F_2) {1:2,2:98,3:412}, idempotents {1:2,2:56}, nilpotents {1:1,2:21,3:42}); full 343-line output byte-identical to OMM.
- **Thm 3.1-3.5.** Exact values for subsets (idempotents, square-zero, nilpotents, units, commutators, powers, symmetric/skew finite tables) and relative strong-degree calculus s-deg_{R,Q}, including a degree-two criterion and failure of relative radical invariance. Verification: Proofs in report section 3; exact finite checks in reproduce.sh (subrings of M_2(F_2), T_3(F_2) all 512 matrices histogram {1:192,2:192,3:128}, etc.); output matches OMM.
- **Thm 5.2 / §7.** Prime PI family Q_{D,I} has s-deg=1 when I is proper while algebraicity degree is n; central localization jumps 1 to n (matrix orders), quaternion order 1 to 2, DVR Weyl order 1 to infinity. Verification: Proofs in report sections 5 and 7; exact certificates member m11/m5 run by reproduce.sh; output matches OMM.
- **Thm 6.1 / Thm 4.3.** Exact von Neumann algebra value min{n: nonzero central summand of type I_n} or infinity; C*-/Banach classes; no-exit Leavitt path algebra formula s-deg(L_K(E))=min({m_i} union {n_j}). Verification: Proofs in report sections 6 and 4.3; infinite-dimensional assertions rely on cited literature (Alaminos-Bresar-Villena Lemma 3.12; Lopatkin-Nam/Abrams block classification); no numeric checker.

## Reproduction

```bash
bash run_checks.sh
```

Verified command: `cd /tmp/verify-g17-bd65 && bash research/bd65-strong-degree/reproduce.sh`. Local run: exit code 0, about 11 s, outputs match the Open Math OS run: True.

Notes: First run failed because verify_bd65.py imports verify_bd06 from sibling research/bd06-strong-degree; fetched verify_bd06.py and strong_degree.py there from OMM and reran. Exit 0 in 11.3 s; 343-line output is byte-identical to /tmp/omm-loop-derivations-open-questions/bd65-strong-degree-exact-output.txt.

## Files

This directory holds the checker scripts, data and captured outputs exactly as
verified locally. `SHA256SUMS` fixes their bytes; `bash run_checks.sh` checks the
hashes and reruns the checker.
