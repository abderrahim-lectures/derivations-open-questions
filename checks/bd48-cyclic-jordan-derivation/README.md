# BD-48: BD-48 refuted: explicit 4-dimensional (and unital 5-dimensional) Banach-algebra counterexample to the continuous cyclic Jordan derivation question.

Register item **BD-48**, status after local verification: **refuted** (2027-01-02).

## Main verified claims

- **Question BD-48.** Is every continuous cyclic Jordan derivation from a complex Banach algebra A to its dual Banach bimodule A* a derivation? (Brešar 2021, p. 103, Question (1) after Theorem 6.16.) Verification: Read in report; source and page located.
- **Explicit 4-dimensional counterexample A0.** A0 with basis e1,e2,e3,z and products e1e2=e1e3=e2e3=z, e2e1=e3e1=e3e2=-z (others zero) is associative and anticommutative with A0^3=0; phi(z,e1)=1 defines delta(x)(y)=phi(x,y), a continuous cyclic Jordan derivation that fails the derivation law at (e1,e2,e3) with lhs 0, rhs -1, P(e1,e2,e3)=-1. Verification: Proof read in report and complete; verify_bd48.py exact integer/rational checks pass: associativity 256/0 failures, skew 16/0, Jordan identity 64/0 and 16/0, 6 nonzero defect entries, dimensions skew forms 6, cyclic Jordan 6, derivations 5, gap 1.
- **Unital variant A1.** The 5-dimensional unitization C*1 + A0 with phi extended by phi(1,x)=phi(x,1)=0 also gives a continuous cyclic Jordan derivation that is not a derivation; the same integer data work modulo every prime. Verification: Checker confirms A1: 625/0 associativity, 25/0 skew, 125/0 and 25/0 Jordan identities, 6 cyclic Jordan derivations vs 5 derivations, gap 1, defect -1; modular checks at p=2,3,5,7,101,1000003 all defect_nonzero and derivation fails.
- **Relation to Theorem 6.16/Corollary 6.18.** A0 is not cyclically amenable (5 cyclic derivations, 1 inner derivation), so the example does not contradict the cyclically amenable theorems. Verification: Exact dimension computation gives dim[A,A]=1; reported Theorem 6.16/6.18 hypotheses read in report.

## Reproduction

```bash
bash run_checks.sh
```

Verified command: `cd /tmp/verify-g12-bd48 && bash research/bd48-cyclic-jordan-derivation/reproduce.sh`. Local run: exit code 0, about 0 s, outputs match the Open Math OS run: True.

Notes: Wall 0.42 s. Stdout byte-identical to bd48-cyclic-jordan-derivation-exact-output.txt (47 lines) and results/bd48-cyclic-jordan-derivation-certificate.json byte-identical to OMM certificate JSON. Exact integer/Fraction arithmetic only.

## Files

This directory holds the checker scripts, data and captured outputs exactly as
verified locally. `SHA256SUMS` fixes their bytes; `bash run_checks.sh` checks the
hashes and reruns the checker.
