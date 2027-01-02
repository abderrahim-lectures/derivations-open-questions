# BD-86: Full-algebra prime C*-algebra range-inclusion proof conditional on the unread Kissin-Shulman 2002 abstract; subspace version open.

Register item **BD-86**, status after local verification: **partly settled** (2027-01-02).

## Main verified claims

- **BD-86 main theorem.** Every prime C*-algebra satisfies the full-algebra range-inclusion theorem: a complex-linear T:A to A with R(delta_{Ta}) subset R(delta_a) for every self-adjoint a is commuting and has the form Tx=lambda x+mu(x)1, with mu=0 when A is nonunital. Verification: Report Section 3 gives Lemmas 1-4, the unitization reduction, the Kissin-Shulman quotient formula, and Bresar's commuting-map theorem. The argument is complete relative to the quoted published KS abstract; the KS 2002 full text was not read (report Section 7).
- **exact finite certificates.** For M_n(C), n=1,2,3, the complex-linear self-adjoint range-inclusive maps form the standard space (real dimensions 2, 10, 20). A C^2 non-prime map is a counterexample to the standard form, and sl_2(C) gives an 8-dimensional standard space shrinking to 2 scalar dimensions under T(L) subset L. Verification: check_bd86.py ran exit 0 in 6.32 s; exact output matches results/bd86-kissin-shulman-exact-output.txt byte-for-byte. It reports rank 22 mod two primes for M_2 and rank 142 for M_3, plus symbolic polarization and sample checks.
- **residual subspace wall.** The subspace version L strictly inside A for an arbitrary infinite-dimensional *-subspace is not proved. Verification: Report Section 4 explicitly leaves it open and argues BD-86 as posed through Bresar's Theorem 5.1 is the full-algebra case L=A.

## Reproduction

```bash
bash run_checks.sh
```

Verified command: `cd /tmp/verify-g20-bd86-kissin-shulman && timeout 540 python3 check_bd86.py`. Local run: exit code 0, about 6 s, outputs match the Open Math OS run: True.

Notes: Wall time 6.32 s. Output diffed byte-for-byte against /tmp/omm-loop-derivations-open-questions/bd86-kissin-shulman-exact-output.txt: identical. Canonical reproduce script in the research dir: reproduce.sh (runs the same Python). Downloaded checker and reproduce.sh only; skipped most refs metadata except the OpenAlex and zbMATH snapshots used for the source caveat.

## Files

This directory holds the checker scripts, data and captured outputs exactly as
verified locally. `SHA256SUMS` fixes their bytes; `bash run_checks.sh` checks the
hashes and reruns the checker.
