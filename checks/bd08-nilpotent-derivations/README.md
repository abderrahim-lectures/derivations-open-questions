# BD-08: Dense-algebra classification of noncommuting nilpotent-product derivation pairs remains open; general reading refuted, many exact cases (M_5(C), finite fields, rank-one, quadratic, diagonalizable) proved and checked.

Register item **BD-08**, status after local verification: **partly settled** (2027-01-02).

## Main verified claims

- **general-algebra refutation.** The general (non-dense) reading of BD-08 is false: T_2(F) has non-base noncommuting derivation pairs with nilpotent product range over every field; the same holds for finite incidence and acyclic path algebras. Verification: verify_basics.py passed in reproduce.sh run (exit 0); structural proofs m2/m11 are quoted, not re-run.
- **M_5(C) classification.** On M_5(C), every pair with Q(T)=[[T,B],A] nilpotent for all T is commuting or base-type after scalar shifts, scaling and conjugation. Verification: Report proof Steps 1-4 with all trace identities; verify_m5c_repaired.py passed ('ALL REPAIRED M_5(C) SYMBOLIC CHECKS PASSED').
- **finite-field censuses.** All noncommuting solutions are base-type: M_3(F_3) 162 normalized, M_3(F_5) 2500 normalized, M_4(F_2) 2112 per canonical B; M_2(F_2)=24, M_2(F_3)=432, M_3(F_2)=1344. Verification: search_m3_fp 3, search_m3_fp 5 and search_m4_f2 compiled and run in reproduce.sh with nonbase=0; M_2 counts from verify_basics.py.
- **dense-algebra structural theorems.** Over any field, dense-algebra solutions are commuting or base-type when B has a square-zero shift, B is idempotent/quadratic inner, or A or B has rank one; for diagonalizable outer A with Q^3=0 the same holds; base form gives Q^3=0; noncommuting dense complex solutions must have elementary length 4. Verification: Proofs/sketches in report; verify_rank_one.py and verify_diagonal.py passed in reproduce.sh; base sufficiency proved in §4.3.
- **remaining wall.** The general dense-algebra classification for n>=6 and infinite dimensions remains open; a non-base counterexample must satisfy length(Q)=4, Q(T)^3=0, no square-zero shift of A or B, neither A nor B rank one, A not diagonalizable. Verification: Report §7; no counterexample found; the Chebotar-Ke-Lee 2006 cube-zero theorem is quoted from its review/abstract only and flagged conditional.

## Reproduction

```bash
bash run_checks.sh
```

Verified command: `cd /tmp/verify-g2-bd08 && timeout 540 bash research/bd08-nilpotent-derivations/reproduce.sh`. Local run: exit code 0, about 45 s, outputs match the Open Math OS run: True.

Notes: Output is byte-identical to /tmp/omm-loop-derivations-open-questions/bd08-nilpotent-derivations-exact-output.txt. Required fetching sources/BresarSemrl1999.txt from OMM project root because verify_basics.py reads it; only research/bd08-nilpotent-derivations files were otherwise downloaded (including literature logs).

## Files

This directory holds the checker scripts, data and captured outputs exactly as
verified locally. `SHA256SUMS` fixes their bytes; `bash run_checks.sh` checks the
hashes and reruns the checker.
