# BD-72 part 2: Degree-3 f-derivations settled for characteristic 2, scalar block-upper algebras and T_n(K) n>=3, plus alternating cubic; 12/13 Python checkers match OMM, Sage minor-ideal step skipped because sage is absent.

Register item **BD-72 part 2**, status after local verification: **partly settled** (2027-01-02).

## Main verified claims

- **Theorem 1 (char 2).** Over any nonzero commutative unital ring R with 2=0, on every triangular R-algebra and for every multilinear cubic f (no coefficient-sum condition), both the corner projection Pi and id_A are f-derivations outside Der_R(A)+Hom_R(A,Z(A)). Verification: Proof in report section 3.1; check_char2_projection.py, its independent recomputation and larger scans pass in run output and match OMM.
- **Theorem 2 (scalar block-upper).** For A=[[K,V],[0,K]] over any field and nonzero degree-3 f with coefficient sum zero: char 2 always fails; char !=2 has V_f subset Std_f iff Q!=0 or (X=Y=Z and f nonalternating). No dimension or field-size restriction. Verification: Proof in report section 4 (Lemmas 1-3); exact symbolic, finite-field and direct scans (check_block_upper_*, check_t2_*) pass and match OMM; minor-ideal Step check_q_minors.sage not run (sage absent).
- **Theorem 3 (T_n(K), n>=3).** For char !=2 and n>=3, V_f subset Std_f iff f is nonalternating: Case 2 gives V_f=Std_f; alternating forms have witness D(X)=x_11 E_1n outside Der+Hom(A,Z); all other coefficient vectors give V_f=Der(A). Verification: Proof in report section 5A; symbolic 18-equation check, T_2-T_5 witness checks, cached-solver cross-check, and exhaustive scans T_3(F_3),T_3(F_5),T_3(F_7),T_4(F_3),T_4(F_5) pass and match OMM. Relies on Kim-Lee 2016 Theorem 12, Cheung 2003, Xiao-Wei 2012.
- **Theorem 4 (alternating s_3).** On any triangular algebra with 0!=u in N_A={u in M: [B,B]u=0, u[C,C]=0}, D_u(b,m,c)=(0,bu,0) is an s_3-derivation outside Der_R(A)+Hom_R(A,Z(A)); corollaries cover T_n(R), incidence algebras with min and max, and T_2(T_2(S)). Verification: Proof in report section 6; symbolic expansion check and exact finite checks (check_alternating_s3.py) ran separately: exit 0 in 16.4 s, output matches OMM section.
- **T_2(K) table.** All-characteristic rank/dimension table for T_2(K) and exact projective-form counts for p=2,3,5,7,11,13; contained forms count p^4+p for odd p. Verification: check_t2_symbolic.py, check_t2_finite_prime.py, check_t2_char2_fields.py, check_t2_prime_counts.py pass and match OMM.

## Reproduction

```bash
bash run_checks.sh
```

Verified command: `cd /tmp/verify-g17-bd72 && timeout 540 bash research/bd72/part2/reproduce.sh ; (separately) PYTHONPATH=$PWD:$PWD/research/bd72/part2 PYTHONDONTWRITEBYTECODE=1 python3 research/bd72/part2/check_alternating_s3.py`. Local run: exit code 127, about 200 s, outputs match the Open Math OS run: False.

Notes: reproduce.sh ran 3m20s and exited 127 at step 12 because 'sage' is not installed. Outputs of the first 12 Python checkers (249 lines) match OMM exactly after stripping time=/elapsed= timing lines; check_alternating_s3.py ran separately (exit 0, 16.4 s, 36 lines) and matches OMM's final section. check_q_minors.sage was not run, so full output is not reproduced.

## Files

This directory holds the checker scripts, data and captured outputs exactly as
verified locally. `SHA256SUMS` fixes their bytes; `bash run_checks.sh` checks the
hashes and reruns the checker.
