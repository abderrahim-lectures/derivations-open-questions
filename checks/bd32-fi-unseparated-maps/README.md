# BD-32: BD-32 (register row open; report status 'partly settled, with a documented wall'): r<=3 classified in prime rings, r=4 reduced with cycle/path counterexamples, general r>=4 open.

Register item **BD-32**, status after local verification: **partly settled** (2027-01-02).

## Main verified claims

- **Theorem 1 (r=1,2).** For unital prime rings and Q-valued maps, r=1 collapses to a=0 or b=0; r=2 is classified: when a,b are nonzero there is a unique q in Q with G(x)=-axq and F(y)=qyb; otherwise one map is zero or both are arbitrary. Verification: Proof read in report §3.1; check_all_functions.py reproduced 26/849/2160 all-function solutions with zero classification failures.
- **Theorem 2 (endpoint reduction).** Normalized SP_r solutions biject with reduced Q_r solutions via E_i=A_i+x1*c_i, F_i=N_i+f_i*x_r and explicit reconstruction formulas. Verification: Proof outline read in report §3.2; algebraic identities verified symbolically by check_counterexamples.py; bijection not independently formalized.
- **Theorem 3 (r=3).** Universal normal form reduces to D(x1)R M(x3)=0; over prime rings D=0 or M=0 (Forms A/B); over T_n and incidence algebras a cut/support criterion classifies solutions; explicit T_n solutions lie outside Forms A and B. Verification: Proofs read in report §3.3; check_affine_formal.py and check_counterexamples.py reproduced F2/F3 counts and T2 cases.
- **Theorem 4 (r=4).** Normalized r=4 reduces to Q4; disjoint pair cancellation, a free-algebra 4-cycle in char 0, a char-2 path on M2(F2), and non-invertible examples refute naive star-forest or endpoint-pair classifications. Verification: Explicit identities in report §3.4; check_counterexamples.py verified the 4-cycle, char-2 path, matrix cases and five reconstruction families.
- **Theorems 5-6 (finite classifications).** Affine-linear formal solutions obey a quadratic system; exact counts are given for r<=4 over F2,F3,F5,F7, and exhaustive all-function counts for r=2 over F2,F3 and r=3 over F2. Verification: check_affine_formal.py and check_all_functions.py reproduced every count in the exact output.

## Reproduction

```bash
bash run_checks.sh
```

Verified command: `bash research/bd32-fi-unseparated-maps/reproduce.sh`. Local run: exit code 0, about 3 s, outputs match the Open Math OS run: True.

Notes: Ran in a /tmp mirror containing all 4 research-dir files; stdout identical to OMM exact-output.txt (45 lines, ends ALL BD-32 CHECKS PASSED). Nothing >40 MB; nothing skipped.

## Files

This directory holds the checker scripts, data and captured outputs exactly as
verified locally. `SHA256SUMS` fixes their bytes; `bash run_checks.sh` checks the
hashes and reruns the checker.
