# BD-13: Question 3.7 solved affirmatively for all discrete groups and for new non-discrete classes (totally disconnected compact-element groups, products with abelian locally compact groups); general locally compact non-amenable case remains open.

Register item **BD-13**, status after local verification: **partly settled** (2027-01-02).

## Main verified claims

- **all discrete groups.** For every discrete group G, ell^1(G) is zero Jordan product determined over C. Verification: Report Theorems 3.1-3.4 with complete written proofs (Fourier double-coset approximation on F_S + quotient permanence); not computer-checked; finite auxiliary identities checked.
- **totally disconnected compact-element groups.** L^1(G) is zJpd for every totally disconnected locally compact group in which every element is a finite product of compact elements, including SL_2(Q_p) and PSL_2(Q_p). Verification: Report Theorem 3.6 proof; verify_group_certificates.py checks SL_2(Q_p) identities and C_2*C_3 certificates.
- **products with abelian groups.** If L^1(G) is zJpd and H is abelian locally compact, then L^1(G x H) is zJpd, and every quotient by a closed normal subgroup is zJpd. Verification: Report Theorem 3.7 and Lemma 2.2 proofs.
- **wall and reductions.** Question 3.7 reduces to second-countable compactly generated non-discrete non-amenable groups; a counterexample functional must be singular to both C* completions; algebraic C[F_2] is not algebraically zJpd. Verification: Report §4; verify_magnus.py (R_3 Groebner certificate), verify_cyclotomic.py, verify_finite_groups.py and verify_double_coset.py all passed.

## Reproduction

```bash
bash run_checks.sh
```

Verified command: `cd /tmp/verify-g2-bd13 && timeout 540 bash research/bd13-group-algebra-zjpd/reproduce.sh`. Local run: exit code 0, about 8 s, outputs match the Open Math OS run: True.

Notes: Output byte-identical to /tmp/omm-loop-derivations-open-questions/bd13-group-algebra-zjpd-exact-output.txt. All six files are self-contained in the research dir; exact arithmetic (rationals, F_1009, cyclotomic, Groebner).

## Files

This directory holds the checker scripts, data and captured outputs exactly as
verified locally. `SHA256SUMS` fixes their bytes; `bash run_checks.sh` checks the
hashes and reruns the checker.
