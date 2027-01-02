# BD-07: Partly settled: 5-freeness improved to 4-freeness for field centers; 3-free splitting and non-field center remain open.

Register item **BD-07**, status after local verification: **partly settled** (2027-01-02).

## Main verified claims

- **Audit of the 2002 proof.** In the proof of Theorem 6.7, 5-freeness is used only at Step 4 to conclude E(x,x)=0 via identity (R); Proposition 6.5 also uses 4-freeness of Q'. Verification: Section 2 audit read; depends on local source text and a stated OCR correction. Not independently checked against the printed paper.
- **Theorem A (3-free target, field center).** If C' is a field with 1/2 in C', Q and Q' are 3-free, and theta is bijective additive preserving commutativity both ways, then lambda is invertible, mu: Q->C' is additive, phi = lambda theta + (1/2)mu is a Jordan isomorphism, and theta = c phi + f with c in C' and f additive into C'. Verification: Proof in Section 3.1 using Lemmas 1-2 (BCM07 Lemma 3.3(vii), Theorem 7.3 first half) and audited Lemma 6.6; read as written, not machine-verified.
- **Theorem B (4-free target, field center).** If C' is a field, Q is 3-free, Q' is 4-free, and theta is as above, the full conclusion of Theorem 6.7 holds including the isomorphism and anti-isomorphism decompositions; for field centers 5-freeness improves to 4-freeness. Verification: Proof in Section 3.2 using Theorem A, Proposition 6.5 with Q' 4-free, and t(1-t)=0 from a degree-3 polynomial identity; read.
- **Bresar 2024 semiprime candidate not 3-free.** The semiprime reduced ring H = {(s1,s2) in SxS : chi(s1)=chi(s2)} from Bresar 2024 Example 2.9 admits a degree-3 functional identity (FI3) with no standard solution, so H is not 3-free. Verification: Proof in Section 3.3; checker part 1 ran exit 0 and checked FI3 on all 841 basis pairs of the length-3 F_3 truncation.
- **Exact critical-identity check on M_3(F_3).** Residual identity (R) has only zero quadratic and cubic solutions on M_3(F_3), M_2(F_3), M_2(F_5): full column ranks 45/165, 10/20, 10/20. Verification: Checker part 2 ran exit 0; exact F_3 Gaussian elimination ranks match the reported table.
- **Open walls.** Identity (R) over a non-field center and the 3-free version of Proposition 6.5 remain open; no proof or counterexample was found. Verification: Sections 4-5; report explicitly states both walls and literature search results.

## Reproduction

```bash
bash run_checks.sh
```

Verified command: `cd /tmp/verify-g1-bd07-3-free-theorem && timeout 540 bash root/research/bd07-3-free-theorem/reproduce.sh`. Local run: exit code 0, about 5 s, outputs match the Open Math OS run: True.

Notes: Exact wall 4.98 s. Combined stdout matches OMM bd07-3-free-theorem-exact-output.txt after removing the '$ python3 ...' and 'exit 0' wrapper lines (both scripts ran sequentially). Research dir: reproduce.sh 193 B, check_example29_degree3_fi.py 3.4 KB, check_m3_critical_fi.py 3.2 KB; no files skipped.

## Files

This directory holds the checker scripts, data and captured outputs exactly as
verified locally. `SHA256SUMS` fixes their bytes; `bash run_checks.sh` checks the
hashes and reruns the checker.
