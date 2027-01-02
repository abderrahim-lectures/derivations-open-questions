# BD-85: proves m_d(F)>=2d for all fields, m_2(F)=4 for all fields, m_3(F)<=8 for all fields, and m_3(F_2)=7 (field dependence); exact m_d for d>=4 remains open.

Register item **BD-85**, status after local verification: **partly settled** (2027-01-02).

## Main verified claims

- **Register item and current state.** BD-85 is 'The minimal degree m_d of a central polynomial of M_d(F) is open; 2d <= m_d <= d^2', current OMM register state 'open' with note 'The exact value of m_d for d>=3'. Report treats the dependence on the field F explicitly and uses arbitrary zero-constant (not necessarily homogeneous) polynomials. Verification: Read OMM reports/conjectures.md line 99 and report Sections 1 and 8; norm in report matches source p.587 as cited.
- **Theorem 1 (all fields lower bound).** m_d(F) >= 2d for every field F and every d>=2, for arbitrary zero-constant polynomials. Proof: finite-difference polarization of a top multidegree component, minimal polynomial-identity degree 2d via staircase matrix units, multilinear Amitsur-Levitzki uniqueness PI^ML_{d,2d}=F s_{2d}, and a monomial-count contradiction. Verification: Full proof read in Section 2 (Lemmas 1-2 and Section 2.3); depends on cited multilinear AL uniqueness (Blachar-Matzri-Rowen-Vishne Section 3.2) and is not a finite computation.
- **Theorem 2 (d=2, all fields).** m_2(F)=4 for every field F: upper bound [x1,x2]^2 (degree 4); lower bound via 39 nonconstant words in 3 variables evaluated on 11^3 integer matrix triples, giving 2849 exact rows, with two 39x39 minors of determinants -729=-3^6 and -512=-2^9 (gcd 1), hence full rank 39 in every characteristic. Verification: Proof read in Section 3; verify_m2.py reproduced and printed 2849 rows, det A=-729, det B=-512 by Bareiss and SymPy, gcd=1, full rank, and upper-bound identities; ALL M2 ALL-FIELD CHECKS PASSED.
- **Theorem 3 (m_3<=8 all fields).** m_3(F)<=8 for every field F: from a 360-term integer weak identity w (checked on 43008 basis tuples), f=w(x0,[u,v],[s,t],y1,y2,y3) vanishes for traceless x0; its Razmyslov reversal c (1440 terms) is central by the reversal lemma and takes values I_3 and -I_3 on two integer matrix-unit tuples, so c is non-PI over every field. Verification: Proof read in Section 4.1 and m3_degree8_upper/proof.md; verify_m3_degree8.cpp reproduced: 360/1440 terms, 43008 tuples, 15,482,880 word evaluations zero, witnesses I_3/-I_3, ALL EXACT M3 DEGREE-8 UPPER-BOUND CHECKS PASSED.
- **Theorem 4 (m_3(F_2)=7).** m_3(F_2)=7. Upper: explicit 28-term polynomial c6+c7 (8 degree-6, 20 degree-7 words) takes only scalar values 0 or I_3 on all 512^2=262,144 pairs, with 53,760 nonzero pairs. Lower: support decomposition reduces degree<=6 central polynomials to full-support spaces of arities r<=6; rank computations (6,114,732,1824,1920) full for r<=5 and rank 719 for r=6 with kernel span(all-ones)=s_6, and s_6 is a PI (vanishes on all 9^6=531,441 matrix-unit tuples). Verification: Proof read in Section 4.3; verify_f2_m3.cpp and independent verify_m3_f2_degree7.cpp both reproduced and agreed (262,144 pairs, 53,760 nonzero, 0 nonscalar; ranks and s_6 check pass); ALL CHECKS PASSED.
- **Proof completeness and admitted limits.** Theorems 1-4 are given complete arguments; the report explicitly marks the 2026 Schutzer-Talpo database and Left-to-Solve Lean claims about m_4=12 / m_5 in [14,16] as unreviewed external claims not used in the proofs, and records the exact remaining wall. Verification: Read report Sections 2-4, 5.2, 7, 8 and checker outputs; external claims were not independently verified.

## Reproduction

```bash
bash run_checks.sh
```

Verified command: `cd /tmp/verify-g19-bd85/repo && timeout 540 bash research/bd85-central-polynomial-degree/reproduce.sh`. Local run: exit code 0, about 15 s, outputs match the Open Math OS run: True.

Notes: Wall time 14.9 s (report claims ~27 s). Diff vs OMM bd85-central-polynomial-degree-exact-output.txt has only two absolute certificate-path lines (/workspace/.../repo vs /tmp/...); after normalizing those paths the 134-line outputs are identical. Top-level sha256sum -c SHA256SUMS passed after copying the two results files from OMM into results/.

## Files

This directory holds the checker scripts, data and captured outputs exactly as
verified locally. `SHA256SUMS` fixes their bytes; `bash run_checks.sh` checks the
hashes and reruns the checker.
