# BD-96: Arbitrary-field proofs for D9a-D9c and P1-P5 plus exact height-two criterion and F2/F3 censuses; general height-two open.

Register item **BD-96**, status after local verification: **partly settled** (2027-01-02).

## Main verified claims

- **D9a-D9c and all <=4-point posets over every field.** BD-96 holds over every field for D9a, D9b, D9c; combined with earlier parts, all connected posets on at most four points are settled over every field. Verification: Report Section 3 and proofs.md Sections 1-2. Uses height-two criterion Theorem 2.1 and prior part-2 results; check_proofs.py verifies formulas, rank strata, and F2/F3/F5 parameter tables, exit 0.
- **P1-P5 dimension-10 posets over every field.** BD-96 holds over every field for all five five-point height-two posets P1-P5 of incidence dimension 10, including characteristic 2. Verification: Report Section 4 and proofs.md Section 3; check_proofs.py confirms core identities, rank-one cones, low-rank lemmas, dualities and parameter tables.
- **exact height-two criterion.** For an n-dimensional E inside A, E is brought to D by a bijective strong shift and an inner automorphism iff E is abelian, satisfies (H1) at non-bridge covers and (H2) at non-cover pairs. Verification: Report Section 2 gives the proof audit; necessity is in .ultramath/smycr4qdi/m5/proof.md (fetched, Theorem 3.1); sufficiency is the part-2 construction in results/bd96-height-two-four-point.md Section 5, which is a sketch.
- **exact censuses.** Over F_2 and F_3, every spectrum candidate for D9a-D9c and P1-P5 satisfies (H1),(H2), is constructively normalized, and no candidate is blocked. Verification: Full part3 reproduce.sh ran exit 0 in 126.42 s. Output matches results/bd96-part3-exact-output.txt after removing timing lines; JSON matches except elapsed_seconds. Counts: D9 F2 32, F3 243 each; P1-P5 F2 72, F3 432 each; blocked 0.
- **remaining wall.** General height-two posets with J^2 != 0 remain open, including 19 five-point height-two types of incidence dimensions 11-13; no counterexample was found. Verification: Report Section 6 lists strict pairs; not verified beyond report. The m5 audit Corollary 4.2 claims (H2) is automatic for every height-two poset, so the wall list in Section 6 looks stale.

## Reproduction

```bash
bash run_checks.sh
```

Verified command: `cd /tmp/verify-g20-bd96-part3-height-two/proj && timeout 540 bash research/bd96/part3/reproduce.sh`. Local run: exit code 0, about 126 s, outputs match the Open Math OS run: True.

Notes: Wall time 126.42 s. Text output diffed after stripping 'sec ...'; JSON diffed ignoring elapsed_seconds (all other fields equal). Downloaded part3 scripts, spectrum_incidence.py, d9_f3_scan.py, proofs.md; skipped unrelated bd96 scripts.

## Files

This directory holds the checker scripts, data and captured outputs exactly as
verified locally. `SHA256SUMS` fixes their bytes; `bash run_checks.sh` checks the
hashes and reruns the checker.
