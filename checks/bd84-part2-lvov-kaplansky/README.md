# BD-84 part 2: complete degree-3 classification for M_3(F_4) and M_4(F_2) with exact certificates and structural proofs; general L'vov-Kaplansky conjecture remains open.

Register item **BD-84 part 2**, status after local verification: **partly settled** (2027-01-02).

## Main verified claims

- **Register item and current state.** BD-84 is the L'vov-Kaplansky conjecture (image of a multilinear polynomial on M_d(F) is a vector space; finite fields lie outside the source's infinite-field hypothesis). Current OMM register state is 'open'; part 2 reports the two smallest remaining degree-3 finite-field cases as completely classified. Verification: Read OMM reports/conjectures.md line 98 and report Sections 1-2, 7.2, 8; report itself says the general conjecture remains open.
- **Theorem 3.1 (M_3(F_4)).** For A=M_3(F_4), degree-3 multilinear: 1 zero form; 255 nonzero W forms (E=O=0) have image sl_3(F_4) (size 4^8=65,536); 3,072 S≠0 forms plus 768 residual S=0,E=O≠0 forms (3,840 total) have image M_3(F_4) (4^9=262,144). No nonzero identity, scalar image, or additive-nonclosure counterexample. Verification: Structural proof read in Section 3 (S≠0 elementary; W via trace criterion + Mesyan since 4≥3; residual normalized to 256 forms / 31 S_3×reversal orbits for 768 forms, certified by 84 conjugacy-class targets). Checker run passed: M12_M3F4_VERIFY_OK, GL_order=181440, conjugacy_classes=84, coefficient_orbits=31, direct_witness_evaluations=24108.
- **Theorem 4.1 (M_4(F_2)).** For A=M_4(F_2), degree-3 multilinear: 1 zero form; 15 nonzero W forms (E=O=0) have image sl_4(F_2) (32,768); 48 remaining masks (32 with S=1 plus 16 with S=0,E=O=1) have image M_4(F_2) (65,536). No finer image type or non-vector-space image. Verification: Proof read in Section 4: 32 elementary S=1 masks; 31 S=0 masks split into 7 orbits; rank-16 witnesses masks 05/27, rank-15 mask 15, commutator specialization orbit 06, 244-matrix double-commutator cover for orbit 30, rank-normal-form construction for mask 10 verified over all 65,536 targets, and block construction for standard s_3 mask 63. Checker run passed all structural, cover, symbolic, mask-10, classification and EXACT_COUNTS_PASS checks.
- **Proof completeness and scope.** Report presents complete proofs/exact certificates for the two finite classifications (no internal gap admitted) and leaves the general conjecture open. It depends on part 1 (BD-84) for the degree-3 trace criterion, the degree-2 case, and the W/Mesyan result. Verification: Read Sections 3-4, 7-8; part1 report bd84-lvov-kaplansky.md available locally was skimmed; part1 checkers were not run. All part2 certificates reproduced.

## Reproduction

```bash
bash run_checks.sh
```

Verified command: `cd /tmp/verify-g19-bd84/repo && timeout 540 bash research/bd84/part2/reproduce.sh`. Local run: exit code 0, about 14 s, outputs match the Open Math OS run: True.

Notes: Wall time 14.0 s (report claims ~32 s). diff -u against OMM results/bd84-part2-exact-output.txt is empty (byte-identical). All 7 required pass strings matched, ending ALL BD84 PART2 CHECKS PASSED.

## Files

This directory holds the checker scripts, data and captured outputs exactly as
verified locally. `SHA256SUMS` fixes their bytes; `bash run_checks.sh` checks the
hashes and reruns the checker.
