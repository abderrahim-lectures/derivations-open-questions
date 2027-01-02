# BD-33: BD-33 (register row open; report status 'documented wall with exact certified cases'): n<=3 complete, reduced minimal n=4 classified modulo block family, n>=5 open.

Register item **BD-33**, status after local verification: **partly settled** (2027-01-02).

## Main verified claims

- **Propositions 2.1-2.2.** Arbitrary two-operator extensions make a finite list for all 4-tuples impossible; reduced non-minimal LLD spaces have unbounded essential range. Verification: Elementary arguments read in report §2; finite cases of Prop 2.2 reproduced by check_nonminimal_family.py (27 cases).
- **Theorem 3.1 (n=2).** Two operators are LLD iff dependent or their images lie in one line; holds over every field and all U,V. Verification: Proof read in report §3.1 based on Meshulam-Semrl 2002; check_n2_finite.py reproduced zero counterexamples in 8 finite cases.
- **Theorem 3.2 (n=3).** For #F>2, LLD triples satisfy one of four alternatives (dependent, 2-dimensional image span, twisted alternating Mat_3 model, rank-one idempotent reduction); over F2 there are 13 minimal triple models. Verification: Report relies on de Seguins Pazzis 2014/2016; check_f2_triples.py reproduced the 13 F2 models' dimension/LLD/reduced/minimal properties.
- **Theorem 3.3 and §4 (n=4, block family).** Reduced minimal n=4 over #F>3 is classified modulo block family (B); block spaces have normal form (4.1); over F5, E1 and E2 are inequivalent (rank distributions 1:4,2:24,3:596 vs 1:4,2:8,3:612). Verification: check_matrix_models.py, check_invariants.py, check_char2_models.py and check_case1_f5_classes.py reproduced; block orbits remain open.
- **F2 block enumeration.** All 29,211 nonzero subspaces of the 7-dimensional standard block space were tested; qualified counts by dimension are 3136, 7168, 2184, 119, 1 for d=3..7. Verification: enumerate_case1_f2.py reproduced counts and signature JSON exactly (diff empty).

## Reproduction

```bash
bash run_checks.sh
```

Verified command: `bash research/bd33-locally-linearly-dependent/reproduce.sh`. Local run: exit code 0, about 308 s, outputs match the Open Math OS run: True.

Notes: Downloaded reproduce.sh, 10 checkers and gf2m.py; skipped literature/ (2.13 MB) and __pycache__. Ran 308 s; stdout and generated exact-output.txt identical to OMM file (1567 lines).

## Files

This directory holds the checker scripts, data and captured outputs exactly as
verified locally. `SHA256SUMS` fixes their bytes; `bash run_checks.sh` checks the
hashes and reruns the checker.
