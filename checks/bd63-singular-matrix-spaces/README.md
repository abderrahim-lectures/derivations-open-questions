# BD-63: BD-63 partly settled: complete n<=3 classifications, n=4 ten classes and 8+2|F*/F*^2| descent, exact F2 census, and documented n>=5 wall.

Register item **BD-63**, status after local verification: **partly settled** (2027-01-02).

## Main verified claims

- **n=1 and n=2 over every field.** For n=1 the unique maximal singular subspace is {0}; for n=2 over every field there are exactly two left-right classes C(0,1) and C(1,2), both 2-dimensional with generic rank 1; finite-field censuses give 67/16/6 (F2), 212/25/8 (F3), 1120/49/12 (F5) subspaces/singular/maximal. Verification: Theorem 4.1 proof read; check_bd63.py census matched; Lean n_two_classification and compressionSubspace_maximal compiled with no sorry and three-axiom audit.
- **n=3 classification for |F|>=3.** For every field with |F|>=3, every maximal singular subspace of M_3(F) is left-right equivalent to exactly one of C(0,1), C(1,2), C(2,3), Alt_3; the printed Brešar–Šemrl list omits C(2,3). Verification: Proof §5.1 read (self-contained n3_selfcontained_proof.md and m2 descent); central checker verifies four classes over Q and invariants; support/m2 F3 orbit check gives 5,811 maximal spaces in 4 orbits; component output matched exact output.
- **Exact F_2 census at n=3.** M_3(F_2) has 3,719,038 singular subspaces and 1,848 maximal ones forming 6 GL_3 x GL_3 orbits (sizes 168,49,7,7,441,1176), including two non-geometric orbits of dimensions 4 and 5; J_3(F_2) lies in the dim-5 orbit. Verification: enum_m3_f2.cpp and orbit_m3_f2.py ran (3.3 s and 0.2 s) and matched the OMM exact output; counts are exact.
- **n=4 ten geometric classes.** Over an algebraically closed field of characteristic 0 (or !=2) there are ten left-right classes of maximal singular subspaces of M_4(F): four compressions C(a,a+1), P12, P12^T, P13, P13^T, and two 7-dimensional spaces A, B; all are maximal and pairwise inequivalent. Verification: check_bd63.py verified determinant identities, rank-3 witnesses, tangent ranks 4,6,6,4,12,12,12,12,9,9 and pairwise inequivalence vector invariants; matched. Completeness cites the Eisenbud–Harris rank<=3 classification.
- **n=4 descent class count.** For infinite perfect F with char F!=2, the number of left-right classes of maximal singular subspaces of M_4(F) is 8+2|F*/F*^2|: 10 over algebraically closed fields, 12 over R, and countably infinite over Q. Verification: Extra report bd63-descent-forms-m4.md theorem and proof sketch read; descent_forms_m4/checker.py ran (9.3 s), its 87-line output matched OMM exactly. Stabilizer cohomology is proved in text, not formalized.
- **General bounds and families for n>=5.** For every field, dim V<=n(n-1) (Dieudonne) and C(a,a+1) is maximal singular (n classes); for odd n char!=2 Skew_n is maximal; cyclic Pare spaces B_cyc(n) are maximal for |F|>=3; Draisma's sl_3 spaces give 8-dimensional maximal singular spaces at N=10 and N=28. Verification: Report proofs read; check_bd63.py, families/verify_draisma (92 and 776 certificate points), verify_small, verify_parre, bd63_ff_checker and Lean compressionSubspace_maximal all passed and matched exact output.
- **The n>=5 wall as stated.** For infinite K with char K!=2 and N>=5 there are infinitely many left-right classes (Boralevi et al. Theorem 3.4); the general classification for n>4, primitive rank>=4 spaces, and finite-field classifications such as M_4(F_2) remain open. Verification: §7.7 dimension count 49>48 at N=5 read; report explicitly claims no classification for n>=5 and lists limitations in §10.
- **Proof completeness and stated limits.** Low-dimensional classifications have substantial proofs and exact certificates, but n=4 completeness uses the cited Eisenbud–Harris classification, m4 descent uses unformalized stabilizer/cohomology arguments, and n>=5 is openly left as a wall. Verification: Read main report §6 and §10 and extra report §5 limitations. No self-admitted gap in the stated counterexamples/certificates, but external inputs and unformalized cohomology are explicit limitations.

## Reproduction

```bash
bash run_checks.sh
```

Verified command: `cd /tmp/verify-g16-bd63-singular-matrix-spaces && timeout 540 python3 check_bd63.py`. Local run: exit code 0, about 2 s, outputs match the Open Math OS run: True.

Notes: Primary checker 1.8 s; descent checker 9.3 s; enum+orbit, families (20.5 s), m2 (13.8 s), m7 (6.8 s), m9 (3.2 s), Lean BD63/Api/compression (with LEAN_PATH to shared cache) all exited 0 and reproduced the OMM exact output (timing strings and stdout/stderr interleaving accounted for). Full reproduce.sh aborts exit 2 at 54.3 s inside lean/run-checks.sh because /opt/nucleus/docs/PROVENANCE.md is absent in this environment; every component was run individually.

## Files

This directory holds the checker scripts, data and captured outputs exactly as
verified locally. `SHA256SUMS` fixes their bytes; `bash run_checks.sh` checks the
hashes and reruns the checker.
