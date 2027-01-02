# BD-16: New 3-free families and exact counterexamples proved; general BD-16 conjecture remains open

Register item **BD-16**, status after local verification: **partly settled** (2027-01-02).

## Main verified claims

- **Theorems 1-4 positive families.** Tensor/current L tensor S over finite-dimensional unital F-algebras S (including sl_n(S) for n>=4, so_n(S) n>=7 char != 2, sp_{2r}(S) 2r>=8 char != 2), block upper triangular T_d(M_n(R)) for n>=3, identical products L^r, and central extensions/supersets in one envelope are 3-free. Verification: Proofs read; rely on [BCM Cor 2.22, Thm 5.11, Cor 5.12, 5.16, 5.18, 5.19, Thm 3.4/Cor 3.5] and [B16 Thm 3.2/Cor 3.3]. Local refs/FItensor_2016.txt confirms Thm 3.2, Cor 3.3, Ex 4.1 (lines 394, 586, 597); BCM book text not downloaded by me.
- **Theorem 5 nilpotent obstruction.** No nonzero nilpotent Lie algebra L is 3-free (not even 2-free) in any unital associative algebra it generates, in every characteristic; scope explicitly restricted to generated envelopes. Verification: Abelian and nonabelian cases read and checked (proof complete). verify_heisenberg.py and verify_free_nilpotent_class3.py ran exact PBW/Fraction certificates; outputs match OMM.
- **Theorem 6 explicit counterexamples.** sl_2 in its 3-dimensional irreducible M_3 envelope, so_3 in M_3, so_4 in M_4 and T_n(F) n>=2 fail 3-freeness over every field, with integer linear maps; sl_2 also fails in M_2. Verification: verify_certificates.py ran all integer matrix identities (9, 9, 36 basis pairs; T_n n=2..6 up to 441 pairs; 2308 generation identities n=3..10); PASS; output matches OMM. M_2 failure is cited via BCM degree bound, not separately computed.
- **Theorem 7 exact census.** For p=2,3 no Lie subalgebra of M_2(F_p) or T_2(F_p) is 3-free; counts 42, 13, 71, 21 Lie subspaces; all 20+3 F_2 survivors refuted at m=1 or 2; odd characteristics excluded by degree<=2. Verification: census_m2_t2.py (with m2t2_enum/m2t2_check) ran; output and witness counts match OMM; F_3 survivors=0.
- **Multilinear evidence over F_101.** Exact multilinear FI checks: sl_3 in M_3 passes 19 orbits m<=3 and 25 orbits m<=4; so_5, sp_4, so_6 m<=2 zero failures; sl_2, so_3, so_4, T_3 fail as expected. Verification: ml_checks.py with FULL_ML=1 ran; output matches OMM; report explicitly restricts this to multilinear maps, not arbitrary maps.
- **Status/wall.** General conjectural question remains open; 7 wall items listed (sl_3 arbitrary maps, sl_2 in U, low-rank classical, exceptional, infinite-dimensional S, non-identical products, block n=2/unequal). Verification: Matches report Section 6; no overclaim found in our read of proofs/checks.

## Reproduction

```bash
bash run_checks.sh
```

Verified command: `cd /tmp/verify-g3-bd16 && timeout 540 bash research/bd16-three-free-lie/reproduce.sh`. Local run: exit code 0, about 54 s, outputs match the Open Math OS run: True.

Notes: First run exited 1 only because results/ was absent and tee failed; after mkdir -p results, rerun exited 0 in 54 s. Compared with OMM exact output after stripping the 'Project root:' line and time=/elapsed timing fields: all other lines identical.

## Files

This directory holds the checker scripts, data and captured outputs exactly as
verified locally. `SHA256SUMS` fixes their bytes; `bash run_checks.sh` checks the
hashes and reruns the checker.
