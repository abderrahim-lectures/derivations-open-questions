# BD-59: BD-59 refuted: Z/2 Lie gradings of Lie subalgebras need not come from associative gradings; robust sl_n(F) counterexample for n>=3, char F!=2.

Register item **BD-59**, status after local verification: **refuted** (2027-01-02).

## Main verified claims

- **Literal 1- and 2-dimensional counterexamples.** Over every field, A=L=F[x]/(x^2), G=Z/2, L_0=span{x}, L_1=span{1} gives a Lie grading not induced by any associative grading; dimension-one L=A=F and a Q example with 1 in degree 0 also fail. Verification: Proof in report §2.1-2.3 read; check_bd59.py passed for p=2,3,5,7,11; run output is byte-identical to the OMM exact-output file.
- **Robust matrix counterexample.** For F with char F!=2, n>=3, A=M_n(F), L=sl_n(F), L_0={X^T=-X}, L_1={X^T=X} is a Lie Z/2-grading, L=[A,A] is perfect, and no associative grading induces it; the n=2 boundary is induced. Verification: Proof in §3 read and complete (theta(a0+a1)=a0-a1; E_ij E_jk=E_ik contradiction). Checker verified n=3,4 for p=3,5,7,11 and M_3(Q): dimensions 3,5,8, all bracket closures, perfection and obstruction; outputs matched.
- **Characteristic-2 simple-algebra example.** In M_2(F_2), L=[A,A]=span{I,E_12,E_21}, L_0=span{E_21}, L_1=span{E_12,I} is a Z/2 Lie grading not induced from an associative grading; [L,L] is 1-dimensional (not perfect). Verification: Proof in §3 read; check_char2_m2 verifies brackets, [A,A]=L and I in L_1 not L_0; checker passed and output matched.
- **Proof completeness and stated limits.** The refutation theorem has a complete self-contained proof; the report does not claim the perfect characteristic-2 case and proves a positive boundary only for n=2 in characteristic 0. Verification: Read §2-§4 and §5. No gap is admitted for the counterexample; the positive n=2 Killing-form argument is not machine-checked; no Lean formalization.
- **Literature boundary.** The positive theorem in Brešar 2023 concerns [K,K] for skew elements of central simple algebras with involution, not [A,A]; Bahturin–Brešar 2009 proves induced gradings for perfect Lie ideals in large centrally closed prime algebras. Verification: Specific locators are given (Brešar 2023 p. 2330002-52; Bahturin–Brešar 2009 Theorems 6.8, 7.1-7.2, 8.6/8.4); the source texts are not in the research dir.

## Reproduction

```bash
bash run_checks.sh
```

Verified command: `cd /tmp/verify-g16-bd59-graded-lie-subalgebra/repo/research/bd59-graded-lie-subalgebra && timeout 540 bash reproduce.sh`. Local run: exit code 0, about 0 s, outputs match the Open Math OS run: True.

Notes: Literal reproduce.sh exited 0 in 0.17 s; diff against OMM bd59-graded-lie-subalgebra-exact-output.txt is empty. Checker uses exact Fraction/modular Python; research dir has 5 files (~20 KB).
