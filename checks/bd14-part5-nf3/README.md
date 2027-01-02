# BD-14 part 5: N_F(3) <= 8 over every field proved; exact N_F(3) remains open in {5,6,7,8}

Register item **BD-14 part 5**, status after local verification: **partly settled** (2027-01-02).

## Main verified claims

- **Theorem A (N_F(3)<=.** Theorem A: for every field F there are multilinear f,g in P_8(F) with Z(f) subseteq Z(g) and g not in Ff + PI_{3,8}(F): f=c+h, g=h for char != 3 with h=[x0,x1x2x3x4x5x6x7]; f=c+h, g=h for char 3 with tr(h)=c. Hence 5 <= N_F(3) <= 8 for all fields. Verification: Proof read and sound assuming c central from results/bd14-m3-central-degree8.md (Lemmas 1-2 read). reproduce.sh ran exit 0, 116 s; output byte-identical to OMM bd14-part5-exact-output.txt. verify_degree8.py checks alternation, T1, T2, trace cyclicity over Z; verify_char3_proof.py checks char-3 T2 arithmetic.
- **Char-3 exhaustive trace identity.** tr(h(A))=c(A) for all A in M_3(F)^8 over every char-3 field; h_trace_char3.tsv has 5040 cyclic classes, 3456 nonzero coefficients in F_3. Verification: C++ checker enumerated all 9^8=43,046,721 matrix-unit tuples mod 3: active=1,949,181, trails=264,539,520; printed EXHAUSTIVE TRACE IDENTITY PASSED. Code read: checks c(T) scalar (M0=M1=M2) and equals cyclic-class trace sum. Output matched OMM.
- **Auxiliary degree-7 central/PI dimensions.** Report claims dim PI_{3,7}=dim C_{3,7}=48 in characteristics 0,2,3,5,7 and that the 56 consequences of s_6 span rank 48 over F_2,F_3,F_5,F_7. Verification: PARTLY CONTRADICTED. verify_id47.py passes rank 48, but its 42 insertion polynomials use only 5! words (block fixed last) rather than the 6! words of s_6 substitution; recomputation shows they lie outside the span of Magma's 56 consequences (rank 42 over F_2, 48 over F_3; union rank 77 over F_2). Saved m2_rank57-output.txt reports rank 42 over F_2 for the genuine 56 consequences, so equality 48 in char 2 is unsupported; main Theorem A does not use it.
- **Auxiliary member theorems.** Degree-5 size-9 supports of component type 8+1 are rigid over every field; the six-word degree-6 rotation-cycle span is rigid over every field and PI_{3,6} cap span(C)=0. Verification: Ran verify_size9_8plus1.py and verify_cycle_theorem.py separately (not run by reproduce.sh): both exit 0 and print THEOREM CERTIFIED / THEOREM VERIFIED; checkers not independently re-proved beyond run.
- **Literature claims.** Prior N_F(3)<=9 for |F|>3; no post-2024 determination of N_F(3); no degree-<=7 multilinear central polynomial in char 2,3. Verification: Question source located: Bajuk-Bresar-Fagundes-Ioppolo 2024, Prop 4.1 p. 609 and p. 618. Drensky-Kostadinov 2026 and Bresar-Drensky 2013 are named without title/arXiv/page locators; not independently checked.

## Reproduction

```bash
bash run_checks.sh
```

Verified command: `cd /tmp/verify-g3-bd14 && timeout 540 bash research/bd14/part5/reproduce.sh`. Local run: exit code 0, about 116 s, outputs match the Open Math OS run: True.

Notes: Ran with research/bd14/c_terms.tsv and research/bd14/part5/* downloaded into /tmp/verify-g3-bd14; pre-created results/ because the script lacks mkdir -p results. diff versus local OMM exact output: byte-identical. verify_size9_8plus1.py and verify_cycle_theorem.py also ran exit 0 separately.

## Files

This directory holds the checker scripts, data and captured outputs exactly as
verified locally. `SHA256SUMS` fixes their bytes; `bash run_checks.sh` checks the
hashes and reruns the checker.
