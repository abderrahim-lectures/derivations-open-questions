# Self-check of proof.md

## Mathematical audit

- The bracket is realized by derivations on the group algebra, so alternation and Jacobi do not depend on a finite computation.
- The lowest-support argument uses a compatible total order on Gamma and characteristic zero exactly where the coefficient s-r must be nonzero. After removing the common lowest term, z is nonzero by the assumed linear independence; this justifies the second application of the argument.
- The form phi is alternating on every basis pair, including r=0. Therefore it vanishes on every dependent pair and, by the lemma, on every commuting pair.
- The wedge omega_r has bracket 2(-2r)e_0-(-4r)e_0=0 and phi-value 2r^3-(2r)^3=-6r^3. Characteristic zero makes this nonzero for r nonzero.
- Corollary 3 is the only main-result step using cited Theorem 4.2. Theorem 2 and Corollary 4's algebra S_alpha have a self-contained certificate instead.
- The embedding uses Z-independence of the alpha_i for both injectivity of a->r_a and identification with W_Gamma. No claim transfers non-zpd from S_alpha to ambient W_n.

## Computation audit

The first run of verify_generalized_witt.py failed at Jacobi tuple (-4,-4,-3). Inspection showed that the checker, not the bracket, was wrong: its third term was [[e_s,e_r],e_t] instead of [[e_s,e_t],e_r]. The term was corrected and the complete suite rerun.

Final command:

    python3 verify_generalized_witt.py

Final exit status: 0.

Final output:

    OK: Jacobi identity for all 9^3 integer-mode basis triples with modes in [-4,4]
    OK: all 31 commuting pairs in the stated 31-vector finite set are dependent
    OK: symbolic kernel-wedge certificate beta(omega_r)=0 and phi(omega_r)=-6r^3
    OK: non-coboundary equations encoded exactly as [Eq(r**3, -2*c*r), Eq(8*r**3, -4*c*r)]; elimination gives -6r^3
    OK: general two-variable derivation identity with exact alpha=(1,sqrt(2))
    ALL EXACT CHECKS PASSED

The 31-vector enumeration is a finite sanity check only. The general commuting-dependence result is proved in proof.md. The embedding check is symbolic in the exponents, not a floating-point or sampled calculation.

## Not checked or not claimed

- No Lean formalization was produced; the verification is a mathematical self-reading plus exact Python/SymPy checks.
- No zpd classification of full higher-rank Laurent or polynomial Witt algebras is claimed.
- Web search found no directly matching prior statement, but that is not a systematic proof of novelty.
