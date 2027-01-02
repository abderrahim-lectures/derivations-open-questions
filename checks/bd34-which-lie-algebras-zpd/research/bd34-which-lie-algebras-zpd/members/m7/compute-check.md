# Exact recomputation

Command run from `.ultramath/smycr318z/m7/`:

```sh
python3 verify.py
```

Exit status: 0.

Output:

```text
Virasoro eta = {(('e', 1), ('e', 3)): Fraction(2, 1), (('e', 0), ('e', 4)): Fraction(-1, 1)}
bracket(eta) = 0; phi(eta) = 2; phi(c wedge W) = 0
Symbolic coefficient of e_r in B(eta_r): 0
Both index sums in eta_r are r; central terms vanish for r >= 3
Checked eta_r bracket/central identities and unique coordinates for 3 <= r <= 30
Checked derivation bracket on 6 deterministic index pairs
ALL EXACT CHECKS PASSED
```

Coverage: exact rational arithmetic checked the explicit Virasoro wedge and functional certificate; SymPy symbolic expansion checked the general polynomial identity $B(\eta_r)=0$; exact integer computations checked the central terms and unique-coordinate independence argument for $3\leq r\leq30$; symbolic derivatives checked the bracket convention on six deterministic pairs. The general commuting-pair and infinite-dimension arguments are proved by hand in `proof.md`, not asserted on the basis of finite tests. No floating-point or randomized computation was used. No Lean formalization was attempted because the task did not request one.
