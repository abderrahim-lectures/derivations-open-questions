# BD-63: Lean/Mathlib and TauCeti library audit

## Scope and verified environment

This audit covers task 6 only. It does not classify singular matrix spaces and does not duplicate the swarm's proof, literature, finite-field, or high-dimensional-family directions.

The active toolchain was checked directly:

- Lean: `4.37.0`, commit `8ace68f13a4e75a6379035dc8cb6366221ca8c1d`.
- Mathlib: `6766d27c57404d1449a7a0d5e1da2e2ed0dace05`.
- The offline reference identifies its snapshot as `lean-4.37.0-mathlib-6766d27-20261218` and says that its names and types were exported from the same installed environment. Thus “Mathlib 4.37.0” here means Lean 4.37.0 with the pinned Mathlib commit above, not a Mathlib version number.
- `TauCeti` is absent at this project's root. No TauCeti declarations were therefore inspected; this is a project-local observation, not a claim about every checkout.

The primary local sources were `/opt/mathlib/Mathlib`, `/opt/cslib/Cslib`, and `/opt/nucleus/docs`. The reference index covers constants imported by `Mathlib` and `Lean`; CSLib was searched separately at source level. All signatures quoted below were also checked by `lean Api.lean`.

## Recommended mathematical interface

For a field `F`, a finite index type `n`, and `V : Submodule F (Matrix n n F)`, the direct formalization is:

```lean
def IsSingularSubspace (V : Submodule F (Matrix n n F)) : Prop :=
  ∀ A ∈ V, A.det = 0

def IsMaximalSingularSubspace (V : Submodule F (Matrix n n F)) : Prop :=
  IsSingularSubspace V ∧
    ∀ W : Submodule F (Matrix n n F), IsSingularSubspace W → V ≤ W → W ≤ V
```

The second definition is inclusion-maximality, exactly as required by BD-63. It is not a dimension-maximality condition. These definitions are in `BD63.lean`; no matching ready-made BD-63 definition was found in the installed Mathlib/CSLib source search.

## Available APIs

### Matrix spaces and submodules

- `Matrix n n F` has the pointwise `F`-module structure, so `Submodule F (Matrix n n F)`, `Submodule.span`, `Submodule.map`, and `Submodule.comap` apply directly.
- `Submodule.orderIsoMapComap (e : M ≃ₗ[F] N) : Submodule F M ≃o Submodule F N` transports the whole submodule lattice along a linear equivalence. Its forward map is `Submodule.map e`, and its inverse is `Submodule.comap e`.
- `Matrix.transposeLinearEquiv` and `Matrix.reindexLinearEquiv` are bundled linear equivalences.
- `Matrix.GeneralLinearGroup n F` is the unit group of the matrix ring. Useful determinant interfaces are `Matrix.GeneralLinearGroup.det`, `Matrix.GeneralLinearGroup.val_det_apply`, `Matrix.isUnit_iff_isUnit_det`, and `Matrix.isUnits_det_units`.

### Determinant and rank

- `Matrix.det` is available over a `CommRing` with `Fintype n` and `DecidableEq n`.
- Particularly relevant theorems are:
  - `Matrix.det_mul`;
  - `Matrix.det_transpose`;
  - `Matrix.det_eq_zero_of_column_eq_zero` and the row analogue;
  - `Matrix.det_eq_zero_of_not_linearIndependent_cols` and the row analogue over an `IsDomain`;
  - `Matrix.det_ne_zero_of_left_inverse` and `Matrix.det_ne_zero_of_right_inverse`.
- `Matrix.Nonsingular` is a predicate on an individual matrix over a `CommSemiring`, not a singular-subspace notion. Over a `CommRing`/`IsDomain`, `Matrix.nonsingular_iff_det_ne_zero` identifies it with `A.det ≠ 0`; it must not be confused with BD-63's `IsSingularSubspace`.
- `Matrix.rank A : ℕ` is defined for a `Semiring` as the natural-number rank of the column space. `Matrix.rank_eq_finrank_range_toLin` identifies it with the finrank of the range of the associated linear map. `Matrix.finrank_range_mulVecLin` is a convenient specialization.
- `Matrix.rank_of_det_ne_zero` states, over a `CommRing` and `IsDomain`, that `A.det ≠ 0` implies `A.rank = Fintype.card n`. Its contrapositive gives the rank-deficient-to-singular direction used below.
- `Matrix.exists_rank_normal_form` provides left-right reduction to a block rank normal form over a field.
- `LinearMap.det_eq_zero_iff_ker_ne_bot` gives determinant vanishing iff the kernel is nontrivial for an endomorphism of a free, finite module over a `CommRing`/`IsDomain`. Together with `Matrix.det_mulVecLin` and rank-nullity, this is a route to the full matrix equivalence `A.det = 0 ↔ A.rank < Fintype.card n`.

No single matrix declaration with exactly that full `det = 0 ↔ rank < card` statement was found in the reference index. This is a search result, not a proof that no differently named lemma exists.

### Adjugate, multilinear expansion, and tangent information

- `Matrix.adjugate`, `Matrix.mul_adjugate`, and `Matrix.adjugate_mul` provide the two adjugate identities.
- `Matrix.adjugate_apply` expresses an adjugate entry as the determinant of a row-replaced matrix.
- `Matrix.cramer` is a bundled linear map, and `Matrix.cramer_eq_adjugate_mulVec` identifies it with multiplication by the adjugate.
- `Matrix.detRowAlternating` bundles the determinant as an alternating map in the rows. `Matrix.det_updateRow_add`, `Matrix.det_updateRow_smul`, `Matrix.det_updateCol_add`, and `Matrix.det_updateCol_smul` provide exact algebraic expansion steps.
- `Matrix.derivative_det_one_add_X_smul` proves the polynomial identity that the derivative of `det (1 + X • M)` at zero is `trace M`. `Matrix.coeff_det_one_add_X_smul_one` gives the corresponding coefficient statement.
- `MvPolynomial.determinantalIdeal` and `Matrix.mvPolynomialX` are available for generic determinantal polynomial arguments.

No general matrix `HasFDerivAt_det`, `fderiv_det`, or ready-made Jacobi formula
`derivative det at A in direction B = trace (adjugate A * B)` was found in the installed source/index search. The existing polynomial derivative theorem is at the identity, not at an arbitrary singular `A`. For BD-63 over arbitrary or finite fields, an analytic tangent-space formalization would in any case be the wrong level of generality; a polynomial-coefficient or alternating-map formula is the appropriate library task.

## Compiled contributions in `BD63.lean`

All of the following compile with `lean BD63.lean`. Except where a declaration explicitly omits unused instances, the section hypotheses are `[Field F]`, `[Fintype n]`, and `[DecidableEq n]`.

1. `BD63.IsSingularSubspace` and `BD63.IsMaximalSingularSubspace` implement the definitions above.
2. `BD63.zeroColumn j` is the submodule of matrices with column `j` equal to zero. `BD63.isSingularSubspace_zeroColumn` proves that it is singular over every field, including characteristic two and finite fields. This proves singularity only; it does not claim to prove its maximality.
3. `BD63.det_eq_zero_of_rank_lt_card` proves
   `A.rank < Fintype.card n → A.det = 0` by contraposition of `Matrix.rank_of_det_ne_zero`.
4. `BD63.leftRightEquiv P Q`, for units `P Q` of the matrix ring, is the linear equivalence `A ↦ P * A * Q`. `BD63.det_leftRightEquiv` proves the determinant product formula, and `BD63.det_leftRightEquiv_eq_zero_iff` proves that it preserves and reflects determinant zero.
5. `BD63.isSingularSubspace_map_iff` and `BD63.isMaximalSingularSubspace_map` transport singularity and inclusion-maximal singularity along any matrix linear equivalence satisfying a two-way determinant-zero hypothesis. The maximality proof uses the comap of a proposed larger singular space, so it does not confuse maximality with dimension.
6. `BD63.isMaximalSingularSubspace_map_leftRight` specializes this transport to `W = P V Q`.
7. `BD63.isMaximalSingularSubspace_map_transpose` specializes it to transpose.

The file contains no `sorry` and no custom axioms. Its `#print axioms` commands report only `propext`, `Classical.choice`, and `Quot.sound` for the four principal theorems.

These are interface lemmas, not a classification: no completeness theorem, no `n = 2`, `3`, or `4` list, no compression-space maximality theorem, and no finite-field enumeration is claimed here.

## Recorded library tasks

In priority order:

1. Add a project-local module (a candidate name is `SingularSubspace.lean`) with the two definitions above and the transport lemmas in `BD63.lean`, after independent review.
2. Prove the full field-level bridge `A.det = 0 ↔ A.rank < Fintype.card n`, using `Matrix.det_mulVecLin`, `LinearMap.det_eq_zero_iff_ker_ne_bot`, and rank-nullity, or rank normal form.
3. Define compression spaces using submodules of the domain and codomain. Prove singularity for `a < b` and inclusion-maximality for `b = a + 1` over arbitrary fields. The zero-column space is a useful base case, but its maximality proof remains to be done.
4. Prove an algebraic Jacobi/cofactor formula for the degree-one coefficient of `det (A + X • B)` over a `CommRing`, using `detRowAlternating`, `cramer`, and `adjugate`. Do not restrict this to analytic tangent spaces if the goal includes finite fields or characteristic two.
5. Bundle left-right equivalence as a group action on matrix submodules and derive the two-way preservation statements from the inverse action. Add rank-normal-form invariants for inequivalence proofs.
6. Only after those interfaces exist, assess whether a finite-field enumeration certificate or any `n ≤ 4` classification theorem is worth formalizing. The present run intentionally did not spend its budget on a large Lean classification development.

## Reproduction and limitations

From this directory, run:

```bash
bash run-checks.sh
```

The script runs `lean Api.lean` for exact signature checks and `lean BD63.lean` for the proof build and axiom audit. It writes the combined output to `exact-output.txt` only after both Lean commands succeed. No floating-point or randomized computation is used.

Absence statements above are scoped to the stated local source and index searches. The offline index can miss declarations outside its import scope, and a name search cannot exclude a differently named theorem. TauCeti remains unchecked because it is absent from this project root.
