import Mathlib

/-!
# Basic formal interface for BD-63

This file intentionally formalizes only the library-level interface: singular and
inclusion-maximal singular submodules, a zero-column example, the rank/determinant
bridge, and invariance under left-right equivalence and transpose.  It does not
formalize any classification theorem.
-/

universe u v

namespace BD63

variable {F : Type u} [Field F]
variable {n : Type v} [Fintype n] [DecidableEq n]

/-- A linear subspace all of whose matrices have determinant zero. -/
def IsSingularSubspace (V : Submodule F (Matrix n n F)) : Prop :=
  ∀ A ∈ V, A.det = 0

/-- Inclusion-maximality among singular submodules, not maximality of dimension. -/
def IsMaximalSingularSubspace (V : Submodule F (Matrix n n F)) : Prop :=
  IsSingularSubspace V ∧
    ∀ W : Submodule F (Matrix n n F), IsSingularSubspace W → V ≤ W → W ≤ V

/-- The matrices whose `j`-th column is zero. -/
def zeroColumn (j : n) : Submodule F (Matrix n n F) where
  carrier := {A | ∀ i, A i j = 0}
  zero_mem' := by
    change ∀ i, (0 : Matrix n n F) i j = 0
    simp
  add_mem' := by
    rintro A B hA hB i
    change ∀ k, A k j = 0 at hA
    change ∀ k, B k j = 0 at hB
    change A i j + B i j = 0
    rw [hA i, hB i, add_zero]
  smul_mem' := by
    rintro c A hA i
    change ∀ k, A k j = 0 at hA
    change c * A i j = 0
    rw [hA i, mul_zero]

omit [Fintype n] [DecidableEq n] in
@[simp] theorem mem_zeroColumn_iff {A : Matrix n n F} {j : n} :
    A ∈ zeroColumn (F := F) j ↔ ∀ i, A i j = 0 :=
  Iff.rfl

theorem isSingularSubspace_zeroColumn (j : n) :
    IsSingularSubspace (zeroColumn (F := F) j) := by
  intro A hA
  exact Matrix.det_eq_zero_of_column_eq_zero j (mem_zeroColumn_iff.mp hA)

/-- The contrapositive of `Matrix.rank_of_det_ne_zero`. -/
theorem det_eq_zero_of_rank_lt_card {A : Matrix n n F}
    (hA : A.rank < Fintype.card n) : A.det = 0 := by
  by_contra hdet
  exact (Nat.ne_of_lt hA) (Matrix.rank_of_det_ne_zero hdet)

/-- Left-right multiplication as a linear map on the matrix space. -/
def leftRightLinearMap (P Q : Matrix n n F) :
    Matrix n n F →ₗ[F] Matrix n n F where
  toFun A := P * A * Q
  map_add' A B := by
    simp [Matrix.mul_add, Matrix.add_mul]
  map_smul' c A := by
    simp

/-- Left-right multiplication by invertible matrices as a linear equivalence. -/
def leftRightEquiv (P Q : (Matrix n n F)ˣ) :
    Matrix n n F ≃ₗ[F] Matrix n n F where
  toFun A := P.val * A * Q.val
  invFun B := (P⁻¹).val * B * (Q⁻¹).val
  left_inv A := by
    dsimp
    simp [Matrix.mul_assoc]
  right_inv B := by
    dsimp
    simp [Matrix.mul_assoc]
  map_add' A B := by
    simp [Matrix.mul_add, Matrix.add_mul]
  map_smul' c A := by
    simp

@[simp] theorem leftRightEquiv_apply (P Q : (Matrix n n F)ˣ) (A : Matrix n n F) :
    leftRightEquiv P Q A = P.val * A * Q.val :=
  rfl

theorem det_leftRightEquiv (P Q : (Matrix n n F)ˣ) (A : Matrix n n F) :
    (leftRightEquiv P Q A).det = P.val.det * A.det * Q.val.det := by
  simp only [leftRightEquiv_apply, Matrix.det_mul]

theorem det_leftRightEquiv_eq_zero_iff (P Q : (Matrix n n F)ˣ)
    (A : Matrix n n F) :
    (leftRightEquiv P Q A).det = 0 ↔ A.det = 0 := by
  rw [det_leftRightEquiv]
  have hP : P.val.det ≠ 0 := (Matrix.isUnits_det_units P).ne_zero
  have hQ : Q.val.det ≠ 0 := (Matrix.isUnits_det_units Q).ne_zero
  constructor
  · intro h
    rcases mul_eq_zero.mp h with h | h
    · exact (mul_eq_zero.mp h).resolve_left hP
    · exact absurd h hQ
  · intro h
    simp [h]

/-- Transport of singularity along a determinant-preserving linear equivalence. -/
theorem isSingularSubspace_map_iff
    (e : Matrix n n F ≃ₗ[F] Matrix n n F)
    (he : ∀ A, (e A).det = 0 ↔ A.det = 0)
    (V : Submodule F (Matrix n n F)) :
    IsSingularSubspace (V.map e.toLinearMap) ↔ IsSingularSubspace V := by
  constructor
  · intro h A hA
    apply (he A).mp
    apply h
    exact ⟨A, hA, rfl⟩
  · intro h B hB
    rcases hB with ⟨A, hA, rfl⟩
    exact (he A).mpr (h A hA)

/-- Transport of inclusion-maximal singularity along a linear equivalence.
The determinant hypothesis is used in both directions, via the comap. -/
theorem isMaximalSingularSubspace_map
    (e : Matrix n n F ≃ₗ[F] Matrix n n F)
    (he : ∀ A, (e A).det = 0 ↔ A.det = 0)
    {V : Submodule F (Matrix n n F)}
    (hV : IsMaximalSingularSubspace V) :
    IsMaximalSingularSubspace (V.map e.toLinearMap) := by
  refine ⟨(isSingularSubspace_map_iff e he V).mpr hV.1, ?_⟩
  intro W hW hVW
  let W' := W.comap e.toLinearMap
  have hW' : IsSingularSubspace W' := by
    intro A hA
    apply (he A).mp
    exact hW (e A) hA
  have hVW' : V ≤ W' := by
    intro A hA
    change e A ∈ W
    apply hVW
    exact ⟨A, hA, rfl⟩
  have hW'V : W' ≤ V := hV.2 W' hW' hVW'
  intro B hB
  have hs : e.symm B ∈ V := by
    apply hW'V
    change e (e.symm B) ∈ W
    simpa using hB
  exact ⟨e.symm B, hs, by simp⟩

theorem isSingularSubspace_map_leftRight_iff (P Q : (Matrix n n F)ˣ)
    (V : Submodule F (Matrix n n F)) :
    IsSingularSubspace (V.map (leftRightEquiv P Q).toLinearMap) ↔
      IsSingularSubspace V :=
  isSingularSubspace_map_iff (leftRightEquiv P Q)
    (det_leftRightEquiv_eq_zero_iff P Q) V

theorem isMaximalSingularSubspace_map_leftRight (P Q : (Matrix n n F)ˣ)
    {V : Submodule F (Matrix n n F)}
    (hV : IsMaximalSingularSubspace V) :
    IsMaximalSingularSubspace (V.map (leftRightEquiv P Q).toLinearMap) :=
  isMaximalSingularSubspace_map (leftRightEquiv P Q)
    (det_leftRightEquiv_eq_zero_iff P Q) hV

/-- Transpose also preserves inclusion-maximal singularity. -/
theorem isMaximalSingularSubspace_map_transpose
    {V : Submodule F (Matrix n n F)}
    (hV : IsMaximalSingularSubspace V) :
    IsMaximalSingularSubspace
      (V.map (Matrix.transposeLinearEquiv n n F F).toLinearMap) := by
  apply isMaximalSingularSubspace_map (Matrix.transposeLinearEquiv n n F F) ?_ hV
  intro A
  change A.transpose.det = 0 ↔ A.det = 0
  rw [Matrix.det_transpose]

end BD63

#print axioms BD63.isSingularSubspace_zeroColumn
#print axioms BD63.det_eq_zero_of_rank_lt_card
#print axioms BD63.isMaximalSingularSubspace_map_leftRight
#print axioms BD63.isMaximalSingularSubspace_map_transpose
