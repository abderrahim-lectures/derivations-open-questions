import BD63

/-!
# BD-63: partial `n = 2` classification in Lean

This file records a self-contained `n = 2` coordinate lemma: a maximal
singular subspace of `M_2(F)` containing the matrix unit `E₀₀` is one of the
two explicit coordinate spaces: bottom row zero (`C(1,2)`) or second column
zero.  Over every field.
-/

namespace BD63

variable {F : Type*} [Field F]

/-- The matrix unit with a single `1` in row `0`, column `0`. -/
def E00 : Matrix (Fin 2) (Fin 2) F := fun i j => if i = 0 ∧ j = 0 then 1 else 0

/-- The submodule of `2 x 2` matrices whose second column is zero. -/
def secondColumnZero : Submodule F (Matrix (Fin 2) (Fin 2) F) where
  carrier := {A | ∀ i : Fin 2, A i 1 = 0}
  add_mem' := by
    intro A B hA hB i
    simp [hA i, hB i]
  zero_mem' := by
    intro i
    simp
  smul_mem' := by
    intro c A hA i
    simp [hA i]

@[simp]
theorem mem_secondColumnZero {A : Matrix (Fin 2) (Fin 2) F} :
    A ∈ secondColumnZero ↔ ∀ i : Fin 2, A i 1 = 0 := Iff.rfl

theorem secondColumnZero_singular :
    IsSingularSubspace (F := F) 2 secondColumnZero := by
  intro A hA
  rw [Matrix.det_fin_two]
  have h0 : A 0 1 = 0 := hA 0
  have h1 : A 1 1 = 0 := hA 1
  simp [h0, h1]

lemma det_add_E00_of_det_eq_zero {B : Matrix (Fin 2) (Fin 2) F}
    (hB : B.det = 0) :
    (E00 + B).det = B 1 1 := by
  rw [Matrix.det_fin_two] at hB ⊢
  simp [E00]
  linear_combination hB

/-- If `V` is maximal singular in `M_2(F)` and contains `E00`, then `V` is
either the compression space with bottom row zero or the space with second
column zero. -/
theorem n_two_E00_classification
    (V : Submodule F (Matrix (Fin 2) (Fin 2) F))
    (hV : IsMaximalSingular 2 V) (hE : E00 ∈ V) :
    V = compressionSubspace F 2 1 2 ∨ V = secondColumnZero := by
  classical
  have hmax_le : ∀ W : Submodule F (Matrix (Fin 2) (Fin 2) F),
      V ≤ W → IsSingularSubspace 2 W → W ≤ V := by
    intro W hVW hWsing
    by_contra hWV
    have hlt : V < W := lt_of_le_of_ne hVW (fun h => hWV (le_of_eq h.symm))
    exact hV.2 W hlt hWsing
  have hB11 : ∀ B ∈ V, B 1 1 = 0 := by
    intro B hB
    have hdetB : B.det = 0 := hV.1 B hB
    have hdet : (E00 + B).det = 0 := hV.1 (E00 + B) (V.add_mem hE hB)
    rwa [det_add_E00_of_det_eq_zero hdetB] at hdet
  have hbc : ∀ B ∈ V, B 0 1 * B 1 0 = 0 := by
    intro B hB
    have hdet : B.det = 0 := hV.1 B hB
    rw [Matrix.det_fin_two, hB11 B hB] at hdet
    simpa using hdet
  by_cases hrow : ∀ B ∈ V, B 1 0 = 0
  · left
    have hVC : V ≤ compressionSubspace F 2 1 2 := by
      intro B hB
      rw [mem_compressionSubspace]
      intro i j hi hj
      fin_cases i <;> fin_cases j <;> simp_all
    have hCsing : IsSingularSubspace (F := F) 2 (compressionSubspace F 2 1 2) :=
      compressionSubspace_singular (F := F) (n := 2) (a := 1) (b := 2)
        (by norm_num) (by norm_num)
    exact le_antisymm hVC (hmax_le _ hVC hCsing)
  · right
    push Not at hrow
    obtain ⟨B1, hB1, hB1_10⟩ := hrow
    have hB1_01 : B1 0 1 = 0 := by
      rcases mul_eq_zero.mp (hbc B1 hB1) with h | h
      · exact h
      · exact absurd h hB1_10
    have hcol : ∀ B ∈ V, B 0 1 = 0 := by
      intro B hB
      by_contra hB01
      have hB_10 : B 1 0 = 0 := by
        rcases mul_eq_zero.mp (hbc B hB) with h | h
        · exact absurd h hB01
        · exact h
      have hsum_mem : B1 + B ∈ V := V.add_mem hB1 hB
      have hsum_bc : (B1 + B) 0 1 * (B1 + B) 1 0 = 0 := hbc (B1 + B) hsum_mem
      simp only [Matrix.add_apply, hB1_01, hB_10, zero_add, add_zero] at hsum_bc
      exact mul_ne_zero hB01 hB1_10 hsum_bc
    have hVS : V ≤ secondColumnZero := by
      intro B hB i
      fin_cases i
      · exact hcol B hB
      · exact hB11 B hB
    exact le_antisymm hVS (hmax_le secondColumnZero hVS secondColumnZero_singular)

end BD63

#print axioms BD63.n_two_E00_classification
