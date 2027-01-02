import BD63N2

set_option linter.style.haveILetI false

/-!
# BD-63: full `n = 2` classification in Lean

Building on `BD63N2.lean` and the left-right transport lemmas (adapted from
member m12's d6 file, with attribution), we prove that every inclusion-maximal
singular subspace of `M_2(F)` over any field is either a common-kernel line
space or a common-image line space.
-/

namespace BD63

variable {F : Type*} [Field F] {n : ℕ}

/-! ## Left-right transport (adapted from `.ultramath/smycxdvql/m12/BD63.lean`) -/

def leftRightEquiv (P Q : (Matrix (Fin n) (Fin n) F)ˣ) :
    Matrix (Fin n) (Fin n) F ≃ₗ[F] Matrix (Fin n) (Fin n) F where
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

theorem det_leftRightEquiv (P Q : (Matrix (Fin n) (Fin n) F)ˣ)
    (A : Matrix (Fin n) (Fin n) F) :
    (leftRightEquiv P Q A).det = P.val.det * A.det * Q.val.det := by
  simp only [leftRightEquiv, LinearEquiv.coe_mk, LinearMap.coe_mk, AddHom.coe_mk,
    Matrix.det_mul]

theorem det_leftRightEquiv_eq_zero_iff (P Q : (Matrix (Fin n) (Fin n) F)ˣ)
    (A : Matrix (Fin n) (Fin n) F) :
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

theorem isMaximalSingular_map_leftRight (P Q : (Matrix (Fin n) (Fin n) F)ˣ)
    {V : Submodule F (Matrix (Fin n) (Fin n) F)}
    (hV : IsMaximalSingular n V) :
    IsMaximalSingular n (V.map (leftRightEquiv P Q).toLinearMap) := by
  classical
  have hdet := det_leftRightEquiv_eq_zero_iff P Q
  constructor
  · intro B hB
    rcases hB with ⟨A, hA, rfl⟩
    exact (hdet A).mpr (hV.1 A hA)
  · intro W hW hWsing
    let W' := W.comap (leftRightEquiv P Q).toLinearMap
    have hW'sing : IsSingularSubspace n W' := by
      intro A hA
      apply (hdet A).mp
      exact hWsing _ hA
    have hVW' : V ≤ W' := by
      intro A hA
      change leftRightEquiv P Q A ∈ W
      apply le_of_lt hW
      exact ⟨A, hA, rfl⟩
    have hW'V : W' ≤ V := by
      by_contra hnot
      have hlt : V < W' := lt_of_le_of_ne hVW' (fun h => hnot (le_of_eq h.symm))
      exact hV.2 W' hlt hW'sing
    obtain ⟨B, hBW, hBnot⟩ := exists_mem_notMem_of_lt hW
    have hpre : (leftRightEquiv P Q).symm B ∈ W' := by
      change leftRightEquiv P Q ((leftRightEquiv P Q).symm B) ∈ W
      simpa using hBW
    have hpreV : (leftRightEquiv P Q).symm B ∈ V := hW'V hpre
    exact hBnot ⟨(leftRightEquiv P Q).symm B, hpreV, by simp⟩

/-! ## Rank one for nonzero singular `2 x 2` matrices -/

lemma rank_eq_one_of_ne_zero_of_det_eq_zero {A : Matrix (Fin 2) (Fin 2) F}
    (hA0 : A ≠ 0) (hdet : A.det = 0) : A.rank = 1 := by
  classical
  have hle : A.rank ≤ 2 := by simpa using A.rank_le_height
  have hne0 : A.rank ≠ 0 := by
    intro h0
    have hrange_fin : Module.finrank F (LinearMap.range A.mulVecLin) = 0 := by
      rw [Matrix.finrank_range_mulVecLin, h0]
    have hbot : LinearMap.range A.mulVecLin = ⊥ :=
      Submodule.finrank_eq_zero.mp hrange_fin
    have hlin0 : A.mulVecLin = 0 := by
      apply LinearMap.ext
      intro x
      have : A.mulVecLin x ∈ LinearMap.range A.mulVecLin := ⟨x, rfl⟩
      rw [hbot] at this
      simpa using this
    apply hA0
    apply Matrix.mulVecLin_injective
    rw [hlin0]
    simp
  have hne2 : A.rank ≠ 2 := by
    intro h2
    have hrange_fin : Module.finrank F (LinearMap.range A.mulVecLin) = 2 := by
      rw [Matrix.finrank_range_mulVecLin, h2]
    have hVdim : Module.finrank F (Fin 2 → F) = 2 := by
      simp [Module.finrank_fintype_fun_eq_card]
    have htop : LinearMap.range A.mulVecLin = ⊤ :=
      Submodule.eq_top_of_finrank_eq (by rw [hrange_fin, hVdim])
    have hsurj_lin : Function.Surjective A.mulVecLin := LinearMap.range_eq_top.mp htop
    have hsurj : Function.Surjective A.mulVec := by
      intro y
      obtain ⟨x, hx⟩ := hsurj_lin y
      exact ⟨x, by simpa [Matrix.mulVecLin_apply] using hx⟩
    have hAunit : IsUnit A := (Matrix.mulVec_surjective_iff_isUnit).mp hsurj
    have hdetunit : IsUnit A.det := (Matrix.isUnit_iff_isUnit_det A).mp hAunit
    exact (isUnit_iff_ne_zero.mp hdetunit) hdet
  omega


/-! ## Normal form of a nonzero singular `2 x 2` matrix -/

/-- The matrix unit with a single `1` in row `1`, column `1`. -/
def E11 : Matrix (Fin 2) (Fin 2) F := fun i j => if i = 1 ∧ j = 1 then 1 else 0

lemma fromBlocks_rank_one_submatrix (r : ℕ) (hr : r = 1)
    (e : Fin 2 ≃ Fin r ⊕ Fin (Fintype.card (Fin 2) - r)) :
    (Matrix.fromBlocks (1 : Matrix (Fin r) (Fin r) F) 0 0 0).submatrix (⇑e) (⇑e) = E00 ∨
    (Matrix.fromBlocks (1 : Matrix (Fin r) (Fin r) F) 0 0 0).submatrix (⇑e) (⇑e) = E11 := by
  haveI : NeZero r := ⟨by omega⟩
  have hsub2 : Fintype.card (Fin 2) - r = 1 := by
    rw [Fintype.card_fin]; omega
  haveI : NeZero (Fintype.card (Fin 2) - r) := ⟨by omega⟩
  have hleft : ∀ a : Fin r, a = 0 := fun a => Fin.ext (by have := a.2; omega)
  have hright : ∀ b : Fin (Fintype.card (Fin 2) - r), b = 0 :=
    fun b => Fin.ext (by have := b.2; omega)
  have h0cases : e 0 = Sum.inl (0 : Fin r) ∨
      e 0 = Sum.inr (0 : Fin (Fintype.card (Fin 2) - r)) := by
    rcases h : e 0 with a | b
    · left; rw [hleft a]
    · right; rw [hright b]
  rcases h0cases with h0 | h0
  · left
    have h1 : e 1 = Sum.inr (0 : Fin (Fintype.card (Fin 2) - r)) := by
      rcases h : e 1 with a | b
      · exfalso
        have : e 1 = e 0 := by rw [h, h0, hleft a]
        have := e.injective this
        norm_num at this
      · congr 1; exact hright b
    ext i j
    fin_cases i <;> fin_cases j <;>
      simp [Matrix.submatrix_apply, Matrix.fromBlocks, h0, h1, E00]
  · right
    have h1 : e 1 = Sum.inl (0 : Fin r) := by
      rcases h : e 1 with a | b
      · congr 1; exact hleft a
      · exfalso
        have : e 1 = e 0 := by rw [h, h0, hright b]
        have := e.injective this
        norm_num at this
    ext i j
    fin_cases i <;> fin_cases j <;>
      simp [Matrix.submatrix_apply, Matrix.fromBlocks, h0, h1, E11]

lemma exists_units_mul_eq_E00_or_E11 {A : Matrix (Fin 2) (Fin 2) F}
    (hr : A.rank = 1) :
    ∃ P Q : (Matrix (Fin 2) (Fin 2) F)ˣ,
      P.val * A * Q.val = E00 ∨ P.val * A * Q.val = E11 := by
  classical
  obtain ⟨P, Q, e, hP, hQ, hPAQ⟩ := Matrix.exists_rank_normal_form A
  let Pu : (Matrix (Fin 2) (Fin 2) F)ˣ := hP.unit
  let Qu : (Matrix (Fin 2) (Fin 2) F)ˣ := hQ.unit
  have hPval : Pu.val = P := hP.unit_spec
  have hQval : Qu.val = Q := hQ.unit_spec
  refine ⟨Pu, Qu, ?_⟩
  rw [hPval, hQval, hPAQ]
  exact fromBlocks_rank_one_submatrix A.rank hr e

/-- The permutation matrix swapping the two coordinates. -/
def swapMat : Matrix (Fin 2) (Fin 2) F := fun i j => if i ≠ j then 1 else 0

lemma swapMat_det_ne_zero : swapMat (F := F).det ≠ 0 := by
  rw [Matrix.det_fin_two]
  simp [swapMat]

lemma swapMat_mul_E11_mul_swapMat : swapMat (F := F) * E11 (F := F) * swapMat = E00 := by
  ext i j
  fin_cases i <;> fin_cases j <;>
    simp [swapMat, E11, E00, Matrix.mul_apply, Fin.sum_univ_two]

lemma exists_units_mul_eq_E00 {A : Matrix (Fin 2) (Fin 2) F}
    (hA0 : A ≠ 0) (hdet : A.det = 0) :
    ∃ P Q : (Matrix (Fin 2) (Fin 2) F)ˣ, P.val * A * Q.val = E00 := by
  have hr : A.rank = 1 := rank_eq_one_of_ne_zero_of_det_eq_zero hA0 hdet
  obtain ⟨P, Q, hPQ⟩ := exists_units_mul_eq_E00_or_E11 hr
  rcases hPQ with hE00 | hE11
  · exact ⟨P, Q, hE00⟩
  · let Su : (Matrix (Fin 2) (Fin 2) F)ˣ := by
      have hunit : IsUnit (swapMat (F := F)) := by
        rw [Matrix.isUnit_iff_isUnit_det]
        exact isUnit_iff_ne_zero.mpr swapMat_det_ne_zero
      exact hunit.unit
    have hSval : Su.val = swapMat := by
      have hunit : IsUnit (swapMat (F := F)) := by
        rw [Matrix.isUnit_iff_isUnit_det]
        exact isUnit_iff_ne_zero.mpr swapMat_det_ne_zero
      exact hunit.unit_spec
    refine ⟨Su * P, Q * Su, ?_⟩
    simp only [Units.val_mul, hSval]
    have h1 : P.val * A * Q.val = E11 := hE11
    have h2 : swapMat * P.val * A * (Q.val * swapMat)
        = swapMat * (P.val * A * Q.val) * swapMat := by
      simp only [Matrix.mul_assoc]
    rw [h2, h1, swapMat_mul_E11_mul_swapMat]


/-! ## Kernel-line and image-line spaces -/

/-- Matrices annihilating a fixed vector `v`. -/
def kernelLineSpace (v : Fin 2 → F) : Submodule F (Matrix (Fin 2) (Fin 2) F) where
  carrier := {A | A.mulVec v = 0}
  add_mem' := by
    intro A B hA hB
    change (A + B).mulVec v = 0
    rw [Matrix.add_mulVec, hA, hB, add_zero]
  zero_mem' := by
    change (0 : Matrix (Fin 2) (Fin 2) F).mulVec v = 0
    simp
  smul_mem' := by
    intro c A hA
    change (c • A).mulVec v = 0
    rw [Matrix.smul_mulVec, hA, smul_zero]

@[simp]
theorem mem_kernelLineSpace {v : Fin 2 → F} {A : Matrix (Fin 2) (Fin 2) F} :
    A ∈ kernelLineSpace v ↔ A.mulVec v = 0 := Iff.rfl

/-- Matrices whose image is contained in the line spanned by `w`. -/
def imageLineSpace (w : Fin 2 → F) : Submodule F (Matrix (Fin 2) (Fin 2) F) where
  carrier := {A | ∀ x : Fin 2 → F, ∃ c : F, A.mulVec x = c • w}
  add_mem' := by
    intro A B hA hB x
    obtain ⟨c1, hc1⟩ := hA x
    obtain ⟨c2, hc2⟩ := hB x
    refine ⟨c1 + c2, ?_⟩
    rw [Matrix.add_mulVec, hc1, hc2, add_smul]
  zero_mem' := by
    intro x
    exact ⟨0, by simp⟩
  smul_mem' := by
    intro c A hA x
    obtain ⟨d, hd⟩ := hA x
    refine ⟨c * d, ?_⟩
    rw [Matrix.smul_mulVec, hd, smul_smul]

@[simp]
theorem mem_imageLineSpace {w : Fin 2 → F} {A : Matrix (Fin 2) (Fin 2) F} :
    A ∈ imageLineSpace w ↔ ∀ x : Fin 2 → F, ∃ c : F, A.mulVec x = c • w := Iff.rfl

/-- Standard coordinate image line `span e₀`. -/
def e0Vec : Fin 2 → F := Pi.single (0 : Fin 2) (1 : F)
/-- Standard coordinate kernel line `span e₁`. -/
def e1Vec : Fin 2 → F := Pi.single (1 : Fin 2) (1 : F)

lemma imageLineSpace_e0_eq_compression :
    imageLineSpace (F := F) e0Vec = compressionSubspace F 2 1 2 := by
  apply le_antisymm
  · intro A hA
    rw [mem_compressionSubspace]
    intro i j hi hj
    fin_cases i <;> fin_cases j
    · norm_num at hi
    · norm_num at hi
    · have h := hA (Pi.single (0 : Fin 2) (1 : F))
      obtain ⟨c, hc⟩ := h
      have h1 := congrFun hc (1 : Fin 2)
      simpa [Matrix.mulVec, dotProduct, e0Vec, Fin.sum_univ_two] using h1
    · have h := hA (Pi.single (1 : Fin 2) (1 : F))
      obtain ⟨c, hc⟩ := h
      have h1 := congrFun hc (1 : Fin 2)
      simpa [Matrix.mulVec, dotProduct, e0Vec, Fin.sum_univ_two] using h1
  · intro A hA x
    refine ⟨A 0 0 * x 0 + A 0 1 * x 1, ?_⟩
    funext i
    fin_cases i
    · simp [Matrix.mulVec, dotProduct, e0Vec, Fin.sum_univ_two]
    · have h0 : A 1 0 = 0 := (mem_compressionSubspace.mp hA) 1 0 (by norm_num) (by norm_num)
      have h1 : A 1 1 = 0 := (mem_compressionSubspace.mp hA) 1 1 (by norm_num) (by norm_num)
      simp [Matrix.mulVec, dotProduct, e0Vec, Fin.sum_univ_two, h0, h1]

lemma secondColumnZero_eq_kernelLineSpace_e1 :
    secondColumnZero (F := F) = kernelLineSpace e1Vec := by
  ext A
  simp only [mem_secondColumnZero, mem_kernelLineSpace]
  constructor
  · intro hA
    funext i
    have := hA i
    simpa [Matrix.mulVec, dotProduct, e1Vec, Pi.single_apply, Fin.sum_univ_two] using this
  · intro hA i
    have h := congrFun hA i
    simpa [Matrix.mulVec, dotProduct, e1Vec, Pi.single_apply, Fin.sum_univ_two] using h


lemma e0Vec_ne_zero : (e0Vec (F := F)) ≠ 0 := by
  intro h
  have := congrFun h (0 : Fin 2)
  simp [e0Vec] at this

lemma e1Vec_ne_zero : (e1Vec (F := F)) ≠ 0 := by
  intro h
  have := congrFun h (1 : Fin 2)
  simp [e1Vec] at this

lemma leftRightEquiv_mulVec_apply (P Q : (Matrix (Fin 2) (Fin 2) F)ˣ)
    (A : Matrix (Fin 2) (Fin 2) F) (x : Fin 2 → F) :
    (leftRightEquiv P Q A).mulVec x =
      P.val.mulVec (A.mulVec (Q.val.mulVec x)) := by
  simp only [leftRightEquiv, LinearEquiv.coe_mk, LinearMap.coe_mk, AddHom.coe_mk]
  rw [Matrix.mulVec_mulVec, Matrix.mulVec_mulVec]

lemma mulVec_injective_unit (P : (Matrix (Fin 2) (Fin 2) F)ˣ) :
    Function.Injective P.val.mulVec :=
  (Matrix.mulVec_injective_iff_isUnit).mpr P.isUnit

lemma mem_map_leftRightEquiv_iff (P Q : (Matrix (Fin 2) (Fin 2) F)ˣ)
    (V : Submodule F (Matrix (Fin 2) (Fin 2) F)) (A : Matrix (Fin 2) (Fin 2) F) :
    leftRightEquiv P Q A ∈ V.map (leftRightEquiv P Q).toLinearMap ↔ A ∈ V := by
  constructor
  · rintro ⟨B, hB, hBA⟩
    have hEq : B = A := (leftRightEquiv P Q).injective hBA
    simpa [hEq] using hB
  · intro hA
    exact ⟨A, hA, rfl⟩

/-- Full `n = 2` classification over an arbitrary field: every inclusion-maximal
singular subspace of `M_2(F)` is either a common-kernel line space (all
matrices annihilate a fixed nonzero vector) or a common-image line space (all
images lie in a fixed line). -/
theorem n_two_classification
    (V : Submodule F (Matrix (Fin 2) (Fin 2) F))
    (hV : IsMaximalSingular 2 V) :
    (∃ v : Fin 2 → F, v ≠ 0 ∧ V = kernelLineSpace v) ∨
    (∃ w : Fin 2 → F, w ≠ 0 ∧ V = imageLineSpace w) := by
  classical
  -- `V` is nonzero: `⊥` is not maximal singular since `C(1,2)` is singular and nonzero.
  have hVne : V ≠ ⊥ := by
    intro hbot
    have hWsing : IsSingularSubspace (F := F) 2 (compressionSubspace F 2 1 2) :=
      compressionSubspace_singular (F := F) (n := 2) (a := 1) (b := 2)
        (by norm_num) (by norm_num)
    have hWne : compressionSubspace F 2 1 2 ≠ ⊥ := by
      intro hWbot
      have hE : E00 (F := F) ∈ compressionSubspace F 2 1 2 := by
        rw [mem_compressionSubspace]
        intro i j hi hj
        fin_cases i <;> fin_cases j <;> simp_all [E00]
      rw [hWbot] at hE
      have : E00 (F := F) = 0 := by simpa using hE
      have h00 := congrFun (congrFun this 0) 0
      simp [E00] at h00
    have hlt : V < compressionSubspace F 2 1 2 := by
      rw [hbot]
      exact lt_of_le_of_ne bot_le (fun h => hWne h.symm)
    exact hV.2 (compressionSubspace F 2 1 2) hlt hWsing
  obtain ⟨A, hAV, hA0⟩ : ∃ A, A ∈ V ∧ A ≠ 0 := by
    by_contra h
    push Not at h
    apply hVne
    rw [Submodule.eq_bot_iff]
    intro A hA
    exact h A hA
  have hAdet : A.det = 0 := hV.1 A hAV
  obtain ⟨P, Q, hPAQ⟩ := exists_units_mul_eq_E00 hA0 hAdet
  let V' := V.map (leftRightEquiv P Q).toLinearMap
  have hV'max : IsMaximalSingular 2 V' :=
    isMaximalSingular_map_leftRight P Q hV
  have hE00_mem : E00 (F := F) ∈ V' := by
    refine ⟨A, hAV, ?_⟩
    show leftRightEquiv P Q A = E00
    simp only [leftRightEquiv, LinearEquiv.coe_mk, LinearMap.coe_mk, AddHom.coe_mk]
    exact hPAQ
  have hV'cases := n_two_E00_classification V' hV'max hE00_mem
  rcases hV'cases with hV'C | hV'S
  · -- image-line case: `V' = C(1,2) = imageLineSpace e0`
    right
    have hV'img : V' = imageLineSpace (F := F) e0Vec := by
      rw [hV'C, ← imageLineSpace_e0_eq_compression]
    let w : Fin 2 → F := (P⁻¹).val.mulVec (e0Vec (F := F))
    have hPw : P.val.mulVec w = e0Vec (F := F) := by
      simp only [w]
      rw [Matrix.mulVec_mulVec, P.mul_inv]
      simp
    have hw0 : w ≠ 0 := by
      intro hw
      have : e0Vec (F := F) = 0 := by
        rw [← hPw, hw]
        simp
      exact e0Vec_ne_zero this
    refine ⟨w, hw0, ?_⟩
    ext A
    rw [mem_imageLineSpace]
    have hmap := mem_map_leftRightEquiv_iff P Q V A
    have hAQ : A ∈ V ↔ leftRightEquiv P Q A ∈ imageLineSpace (F := F) e0Vec := by
      rw [← hV'img]
      exact hmap.symm
    rw [hAQ]
    constructor
    · intro h B
      obtain ⟨x, hx⟩ : ∃ x : Fin 2 → F, Q.val.mulVec x = B := by
        -- surjectivity of Q.mulVec
        exact (Matrix.mulVec_surjective_iff_isUnit).mpr Q.isUnit B
      obtain ⟨c, hc⟩ := h x
      rw [leftRightEquiv_mulVec_apply, hx] at hc
      refine ⟨c, ?_⟩
      apply mulVec_injective_unit P
      rw [hc, Matrix.mulVec_smul, hPw]
    · intro h x
      obtain ⟨d, hd⟩ := h (Q.val.mulVec x)
      refine ⟨d, ?_⟩
      rw [leftRightEquiv_mulVec_apply, hd, Matrix.mulVec_smul, hPw]
  · -- kernel-line case: `V' = secondColumnZero = kernelLineSpace e1`
    left
    have hV'ker : V' = kernelLineSpace (F := F) e1Vec := by
      rw [hV'S, secondColumnZero_eq_kernelLineSpace_e1]
    let v : Fin 2 → F := Q.val.mulVec (e1Vec (F := F))
    have hv0 : v ≠ 0 := by
      intro hv
      have hq : Q.val.mulVec (e1Vec (F := F)) = 0 := hv
      have : e1Vec (F := F) = 0 := by
        apply mulVec_injective_unit Q
        simpa using hq
      exact e1Vec_ne_zero this
    refine ⟨v, hv0, ?_⟩
    ext A
    rw [mem_kernelLineSpace]
    have hmap := mem_map_leftRightEquiv_iff P Q V A
    have hAQ : A ∈ V ↔ leftRightEquiv P Q A ∈ kernelLineSpace (F := F) e1Vec := by
      rw [← hV'ker]
      exact hmap.symm
    rw [hAQ, mem_kernelLineSpace, leftRightEquiv_mulVec_apply]
    constructor
    · intro h
      apply mulVec_injective_unit P
      simpa [v] using h
    · intro h
      rw [h]
      simp

end BD63

#print axioms BD63.n_two_classification


