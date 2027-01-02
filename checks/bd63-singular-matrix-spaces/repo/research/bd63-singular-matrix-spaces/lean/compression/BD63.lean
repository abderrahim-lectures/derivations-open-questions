import Mathlib

set_option linter.style.haveILetI false

/-!
# BD-63: maximal singular matrix subspaces — Lean formalization

Definitions and machine-checked results:
* singular subspace and inclusion-maximal singular subspace of `M_n(F)`;
* the n = 1 classification over an arbitrary field;
* compression spaces `C(a,b)`: singularity for all `a < b <= n` and
  inclusion-maximality for `b = a + 1`, over every field.
-/

namespace BD63

open Matrix

variable {F : Type*} [Field F]

/-- A linear subspace of `n x n` matrices over `F` is singular if every element
has determinant zero. -/
def IsSingularSubspace (n : ℕ)
    (V : Submodule F (Matrix (Fin n) (Fin n) F)) : Prop :=
  ∀ A ∈ V, A.det = 0

/-- Inclusion-maximality among singular subspaces. -/
def IsMaximalSingular (n : ℕ)
    (V : Submodule F (Matrix (Fin n) (Fin n) F)) : Prop :=
  IsSingularSubspace n V ∧
    ∀ W : Submodule F (Matrix (Fin n) (Fin n) F), V < W → ¬ IsSingularSubspace n W

/-! ## The `n = 1` classification -/

theorem isMaximalSingular_one_bot :
    IsMaximalSingular (F := F) 1 (⊥ : Submodule F (Matrix (Fin 1) (Fin 1) F)) := by
  constructor
  · intro A hA
    have hzero : A = 0 := by
      have hmem : A ∈ (⊥ : Submodule F (Matrix (Fin 1) (Fin 1) F)) := hA
      simpa using hmem
    simp [hzero]
  · intro W hW hsing
    obtain ⟨A, hAW, hA0⟩ := exists_mem_notMem_of_lt hW
    have hAdet : A.det = 0 := hsing A hAW
    have hA : A = 0 := by
      ext i j
      fin_cases i
      fin_cases j
      simpa [Matrix.det_fin_one] using hAdet
    exact hA0 (by simpa using hA)

theorem n_one_classification
    (V : Submodule F (Matrix (Fin 1) (Fin 1) F)) :
    IsMaximalSingular 1 V ↔ V = ⊥ := by
  constructor
  · intro hV
    rw [Submodule.eq_bot_iff]
    intro A hA
    have hAdet : A.det = 0 := hV.1 A hA
    ext i j
    fin_cases i
    fin_cases j
    simpa [Matrix.det_fin_one] using hAdet
  · intro hV
    subst hV
    exact isMaximalSingular_one_bot

/-! ## Compression spaces -/

/-- `C(a,b)`: matrices whose bottom-left `(n-a) x b` block is zero, i.e.
`T(F^b) ⊆ F^a` in the standard basis. -/
def compressionSubspace (F : Type*) [Field F] (n a b : ℕ) :
    Submodule F (Matrix (Fin n) (Fin n) F) where
  carrier := {A | ∀ i j : Fin n, a ≤ i.1 → j.1 < b → A i j = 0}
  add_mem' := by
    intro A B hA hB i j hi hj
    simp [hA i j hi hj, hB i j hi hj]
  zero_mem' := by
    intro i j hi hj
    simp
  smul_mem' := by
    intro c A hA i j hi hj
    simp [hA i j hi hj]

@[simp]
theorem mem_compressionSubspace {n a b : ℕ}
    {A : Matrix (Fin n) (Fin n) F} :
    A ∈ compressionSubspace F n a b ↔
      ∀ i j : Fin n, a ≤ i.1 → j.1 < b → A i j = 0 := Iff.rfl

/-! ### Coordinate support subspaces -/

/-- Vectors whose coordinates with index `≥ k` vanish. -/
def supportLtSubspace (F : Type*) [Field F] (n k : ℕ) :
    Submodule F (Fin n → F) where
  carrier := {v | ∀ i : Fin n, k ≤ i.1 → v i = 0}
  add_mem' := by
    intro v w hv hw i hi
    simp [hv i hi, hw i hi]
  zero_mem' := by
    intro i hi
    simp
  smul_mem' := by
    intro c v hv i hi
    simp [hv i hi]

@[simp]
theorem mem_supportLtSubspace {n k : ℕ} {v : Fin n → F} :
    v ∈ supportLtSubspace F n k ↔ ∀ i : Fin n, k ≤ i.1 → v i = 0 := Iff.rfl

/-- `supportLtSubspace n k` is linearly isomorphic to `Fin k → F` when `k ≤ n`. -/
noncomputable def supportLtEquiv {n k : ℕ} (hk : k ≤ n) :
    supportLtSubspace (F := F) n k ≃ₗ[F] (Fin k → F) where
  toFun v i := (v : Fin n → F) ⟨i.1, lt_of_lt_of_le i.2 hk⟩
  invFun w := ⟨fun j => if h : j.1 < k then w ⟨j.1, h⟩ else 0, by
    intro j hj
    have h : ¬ j.1 < k := by omega
    simp [h]⟩
  left_inv := by
    intro v
    ext j
    by_cases hj : j.1 < k
    · simp [hj]
    · have hzero : (v : Fin n → F) j = 0 := v.2 j (by omega)
      simp [hj, hzero]
  right_inv := by
    intro w
    funext i
    simp [i.2]
  map_add' := by
    intro v w
    funext i
    rfl
  map_smul' := by
    intro c v
    funext i
    rfl

lemma finrank_supportLtSubspace {n k : ℕ} (hk : k ≤ n) :
    Module.finrank F (supportLtSubspace (F := F) n k) = k := by
  rw [LinearEquiv.finrank_eq (supportLtEquiv (F := F) (n := n) (k := k) hk)]
  simp [Module.finrank_fintype_fun_eq_card]

/-- Coordinate characterization of the maximal compression space `C(a,a+1)`:
`A ∈ C(a,a+1)` iff `A` maps the first `a+1` coordinate subspace into the
first `a` coordinate subspace. -/
lemma mem_compression_iff_mulVecLin {n a : ℕ}
    {A : Matrix (Fin n) (Fin n) F} :
    A ∈ compressionSubspace F n a (a + 1) ↔
      ∀ u : Fin n → F, (∀ j : Fin n, a + 1 ≤ j.1 → u j = 0) →
        A.mulVecLin u ∈ supportLtSubspace F n a := by
  constructor
  · intro hA u hu i hi
    rw [Matrix.mulVecLin_apply]
    have h0 : A *ᵥ u = fun i => ∑ j : Fin n, A i j * u j := rfl
    rw [h0]
    exact Finset.sum_eq_zero (fun j _ => by
      by_cases hj : j.1 < a + 1
      · rw [hA i j hi hj, zero_mul]
      · rw [hu j (by omega), mul_zero])
  · intro h i j hi hj
    have hu : ∀ k : Fin n, a + 1 ≤ k.1 → (Pi.single j (1 : F) : Fin n → F) k = 0 := by
      intro k hk
      have hne : k ≠ j := by
        intro hkj
        subst hkj
        omega
      simp [hne]
    have hmem := h (Pi.single j (1 : F)) hu i hi
    simpa [Matrix.mulVecLin_apply, Matrix.mulVec, dotProduct, Pi.single_apply, hj] using hmem

/-! ### Singularity of all compression spaces `C(a,b)` with `a < b` -/

/-- If `v : Fin n → F` has no nonzero coordinate in `a ≤ i`, then `v` lies
in the span of the first `a` standard basis vectors. -/
lemma mem_span_first_of_forall_eq_zero {n a : ℕ} (v : Fin n → F)
    (hv : ∀ i : Fin n, a ≤ i.1 → v i = 0) :
    v ∈ Submodule.span F (Set.range (fun i : {i : Fin n // i.1 < a} =>
      (Pi.single i.1 (1 : F) : Fin n → F))) := by
  classical
  have hsum : v = ∑ i : Fin n, v i • (Pi.single i (1 : F) : Fin n → F) := by
    funext j
    simp [Pi.single_apply]
  rw [hsum]
  refine Submodule.sum_mem _ ?_
  intro i _
  by_cases hi : i.1 < a
  · refine Submodule.smul_mem _ (v i) ?_
    exact Submodule.subset_span ⟨⟨i, hi⟩, rfl⟩
  · have hvi : v i = 0 := hv i (by omega)
    simp [hvi]

/-- Rank bound for a compression space: `rank A ≤ a + (n - b)`. -/
lemma rank_le_of_mem_compressionSubspace {n a b : ℕ} (hb : b ≤ n)
    {A : Matrix (Fin n) (Fin n) F} (hA : A ∈ compressionSubspace F n a b) :
    A.rank ≤ a + (n - b) := by
  classical
  -- The first `a` standard coordinates span `L`, of dimension at most `a`.
  let L : Submodule F (Fin n → F) :=
    Submodule.span F (Set.range (fun i : {i : Fin n // i.1 < a} =>
      (Pi.single i.1 (1 : F) : Fin n → F)))
  -- The columns with index `≥ b` generate `R`.
  let R : Submodule F (Fin n → F) :=
    Submodule.span F (Set.range (fun j : {j : Fin n // b ≤ j.1} => A.col j.1))
  have hL : Module.finrank F L ≤ a := by
    refine (finrank_span_le_card (R := F)
      (s := Set.range (fun i : {i : Fin n // i.1 < a} =>
        (Pi.single i.1 (1 : F) : Fin n → F)))).trans ?_
    rw [Set.toFinset_card]
    refine (Fintype.card_range_le _).trans ?_
    have h2 : Fintype.card {i : Fin n // i.1 < a} ≤ Fintype.card (Fin a) := by
      refine Fintype.card_le_of_injective
        (fun x : {i : Fin n // i.1 < a} => (⟨x.1.1, x.2⟩ : Fin a)) ?_
      intro x y h
      ext
      simpa using congrArg Fin.val h
    simpa using h2
  have hR : Module.finrank F R ≤ n - b := by
    refine (finrank_span_le_card (R := F)
      (s := Set.range (fun j : {j : Fin n // b ≤ j.1} => A.col j.1))).trans ?_
    rw [Set.toFinset_card]
    refine (Fintype.card_range_le _).trans ?_
    have h2 : Fintype.card {j : Fin n // b ≤ j.1} ≤ Fintype.card (Fin (n - b)) := by
      refine Fintype.card_le_of_injective
        (fun x : {j : Fin n // b ≤ j.1} => (⟨x.1.1 - b, by omega⟩ : Fin (n - b))) ?_
      intro x y h
      ext
      have hval := congrArg Fin.val h
      simp only at hval
      omega
    simpa using h2
  have hrange : LinearMap.range A.mulVecLin ≤ L ⊔ R := by
    rintro v ⟨u, rfl⟩
    rw [Matrix.mulVecLin_apply]
    -- express `A *ᵥ u` as a linear combination of columns
    have hcol : A *ᵥ u = ∑ j : Fin n, u j • A.col j := by
      funext i
      simp [Matrix.mulVec, dotProduct, Matrix.col, Finset.sum_apply, mul_comm]
    rw [hcol]
    refine Submodule.sum_mem _ ?_
    intro j _
    by_cases hjb : j.1 < b
    · have hmemL : A.col j ∈ L := by
        apply mem_span_first_of_forall_eq_zero
        intro i hai
        simpa [Matrix.col] using hA i j hai hjb
      exact Submodule.smul_mem _ (u j) (Submodule.mem_sup_left hmemL)
    · have hmemR : A.col j ∈ R := by
        apply Submodule.subset_span
        exact ⟨⟨j, by omega⟩, rfl⟩
      exact Submodule.smul_mem _ (u j) (Submodule.mem_sup_right hmemR)
  have hrank : A.rank = Module.finrank F (LinearMap.range A.mulVecLin) := by
    rw [← Matrix.finrank_range_mulVecLin]
  calc
    A.rank = Module.finrank F (LinearMap.range A.mulVecLin) := hrank
    _ ≤ Module.finrank F (L ⊔ R : Submodule F (Fin n → F)) :=
      Submodule.finrank_mono hrange
    _ ≤ Module.finrank F L + Module.finrank F R :=
      Submodule.finrank_add_le_finrank_add_finrank L R
    _ ≤ a + (n - b) := Nat.add_le_add hL hR

theorem compressionSubspace_singular {n a b : ℕ} (hab : a < b) (hb : b ≤ n) :
    IsSingularSubspace (F := F) n (compressionSubspace F n a b) := by
  intro A hA
  by_contra hdet
  have hrank : A.rank = Fintype.card (Fin n) := Matrix.rank_of_det_ne_zero hdet
  rw [Fintype.card_fin] at hrank
  have hle := rank_le_of_mem_compressionSubspace (F := F) (n := n) (a := a) (b := b)
    hb hA
  omega


/-! ### Maximality of `C(a,a+1)` -/

/-- Key perturbation lemma: if `A` is not in `C(a,a+1)` and `a < n`, there is
`B ∈ C(a,a+1)` with `A + B` invertible (nonzero determinant). -/
theorem exists_compression_add_det_ne_zero {n a : ℕ} (ha : a < n)
    {A : Matrix (Fin n) (Fin n) F}
    (hA : A ∉ compressionSubspace F n a (a + 1)) :
    ∃ B : Matrix (Fin n) (Fin n) F,
      B ∈ compressionSubspace F n a (a + 1) ∧ (A + B).det ≠ 0 := by
  classical
  let V := Fin n → F
  let L : Submodule F V := supportLtSubspace F n a
  let U : Submodule F V := supportLtSubspace F n (a + 1)
  have hLdim : Module.finrank F L = a :=
    finrank_supportLtSubspace (F := F) (n := n) (k := a) (by omega)
  have hUdim : Module.finrank F U = a + 1 :=
    finrank_supportLtSubspace (F := F) (n := n) (k := a + 1) (by omega)
  let A_U : U →ₗ[F] V := A.mulVecLin.comp U.subtype
  let f : U →ₗ[F] V ⧸ L := L.mkQ.comp A_U
  have hf_ne : f ≠ 0 := by
    intro hf
    apply hA
    rw [mem_compression_iff_mulVecLin]
    intro u hu
    have hzero : L.mkQ (A.mulVecLin u) = 0 := by
      have h := congrArg (fun (φ : U →ₗ[F] V ⧸ L) => φ ⟨u, hu⟩) hf
      simpa [f, A_U] using h
    show A.mulVecLin u ∈ L
    rw [← Submodule.ker_mkQ L, LinearMap.mem_ker]
    exact hzero
  let K : Submodule F U := LinearMap.ker f
  have hKdim : Module.finrank F K ≤ a := by
    have hrn := LinearMap.finrank_range_add_finrank_ker f
    rw [hUdim] at hrn
    change Module.finrank F (LinearMap.ker f) ≤ a
    have hrange_ne : LinearMap.range f ≠ ⊥ := by
      intro hbot
      apply hf_ne
      ext u
      have hu : f u ∈ LinearMap.range f := LinearMap.mem_range_self f u
      rw [hbot] at hu
      simpa using hu
    have hpos : 1 ≤ Module.finrank F (LinearMap.range f) :=
      (Submodule.one_le_finrank_iff).mpr hrange_ne
    omega
  have hKL : Module.finrank F K ≤ Module.finrank F L := by
    rw [hLdim]
    exact hKdim
  haveI : Module.Free F K := Module.Free.of_divisionRing F K
  haveI : Module.Free F L := Module.Free.of_divisionRing F L
  obtain ⟨g, hg_inj⟩ :=
    (finrank_le_iff_exists_linearMap (R := F) (M := K) (M' := L)).mp hKL
  have hmemK : ∀ k : K, A_U k.val ∈ L := by
    intro k
    have hfk : f k.val = 0 := LinearMap.mem_ker.mp k.2
    have hmk : L.mkQ (A_U k.val) = 0 := by
      change f k.val = 0
      exact hfk
    exact (Submodule.Quotient.mk_eq_zero L).mp hmk
  let A_K_L : K →ₗ[F] L := (A_U.comp K.subtype).codRestrict L hmemK
  let βK_L : K →ₗ[F] L := g - A_K_L
  obtain ⟨βU_L, hβU_L⟩ := LinearMap.exists_extend βK_L
  let βU : U →ₗ[F] V := L.subtype.comp βU_L
  let F_U : U →ₗ[F] V := (A.mulVecLin.comp U.subtype) + βU
  have hF_U_inj : Function.Injective F_U := by
    intro u v huv
    set w : U := u - v with hwdef
    have hwzero : F_U w = 0 := by
      rw [hwdef, map_sub, huv, sub_self]
    have hsum : A_U w + βU w = 0 := by
      simpa [F_U, A_U] using hwzero
    have hwK : w ∈ K := by
      change w ∈ LinearMap.ker f
      rw [LinearMap.mem_ker]
      show f w = 0
      have hβLmk : L.mkQ (βU w) = 0 := by
        rw [Submodule.mkQ_apply, Submodule.Quotient.mk_eq_zero]
        exact Submodule.coe_mem (βU_L w)
      have hmk : L.mkQ (A_U w) = 0 := by
        have := congrArg L.mkQ hsum
        simpa [map_add, hβLmk] using this
      simpa [f] using hmk
    have hext : βU_L w = βK_L ⟨w, hwK⟩ := by
      have h := congrArg (fun (φ : K →ₗ[F] L) => φ ⟨w, hwK⟩) hβU_L
      simpa [LinearMap.comp_apply] using h
    have hβw : βU w = L.subtype (g ⟨w, hwK⟩) - A_U w := by
      show L.subtype (βU_L w) = _
      rw [hext]
      change L.subtype (g ⟨w, hwK⟩ - A_K_L ⟨w, hwK⟩) = _
      rw [map_sub]
      congr 1
    rw [hβw] at hsum
    have hsub : L.subtype (g ⟨w, hwK⟩) = 0 := by
      simpa [sub_eq_add_neg, add_assoc, add_comm, add_left_comm] using hsum
    have hg0 : g ⟨w, hwK⟩ = 0 := by
      apply Subtype.ext
      simpa using hsub
    have hk0 : (⟨w, hwK⟩ : K) = 0 := hg_inj (by simpa using hg0)
    have hw0 : w = 0 := by
      simpa using congrArg (fun (x : K) => (x : U)) hk0
    exact sub_eq_zero.mp hw0
  let W : Submodule F V := LinearMap.range F_U
  have hWdim : Module.finrank F W = a + 1 := by
    change Module.finrank F (LinearMap.range F_U) = a + 1
    rw [LinearMap.finrank_range_of_inj hF_U_inj, hUdim]
  obtain ⟨W', hWW'⟩ := Submodule.exists_isCompl W
  obtain ⟨C0, hUC0⟩ := Submodule.exists_isCompl U
  have hVdim : Module.finrank F V = n := by
    simp [V, Module.finrank_fintype_fun_eq_card]
  have hWW'dim := Submodule.finrank_add_eq_of_isCompl hWW'
  have hUC0dim := Submodule.finrank_add_eq_of_isCompl hUC0
  have hW'dim : Module.finrank F W' = Module.finrank F C0 := by
    rw [hVdim] at hWW'dim hUC0dim
    omega
  let eC0W' : C0 ≃ₗ[F] W' := LinearEquiv.ofFinrankEq C0 W' hW'dim.symm
  let phi : C0 →ₗ[F] V := W'.subtype.comp eC0W'.toLinearMap
  let γ : C0 →ₗ[F] V := phi - A.mulVecLin.comp C0.subtype
  let eUC := Submodule.prodEquivOfIsCompl U C0 hUC0
  let Blin : V →ₗ[F] V := (βU.coprod γ).comp eUC.symm.toLinearMap
  let B : Matrix (Fin n) (Fin n) F := LinearMap.toMatrix' Blin
  have hBmulLin : B.mulVecLin = Blin := by
    simp [B, LinearMap.mulVecLin_toMatrix']
  have hBlin_U : ∀ uU : U, Blin (uU : V) = βU uU := by
    intro uU
    have h := Submodule.prodEquivOfIsCompl_symm_apply_left U C0 hUC0 uU
    simp only [Blin, LinearMap.comp_apply]
    change (βU.coprod γ) (eUC.symm (uU : V)) = βU uU
    rw [show eUC.symm (uU : V) = (uU, 0) from h]
    simp [LinearMap.coprod_apply]
  have hBlin_C0 : ∀ cC : C0, Blin (cC : V) = γ cC := by
    intro cC
    have h := Submodule.prodEquivOfIsCompl_symm_apply_right U C0 hUC0 cC
    simp only [Blin, LinearMap.comp_apply]
    change (βU.coprod γ) (eUC.symm (cC : V)) = γ cC
    rw [show eUC.symm (cC : V) = (0, cC) from h]
    simp [LinearMap.coprod_apply]
  have hBmem : B ∈ compressionSubspace F n a (a + 1) := by
    rw [mem_compression_iff_mulVecLin]
    intro u hu
    let uU : U := ⟨u, hu⟩
    have hBu : B.mulVecLin u = βU uU := by
      rw [hBmulLin]
      exact hBlin_U uU
    show B.mulVecLin u ∈ L
    rw [hBu]
    exact Submodule.coe_mem (βU_L uU)
  have hAB_u : ∀ uU : U,
      (A + B).mulVecLin (uU : V) = F_U uU := by
    intro uU
    rw [Matrix.mulVecLin_add]
    simp only [LinearMap.add_apply]
    rw [hBmulLin, hBlin_U uU]
    simp [F_U]
  have hAB_c : ∀ cC : C0,
      (A + B).mulVecLin (cC : V) = phi cC := by
    intro cC
    rw [Matrix.mulVecLin_add]
    simp only [LinearMap.add_apply]
    rw [hBmulLin, hBlin_C0 cC]
    simp [γ]
  have hABlin_inj : Function.Injective (A + B).mulVecLin := by
    intro x y hxy
    have hzero : (A + B).mulVecLin (x - y) = 0 := by
      rw [map_sub, hxy, sub_self]
    let pair := eUC.symm (x - y)
    let uU : U := pair.1
    let cC : C0 := pair.2
    have hdecomp : x - y = (uU : V) + (cC : V) := by
      have h := eUC.apply_symm_apply (x - y)
      have h2 : eUC (eUC.symm (x - y)) = (uU : V) + (cC : V) := by
        change Submodule.prodEquivOfIsCompl U C0 hUC0 (eUC.symm (x - y)) = _
        rw [Submodule.coe_prodEquivOfIsCompl']
      calc
        x - y = eUC (eUC.symm (x - y)) := h.symm
        _ = (uU : V) + (cC : V) := h2
    have heq : F_U uU + phi cC = 0 := by
      have hsum := hzero
      rw [hdecomp, map_add, hAB_u uU, hAB_c cC] at hsum
      exact hsum
    have hFmemW : F_U uU ∈ W := LinearMap.mem_range_self F_U uU
    have hφmemW' : phi cC ∈ W' := by
      simp [phi]
    have hFu_neg : F_U uU = - phi cC := by
      have := congrArg (fun v : V => v - phi cC) heq
      simpa using this
    have hFumemW' : F_U uU ∈ W' := by
      rw [hFu_neg]
      exact W'.neg_mem hφmemW'
    have hdisj := hWW'.disjoint
    rw [disjoint_iff_inf_le] at hdisj
    have hFu_mem_inter : F_U uU ∈ W ⊓ W' := ⟨hFmemW, hFumemW'⟩
    have hFubot : F_U uU ∈ (⊥ : Submodule F V) := hdisj hFu_mem_inter
    have hFu0 : F_U uU = 0 := by simpa using hFubot
    have hphi0 : phi cC = 0 := by
      rw [hFu0] at heq
      simpa using heq
    have hu0 : uU = 0 := hF_U_inj (by simpa using hFu0)
    have hcinj : Function.Injective phi := by
      intro c1 c2 hc
      have h1 : W'.subtype (eC0W' c1) = W'.subtype (eC0W' c2) := by
        simpa [phi] using hc
      have h2 : eC0W' c1 = eC0W' c2 := Subtype.ext h1
      exact eC0W'.injective h2
    have hc0 : cC = 0 := hcinj (by simpa using hphi0)
    have hxy : x - y = 0 := by
      rw [hdecomp, hu0, hc0]
      simp
    exact sub_eq_zero.mp hxy
  have hABvec_inj : Function.Injective (A + B).mulVec := by
    intro x y h
    apply hABlin_inj
    rw [Matrix.mulVecLin_apply, Matrix.mulVecLin_apply]
    exact h
  have hABunit : IsUnit (A + B) :=
    (Matrix.mulVec_injective_iff_isUnit).mp hABvec_inj
  have hABdetunit : IsUnit (A + B).det :=
    (Matrix.isUnit_iff_isUnit_det (A + B)).mp hABunit
  have hABdet : (A + B).det ≠ 0 := isUnit_iff_ne_zero.mp hABdetunit
  exact ⟨B, hBmem, hABdet⟩

/-- Every maximal compression space `C(a,a+1)` (`0 ≤ a < n`) is an
inclusion-maximal singular subspace, over every field. -/
theorem compressionSubspace_maximal {n a : ℕ} (ha : a < n) :
    IsMaximalSingular (F := F) n (compressionSubspace F n a (a + 1)) := by
  constructor
  · exact compressionSubspace_singular (F := F) (n := n) (a := a) (b := a + 1)
      (by omega) (by omega)
  · intro W hW hsing
    obtain ⟨A, hAW, hA⟩ := exists_mem_notMem_of_lt hW
    obtain ⟨B, hBmem, hABdet⟩ :=
      exists_compression_add_det_ne_zero (F := F) (n := n) (a := a) ha hA
    have hABW : A + B ∈ W := W.add_mem hAW (hW.le hBmem)
    exact hABdet (hsing (A + B) hABW)


/-! ### Explicit `n = 2` corollaries -/

/-- The compression space of `2 x 2` matrices with first column zero (a = 0). -/
theorem compressionSubspace_two_zero_one_maximal :
    IsMaximalSingular (F := F) 2 (compressionSubspace F 2 0 1) :=
  compressionSubspace_maximal (F := F) (n := 2) (a := 0) (by norm_num)

/-- The compression space of `2 x 2` matrices with bottom row zero (a = 1). -/
theorem compressionSubspace_two_one_two_maximal :
    IsMaximalSingular (F := F) 2 (compressionSubspace F 2 1 2) :=
  compressionSubspace_maximal (F := F) (n := 2) (a := 1) (by norm_num)

/-- The two standard `n = 2` maximal compression spaces are distinct. -/
theorem compressionSubspace_two_zero_one_ne_one_two :
    (compressionSubspace (F := F) 2 0 1) ≠ compressionSubspace (F := F) 2 1 2 := by
  intro h
  let E : Matrix (Fin 2) (Fin 2) F := fun i j => if i = 0 ∧ j = 0 then 1 else 0
  have hE_in : E ∈ compressionSubspace F 2 1 2 := by
    rw [mem_compressionSubspace]
    intro i j hi hj
    fin_cases i <;> fin_cases j <;> simp_all [E]
  have hE_not : E ∉ compressionSubspace F 2 0 1 := by
    intro hmem
    have h00 := (mem_compressionSubspace.mp hmem) 0 0 (by norm_num) (by norm_num)
    simp [E] at h00
  apply hE_not
  rw [h]
  exact hE_in

end BD63

#print axioms BD63.n_one_classification
#print axioms BD63.compressionSubspace_singular
#print axioms BD63.exists_compression_add_det_ne_zero
#print axioms BD63.compressionSubspace_maximal
#print axioms BD63.compressionSubspace_two_zero_one_maximal
#print axioms BD63.compressionSubspace_two_one_two_maximal

