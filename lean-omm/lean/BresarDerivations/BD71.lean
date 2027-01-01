import Mathlib
import BresarDerivations.Basic
import LieDerivations
import DerInnder

/-!
# BD-71: Herstein's Problem 3 refuted in characteristic 2

This file formalizes the BD-71 result: over `F₂ = ZMod 2`, on the simple ring
`A = M₂(F₂) = Matrix (Fin 2) (Fin 2) (ZMod 2)`, the map `D` with
`D(E₂₁) = E₁₂` and `D(E₁₁) = D(E₁₂) = D(E₂₂) = 0` is a Lie derivation of `A`
which is not of the form `d + τ` with `d` a derivation and `τ` a linear map
into the centre `Z(A)` vanishing on `[A,A]`.

Main declarations (namespace `BresarDerivations.BD71`):
* `D`, `D_E11`, `D_E12`, `D_E21`, `D_E22`;
* `thm_lie : IsLieDerivation D.toAddMonoidHom`;
* `thm_nonstandard : ¬ IsStandardForm D`;
* `thm_derivations_inner`, `thm_derivations_dim : finrank = 3`;
* `thm_central_maps_dim : finrank = 1` (`tau0 X = tr(X) • 1`);
* `thm_lie_dim : finrank lieDerivationSpace = 7`;
* `thm_standard_dim : finrank (derivationSpace ⊔ centralMapsSpace) = 4`;
* `D_not_mem_standard`, `simple_A`;
* `cor_answer` (Herstein's Problem 3 fails in characteristic 2 on `M₂(F₂)`).

The foundation definitions `IsDerivation`, `IsLieDerivation` and `commutator`
are reused from `BresarDerivations.Basic`; `isDerivation_iff_LieDerivations`,
`isLieDerivation_iff_LieDerivations`, `isDerivation_iff_Der` and `hh1Trivial`
connect to the shared files `lean/LieDerivations.lean` and
`lean/DerInnder.lean`.  No `sorry`, `admit`, new axiom or `native_decide`.
-/

set_option linter.unusedSimpArgs false
set_option linter.unusedTactic false
set_option linter.unreachableTactic false
set_option linter.unnecessarySeqFocus false

open scoped BigOperators

namespace BresarDerivations.BD71


theorem zmod2_neg (x : ZMod 2) : -x = x := by revert x; decide
theorem zmod2_two : (2 : ZMod 2) = 0 := by decide

abbrev F2 := ZMod 2

abbrev A := Matrix (Fin 2) (Fin 2) F2

def E (i j : Fin 2) : A := Matrix.single i j 1

abbrev E11 : A := E 0 0
abbrev E12 : A := E 0 1
abbrev E21 : A := E 1 0
abbrev E22 : A := E 1 1

@[simp] theorem E_apply (i j r c : Fin 2) :
    E i j r c = if i = r ∧ j = c then 1 else 0 := by
  simp [E, Matrix.single_apply]

@[simp] theorem matMul_apply (X Y : A) (i j : Fin 2) :
    (X * Y) i j = X i 0 * Y 0 j + X i 1 * Y 1 j := by
  simp [Matrix.mul_apply, Fin.sum_univ_two]

def Dfun (X : A) : A := fun i j => if i = 0 ∧ j = 1 then X 1 0 else 0

def Dadd : A →+ A where
  toFun := Dfun
  map_zero' := by
    funext i j
    fin_cases i <;> fin_cases j <;> simp [Dfun]
  map_add' := by
    intro X Y
    funext i j
    fin_cases i <;> fin_cases j <;> simp [Dfun, Matrix.add_apply]

def D : A →ₗ[F2] A := Dadd.toZModLinearMap 2

@[simp] theorem D_apply (X : A) : D X = Dfun X := rfl

theorem D_E21 : D E21 = E12 := by
  funext i j
  fin_cases i <;> fin_cases j <;> simp [D_apply, Dfun, E_apply]

theorem D_E11 : D E11 = 0 := by
  funext i j
  fin_cases i <;> fin_cases j <;> simp [D_apply, Dfun, E_apply]

theorem D_E12 : D E12 = 0 := by
  funext i j
  fin_cases i <;> fin_cases j <;> simp [D_apply, Dfun, E_apply]

theorem D_E22 : D E22 = 0 := by
  funext i j
  fin_cases i <;> fin_cases j <;> simp [D_apply, Dfun, E_apply]

set_option maxHeartbeats 2000000 in
theorem thm_lie : IsLieDerivation D.toAddMonoidHom := by
  intro X Y
  funext i j
  fin_cases i <;> fin_cases j <;>
    simp [commutator, D_apply, Dfun, Matrix.sub_apply, Matrix.add_apply, matMul_apply] <;>
    decide +revert

/-! ## Centre of A and the nonstandardness of D -/

theorem neg_zmod2 (x : F2) : -x = x := zmod2_neg x

theorem mem_center_iff_scalar (M : A) :
    M ∈ Set.center A ↔ ∃ lam : F2, M = Matrix.scalar (Fin 2) lam := by
  rw [Matrix.center_eq_scalar_image]
  constructor
  · rintro ⟨lam, -, h⟩
    exact ⟨lam, h.symm⟩
  · rintro ⟨lam, rfl⟩
    exact ⟨lam, by simp, rfl⟩

@[simp] theorem scalar_apply_entry (lam : F2) (i j : Fin 2) :
    Matrix.scalar (Fin 2) lam i j = if i = j then lam else 0 := by
  simp [Matrix.scalar, Matrix.diagonal]

@[simp] theorem neg_scalar (lam : F2) :
    - Matrix.scalar (Fin 2) lam = Matrix.scalar (Fin 2) lam := by
  ext i j
  fin_cases i <;> fin_cases j <;> simp [zmod2_neg]

theorem neg_eq_self_of_mem_center {Z : A} (h : Z ∈ Set.center A) : -Z = Z := by
  obtain ⟨lam, rfl⟩ := (mem_center_iff_scalar Z).mp h
  exact neg_scalar lam

theorem E11_mul_E12 : E11 * E12 = E12 := by
  ext i j; fin_cases i <;> fin_cases j <;> simp [matMul_apply]
theorem E12_mul_E21 : E12 * E21 = E11 := by
  ext i j; fin_cases i <;> fin_cases j <;> simp [matMul_apply]
theorem E21_mul_E12 : E21 * E12 = E22 := by
  ext i j; fin_cases i <;> fin_cases j <;> simp [matMul_apply]
theorem E21_sq : E21 * E21 = 0 := by
  ext i j; fin_cases i <;> fin_cases j <;> simp [matMul_apply]
theorem E12_sq : E12 * E12 = 0 := by
  ext i j; fin_cases i <;> fin_cases j <;> simp [matMul_apply]
theorem E21_mul_E21_zero' : E21 * E21 = 0 := E21_sq

/-- Standard form: `d + τ` with `d` a derivation of `A` and `τ` a linear map
into the centre of `A` vanishing on all commutators (hence on `[A,A]`). -/
def IsStandardForm (δ : A →ₗ[F2] A) : Prop :=
  ∃ (d τ : A →ₗ[F2] A),
    IsDerivation d.toAddMonoidHom ∧
      (∀ X : A, τ X ∈ Set.center A) ∧
      (∀ X Y : A, τ (commutator X Y) = 0) ∧
      δ = d + τ

theorem thm_nonstandard : ¬ IsStandardForm D := by
  rintro ⟨d, τ, hd, hτc, -, hδ⟩
  have hval : ∀ X : A, D X = d X + τ X := by
    intro X; rw [hδ]; rfl
  have hderiv : ∀ X, D X = 0 → d X = τ X := by
    intro X hX
    have h : d X + τ X = 0 := by rw [← hval X, hX]
    have hneg : d X = - τ X := eq_neg_of_add_eq_zero_left h
    rw [hneg, neg_eq_self_of_mem_center (hτc X)]
  -- d E11 = τ E11, d E12 = τ E12, d E22 = τ E22
  have hd11 : d E11 = τ E11 := hderiv E11 D_E11
  have hd12 : d E12 = τ E12 := hderiv E12 D_E12
  have hd22 : d E22 = τ E22 := hderiv E22 D_E22
  -- write the central values as scalars
  obtain ⟨α, hα⟩ := (mem_center_iff_scalar (τ E11)).mp (hτc E11)
  obtain ⟨β, hβ⟩ := (mem_center_iff_scalar (τ E12)).mp (hτc E12)
  obtain ⟨γ, hγ⟩ := (mem_center_iff_scalar (τ E21)).mp (hτc E21)
  obtain ⟨δ, hδs⟩ := (mem_center_iff_scalar (τ E22)).mp (hτc E22)
  -- d E21 = E12 + τ E21
  have hd21 : d E21 = E12 + Matrix.scalar (Fin 2) γ := by
    have h : D E21 = d E21 + τ E21 := hval E21
    rw [D_E21, hγ] at h
    -- E12 = d E21 + scalar γ
    -- over F2 and scalar γ = - scalar γ
    have h2 : d E21 = E12 - Matrix.scalar (Fin 2) γ := eq_sub_of_add_eq h.symm
    rw [h2, sub_eq_add_neg, neg_scalar]
  -- the relation E11 * E12 = E12 forces α = 0 and β = 0
  have hR1 : d (E11 * E12) = d E11 * E12 + E11 * d E12 := hd E11 E12
  rw [E11_mul_E12, hd11, hd12, hα, hβ] at hR1
  have hR1_01 := congrFun (congrFun hR1 0) 1
  have hR1_11 := congrFun (congrFun hR1 1) 1
  simp [matMul_apply] at hR1_01 hR1_11
  have hα0 : α = 0 := hR1_01.symm
  have hβ0 : β = 0 := hR1_11
  have hd11' : d E11 = 0 := by rw [hd11, hα, hα0]; simp
  have hd12' : d E12 = 0 := by rw [hd12, hβ, hβ0]; simp
  -- the relation E12 * E21 = E11 forces γ = 0
  have hR2 : d (E12 * E21) = d E12 * E21 + E12 * d E21 := hd E12 E21
  rw [E12_mul_E21, hd11', hd12', hd21] at hR2
  have hR2_01 := congrFun (congrFun hR2 0) 1
  simp [matMul_apply] at hR2_01
  have hγ0 : γ = 0 := hR2_01.symm
  rw [hγ0] at hd21
  simp at hd21
  -- the relation E21 * E21 = 0 gives 0 = E11 + E22
  have hR3 : d (E21 * E21) = d E21 * E21 + E21 * d E21 := hd E21 E21
  rw [E21_sq, map_zero, hd21] at hR3
  have hR3_00 := congrFun (congrFun hR3 0) 0
  simp [matMul_apply] at hR3_00


theorem zmod2_add_self (x : F2) : x + x = 0 := by decide +revert

theorem mat_add_self (M : A) : M + M = 0 := by
  ext i j
  simp [Matrix.add_apply, zmod2_add_self]

theorem mat_neg_self (M : A) : -M = M := by
  ext i j
  simp [zmod2_neg]

theorem E11_add_E22 : E11 + E22 = (1 : A) := by
  ext i j; fin_cases i <;> fin_cases j <;> simp [E_apply]

theorem matrix_eq_sum_smul_units (X : A) :
    X = X 0 0 • E11 + X 0 1 • E12 + X 1 0 • E21 + X 1 1 • E22 := by
  ext i j
  fin_cases i <;> fin_cases j <;>
    simp [E_apply, Matrix.add_apply, Matrix.smul_apply, mul_comm]



def ad (a : A) : A →ₗ[F2] A := (innerDerivation a).toZModLinearMap 2

@[simp] theorem ad_apply (a X : A) : ad a X = a * X - X * a := rfl

theorem ad_isDerivation (a : A) : IsDerivation (ad a).toAddMonoidHom := by
  change IsDerivation (innerDerivation a)
  exact innerDerivation_isDerivation a

theorem isDerivation_sub {f g : A →+ A} (hf : IsDerivation f) (hg : IsDerivation g) :
    IsDerivation (f - g) := by
  intro X Y
  simp only [AddMonoidHom.sub_apply, hf X Y, hg X Y]
  noncomm_ring

theorem zmod2_smul_cases (r : F2) : r = 0 ∨ r = 1 := by
  revert r; decide

theorem addMonoidHom_zmod2_smul (f : A →+ A) (r : F2) (X : A) :
    f (r • X) = r • f X := by
  rcases zmod2_smul_cases r with rfl | rfl <;> simp

theorem E11_mul_E11 : E11 * E11 = E11 := by
  ext i j; fin_cases i <;> fin_cases j <;> simp [matMul_apply]
theorem E11_mul_E21 : E11 * E21 = 0 := by
  ext i j; fin_cases i <;> fin_cases j <;> simp [matMul_apply]
theorem E21_mul_E11 : E21 * E11 = E21 := by
  ext i j; fin_cases i <;> fin_cases j <;> simp [matMul_apply]
theorem E22_mul_E21 : E22 * E21 = E21 := by
  ext i j; fin_cases i <;> fin_cases j <;> simp [matMul_apply]
theorem E21_mul_E22 : E21 * E22 = 0 := by
  ext i j; fin_cases i <;> fin_cases j <;> simp [matMul_apply]
theorem E12_mul_E11 : E12 * E11 = 0 := by
  ext i j; fin_cases i <;> fin_cases j <;> simp [matMul_apply]
theorem E22_mul_E12 : E22 * E12 = 0 := by
  ext i j; fin_cases i <;> fin_cases j <;> simp [matMul_apply]
theorem E12_mul_E22 : E12 * E22 = E12 := by
  ext i j; fin_cases i <;> fin_cases j <;> simp [matMul_apply]
theorem E22_mul_E22 : E22 * E22 = E22 := by
  ext i j; fin_cases i <;> fin_cases j <;> simp [matMul_apply]
theorem E11_mul_E22 : E11 * E22 = 0 := by
  ext i j; fin_cases i <;> fin_cases j <;> simp [matMul_apply]
theorem E22_mul_E11 : E22 * E11 = 0 := by
  ext i j; fin_cases i <;> fin_cases j <;> simp [matMul_apply]

theorem derivation_eq_ad_formula (d : A →+ A) (hd : IsDerivation d) :
    ∀ X : A,
      d X = ((d E12 0 1) • E11 + (d E11 0 1) • E12 + (d E11 1 0) • E21) * X -
        X * ((d E12 0 1) • E11 + (d E11 0 1) • E12 + (d E11 1 0) • E21) := by
  let α : F2 := d E12 0 1
  let β : F2 := d E11 0 1
  let γ : F2 := d E11 1 0
  change ∀ X : A, d X = (α • E11 + β • E12 + γ • E21) * X - X * (α • E11 + β • E12 + γ • E21)
  have hE11 : d E11 = β • E12 + γ • E21 := by
    have h := hd E11 E11
    rw [E11_mul_E11] at h
    have h00 := congrFun (congrFun h 0) 0
    have h11 := congrFun (congrFun h 1) 1
    simp [matMul_apply, zmod2_add_self] at h00 h11
    ext i j
    fin_cases i <;> fin_cases j <;>
      simp [β, γ, E_apply, Matrix.add_apply, Matrix.smul_apply, h00, h11]
  have hE12 : d E12 = α • E12 + Matrix.scalar (Fin 2) γ := by
    have h := hd E11 E12
    rw [E11_mul_E12, hE11] at h
    have h10 := congrFun (congrFun h 1) 0
    have h11 := congrFun (congrFun h 1) 1
    simp [β, γ, matMul_apply, E_apply, Matrix.add_apply, Matrix.smul_apply] at h10 h11
    have hsq := hd E12 E12
    rw [E12_sq, map_zero] at hsq
    have hs01 := congrFun (congrFun hsq 0) 1
    simp [matMul_apply, E_apply, Matrix.add_apply, Matrix.smul_apply, h10, h11] at hs01
    have h00 : d E12 0 0 = γ := by
      have hz : d E12 0 0 + γ = 0 := hs01.symm
      rw [eq_neg_of_add_eq_zero_left hz, zmod2_neg]
    ext i j
    fin_cases i <;> fin_cases j <;>
      simp [α, γ, E_apply, Matrix.add_apply, Matrix.smul_apply, scalar_apply_entry, h00, h10, h11]
  let a : A := α • E11 + β • E12 + γ • E21
  let e : A →+ A := d - (ad a).toAddMonoidHom
  have he : IsDerivation e := isDerivation_sub hd (ad_isDerivation a)
  have had11 : ad a E11 = β • E12 + γ • E21 := by
    ext i j
    fin_cases i <;> fin_cases j <;>
      simp [a, ad_apply, E_apply, matMul_apply, Matrix.add_apply, Matrix.sub_apply, Matrix.smul_apply] <;>
      decide +revert
  have had12 : ad a E12 = α • E12 + Matrix.scalar (Fin 2) γ := by
    ext i j
    fin_cases i <;> fin_cases j <;>
      simp [a, ad_apply, E_apply, matMul_apply, Matrix.add_apply, Matrix.sub_apply, Matrix.smul_apply,
        scalar_apply_entry] <;>
      decide +revert
  have he11 : e E11 = 0 := by
    change d E11 - ad a E11 = 0
    rw [hE11, had11]
    simp only [sub_self]
  have he12 : e E12 = 0 := by
    change d E12 - ad a E12 = 0
    rw [hE12, had12]
    simp only [Matrix.scalar_apply, sub_self]
  have hI : e 1 = 0 := by
    have h := he 1 1
    simp only [one_mul, mul_one] at h
    have h2 := congrArg (fun y => y - e 1) h
    simpa using h2.symm
  have he22 : e E22 = 0 := by
    have h := congrArg e E11_add_E22
    rw [map_add, he11, hI] at h
    simpa using h
  have he21 : e E21 = 0 := by
    have h := he E12 E21
    rw [E12_mul_E21, he11, he12] at h
    simp only [map_zero, zero_mul, zero_add] at h
    have hz00 := congrFun (congrFun h 0) 0
    have hz01 := congrFun (congrFun h 0) 1
    simp [matMul_apply, E_apply] at hz00 hz01
    have hz00' : e E21 1 0 = 0 := hz00.symm
    have hz01' : e E21 1 1 = 0 := hz01.symm
    have hform : e E21 = (e E21 0 0) • E11 + (e E21 0 1) • E12 := by
      ext i j
      fin_cases i <;> fin_cases j <;>
        simp [E_apply, Matrix.add_apply, Matrix.smul_apply, hz00', hz01']
    have h22 := he E21 E12
    rw [E21_mul_E12, he22, hform, he12, mul_zero, add_zero] at h22
    have hp01 := congrFun (congrFun h22 0) 1
    simp [matMul_apply, E_apply, Matrix.add_apply, Matrix.smul_apply] at hp01
    have hp : e E21 0 0 = 0 := by
      -- hp01 : 0 = e E21 0 0
      exact hp01.symm
    have hsq := he E21 E21
    rw [E21_sq, map_zero, hform, hp] at hsq
    have hq00 := congrFun (congrFun hsq 0) 0
    simp [matMul_apply, E_apply, Matrix.add_apply, Matrix.smul_apply] at hq00
    have hq : e E21 0 1 = 0 := by
      -- hq00 : 0 = q or q = 0
      exact hq00.symm
    rw [hform, hp, hq]
    simp only [zero_smul, add_zero]
  have he_zero : ∀ X : A, e X = 0 := by
    intro X
    rw [matrix_eq_sum_smul_units X]
    simp only [map_add, addMonoidHom_zmod2_smul, he11, he12, he21, he22, smul_zero, add_zero]
  intro X
  have h0 : e X = 0 := he_zero X
  have hsub : d X - ad a X = 0 := h0
  have hdX : d X = ad a X := sub_eq_zero.mp hsub
  rw [hdX, ad_apply]

theorem derivation_eq_ad (d : A →+ A) (hd : IsDerivation d) :
    ∃ a : A, ∀ X : A, d X = a * X - X * a :=
  ⟨_, derivation_eq_ad_formula d hd⟩


/-! ## The space of derivations of `A` -/

def derivationSpace : Submodule F2 (A →ₗ[F2] A) where
  carrier := {d | IsDerivation d.toAddMonoidHom}
  zero_mem' := by
    intro X Y
    simp only [LinearMap.toAddMonoidHom_coe, LinearMap.zero_apply, zero_mul, mul_zero, add_zero]
  add_mem' := by
    intro d1 d2 h1 h2 X Y
    have h1' : d1 (X * Y) = d1 X * Y + X * d1 Y := h1 X Y
    have h2' : d2 (X * Y) = d2 X * Y + X * d2 Y := h2 X Y
    change (d1 + d2) (X * Y) = (d1 + d2) X * Y + X * (d1 + d2) Y
    simp only [LinearMap.add_apply, h1', h2']
    noncomm_ring
  smul_mem' := by
    intro r d hd
    rcases zmod2_smul_cases r with rfl | rfl
    · change IsDerivation ((0 : F2) • d).toAddMonoidHom
      intro X Y
      simp only [zero_smul, LinearMap.toAddMonoidHom_coe, LinearMap.zero_apply, zero_mul, mul_zero, add_zero]
    · simpa using hd

theorem mem_derivationSpace {d : A →ₗ[F2] A} :
    d ∈ derivationSpace ↔ IsDerivation d.toAddMonoidHom := Iff.rfl

theorem ad_mem_derivationSpace (a : A) : ad a ∈ derivationSpace := ad_isDerivation a

theorem derivation_eq_combo (d : A →ₗ[F2] A) (hd : IsDerivation d.toAddMonoidHom) :
    d = (d E12 0 1) • ad E11 + (d E11 0 1) • ad E12 + (d E11 1 0) • ad E21 := by
  apply LinearMap.ext
  intro X
  have h := derivation_eq_ad_formula d.toAddMonoidHom hd X
  change d X = ((d E12 0 1) • E11 + (d E11 0 1) • E12 + (d E11 1 0) • E21) * X -
    X * ((d E12 0 1) • E11 + (d E11 0 1) • E12 + (d E11 1 0) • E21) at h
  rw [h]
  simp only [LinearMap.add_apply, LinearMap.smul_apply, ad_apply]
  simp only [add_mul, mul_add, Algebra.smul_mul_assoc, Algebra.mul_smul_comm]
  module

theorem derivationSpace_eq_span :
    derivationSpace = Submodule.span F2 (Set.range ![ad E11, ad E12, ad E21]) := by
  apply le_antisymm
  · intro d hd
    rw [derivation_eq_combo d hd]
    rw [Submodule.mem_span_range_iff_exists_fun]
    refine ⟨![d E12 0 1, d E11 0 1, d E11 1 0], ?_⟩
    simp [Fin.sum_univ_three]
  · rw [Submodule.span_le]
    rintro d ⟨i, rfl⟩
    fin_cases i <;> simp [ad_mem_derivationSpace]

theorem linearIndependent_ad :
    LinearIndependent F2 ![ad E11, ad E12, ad E21] := by
  rw [Fintype.linearIndependent_iff]
  intro g hg
  have h0 : g 0 = 0 := by
    have h := congrFun (congrFun (congrArg (fun f : A →ₗ[F2] A => f E12) hg) 0) 1
    simpa [Fin.sum_univ_three, ad_apply, E_apply, matMul_apply, Matrix.sub_apply,
      Matrix.add_apply, Matrix.smul_apply] using h
  have h1 : g 1 = 0 := by
    have h := congrFun (congrFun (congrArg (fun f : A →ₗ[F2] A => f E11) hg) 0) 1
    simpa [Fin.sum_univ_three, ad_apply, E_apply, matMul_apply, Matrix.sub_apply,
      Matrix.add_apply, Matrix.smul_apply] using h
  have h2 : g 2 = 0 := by
    have h := congrFun (congrFun (congrArg (fun f : A →ₗ[F2] A => f E11) hg) 1) 0
    simpa [Fin.sum_univ_three, ad_apply, E_apply, matMul_apply, Matrix.sub_apply,
      Matrix.add_apply, Matrix.smul_apply] using h
  intro i
  fin_cases i
  · exact h0
  · exact h1
  · exact h2

theorem thm_derivations_dim : Module.finrank F2 derivationSpace = 3 := by
  rw [derivationSpace_eq_span]
  rw [finrank_span_eq_card linearIndependent_ad]
  simp only [Nat.succ_eq_add_one, zero_add, Nat.reduceAdd, Fintype.card_fin]



/-! ## Central maps vanishing on commutators -/

def tau0Fun (X : A) : A := fun i j => if i = j then X 0 0 + X 1 1 else 0

def tau0Add : A →+ A where
  toFun := tau0Fun
  map_zero' := by
    funext i j
    fin_cases i <;> fin_cases j <;> simp [tau0Fun]
  map_add' := by
    intro X Y
    funext i j
    fin_cases i <;> fin_cases j <;> simp [tau0Fun, Matrix.add_apply] <;> abel

def tau0 : A →ₗ[F2] A := tau0Add.toZModLinearMap 2

@[simp] theorem tau0_apply (X : A) : tau0 X = tau0Fun X := rfl

theorem tau0_eq_scalar (X : A) :
    tau0 X = Matrix.scalar (Fin 2) (X 0 0 + X 1 1) := by
  ext i j
  fin_cases i <;> fin_cases j <;> simp [tau0_apply, tau0Fun, scalar_apply_entry]

theorem commutator_trace_zero (X Y : A) :
    (commutator X Y) 0 0 + (commutator X Y) 1 1 = 0 := by
  simp [commutator, Matrix.sub_apply, matMul_apply]
  decide +revert

theorem tau0_commutator_zero (X Y : A) : tau0 (commutator X Y) = 0 := by
  rw [tau0_eq_scalar (commutator X Y), commutator_trace_zero X Y]
  ext i j
  fin_cases i <;> fin_cases j <;> simp [scalar_apply_entry]

def IsCentralCommutatorMap (τ : A →ₗ[F2] A) : Prop :=
  (∀ X : A, τ X ∈ Set.center A) ∧ (∀ X Y : A, τ (commutator X Y) = 0)

def centralMapsSpace : Submodule F2 (A →ₗ[F2] A) where
  carrier := {τ | IsCentralCommutatorMap τ}
  zero_mem' := by
    constructor
    · intro X
      exact (mem_center_iff_scalar ((0 : A →ₗ[F2] A) X)).mpr ⟨0, by ext i j; fin_cases i <;> fin_cases j <;> simp [scalar_apply_entry]⟩
    · intro X Y
      simp only [LinearMap.zero_apply]
  add_mem' := by
    intro τ1 τ2 h1 h2
    constructor
    · intro X
      change τ1 X + τ2 X ∈ Set.center A
      exact Set.add_mem_center (h1.1 X) (h2.1 X)
    · intro X Y
      change τ1 (commutator X Y) + τ2 (commutator X Y) = 0
      rw [h1.2 X Y, h2.2 X Y, add_zero]
  smul_mem' := by
    intro r τ hτ
    rcases zmod2_smul_cases r with rfl | rfl
    · constructor
      · intro X
        change ((0 : F2) • τ) X ∈ Set.center A
        rw [zero_smul]
        exact (mem_center_iff_scalar (0 : A)).mpr ⟨0, by ext i j; fin_cases i <;> fin_cases j <;> simp [scalar_apply_entry]⟩
      · intro X Y
        change ((0 : F2) • τ) (commutator X Y) = 0
        simp only [zero_smul, LinearMap.zero_apply]
    · simpa using hτ

theorem tau0_mem_centralMapsSpace : tau0 ∈ centralMapsSpace := by
  constructor
  · intro X
    exact (mem_center_iff_scalar (tau0 X)).mpr ⟨X 0 0 + X 1 1, tau0_eq_scalar X⟩
  · intro X Y
    exact tau0_commutator_zero X Y

theorem commutator_decomp (C : A) (hC : C 0 0 + C 1 1 = 0) :
    C = (C 0 0) • commutator E12 E21 + (C 0 1) • commutator E11 E12 +
      (C 1 0) • commutator E11 E21 := by
  have h11 : C 1 1 = C 0 0 := by
    rw [eq_neg_of_add_eq_zero_right hC, zmod2_neg]
  have hc1 : commutator E12 E21 = (1 : A) := by
    ext i j; fin_cases i <;> fin_cases j <;>
      simp [commutator, matMul_apply, E_apply, Matrix.sub_apply]
  have hc2 : commutator E11 E12 = E12 := by
    ext i j; fin_cases i <;> fin_cases j <;>
      simp [commutator, matMul_apply, E_apply, Matrix.sub_apply]
  have hc3 : commutator E11 E21 = E21 := by
    ext i j; fin_cases i <;> fin_cases j <;>
      simp [commutator, matMul_apply, E_apply, Matrix.sub_apply]
  rw [hc1, hc2, hc3]
  ext i j
  fin_cases i <;> fin_cases j <;>
    simp [h11, E_apply, matMul_apply, Matrix.add_apply, Matrix.smul_apply]

theorem central_map_eq_smul_tau0 (τ : A →ₗ[F2] A) (hτ : τ ∈ centralMapsSpace) :
    ∃ lam : F2, τ = lam • tau0 := by
  obtain ⟨hτc, hτk⟩ := hτ
  obtain ⟨lam, hlam⟩ := (mem_center_iff_scalar (τ E11)).mp (hτc E11)
  refine ⟨lam, ?_⟩
  apply LinearMap.ext
  intro X
  simp only [LinearMap.smul_apply]
  let t : F2 := X 0 0 + X 1 1
  let C : A := X - t • E11
  have hCtr : C 0 0 + C 1 1 = 0 := by
    simp [C, t, E_apply, Matrix.sub_apply, Matrix.smul_apply]
    decide +revert
  have hτC : τ C = 0 := by
    rw [commutator_decomp C hCtr, map_add, map_add, map_smul, map_smul, map_smul,
      hτk E12 E21, hτk E11 E12, hτk E11 E21]
    simp only [Fin.isValue, smul_zero, add_zero]
  have hX : X = C + t • E11 := by
    simp [C]
  have ht : τ (t • E11) = t • τ E11 :=
    addMonoidHom_zmod2_smul τ.toAddMonoidHom t E11
  have htau0X : tau0 X = Matrix.scalar (Fin 2) t := tau0_eq_scalar X
  calc
    τ X = τ (C + t • E11) := by rw [← hX]
    _ = τ C + τ (t • E11) := by rw [map_add]
    _ = t • τ E11 := by rw [hτC, ht, zero_add]
    _ = t • Matrix.scalar (Fin 2) lam := by rw [hlam]
    _ = lam • tau0 X := by
      rw [htau0X]
      ext i j
      fin_cases i <;> fin_cases j <;>
        simp [scalar_apply_entry, mul_comm]

theorem centralMapsSpace_eq_span :
    centralMapsSpace = Submodule.span F2 (Set.range ![tau0]) := by
  apply le_antisymm
  · intro τ hτ
    obtain ⟨lam, rfl⟩ := central_map_eq_smul_tau0 τ hτ
    rw [Submodule.mem_span_range_iff_exists_fun]
    refine ⟨fun _ : Fin 1 => lam, ?_⟩
    simp only [Nat.succ_eq_add_one, Nat.reduceAdd, Finset.univ_unique, Fin.default_eq_zero, Fin.isValue, Matrix.cons_val_fin_one, Finset.sum_const, Finset.card_singleton, one_smul]
  · rw [Submodule.span_le]
    rintro τ ⟨i, rfl⟩
    fin_cases i
    simp [tau0_mem_centralMapsSpace]

theorem linearIndependent_tau0 : LinearIndependent F2 ![tau0] := by
  rw [Fintype.linearIndependent_iff]
  intro g hg
  have h0 : g 0 = 0 := by
    have h := congrFun (congrFun (congrArg (fun f : A →ₗ[F2] A => f E11) hg) 0) 0
    simpa [Fin.sum_univ_one, tau0_apply, tau0Fun, E_apply] using h
  intro i
  fin_cases i
  exact h0

theorem thm_central_maps_dim : Module.finrank F2 centralMapsSpace = 1 := by
  rw [centralMapsSpace_eq_span, finrank_span_eq_card linearIndependent_tau0]
  simp only [Nat.succ_eq_add_one, zero_add, Fintype.card_unique]

def mkLin (f : A → A) (hf : ∀ X Y : A, f (X + Y) = f X + f Y) : A →ₗ[F2] A :=
  (AddMonoidHom.mk' f hf).toZModLinearMap 2

def v0Fun (X : A) : A := fun i j =>
  if i = 0 ∧ j = 0 then X 0 0 else if i = 0 ∧ j = 1 then X 0 1
  else if i = 1 ∧ j = 1 then X 0 0 else 0

def v1Fun (X : A) : A := fun i j => if i = 1 ∧ j = 0 then X 0 1 else 0

def v3Fun (X : A) : A := fun i j =>
  if i = 0 ∧ j = 0 then X 0 0 else if i = 1 ∧ j = 0 then X 1 0
  else if i = 1 ∧ j = 1 then X 0 0 else 0

def v4Fun (X : A) : A := fun i j =>
  if i = 0 ∧ j = 0 then X 1 0 else if i = 0 ∧ j = 1 then X 1 1 + X 0 0
  else if i = 1 ∧ j = 1 then X 1 0 else 0

def v5Fun (X : A) : A := fun i j =>
  if i = 0 ∧ j = 0 then X 0 1 else if i = 1 ∧ j = 0 then X 0 0 + X 1 1
  else if i = 1 ∧ j = 1 then X 0 1 else 0

def v0 : A →ₗ[F2] A := mkLin v0Fun (by
  intro X Y; ext i j; fin_cases i <;> fin_cases j <;> simp [v0Fun, Matrix.add_apply] <;> abel)
def v1 : A →ₗ[F2] A := mkLin v1Fun (by
  intro X Y; ext i j; fin_cases i <;> fin_cases j <;> simp [v1Fun, Matrix.add_apply])
def v2 : A →ₗ[F2] A := D
def v3 : A →ₗ[F2] A := mkLin v3Fun (by
  intro X Y; ext i j; fin_cases i <;> fin_cases j <;> simp [v3Fun, Matrix.add_apply] <;> abel)
def v4 : A →ₗ[F2] A := mkLin v4Fun (by
  intro X Y; ext i j; fin_cases i <;> fin_cases j <;> simp [v4Fun, Matrix.add_apply] <;> abel)
def v5 : A →ₗ[F2] A := mkLin v5Fun (by
  intro X Y; ext i j; fin_cases i <;> fin_cases j <;> simp [v5Fun, Matrix.add_apply] <;> abel)
def v6 : A →ₗ[F2] A := tau0

@[simp] theorem v0_apply (X : A) : v0 X = v0Fun X := rfl
@[simp] theorem v1_apply (X : A) : v1 X = v1Fun X := rfl
@[simp] theorem v3_apply (X : A) : v3 X = v3Fun X := rfl
@[simp] theorem v4_apply (X : A) : v4 X = v4Fun X := rfl
@[simp] theorem v5_apply (X : A) : v5 X = v5Fun X := rfl
@[simp] theorem v6_apply (X : A) : v6 X = tau0Fun X := rfl

theorem v0_lie : IsLieDerivation v0.toAddMonoidHom := by
  intro X Y
  funext i j
  fin_cases i <;> fin_cases j <;>
    simp [v0_apply, v0Fun, commutator, Matrix.sub_apply, Matrix.add_apply, matMul_apply] <;>
    decide +revert

theorem v1_lie : IsLieDerivation v1.toAddMonoidHom := by
  intro X Y
  funext i j
  fin_cases i <;> fin_cases j <;>
    simp [v1_apply, v1Fun, commutator, Matrix.sub_apply, Matrix.add_apply, matMul_apply] <;>
    decide +revert

theorem v2_lie : IsLieDerivation v2.toAddMonoidHom := thm_lie

theorem v3_lie : IsLieDerivation v3.toAddMonoidHom := by
  intro X Y
  funext i j
  fin_cases i <;> fin_cases j <;>
    simp [v3_apply, v3Fun, commutator, Matrix.sub_apply, Matrix.add_apply, matMul_apply] <;>
    decide +revert

theorem v4_lie : IsLieDerivation v4.toAddMonoidHom := by
  intro X Y
  funext i j
  fin_cases i <;> fin_cases j <;>
    simp [v4_apply, v4Fun, commutator, Matrix.sub_apply, Matrix.add_apply, matMul_apply] <;>
    decide +revert

theorem v5_lie : IsLieDerivation v5.toAddMonoidHom := by
  intro X Y
  funext i j
  fin_cases i <;> fin_cases j <;>
    simp [v5_apply, v5Fun, commutator, Matrix.sub_apply, Matrix.add_apply, matMul_apply] <;>
    decide +revert

theorem v6_lie : IsLieDerivation v6.toAddMonoidHom := by
  intro X Y
  funext i j
  fin_cases i <;> fin_cases j <;>
    simp [v6_apply, tau0Fun, commutator, Matrix.sub_apply, Matrix.add_apply, matMul_apply] <;>
    decide +revert

/-! ## Lie derivations: spanning by seven explicit maps -/

def L7 (c0 c1 c2 c3 c4 c5 c6 : F2) : A →ₗ[F2] A :=
  c0 • v0 + c1 • v1 + c2 • v2 + c3 • v3 + c4 • v4 + c5 • v5 + c6 • v6

theorem isLieDerivation_sub {f g : A →+ A} (hf : IsLieDerivation f) (hg : IsLieDerivation g) :
    IsLieDerivation (f - g) := by
  intro X Y
  have hf' := hf X Y
  have hg' := hg X Y
  simp only [AddMonoidHom.sub_apply, hf', hg']
  simp only [commutator]
  noncomm_ring

theorem isLieDerivation_add (f g : A →ₗ[F2] A)
    (hf : IsLieDerivation f.toAddMonoidHom) (hg : IsLieDerivation g.toAddMonoidHom) :
    IsLieDerivation (f + g).toAddMonoidHom := by
  intro X Y
  have hf' : f (commutator X Y) = commutator (f X) Y + commutator X (f Y) := hf X Y
  have hg' : g (commutator X Y) = commutator (g X) Y + commutator X (g Y) := hg X Y
  change f (commutator X Y) + g (commutator X Y) =
    commutator (f X + g X) Y + commutator X (f Y + g Y)
  rw [hf', hg']
  simp only [commutator]
  noncomm_ring

theorem isLieDerivation_smul (r : F2) (f : A →ₗ[F2] A)
    (hf : IsLieDerivation f.toAddMonoidHom) :
    IsLieDerivation (r • f).toAddMonoidHom := by
  rcases zmod2_smul_cases r with rfl | rfl
  · intro X Y
    change ((0 : F2) • f) (commutator X Y) = commutator (((0 : F2) • f) X) Y + commutator X (((0 : F2) • f) Y)
    simp [commutator]
  · simpa using hf

theorem L7_isLie (c0 c1 c2 c3 c4 c5 c6 : F2) :
    IsLieDerivation (L7 c0 c1 c2 c3 c4 c5 c6).toAddMonoidHom := by
  have h0 := isLieDerivation_smul c0 v0 v0_lie
  have h1 := isLieDerivation_smul c1 v1 v1_lie
  have h2 := isLieDerivation_smul c2 v2 v2_lie
  have h3 := isLieDerivation_smul c3 v3 v3_lie
  have h4 := isLieDerivation_smul c4 v4 v4_lie
  have h5 := isLieDerivation_smul c5 v5 v5_lie
  have h6 := isLieDerivation_smul c6 v6 v6_lie
  have h01 := isLieDerivation_add _ _ h0 h1
  have h012 := isLieDerivation_add _ _ h01 h2
  have h0123 := isLieDerivation_add _ _ h012 h3
  have h01234 := isLieDerivation_add _ _ h0123 h4
  have h012345 := isLieDerivation_add _ _ h01234 h5
  have h0123456 := isLieDerivation_add _ _ h012345 h6
  exact h0123456

theorem L7_E12_01 (c0 c1 c2 c3 c4 c5 c6 : F2) :
    (L7 c0 c1 c2 c3 c4 c5 c6 E12) 0 1 = c0 := by
  simp [L7, LinearMap.add_apply, LinearMap.smul_apply, v0_apply, v0Fun, v1_apply, v1Fun, v2,
    v3_apply, v3Fun, v4_apply, v4Fun, v5_apply, v5Fun, v6_apply, tau0Fun, D_apply, Dfun, E_apply,
    Matrix.smul_apply]

theorem L7_E12_10 (c0 c1 c2 c3 c4 c5 c6 : F2) :
    (L7 c0 c1 c2 c3 c4 c5 c6 E12) 1 0 = c1 := by
  simp [L7, LinearMap.add_apply, LinearMap.smul_apply, v0_apply, v0Fun, v1_apply, v1Fun, v2,
    v3_apply, v3Fun, v4_apply, v4Fun, v5_apply, v5Fun, v6_apply, tau0Fun, D_apply, Dfun, E_apply,
    Matrix.smul_apply]

theorem L7_E21_01 (c0 c1 c2 c3 c4 c5 c6 : F2) :
    (L7 c0 c1 c2 c3 c4 c5 c6 E21) 0 1 = c2 := by
  simp [L7, LinearMap.add_apply, LinearMap.smul_apply, v0_apply, v0Fun, v1_apply, v1Fun, v2,
    v3_apply, v3Fun, v4_apply, v4Fun, v5_apply, v5Fun, v6_apply, tau0Fun, D_apply, Dfun, E_apply,
    Matrix.smul_apply]

theorem L7_E21_10 (c0 c1 c2 c3 c4 c5 c6 : F2) :
    (L7 c0 c1 c2 c3 c4 c5 c6 E21) 1 0 = c3 := by
  simp [L7, LinearMap.add_apply, LinearMap.smul_apply, v0_apply, v0Fun, v1_apply, v1Fun, v2,
    v3_apply, v3Fun, v4_apply, v4Fun, v5_apply, v5Fun, v6_apply, tau0Fun, D_apply, Dfun, E_apply,
    Matrix.smul_apply]

theorem L7_E22_01 (c0 c1 c2 c3 c4 c5 c6 : F2) :
    (L7 c0 c1 c2 c3 c4 c5 c6 E22) 0 1 = c4 := by
  simp [L7, LinearMap.add_apply, LinearMap.smul_apply, v0_apply, v0Fun, v1_apply, v1Fun, v2,
    v3_apply, v3Fun, v4_apply, v4Fun, v5_apply, v5Fun, v6_apply, tau0Fun, D_apply, Dfun, E_apply,
    Matrix.smul_apply]

theorem L7_E22_10 (c0 c1 c2 c3 c4 c5 c6 : F2) :
    (L7 c0 c1 c2 c3 c4 c5 c6 E22) 1 0 = c5 := by
  simp [L7, LinearMap.add_apply, LinearMap.smul_apply, v0_apply, v0Fun, v1_apply, v1Fun, v2,
    v3_apply, v3Fun, v4_apply, v4Fun, v5_apply, v5Fun, v6_apply, tau0Fun, D_apply, Dfun, E_apply,
    Matrix.smul_apply]

theorem L7_E22_11 (c0 c1 c2 c3 c4 c5 c6 : F2) :
    (L7 c0 c1 c2 c3 c4 c5 c6 E22) 1 1 = c6 := by
  simp [L7, LinearMap.add_apply, LinearMap.smul_apply, v0_apply, v0Fun, v1_apply, v1Fun, v2,
    v3_apply, v3Fun, v4_apply, v4Fun, v5_apply, v5Fun, v6_apply, tau0Fun, D_apply, Dfun, E_apply,
    Matrix.smul_apply]

theorem comm_E11_E12 : commutator E11 E12 = E12 := by
  ext i j; fin_cases i <;> fin_cases j <;> simp [commutator, matMul_apply, E_apply, Matrix.sub_apply]

theorem comm_E12_E21 : commutator E12 E21 = (1 : A) := by
  ext i j; fin_cases i <;> fin_cases j <;> simp [commutator, matMul_apply, E_apply, Matrix.sub_apply]

theorem comm_E12_E22 : commutator E12 E22 = E12 := by
  ext i j; fin_cases i <;> fin_cases j <;> simp [commutator, matMul_apply, E_apply, Matrix.sub_apply]

theorem comm_E22_E21 : commutator E22 E21 = E21 := by
  ext i j; fin_cases i <;> fin_cases j <;> simp [commutator, matMul_apply, E_apply, Matrix.sub_apply]

theorem lie_eq_combo (δ : A →ₗ[F2] A) (hδ : IsLieDerivation δ.toAddMonoidHom) :
    δ = (δ E12 0 1) • v0 + (δ E12 1 0) • v1 + (δ E21 0 1) • v2
      + (δ E21 1 0) • v3 + (δ E22 0 1) • v4 + (δ E22 1 0) • v5
      + (δ E22 1 1) • v6 := by
  let c0 : F2 := δ E12 0 1
  let c1 : F2 := δ E12 1 0
  let c2 : F2 := δ E21 0 1
  let c3 : F2 := δ E21 1 0
  let c4 : F2 := δ E22 0 1
  let c5 : F2 := δ E22 1 0
  let c6 : F2 := δ E22 1 1
  let w : A →ₗ[F2] A := L7 c0 c1 c2 c3 c4 c5 c6
  have hw : IsLieDerivation w.toAddMonoidHom := by
    change IsLieDerivation (L7 c0 c1 c2 c3 c4 c5 c6).toAddMonoidHom
    exact L7_isLie c0 c1 c2 c3 c4 c5 c6
  let e : A →+ A := δ.toAddMonoidHom - w.toAddMonoidHom
  have he : IsLieDerivation e := isLieDerivation_sub hδ hw
  have he12_01 : e E12 0 1 = 0 := by
    simp only [e, w, AddMonoidHom.sub_apply, Matrix.sub_apply]
    change δ E12 0 1 - (L7 c0 c1 c2 c3 c4 c5 c6 E12) 0 1 = 0
    rw [L7_E12_01]
    simp [c0]
  have he12_10 : e E12 1 0 = 0 := by
    simp only [e, w, AddMonoidHom.sub_apply, Matrix.sub_apply]
    change δ E12 1 0 - (L7 c0 c1 c2 c3 c4 c5 c6 E12) 1 0 = 0
    rw [L7_E12_10]
    simp [c1]
  have he21_01 : e E21 0 1 = 0 := by
    simp only [e, w, AddMonoidHom.sub_apply, Matrix.sub_apply]
    change δ E21 0 1 - (L7 c0 c1 c2 c3 c4 c5 c6 E21) 0 1 = 0
    rw [L7_E21_01]
    simp [c2]
  have he21_10 : e E21 1 0 = 0 := by
    simp only [e, w, AddMonoidHom.sub_apply, Matrix.sub_apply]
    change δ E21 1 0 - (L7 c0 c1 c2 c3 c4 c5 c6 E21) 1 0 = 0
    rw [L7_E21_10]
    simp [c3]
  have he22_01 : e E22 0 1 = 0 := by
    simp only [e, w, AddMonoidHom.sub_apply, Matrix.sub_apply]
    change δ E22 0 1 - (L7 c0 c1 c2 c3 c4 c5 c6 E22) 0 1 = 0
    rw [L7_E22_01]
    simp [c4]
  have he22_10 : e E22 1 0 = 0 := by
    simp only [e, w, AddMonoidHom.sub_apply, Matrix.sub_apply]
    change δ E22 1 0 - (L7 c0 c1 c2 c3 c4 c5 c6 E22) 1 0 = 0
    rw [L7_E22_10]
    simp [c5]
  have he22_11 : e E22 1 1 = 0 := by
    simp only [e, w, AddMonoidHom.sub_apply, Matrix.sub_apply]
    change δ E22 1 1 - (L7 c0 c1 c2 c3 c4 c5 c6 E22) 1 1 = 0
    rw [L7_E22_11]
    simp [c6]
  -- normal forms of the three images from the pivot zeros
  have hE12form : e E12 = (e E12 0 0) • E11 + (e E12 1 1) • E22 := by
    ext i j
    fin_cases i <;> fin_cases j <;>
      simp [E_apply, Matrix.add_apply, Matrix.smul_apply, he12_01, he12_10]
  have hE21form : e E21 = (e E21 0 0) • E11 + (e E21 1 1) • E22 := by
    ext i j
    fin_cases i <;> fin_cases j <;>
      simp [E_apply, Matrix.add_apply, Matrix.smul_apply, he21_01, he21_10]
  have hE22form : e E22 = (e E22 0 0) • E11 := by
    ext i j
    fin_cases i <;> fin_cases j <;>
      simp [E_apply, Matrix.add_apply, Matrix.smul_apply, he22_01, he22_10, he22_11]
  -- relation [E12, E22] = E12
  have h4 := he E12 E22
  rw [comm_E12_E22, hE12form, hE22form] at h4
  have hp : e E22 0 0 = 0 := by
    have h := congrFun (congrFun h4 0) 1
    simp [commutator, matMul_apply, E_apply, Matrix.add_apply, Matrix.sub_apply,
      Matrix.smul_apply] at h
    exact h.symm
  have ha : e E12 0 0 = 0 := by
    have h := congrFun (congrFun h4 0) 0
    simp [hp, commutator, matMul_apply, E_apply, Matrix.add_apply, Matrix.sub_apply,
      Matrix.smul_apply] at h
    exact h
  have hd : e E12 1 1 = 0 := by
    have h := congrFun (congrFun h4 1) 1
    simp [hp, commutator, matMul_apply, E_apply, Matrix.add_apply, Matrix.sub_apply,
      Matrix.smul_apply] at h
    exact h
  have hE12zero : e E12 = 0 := by
    rw [hE12form, ha, hd]
    simp only [zero_smul, add_zero]
  have hE22zero : e E22 = 0 := by
    rw [hE22form, hp]
    simp only [zero_smul]
  -- relation [E22, E21] = E21
  have h5 := he E22 E21
  rw [comm_E22_E21, hE21form, hE22zero] at h5
  have hb : e E21 0 0 = 0 := by
    have h := congrFun (congrFun h5 0) 0
    simp [commutator, matMul_apply, E_apply, Matrix.add_apply, Matrix.sub_apply,
      Matrix.smul_apply] at h
    exact h
  have hc : e E21 1 1 = 0 := by
    have h := congrFun (congrFun h5 1) 1
    simp [commutator, matMul_apply, E_apply, Matrix.add_apply, Matrix.sub_apply,
      Matrix.smul_apply] at h
    exact h
  have hE21zero : e E21 = 0 := by
    rw [hE21form, hb, hc]
    simp only [zero_smul, add_zero]
  -- relation [E11, E12] = E12
  have h1 := he E11 E12
  rw [comm_E11_E12, hE12zero] at h1
  have hz : e E11 1 0 = 0 := by
    have h := congrFun (congrFun h1 0) 0
    simp [commutator, matMul_apply, E_apply, Matrix.add_apply, Matrix.sub_apply,
      Matrix.smul_apply] at h
    exact h.symm
  have hE11form : e E11 = (e E11 0 0) • E11 + (e E11 0 1) • E12 +
      (e E11 1 1) • E22 := by
    ext i j
    fin_cases i <;> fin_cases j <;>
      simp [E_apply, Matrix.add_apply, Matrix.smul_apply, hz]
  -- relation [E12, E21] = 1
  have h3 := he E12 E21
  rw [comm_E12_E21, hE12zero, hE21zero] at h3
  have he1 : e 1 = 0 := by
    simpa [commutator] using h3
  have hE11zero : e E11 = 0 := by
    have h := congrArg e E11_add_E22
    rw [map_add, he1, hE22zero] at h
    simpa using h
  -- e vanishes on all matrix units, hence on A
  have he_zero : ∀ X : A, e X = 0 := by
    intro X
    rw [matrix_eq_sum_smul_units X]
    simp only [map_add, addMonoidHom_zmod2_smul, hE11zero, hE12zero, hE21zero, hE22zero,
      smul_zero, add_zero]
  apply LinearMap.ext
  intro X
  have h0 : e X = 0 := he_zero X
  change δ X - w X = 0 at h0
  exact sub_eq_zero.mp h0

/-! ## The Lie derivation space and its dimension -/

def lieDerivationSpace : Submodule F2 (A →ₗ[F2] A) where
  carrier := {δ | IsLieDerivation δ.toAddMonoidHom}
  zero_mem' := by
    intro X Y
    simp [commutator]
  add_mem' := by
    intro δ1 δ2 h1 h2
    exact isLieDerivation_add δ1 δ2 h1 h2
  smul_mem' := by
    intro r δ hδ
    exact isLieDerivation_smul r δ hδ

theorem mem_lieDerivationSpace {δ : A →ₗ[F2] A} :
    δ ∈ lieDerivationSpace ↔ IsLieDerivation δ.toAddMonoidHom := Iff.rfl

theorem derivationSpace_le_lieDerivationSpace :
    derivationSpace ≤ lieDerivationSpace := by
  intro d hd
  exact isLieDerivation_of_isDerivation hd

theorem centralMapsSpace_le_lieDerivationSpace :
    centralMapsSpace ≤ lieDerivationSpace := by
  intro τ hτ
  obtain ⟨hτc, hτk⟩ := hτ
  intro X Y
  change τ (commutator X Y) = commutator (τ X) Y + commutator X (τ Y)
  have hk : τ (commutator X Y) = 0 := hτk X Y
  have h1 : τ X * Y = Y * τ X := ((hτc X).comm Y).eq
  have h2 : τ Y * X = X * τ Y := ((hτc Y).comm X).eq
  rw [hk]
  simp [commutator, h1, h2]

def B7 : Fin 7 → (A →ₗ[F2] A) := ![v0, v1, v2, v3, v4, v5, v6]

def B4 : Fin 4 → (A →ₗ[F2] A) := ![ad E11, ad E12, ad E21, tau0]

lemma sum_smul_apply_entry {n : ℕ} (g : Fin n → F2) (B : Fin n → A →ₗ[F2] A)
    (X : A) (r c : Fin 2) :
    ((∑ i, g i • B i) X) r c = ∑ i, g i * (B i X r c) := by
  simp [LinearMap.sum_apply, LinearMap.smul_apply, Matrix.smul_apply, smul_eq_mul]

lemma entry_eq_of_unique {n : ℕ} (g : Fin n → F2) (B : Fin n → A →ₗ[F2] A)
    (X : A) (r c : Fin 2) (i0 : Fin n)
    (h : ∀ i, i ≠ i0 → B i X r c = 0) (h0 : B i0 X r c = 1) :
    ((∑ i, g i • B i) X) r c = g i0 := by
  rw [sum_smul_apply_entry, Finset.sum_eq_single i0]
  · rw [h0, mul_one]
  · intro i _ hi
    rw [h i hi, mul_zero]
  · intro hi0
    exact absurd (Finset.mem_univ i0) hi0

theorem B7_span_mem (c0 c1 c2 c3 c4 c5 c6 : F2) :
    c0 • v0 + c1 • v1 + c2 • v2 + c3 • v3 + c4 • v4 + c5 • v5 + c6 • v6 ∈
      Submodule.span F2 (Set.range B7) := by
  have h0 : v0 ∈ Submodule.span F2 (Set.range B7) := Submodule.subset_span ⟨0, by simp [B7]⟩
  have h1 : v1 ∈ Submodule.span F2 (Set.range B7) := Submodule.subset_span ⟨1, by simp [B7]⟩
  have h2 : v2 ∈ Submodule.span F2 (Set.range B7) := Submodule.subset_span ⟨2, by simp [B7]⟩
  have h3 : v3 ∈ Submodule.span F2 (Set.range B7) := Submodule.subset_span ⟨3, by simp [B7]⟩
  have h4 : v4 ∈ Submodule.span F2 (Set.range B7) := Submodule.subset_span ⟨4, by simp [B7]⟩
  have h5 : v5 ∈ Submodule.span F2 (Set.range B7) := Submodule.subset_span ⟨5, by simp [B7]⟩
  have h6 : v6 ∈ Submodule.span F2 (Set.range B7) := Submodule.subset_span ⟨6, by simp [B7]⟩
  exact Submodule.add_mem _
    (Submodule.add_mem _
      (Submodule.add_mem _
        (Submodule.add_mem _
          (Submodule.add_mem _
            (Submodule.add_mem _ (Submodule.smul_mem _ c0 h0) (Submodule.smul_mem _ c1 h1))
            (Submodule.smul_mem _ c2 h2))
          (Submodule.smul_mem _ c3 h3))
        (Submodule.smul_mem _ c4 h4))
      (Submodule.smul_mem _ c5 h5))
    (Submodule.smul_mem _ c6 h6)

theorem lieDerivationSpace_eq_span :
    lieDerivationSpace = Submodule.span F2 (Set.range B7) := by
  apply le_antisymm
  · intro δ hδ
    rw [lie_eq_combo δ hδ]
    exact B7_span_mem _ _ _ _ _ _ _
  · rw [Submodule.span_le]
    rintro δ ⟨i, rfl⟩
    fin_cases i
    · change IsLieDerivation v0.toAddMonoidHom; exact v0_lie
    · change IsLieDerivation v1.toAddMonoidHom; exact v1_lie
    · change IsLieDerivation v2.toAddMonoidHom; exact v2_lie
    · change IsLieDerivation v3.toAddMonoidHom; exact v3_lie
    · change IsLieDerivation v4.toAddMonoidHom; exact v4_lie
    · change IsLieDerivation v5.toAddMonoidHom; exact v5_lie
    · change IsLieDerivation v6.toAddMonoidHom; exact v6_lie

theorem linearIndependent_B7 : LinearIndependent F2 B7 := by
  rw [Fintype.linearIndependent_iff]
  intro g hg
  have h0 : g 0 = 0 := by
    have hsum : ((∑ i, g i • B7 i) E12) 0 1 = 0 := by
      rw [hg]; simp
    rw [entry_eq_of_unique g B7 E12 0 1 0 ?_ ?_] at hsum
    · exact hsum
    · intro i hi
      fin_cases i <;> simp_all [B7, v0_apply, v0Fun, v1_apply, v1Fun, v2, v3_apply, v3Fun,
        v4_apply, v4Fun, v5_apply, v5Fun, v6_apply, tau0Fun, D_apply, Dfun, E_apply,
        Matrix.smul_apply]
    · simp [B7, v0_apply, v0Fun, E_apply]
  have h1 : g 1 = 0 := by
    have hsum : ((∑ i, g i • B7 i) E12) 1 0 = 0 := by
      rw [hg]; simp
    rw [entry_eq_of_unique g B7 E12 1 0 1 ?_ ?_] at hsum
    · exact hsum
    · intro i hi
      fin_cases i <;> simp_all [B7, v0_apply, v0Fun, v1_apply, v1Fun, v2, v3_apply, v3Fun,
        v4_apply, v4Fun, v5_apply, v5Fun, v6_apply, tau0Fun, D_apply, Dfun, E_apply,
        Matrix.smul_apply]
    · simp [B7, v1_apply, v1Fun, E_apply]
  have h2 : g 2 = 0 := by
    have hsum : ((∑ i, g i • B7 i) E21) 0 1 = 0 := by
      rw [hg]; simp
    rw [entry_eq_of_unique g B7 E21 0 1 2 ?_ ?_] at hsum
    · exact hsum
    · intro i hi
      fin_cases i <;> simp_all [B7, v0_apply, v0Fun, v1_apply, v1Fun, v2, v3_apply, v3Fun,
        v4_apply, v4Fun, v5_apply, v5Fun, v6_apply, tau0Fun, D_apply, Dfun, E_apply,
        Matrix.smul_apply]
    · simp [B7, v2, D_apply, Dfun, E_apply]
  have h3 : g 3 = 0 := by
    have hsum : ((∑ i, g i • B7 i) E21) 1 0 = 0 := by
      rw [hg]; simp
    rw [entry_eq_of_unique g B7 E21 1 0 3 ?_ ?_] at hsum
    · exact hsum
    · intro i hi
      fin_cases i <;> simp_all [B7, v0_apply, v0Fun, v1_apply, v1Fun, v2, v3_apply, v3Fun,
        v4_apply, v4Fun, v5_apply, v5Fun, v6_apply, tau0Fun, D_apply, Dfun, E_apply,
        Matrix.smul_apply]
    · simp [B7, v3_apply, v3Fun, E_apply]
  have h4 : g 4 = 0 := by
    have hsum : ((∑ i, g i • B7 i) E22) 0 1 = 0 := by
      rw [hg]; simp
    rw [entry_eq_of_unique g B7 E22 0 1 4 ?_ ?_] at hsum
    · exact hsum
    · intro i hi
      fin_cases i <;> simp_all [B7, v0_apply, v0Fun, v1_apply, v1Fun, v2, v3_apply, v3Fun,
        v4_apply, v4Fun, v5_apply, v5Fun, v6_apply, tau0Fun, D_apply, Dfun, E_apply,
        Matrix.smul_apply]
    · simp [B7, v4_apply, v4Fun, E_apply]
  have h5 : g 5 = 0 := by
    have hsum : ((∑ i, g i • B7 i) E22) 1 0 = 0 := by
      rw [hg]; simp
    rw [entry_eq_of_unique g B7 E22 1 0 5 ?_ ?_] at hsum
    · exact hsum
    · intro i hi
      fin_cases i <;> simp_all [B7, v0_apply, v0Fun, v1_apply, v1Fun, v2, v3_apply, v3Fun,
        v4_apply, v4Fun, v5_apply, v5Fun, v6_apply, tau0Fun, D_apply, Dfun, E_apply,
        Matrix.smul_apply]
    · simp [B7, v5_apply, v5Fun, E_apply]
  have h6 : g 6 = 0 := by
    have hsum : ((∑ i, g i • B7 i) E22) 1 1 = 0 := by
      rw [hg]; simp
    rw [entry_eq_of_unique g B7 E22 1 1 6 ?_ ?_] at hsum
    · exact hsum
    · intro i hi
      fin_cases i <;> simp_all [B7, v0_apply, v0Fun, v1_apply, v1Fun, v2, v3_apply, v3Fun,
        v4_apply, v4Fun, v5_apply, v5Fun, v6_apply, tau0Fun, D_apply, Dfun, E_apply,
        Matrix.smul_apply]
    · simp [B7, v6_apply, tau0Fun, E_apply]
  intro i
  fin_cases i
  · exact h0
  · exact h1
  · exact h2
  · exact h3
  · exact h4
  · exact h5
  · exact h6

theorem thm_lie_dim : Module.finrank F2 lieDerivationSpace = 7 := by
  rw [lieDerivationSpace_eq_span, finrank_span_eq_card linearIndependent_B7]
  simp only [Fintype.card_fin]

theorem derivation_sup_central_eq_span :
    derivationSpace ⊔ centralMapsSpace =
      Submodule.span F2 (Set.range B4) := by
  apply le_antisymm
  · apply sup_le
    · rw [derivationSpace_eq_span]
      apply Submodule.span_mono
      rintro x ⟨i, rfl⟩
      fin_cases i
      · exact ⟨0, by simp [B4]⟩
      · exact ⟨1, by simp [B4]⟩
      · exact ⟨2, by simp [B4]⟩
    · rw [centralMapsSpace_eq_span]
      apply Submodule.span_mono
      rintro x ⟨i, rfl⟩
      fin_cases i
      exact ⟨3, by simp [B4]⟩
  · rw [Submodule.span_le]
    rintro x ⟨i, rfl⟩
    fin_cases i
    · simpa [B4] using (le_sup_left : derivationSpace ≤ derivationSpace ⊔ centralMapsSpace)
        (ad_mem_derivationSpace E11)
    · simpa [B4] using (le_sup_left : derivationSpace ≤ derivationSpace ⊔ centralMapsSpace)
        (ad_mem_derivationSpace E12)
    · simpa [B4] using (le_sup_left : derivationSpace ≤ derivationSpace ⊔ centralMapsSpace)
        (ad_mem_derivationSpace E21)
    · simpa [B4] using (le_sup_right : centralMapsSpace ≤ derivationSpace ⊔ centralMapsSpace)
        tau0_mem_centralMapsSpace

theorem linearIndependent_B4 : LinearIndependent F2 B4 := by
  rw [Fintype.linearIndependent_iff]
  intro g hg
  have h0 : g 0 = 0 := by
    have hsum : ((∑ i, g i • B4 i) E12) 0 1 = 0 := by
      rw [hg]; simp
    rw [entry_eq_of_unique g B4 E12 0 1 0 ?_ ?_] at hsum
    · exact hsum
    · intro i hi
      fin_cases i <;> simp_all [B4, ad_apply, tau0_apply, tau0Fun, E_apply, matMul_apply,
        Matrix.sub_apply]
    · simp [B4, ad_apply, E_apply, matMul_apply, Matrix.sub_apply]
  have h1 : g 1 = 0 := by
    have hsum : ((∑ i, g i • B4 i) E11) 0 1 = 0 := by
      rw [hg]; simp
    rw [entry_eq_of_unique g B4 E11 0 1 1 ?_ ?_] at hsum
    · exact hsum
    · intro i hi
      fin_cases i <;> simp_all [B4, ad_apply, tau0_apply, tau0Fun, E_apply, matMul_apply,
        Matrix.sub_apply]
    · simp [B4, ad_apply, E_apply, matMul_apply, Matrix.sub_apply]
  have h2 : g 2 = 0 := by
    have hsum : ((∑ i, g i • B4 i) E11) 1 0 = 0 := by
      rw [hg]; simp
    rw [entry_eq_of_unique g B4 E11 1 0 2 ?_ ?_] at hsum
    · exact hsum
    · intro i hi
      fin_cases i <;> simp_all [B4, ad_apply, tau0_apply, tau0Fun, E_apply, matMul_apply,
        Matrix.sub_apply]
    · simp [B4, ad_apply, E_apply, matMul_apply, Matrix.sub_apply]
  have h3 : g 3 = 0 := by
    have hsum : ((∑ i, g i • B4 i) E22) 1 1 = 0 := by
      rw [hg]; simp
    rw [entry_eq_of_unique g B4 E22 1 1 3 ?_ ?_] at hsum
    · exact hsum
    · intro i hi
      fin_cases i <;> simp_all [B4, ad_apply, tau0_apply, tau0Fun, E_apply, matMul_apply,
        Matrix.sub_apply]
    · simp [B4, tau0_apply, tau0Fun, E_apply]
  intro i
  fin_cases i
  · exact h0
  · exact h1
  · exact h2
  · exact h3

theorem thm_standard_dim :
    Module.finrank F2 (↥(derivationSpace ⊔ centralMapsSpace)) = 4 := by
  rw [derivation_sup_central_eq_span, finrank_span_eq_card linearIndependent_B4]
  simp only [Fintype.card_fin]

/-! ## Every derivation is inner -/

theorem thm_derivations_inner (d : A →+ A) (hd : IsDerivation d) : IsInnerDerivation d := by
  obtain ⟨a, ha⟩ := derivation_eq_ad d hd
  refine ⟨a, AddMonoidHom.ext ?_⟩
  intro X
  exact ha X

/-! ## Simplicity of `A = M₂(𝔽₂)` -/

theorem E_mul_E_mul_E (i j k l : Fin 2) :
    E i j * E k l = if j = k then E i l else 0 := by
  ext r c
  fin_cases i <;> fin_cases j <;> fin_cases k <;> fin_cases l <;>
    fin_cases r <;> fin_cases c <;>
    simp [matMul_apply, E_apply]

theorem simple_A : IsSimpleRing A := by
  apply IsSimpleRing.of_eq_bot_or_eq_top
  intro I
  by_cases hI : I = ⊥
  · exact Or.inl hI
  · right
    have hex : ∃ x ∈ I, x ≠ 0 := by
      by_contra h
      apply hI
      apply TwoSidedIdeal.ext
      intro x
      rw [TwoSidedIdeal.mem_bot]
      constructor
      · intro hx
        by_contra hx0
        exact h ⟨x, hx, hx0⟩
      · intro hx
        rw [hx]
        exact I.zero_mem
    obtain ⟨x, hxI, hxne⟩ := hex
    have hexij : ∃ i j : Fin 2, x i j ≠ 0 := by
      by_contra h
      apply hxne
      ext i j
      by_contra hne
      exact h ⟨i, j, hne⟩
    obtain ⟨i, j, hij⟩ := hexij
    have hij1 : x i j = 1 := by
      rcases zmod2_smul_cases (x i j) with h0 | h1
      · exact absurd h0 hij
      · exact h1
    have hEij_eq0 : E i i * x * E j j = x i j • E i j := by
      ext r c
      fin_cases i <;> fin_cases j <;> fin_cases r <;> fin_cases c <;>
        simp [matMul_apply, E_apply, Matrix.smul_apply]
    have hEij_eq : E i i * x * E j j = E i j := by
      rw [hEij_eq0, hij1, one_smul]
    have hEij_mem : E i j ∈ I := by
      rw [← hEij_eq]
      exact I.mul_mem_right (E i i * x) (E j j) (I.mul_mem_left (E i i) x hxI)
    have allE : ∀ k l : Fin 2, E k l ∈ I := by
      intro k l
      have hEq : E k l = E k i * E i j * E j l := by
        rw [E_mul_E_mul_E k i i j]
        simp only [↓reduceIte]
        rw [E_mul_E_mul_E k j j l]
        simp only [↓reduceIte]
      rw [hEq]
      exact I.mul_mem_right (E k i * E i j) (E j l)
        (I.mul_mem_left (E k i) (E i j) hEij_mem)
    have h1I : (1 : A) ∈ I := by
      have h := I.add_mem (allE 0 0) (allE 1 1)
      rwa [E11_add_E22] at h
    exact (TwoSidedIdeal.one_mem_iff I).mp h1I

/-! ## `D` is outside the standard space -/

theorem D_not_mem_standard :
    D ∉ (derivationSpace ⊔ centralMapsSpace : Submodule F2 (A →ₗ[F2] A)) := by
  intro hD
  obtain ⟨d, hd, τ, hτ, hsum⟩ := (Submodule.mem_sup).mp hD
  exact thm_nonstandard ⟨d, τ, hd, hτ.1, hτ.2, hsum.symm⟩

/-! ## Herstein's Problem 3 -/

/-- Herstein's Problem 3 fails in characteristic 2 on the simple ring `M₂(𝔽₂)`:
`D` is a Lie derivation which is not a derivation plus a central-valued linear
map vanishing on commutators; the Lie derivations have dimension 7, the
derivations dimension 3 (all inner), the central commutator-vanishing maps
dimension 1, and their sum dimension 4. -/
theorem cor_answer :
    IsSimpleRing A ∧
      IsLieDerivation D.toAddMonoidHom ∧
      ¬ IsStandardForm D ∧
      (∀ d : A →+ A, IsDerivation d → IsInnerDerivation d) ∧
      Module.finrank F2 lieDerivationSpace = 7 ∧
      Module.finrank F2 derivationSpace = 3 ∧
      Module.finrank F2 centralMapsSpace = 1 ∧
      Module.finrank F2 (↥(derivationSpace ⊔ centralMapsSpace)) = 4 :=
  ⟨simple_A, thm_lie, thm_nonstandard, thm_derivations_inner,
    thm_lie_dim, thm_derivations_dim, thm_central_maps_dim, thm_standard_dim⟩

/-! ## Compatibility with the shared `LieDerivations.lean` and `DerInnder.lean` -/

theorem isDerivation_iff_LieDerivations {D : A →+ A} :
    BresarDerivations.IsDerivation D ↔ Research.LieDerivations.IsDerivation D := by
  constructor <;> intro h x y <;> exact h x y

theorem isLieDerivation_iff_LieDerivations {D : A →+ A} :
    BresarDerivations.IsLieDerivation D ↔ Research.LieDerivations.IsLieDerivation D := by
  constructor <;> intro h x y <;> exact h x y

theorem isDerivation_iff_Der {D : A →+ A} :
    BresarDerivations.IsDerivation D ↔ D ∈ Research.Derivations.Der A := by
  rw [Research.Derivations.Der.mem]
  rfl

theorem hh1Trivial : Research.Derivations.HH1Trivial A := by
  intro D hD
  have hD' : BresarDerivations.IsDerivation D := (isDerivation_iff_Der).mpr hD
  obtain ⟨a, ha⟩ := derivation_eq_ad D hD'
  refine ⟨a, AddMonoidHom.ext ?_⟩
  intro X
  rw [ha X]
  rfl

/-! ## Axiom checks -/

#print axioms thm_lie
#print axioms thm_nonstandard
#print axioms thm_derivations_inner
#print axioms thm_derivations_dim
#print axioms thm_central_maps_dim
#print axioms thm_lie_dim
#print axioms thm_standard_dim
#print axioms D_not_mem_standard
#print axioms simple_A
#print axioms cor_answer
#print axioms hh1Trivial

end BresarDerivations.BD71
