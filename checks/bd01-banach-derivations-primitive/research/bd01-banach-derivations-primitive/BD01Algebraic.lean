import Mathlib

/-!
# Algebraic core of the BD-01 canonical test case

This file deliberately contains no Banach-space or primitive-ideal theory.
It checks the noncommutative algebraic identities used in the reduction:
inner `φ`-derivation conversions, the fact that a derivation kills the unit,
and the exact `(f,d)` equations on a unitization.
-/

namespace BD01

section InnerPhi

variable {A : Type*} [Ring A]

/-- A bare-map `φ`-derivation, with the convention used by Brešar--Villena. -/
def IsPhiDerivation (φ Δ : A → A) : Prop :=
  ∀ x y, Δ (x * y) = Δ x * φ y + x * Δ y

/-- If `D` is a derivation and `b` is a unit, `x ↦ D x * b` is a
`φ_b`-derivation for `φ_b(x)=b⁻¹xb`. -/
theorem derivation_mul_unit_isPhiDerivation (D : A → A)
    (hD : ∀ x y, D (x * y) = D x * y + x * D y) (b : Aˣ) :
    IsPhiDerivation (fun x => (↑b⁻¹ : A) * x * b) (fun x => D x * b) := by
  intro x y
  simp only [hD, add_mul]
  congr 1
  · simp only [mul_assoc]
    rw [← mul_assoc (↑b : A) (↑b⁻¹ : A)]
    simp
  · simp only [mul_assoc]

/-- Conversely, right multiplication by `b⁻¹` turns a `φ_b`-derivation
into an ordinary derivation. -/
theorem isPhiDerivation_mul_inv_isDerivation (Δ : A → A) (b : Aˣ)
    (hΔ : IsPhiDerivation (fun x => (↑b⁻¹ : A) * x * b) Δ) :
    ∀ x y, Δ (x * y) * (↑b⁻¹ : A) =
      Δ x * (↑b⁻¹ : A) * y + x * (Δ y * (↑b⁻¹ : A)) := by
  intro x y
  rw [hΔ, add_mul]
  congr 1
  · simp only [mul_assoc]
    simp
  · simp only [mul_assoc]

/-- Any additive-map derivation of a unital ring kills the unit. -/
theorem derivation_one_eq_zero (D : A → A)
    (hD : ∀ x y, D (x * y) = D x * y + x * D y) : D 1 = 0 := by
  have h := hD 1 1
  simp only [mul_one, one_mul] at h
  apply add_left_cancel (a := D 1)
  rw [add_zero]
  exact h.symm

end InnerPhi

section Unitization

variable {𝕜 R : Type*} [CommRing 𝕜] [NonUnitalRing R] [Module 𝕜 R]

/-- The map on the unitization associated to a scalar part `f` and a
radical part `d`. -/
def canonicalD (f : R →ₗ[𝕜] 𝕜) (d : R →ₗ[𝕜] R) :
    Unitization 𝕜 R →ₗ[𝕜] Unitization 𝕜 R where
  toFun x := Unitization.mk (f x.snd, d x.snd)
  map_add' x y := by
    apply Unitization.ext <;> simp
  map_smul' c x := by
    apply Unitization.ext <;> simp

@[simp] theorem canonicalD_fst (f : R →ₗ[𝕜] 𝕜) (d : R →ₗ[𝕜] R)
    (x : Unitization 𝕜 R) : (canonicalD f d x).fst = f x.snd := rfl

@[simp] theorem canonicalD_snd (f : R →ₗ[𝕜] 𝕜) (d : R →ₗ[𝕜] R)
    (x : Unitization 𝕜 R) : (canonicalD f d x).snd = d x.snd := rfl

/-- The canonical map is a derivation precisely under the two canonical
identities (the converse restriction statement is below). -/
theorem canonicalD_isDerivation (f : R →ₗ[𝕜] 𝕜) (d : R →ₗ[𝕜] R)
    (hf : ∀ x y : R, f (x * y) = 0)
    (hd : ∀ x y : R, d (x * y) = d x * y + x * d y + f x • y + f y • x) :
    ∀ X Y, canonicalD f d (X * Y) =
      canonicalD f d X * Y + X * canonicalD f d Y := by
  intro X Y
  apply Unitization.ext
  · simp [hf, add_comm, mul_comm]
  · simp only [canonicalD_fst, canonicalD_snd, Unitization.snd_mul, map_add,
      map_smul, hd, Unitization.snd_add]
    module

/-- Every derivation on a unitization restricts to the two canonical
identities on the embedded nonunital algebra. -/
theorem derivation_restricts_to_canonical_identities
    (D : Unitization 𝕜 R →ₗ[𝕜] Unitization 𝕜 R)
    (hD : ∀ X Y, D (X * Y) = D X * Y + X * D Y) (x y : R) :
    (D (x * y : R)).fst = 0 ∧
      (D (x * y : R)).snd =
        (D x).snd * y + x * (D y).snd + (D x).fst • y + (D y).fst • x := by
  have h := hD (x : Unitization 𝕜 R) (y : Unitization 𝕜 R)
  constructor
  · have h1 := congrArg (fun z : Unitization 𝕜 R => z.fst) h
    simpa using h1
  · have h2 := congrArg (fun z : Unitization 𝕜 R => z.snd) h
    simpa only [Unitization.inr_mul, Unitization.snd_mul, Unitization.snd_inr,
      Unitization.fst_inr, zero_smul, zero_add, Unitization.snd_add,
      Unitization.fst_add, add_zero, add_comm, add_left_comm, add_assoc] using h2

/-- Scalar component of the restriction of a map on the unitization. -/
def scalarPart (D : Unitization 𝕜 R →ₗ[𝕜] Unitization 𝕜 R) : R →ₗ[𝕜] 𝕜 where
  toFun x := (D x).fst
  map_add' x y := by simp
  map_smul' c x := by simp

/-- Radical component of the restriction of a map on the unitization. -/
def radicalPart (D : Unitization 𝕜 R →ₗ[𝕜] Unitization 𝕜 R) : R →ₗ[𝕜] R where
  toFun x := (D x).snd
  map_add' x y := by simp
  map_smul' c x := by simp

/-- The two canonical identities are necessary and sufficient. -/
theorem canonicalD_isDerivation_iff (f : R →ₗ[𝕜] 𝕜) (d : R →ₗ[𝕜] R) :
    (∀ X Y, canonicalD f d (X * Y) =
      canonicalD f d X * Y + X * canonicalD f d Y) ↔
      (∀ x y : R, f (x * y) = 0) ∧
      (∀ x y : R, d (x * y) = d x * y + x * d y + f x • y + f y • x) := by
  constructor
  · intro h
    constructor
    · intro x y
      have h1 := (derivation_restricts_to_canonical_identities
        (canonicalD f d) h x y).1
      simpa using h1
    · intro x y
      have h2 := (derivation_restricts_to_canonical_identities
        (canonicalD f d) h x y).2
      simpa only [canonicalD_fst, canonicalD_snd, Unitization.snd_inr,
        Unitization.fst_inr] using h2
  · rintro ⟨hf, hd⟩
    exact canonicalD_isDerivation f d hf hd

variable [IsScalarTower 𝕜 R R] [SMulCommClass 𝕜 R R]

/-- Every derivation of the unitization is the canonical map of its two
restricted components. -/
theorem eq_canonicalD (D : Unitization 𝕜 R →ₗ[𝕜] Unitization 𝕜 R)
    (hD : ∀ X Y, D (X * Y) = D X * Y + X * D Y) :
    D = canonicalD (scalarPart D) (radicalPart D) := by
  apply LinearMap.ext
  intro X
  have hscalar : (Unitization.inl X.fst : Unitization 𝕜 R) =
      X.fst • (1 : Unitization 𝕜 R) := by
    apply Unitization.ext <;> simp
  have hinl : D (Unitization.inl X.fst) = 0 := by
    rw [hscalar, map_smul, derivation_one_eq_zero D hD, smul_zero]
  calc
    D X = D (Unitization.inl X.fst + (X.snd : Unitization 𝕜 R)) := by
      rw [Unitization.inl_fst_add_inr_snd_eq]
    _ = D (X.snd : Unitization 𝕜 R) := by rw [map_add, hinl, zero_add]
    _ = canonicalD (scalarPart D) (radicalPart D) X := by
      apply Unitization.ext <;> rfl

end Unitization

end BD01

#print axioms BD01.derivation_mul_unit_isPhiDerivation
#print axioms BD01.isPhiDerivation_mul_inv_isDerivation
#print axioms BD01.derivation_one_eq_zero
#print axioms BD01.canonicalD_isDerivation
#print axioms BD01.derivation_restricts_to_canonical_identities
#print axioms BD01.canonicalD_isDerivation_iff
#print axioms BD01.eq_canonicalD
