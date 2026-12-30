import Mathlib

/-!
# Foundation definitions for the Brešar derivations programme

Self-contained Lean 4 foundation layer for the notions in the programme
register (`reports/conjectures.md`): derivations, Jordan and Lie derivations,
local and 2-local derivations, inner derivations, associative and Lie
biderivations, commuting and centralizing maps, functional identities and
d-free sets, and zero (Jordan) product determined algebras.

Everything is stated over Mathlib's `Ring` (unital associative, possibly
noncommutative) and `AddMonoidHom` for additive maps; the field-algebra
definitions of zpd/zJpd use `[Field F] [Ring A] [Algebra F A]`.  The file is
self-contained (Mathlib only) and compiles with `lean lean/BresarDerivations/Basic.lean`.

Sources for definitions:
* M. Brešar, *Commuting maps: a survey*, Taiwanese J. Math. 8 (2004), §1, §3.
* M. Brešar, M. Chebotar, W. S. Martindale III, *Functional Identities*, 2007, Ch. 1.
* M. Brešar, *On d-free rings*, Comm. Algebra 31 (2003), Definition 2.1;
  and *Functional identities and their applications*, Bull. Math. Sci. 13
  (2023), §3.1, Definition 3.5.
* M. Brešar, *Zero Product Determined Algebras*, 2021, Definition 1.1,
  Definition 2.1, Definition 3.14, Definition 8.7.

Existing shared layer (checked, not re-imported because it lives under the
`Research.*` module root in the source tree):
* `lean/LieDerivations.lean`: `Research.LieDerivations.IsDerivation`,
  `IsJordanDerivation`, `IsLieDerivation`,
  `isJordanDerivation_of_isDerivation`, `isDerivation_iff_isJordanDerivation`.
* `lean/DerInnder.lean`: `Research.Derivations.innerDerivation`,
  `innerDerivation_mem_Der`.
* `lean/DerivableAtZero.lean`: `Research.Derivations.IsDerivableAtZero`,
  `Research.Derivations.IsDerivation` (bare-function version).

Mathlib declarations checked and cited: `Derivation` (`Derivation.leibniz`,
`Derivation.map_add`, `Derivation.map_zero`, `Derivation.map_smul`) in
`Mathlib.RingTheory.Derivation.Basic`, which requires `[CommSemiring A]` (so
it cannot express derivations of a noncommutative ring); `LieDerivation`
(`LieDerivation.leibniz'`, `LieDerivation.apply_lie_eq_sub`,
`LieDerivation.apply_lie_eq_add`) in `Mathlib.Algebra.Lie.Derivation.Basic`,
which requires a Lie algebra over a commutative ring; `Set.center`,
`Set.mem_center_iff`, `Set.zero_mem_center`, `Commute`, `AddMonoidHom.mk'`,
`LinearMap`, `Finset.sum`.
-/

open scoped BigOperators

namespace BresarDerivations


/-! ## Core products -/

/-- The commutator `[x,y] = xy - yx`. -/
def commutator {A : Type*} [Mul A] [Sub A] (x y : A) : A := x * y - y * x

/-- The Jordan product `x ∘ y = xy + yx`. -/
def jordanProduct {A : Type*} [Mul A] [Add A] (x y : A) : A := x * y + y * x

section Ring

variable {A : Type*} [Ring A]

/-! ## Derivations and their relatives -/

/-- A derivation of a (possibly noncommutative) ring `A` is an additive map
`D : A →+ A` satisfying `D (x * y) = D x * y + x * D y`. -/
def IsDerivation (D : A →+ A) : Prop :=
  ∀ x y : A, D (x * y) = D x * y + x * D y

/-- A Jordan derivation satisfies the Leibniz rule for the Jordan product
`x ∘ y = x*y + y*x`. -/
def IsJordanDerivation (D : A →+ A) : Prop :=
  ∀ x y : A, D (jordanProduct x y) =
    jordanProduct (D x) y + jordanProduct x (D y)

/-- A Lie derivation satisfies the Leibniz rule for the commutator
`[x,y] = x*y - y*x`. -/
def IsLieDerivation (D : A →+ A) : Prop :=
  ∀ x y : A, D (commutator x y) =
    commutator (D x) y + commutator x (D y)

/-- A local derivation: an additive map which at every element agrees with
some derivation. -/
def IsLocalDerivation (D : A →+ A) : Prop :=
  ∀ x : A, ∃ Dx : A →+ A, IsDerivation Dx ∧ D x = Dx x

/-- A 2-local derivation (not assumed additive): an arbitrary map which at
every pair of elements agrees with some derivation. -/
def IsTwoLocalDerivation (D : A → A) : Prop :=
  ∀ x y : A, ∃ Dx : A →+ A, IsDerivation Dx ∧ D x = Dx x ∧ D y = Dx y

/-- The inner derivation `x ↦ a * x - x * a`. -/
def innerDerivation (a : A) : A →+ A :=
  AddMonoidHom.mk' (fun x => a * x - x * a) fun x y => by noncomm_ring

@[simp] theorem innerDerivation_apply (a x : A) : innerDerivation a x = a * x - x * a := rfl

/-- An additive map is an inner derivation if it is `innerDerivation a`. -/
def IsInnerDerivation (D : A →+ A) : Prop :=
  ∃ a : A, D = innerDerivation a

/-! ## Basic tying lemmas for derivations -/

/-- Every derivation is a Jordan derivation. -/
theorem isJordanDerivation_of_isDerivation {D : A →+ A} (hD : IsDerivation D) :
    IsJordanDerivation D := by
  intro x y
  simp only [jordanProduct, map_add, hD x y, hD y x]
  abel

/-- Every derivation is a Lie derivation. -/
theorem isLieDerivation_of_isDerivation {D : A →+ A} (hD : IsDerivation D) :
    IsLieDerivation D := by
  intro x y
  simp only [commutator, map_sub, hD x y, hD y x]
  abel

/-- Every derivation is a local derivation. -/
theorem isLocalDerivation_of_isDerivation {D : A →+ A} (hD : IsDerivation D) :
    IsLocalDerivation D :=
  fun _ => ⟨D, hD, rfl⟩

/-- Every derivation, viewed as a bare map, is a 2-local derivation. -/
theorem isTwoLocalDerivation_of_isDerivation {D : A →+ A} (hD : IsDerivation D) :
    IsTwoLocalDerivation (fun x => D x) :=
  fun _ _ => ⟨D, hD, rfl, rfl⟩

/-- An additive 2-local derivation is a local derivation. -/
theorem isLocalDerivation_of_isTwoLocalDerivation {D : A →+ A}
    (hD : IsTwoLocalDerivation (fun x => D x)) : IsLocalDerivation D := by
  intro x
  obtain ⟨Dx, hdx, hx, -⟩ := hD x x
  exact ⟨Dx, hdx, hx⟩

/-- Every inner derivation is a derivation. -/
theorem isDerivation_of_isInnerDerivation {D : A →+ A} (hD : IsInnerDerivation D) :
    IsDerivation D := by
  obtain ⟨a, rfl⟩ := hD
  intro x y
  simp only [innerDerivation, AddMonoidHom.mk'_apply]
  noncomm_ring

theorem innerDerivation_isDerivation (a : A) : IsDerivation (innerDerivation a) :=
  isDerivation_of_isInnerDerivation ⟨a, rfl⟩

/-- Every inner derivation is also Jordan, Lie and local. -/
theorem innerDerivation_isJordanDerivation (a : A) : IsJordanDerivation (innerDerivation a) :=
  isJordanDerivation_of_isDerivation (innerDerivation_isDerivation a)

theorem innerDerivation_isLieDerivation (a : A) : IsLieDerivation (innerDerivation a) :=
  isLieDerivation_of_isDerivation (innerDerivation_isDerivation a)

theorem innerDerivation_isLocalDerivation (a : A) : IsLocalDerivation (innerDerivation a) :=
  isLocalDerivation_of_isDerivation (innerDerivation_isDerivation a)

theorem isDerivation_zero : IsDerivation (0 : A →+ A) := by
  intro x y
  simp

theorem IsTwoLocalDerivation.map_zero {D : A → A} (hD : IsTwoLocalDerivation D) :
    D 0 = 0 := by
  obtain ⟨d, hd, h0, -⟩ := hD 0 0
  rw [h0]
  exact d.map_zero

/-- The defect of the Leibniz rule of `D` at `(x, y)`: `D(xy) - D(x)y - xD(y)`. -/
def associatorDefect (D : A →+ A) (x y : A) : A :=
  D (x * y) - D x * y - x * D y

/-- The associator defect of a Lie derivation is symmetric. This is the
associator lemma `lem:assoc-symm` of `lean/LieDerivations.lean`
(`Research.LieDerivations.assoc_symm`). -/
theorem associatorDefect_symm {D : A →+ A} (hL : IsLieDerivation D) (x y : A) :
    associatorDefect D x y = associatorDefect D y x := by
  have key := hL x y
  simp only [commutator, map_sub] at key
  have step : (D (x * y) - D (y * x)) -
      ((D x * y - y * D x) + (x * D y - D y * x)) = 0 := by
    rw [key, sub_self]
  have rearr : associatorDefect D x y - associatorDefect D y x =
      (D (x * y) - D (y * x)) -
        ((D x * y - y * D x) + (x * D y - D y * x)) := by
    simp only [associatorDefect]
    abel
  have hsub : associatorDefect D x y - associatorDefect D y x = 0 := by
    rw [rearr, step]
  exact sub_eq_zero.mp hsub

/-- In a 2-torsion-free ring, a Lie derivation which is a Jordan derivation is a
derivation. The converse is `isJordanDerivation_of_isDerivation`. Mirrors
`Research.LieDerivations.isDerivation_iff_isJordanDerivation`. -/
theorem isDerivation_of_isLieDerivation_and_isJordanDerivation {D : A →+ A}
    (hL : IsLieDerivation D) (hJ : IsJordanDerivation D)
    (htf : ∀ a : A, a + a = 0 → a = 0) : IsDerivation D := by
  intro x y
  have hJxy := hJ x y
  simp only [jordanProduct, map_add] at hJxy
  have hsymm := associatorDefect_symm hL x y
  have hdouble : associatorDefect D x y + associatorDefect D x y = 0 := by
    have expand :
        associatorDefect D x y + associatorDefect D x y =
          (D (x * y) + D (y * x)) -
            ((D x * y + y * D x) + (x * D y + D y * x))
            + (associatorDefect D x y - associatorDefect D y x) := by
      simp only [associatorDefect]
      abel
    rw [expand, hJxy, sub_self, hsymm, sub_self, add_zero]
  have hzero : associatorDefect D x y = 0 := htf _ hdouble
  simp only [associatorDefect] at hzero
  have hz : D (x * y) - (D x * y + x * D y) = 0 := by
    rwa [sub_sub] at hzero
  exact sub_eq_zero.mp hz

/-- In a 2-torsion-free ring, for a Lie derivation `D`, being a derivation is
equivalent to being a Jordan derivation. -/
theorem isDerivation_iff_isJordanDerivation_of_isLieDerivation {D : A →+ A}
    (hL : IsLieDerivation D) (htf : ∀ a : A, a + a = 0 → a = 0) :
    IsDerivation D ↔ IsJordanDerivation D := by
  constructor
  · intro hD x y
    simp only [jordanProduct, map_add, hD x y, hD y x]
    abel
  · intro hJ
    exact isDerivation_of_isLieDerivation_and_isJordanDerivation hL hJ htf

/-! ## Commuting and centralizing maps -/

/-- A map is commuting if each value commutes with its argument. -/
def IsCommutingMap (f : A → A) : Prop :=
  ∀ x : A, f x * x = x * f x

/-- A map is centralizing if each commutator `[f(x), x]` lies in the center. -/
def IsCentralizingMap (f : A → A) : Prop :=
  ∀ x : A, commutator (f x) x ∈ Set.center A

/-- Every commuting map is centralizing. -/
theorem isCentralizingMap_of_isCommutingMap {f : A → A} (hf : IsCommutingMap f) :
    IsCentralizingMap f := by
  intro x
  have hx : commutator (f x) x = 0 := by
    simp only [commutator, sub_eq_zero]
    exact hf x
  rw [hx]
  exact Set.zero_mem_center

/-- In particular a commuting derivation is centralizing. -/
theorem isCentralizingMap_of_commuting_derivation {D : A →+ A}
    (hD : IsCommutingMap (fun x => D x)) : IsCentralizingMap (fun x => D x) :=
  isCentralizingMap_of_isCommutingMap hD

/-! ## Biderivations -/

/-- An associative biderivation is a biadditive map which is a derivation in
each argument. -/
structure IsBiderivation (B : A → A → A) : Prop where
  map_add_left : ∀ x₁ x₂ y : A, B (x₁ + x₂) y = B x₁ y + B x₂ y
  map_add_right : ∀ x y₁ y₂ : A, B x (y₁ + y₂) = B x y₁ + B x y₂
  leibniz_left : ∀ x₁ x₂ y : A, B (x₁ * x₂) y = B x₁ y * x₂ + x₁ * B x₂ y
  leibniz_right : ∀ x y₁ y₂ : A, B x (y₁ * y₂) = B x y₁ * y₂ + y₁ * B x y₂

/-- A symmetric biderivation is a biderivation with `B x y = B y x`. -/
def IsSymmetricBiderivation (B : A → A → A) : Prop :=
  IsBiderivation B ∧ ∀ x y : A, B x y = B y x

/-- A Lie biderivation (for `A` as a Lie ring under the commutator) is a
biadditive map which is a Lie derivation in each argument. -/
structure IsLieBiderivation (B : A → A → A) : Prop where
  map_add_left : ∀ x₁ x₂ y : A, B (x₁ + x₂) y = B x₁ y + B x₂ y
  map_add_right : ∀ x y₁ y₂ : A, B x (y₁ + y₂) = B x y₁ + B x y₂
  leibniz_left : ∀ x₁ x₂ y : A,
    B (commutator x₁ x₂) y = commutator (B x₁ y) x₂ + commutator x₁ (B x₂ y)
  leibniz_right : ∀ x y₁ y₂ : A,
    B x (commutator y₁ y₂) = commutator (B x y₁) y₂ + commutator y₁ (B x y₂)

/-- A symmetric Lie biderivation. -/
def IsSymmetricLieBiderivation (B : A → A → A) : Prop :=
  IsLieBiderivation B ∧ ∀ x y : A, B x y = B y x

/-- From an additive map `f`, build an additive homomorphism from a biadditive
slice. -/
def addHomOfAdd {f : A → A} (h : ∀ x y : A, f (x + y) = f x + f y) : A →+ A where
  toFun := f
  map_add' := h
  map_zero' := by
    have h0 := h 0 0
    simpa using h0.symm

/-- Fixing the second variable of a biderivation gives a derivation. -/
def leftSlice (B : A → A → A) (hB : IsBiderivation B) (y : A) : A →+ A :=
  addHomOfAdd (f := fun x => B x y) (fun x₁ x₂ => hB.map_add_left x₁ x₂ y)

/-- Fixing the first variable of a biderivation gives a derivation. -/
def rightSlice (B : A → A → A) (hB : IsBiderivation B) (x : A) : A →+ A :=
  addHomOfAdd (f := fun y => B x y) (fun y₁ y₂ => hB.map_add_right x y₁ y₂)

theorem IsBiderivation.isDerivation_left {B : A → A → A} (hB : IsBiderivation B) (y : A) :
    IsDerivation (leftSlice B hB y) := by
  intro x₁ x₂
  exact hB.leibniz_left x₁ x₂ y

theorem IsBiderivation.isDerivation_right {B : A → A → A} (hB : IsBiderivation B) (x : A) :
    IsDerivation (rightSlice B hB x) := by
  intro y₁ y₂
  exact hB.leibniz_right x y₁ y₂

/-- Linearization of a commuting additive map: `[f(x), y] = [x, f(y)]`. -/
theorem commutator_f_eq_of_commuting {f : A →+ A} (hf : IsCommutingMap (fun x => f x))
    (x y : A) : commutator (f x) y = commutator x (f y) := by
  have hx : commutator (f x) x = 0 := by
    simp only [commutator, sub_eq_zero]; exact hf x
  have hy : commutator (f y) y = 0 := by
    simp only [commutator, sub_eq_zero]; exact hf y
  have hxy : commutator (f (x + y)) (x + y) = 0 := by
    simp only [commutator, sub_eq_zero]; exact hf (x + y)
  have hxy' : commutator (f x + f y) (x + y) = 0 := by
    simpa only [map_add] using hxy
  have key : commutator (f x) y + commutator (f y) x = 0 := by
    have expand : commutator (f x + f y) (x + y) =
        commutator (f x) x + commutator (f y) y + (commutator (f x) y + commutator (f y) x) := by
      simp only [commutator]
      noncomm_ring
    rw [expand, hx, hy] at hxy'
    simpa using hxy'
  have hneg : commutator (f x) y = - commutator (f y) x := by
    exact eq_neg_of_add_eq_zero_left key
  rw [hneg]
  simp only [commutator]
  noncomm_ring

/-- An additive commuting map `f` gives the inner biderivation
`(x, y) ↦ [f(x), y]`. -/
def biderivationOfCommutingMap (f : A →+ A) : A → A → A :=
  fun x y => commutator (f x) y

theorem biderivationOfCommutingMap_isBiderivation {f : A →+ A}
    (hf : IsCommutingMap (fun x => f x)) :
    IsBiderivation (biderivationOfCommutingMap f) where
  map_add_left := by
    intro x₁ x₂ y
    simp only [biderivationOfCommutingMap, map_add, commutator]
    noncomm_ring
  map_add_right := by
    intro x y₁ y₂
    simp only [biderivationOfCommutingMap, commutator]
    noncomm_ring
  leibniz_left := by
    intro x₁ x₂ y
    simp only [biderivationOfCommutingMap]
    rw [commutator_f_eq_of_commuting hf (x₁ * x₂) y,
        commutator_f_eq_of_commuting hf x₁ y,
        commutator_f_eq_of_commuting hf x₂ y]
    simp only [commutator]
    noncomm_ring
  leibniz_right := by
    intro x y₁ y₂
    simp only [biderivationOfCommutingMap, commutator]
    noncomm_ring

/-- The commutator `(x,y) ↦ [x,y]` is a Lie biderivation. -/
theorem commutator_isLieBiderivation : IsLieBiderivation (fun x y : A => commutator x y) where
  map_add_left := by intro x₁ x₂ y; simp only [commutator]; noncomm_ring
  map_add_right := by intro x y₁ y₂; simp only [commutator]; noncomm_ring
  leibniz_left := by
    intro x₁ x₂ y
    simp only [commutator]
    noncomm_ring
  leibniz_right := by
    intro x y₁ y₂
    simp only [commutator]
    noncomm_ring

/-- If derivations `D₁, D₂` have central values, then
`B(x,y) = D₁(x) * D₂(y)` is an associative biderivation. -/
theorem biderivationOfCentralDerivations_isBiderivation {D₁ D₂ : A →+ A}
    (hD₁ : IsDerivation D₁) (hD₂ : IsDerivation D₂)
    (hc₁ : ∀ x : A, D₁ x ∈ Set.center A) (hc₂ : ∀ x : A, D₂ x ∈ Set.center A) :
    IsBiderivation (fun x y : A => D₁ x * D₂ y) where
  map_add_left := by
    intro x₁ x₂ y
    simp only [map_add, add_mul]
  map_add_right := by
    intro x y₁ y₂
    simp only [map_add, mul_add]
  leibniz_left := by
    intro x₁ x₂ y
    rw [hD₁ x₁ x₂, add_mul, mul_assoc (D₁ x₁) x₂ (D₂ y)]
    have hcomm : x₂ * D₂ y = D₂ y * x₂ := ((hc₂ y).comm x₂).eq.symm
    rw [hcomm, ← mul_assoc, mul_assoc x₁ (D₁ x₂) (D₂ y)]
  leibniz_right := by
    intro x y₁ y₂
    rw [hD₂ y₁ y₂, mul_add, ← mul_assoc (D₁ x) (D₂ y₁) y₂]
    have hcomm : D₁ x * y₁ = y₁ * D₁ x := ((hc₁ x).comm y₁).eq
    rw [← mul_assoc (D₁ x) y₁ (D₂ y₂), hcomm, mul_assoc y₁ (D₁ x) (D₂ y₂)]

/-- A single derivation with central values gives a biderivation. -/
theorem biderivationOfCentralDerivation_isBiderivation {D : A →+ A}
    (hD : IsDerivation D) (hc : ∀ x : A, D x ∈ Set.center A) :
    IsBiderivation (fun x y : A => D x * D y) :=
  biderivationOfCentralDerivations_isBiderivation hD hD hc hc

/-- A commuting derivation gives a biderivation via `(x,y) ↦ [D(x), y]`. -/
theorem biderivationOfCommutingDerivation_isBiderivation {D : A →+ A}
    (hD : IsCommutingMap (fun x => D x)) :
    IsBiderivation (biderivationOfCommutingMap D) :=
  biderivationOfCommutingMap_isBiderivation hD

end Ring

section CommRing

variable {A : Type*} [CommRing A]

/-- On a commutative ring every derivation gives a biderivation
`B(x,y) = D(x) * D(y)`. -/
theorem biderivation_of_derivation_of_commRing {D : A →+ A}
    (hD : IsDerivation D) : IsBiderivation (fun x y : A => D x * D y) := by
  have hc : ∀ x : A, D x ∈ Set.center A := by
    intro x
    constructor
    · intro a; exact mul_comm _ _
    · intro a b; simp [mul_assoc]
    · intro a b; simp [mul_assoc]
  exact biderivationOfCentralDerivations_isBiderivation hD hD hc hc

end CommRing



section ZPDDefs

variable {F A : Type*} [Field F] [Ring A] [Algebra F A]

/-- A (not necessarily unital) associative algebra `A` over a field `F` is
**zero product determined** (zpd) if every bilinear functional `φ : A × A → F`
vanishing on products `x * y = 0` is of the form `φ(x,y) = τ(x*y)` for a linear
functional `τ`. -/
def IsZeroProductDetermined : Prop :=
  ∀ φ : A →ₗ[F] A →ₗ[F] F,
    (∀ x y : A, x * y = 0 → φ x y = 0) →
    ∃ τ : A →ₗ[F] F, ∀ x y : A, φ x y = τ (x * y)

/-- A **zero Jordan product determined** (zJpd) algebra: every bilinear
functional vanishing on pairs with `x ∘ y = x*y + y*x = 0` is of the form
`φ(x,y) = τ(x∘y)`. -/
def IsZeroJordanProductDetermined : Prop :=
  ∀ φ : A →ₗ[F] A →ₗ[F] F,
    (∀ x y : A, x * y + y * x = 0 → φ x y = 0) →
    ∃ τ : A →ₗ[F] F, ∀ x y : A, φ x y = τ (x * y + y * x)

end ZPDDefs

section ZPDRingDefs

variable {A : Type*} [Ring A]

/-- The ring version of zero product determination (Brešar, Zero Product
Determined Algebras, Definition 2.1): every biadditive map `φ : A × A → A`
vanishing on zero products is `φ(x,y) = T(x*y)` for an additive map `T`. -/
def IsZeroProductDeterminedRing (A : Type*) [Ring A] : Prop :=
  ∀ φ : A → A → A,
    (∀ x₁ x₂ y : A, φ (x₁ + x₂) y = φ x₁ y + φ x₂ y) →
    (∀ x y₁ y₂ : A, φ x (y₁ + y₂) = φ x y₁ + φ x y₂) →
    (∀ x y : A, x * y = 0 → φ x y = 0) →
    ∃ T : A →+ A, ∀ x y : A, φ x y = T (x * y)

/-- The Jordan-product analogue of `IsZeroProductDeterminedRing`. -/
def IsZeroJordanProductDeterminedRing (A : Type*) [Ring A] : Prop :=
  ∀ φ : A → A → A,
    (∀ x₁ x₂ y : A, φ (x₁ + x₂) y = φ x₁ y + φ x₂ y) →
    (∀ x y₁ y₂ : A, φ x (y₁ + y₂) = φ x y₁ + φ x y₂) →
    (∀ x y : A, x * y + y * x = 0 → φ x y = 0) →
    ∃ T : A →+ A, ∀ x y : A, φ x y = T (x * y + y * x)

end ZPDRingDefs

section ZPDComm

variable {F A : Type*} [Field F] [CommRing A] [Algebra F A]

private lemma jordan_eq_two_smul (x y : A) :
    x * y + y * x = (2 : F) • (x * y) := by
  rw [mul_comm y x, Algebra.smul_def, map_ofNat]
  simp [two_mul]

/-- Over a commutative algebra of characteristic not 2, zJpd implies zpd. -/
theorem isZeroProductDetermined_of_isZeroJordanProductDetermined
    (h2 : (2 : F) ≠ 0)
    (hJ : IsZeroJordanProductDetermined (F := F) (A := A)) :
    IsZeroProductDetermined (F := F) (A := A) := by
  intro φ hφ
  have hφJ : ∀ x y : A, x * y + y * x = 0 → φ x y = 0 := by
    intro x y hxy
    apply hφ
    have h2smul : (2 : F) • (x * y) = 0 := by
      rw [← jordan_eq_two_smul (F := F) (A := A) x y]
      exact hxy
    have := congrArg (fun z => (2 : F)⁻¹ • z) h2smul
    simpa [smul_smul, inv_mul_cancel₀ h2] using this
  obtain ⟨τ, hτ⟩ := hJ φ hφJ
  refine ⟨(2 : F) • τ, ?_⟩
  intro x y
  calc
    φ x y = τ (x * y + y * x) := hτ x y
    _ = τ ((2 : F) • (x * y)) := by rw [jordan_eq_two_smul (F := F) (A := A) x y]
    _ = (2 : F) • τ (x * y) := by rw [map_smul]
    _ = ((2 : F) • τ) (x * y) := by rw [LinearMap.smul_apply]

/-- Over a commutative algebra of characteristic not 2, zpd implies zJpd. -/
theorem isZeroJordanProductDetermined_of_isZeroProductDetermined
    (h2 : (2 : F) ≠ 0)
    (hZ : IsZeroProductDetermined (F := F) (A := A)) :
    IsZeroJordanProductDetermined (F := F) (A := A) := by
  intro φ hφ
  have hφZ : ∀ x y : A, x * y = 0 → φ x y = 0 := by
    intro x y hxy
    apply hφ
    rw [mul_comm y x, hxy, add_zero]
  obtain ⟨τ, hτ⟩ := hZ φ hφZ
  refine ⟨(2 : F)⁻¹ • τ, ?_⟩
  intro x y
  calc
    φ x y = τ (x * y) := hτ x y
    _ = (2 : F)⁻¹ • ((2 : F) • τ (x * y)) := by
      rw [smul_smul, inv_mul_cancel₀ h2, one_smul]
    _ = (2 : F)⁻¹ • τ ((2 : F) • (x * y)) := by rw [map_smul]
    _ = ((2 : F)⁻¹ • τ) (x * y + y * x) := by
      rw [LinearMap.smul_apply, jordan_eq_two_smul (F := F) (A := A) x y]

end ZPDComm



/-! ## Functional identities and d-free sets -/

section FunctionalIdentities

variable {A : Type*} [Ring A]

/-- Tuples of elements of `R ⊆ A` indexed by all coordinates other than `i`. -/
abbrev TupleExcept (R : Set A) {m : ℕ} (i : Fin m) : Type _ :=
  ({k : Fin m // k ≠ i} → R)

/-- Tuples of elements of `R ⊆ A` indexed by all coordinates other than `i` and `j`. -/
abbrev TupleExcept₂ (R : Set A) {m : ℕ} (i j : Fin m) : Type _ :=
  ({k : Fin m // k ≠ i ∧ k ≠ j} → R)

/-- Restrict a tuple to the coordinates other than `i`. -/
def coordErase {R : Set A} {m : ℕ} (x : Fin m → R) (i : Fin m) : TupleExcept R i :=
  fun k => x k

/-- Restrict a tuple to the coordinates other than `i` and `j`. -/
def coordErase₂ {R : Set A} {m : ℕ} (x : Fin m → R) (i j : Fin m) :
    TupleExcept₂ R i j :=
  fun k => x k

/-- The sum in a basic functional identity of degree `m`:
`∑_{i∈I} E_i(x^{im}) x_i + ∑_{j∈J} x_j F_j(x^{jm})`. -/
def fiSum {R : Set A} {m : ℕ} (I J : Finset (Fin m))
    (E F : ∀ i : Fin m, TupleExcept R i → A) (x : Fin m → R) : A :=
  (∑ i ∈ I, E i (coordErase x i) * (x i : A)) +
    (∑ j ∈ J, (x j : A) * F j (coordErase x j))

/-- The basic functional identity (3.1) on a subset `R ⊆ A`. -/
def IsFunctionalIdentity (R : Set A) {m : ℕ} (I J : Finset (Fin m))
    (E F : ∀ i : Fin m, TupleExcept R i → A) : Prop :=
  ∀ x : Fin m → R, fiSum I J E F x = 0

/-- The basic central functional identity (3.2) on a subset `R ⊆ A`. -/
def IsCentralFunctionalIdentity (R : Set A) {m : ℕ} (I J : Finset (Fin m))
    (E F : ∀ i : Fin m, TupleExcept R i → A) : Prop :=
  ∀ x : Fin m → R, fiSum I J E F x ∈ Set.center A

/-- A standard solution (3.3) of the basic functional identities of degree `m`.
The diagonal values `p i i` are normalized to `0`, which makes the sums over
`J` and `I` in (3.3) valid without filters (the source defines `p i j` only for
`i ≠ j`; extending by `0` is harmless). -/
def IsStandardSolution (R : Set A) {m : ℕ} (I J : Finset (Fin m))
    (E F : ∀ i : Fin m, TupleExcept R i → A) : Prop :=
  ∃ (p : ∀ i j : Fin m, TupleExcept₂ R i j → A)
    (lam : ∀ i : Fin m, TupleExcept R i → A),
      (∀ i : Fin m, p i i = 0) ∧
      (∀ k : Fin m, ∀ t : TupleExcept R k, lam k t ∈ Set.center A) ∧
      (∀ k : Fin m, k ∈ I ∪ J → k ∉ I ∩ J → lam k = fun _ => 0) ∧
      (∀ i : Fin m, i ∈ I → ∀ x : Fin m → R,
        E i (coordErase x i) =
          (∑ j ∈ J, (x j : A) * p i j (coordErase₂ x i j))
            + lam i (coordErase x i)) ∧
      (∀ j : Fin m, j ∈ J → ∀ x : Fin m → R,
        F j (coordErase x j) =
          - (∑ i ∈ I, p i j (coordErase₂ x i j) * (x i : A))
            - lam j (coordErase x j))

/-- `R` is a `d`-free subset of the unital ring `A` (Definition 3.5 of
Bresar, Functional identities and their applications, Bull. Math. Sci. 2023):
for every `m ≥ 1` and `I,J ⊆ {1,...,m}`, the basic FI (3.1) of degree `m` with
`max |I| |J| ≤ d` has only standard solutions, and the central FI (3.2) with
`max |I| |J| ≤ d - 1` has only standard solutions. -/
def IsDFreeSubset (R : Set A) (d : ℕ) : Prop :=
  R.Nonempty ∧ 1 ≤ d ∧
    ∀ ⦃m : ℕ⦄, 1 ≤ m → ∀ (I J : Finset (Fin m)),
      (max I.card J.card ≤ d →
        ∀ E F, IsFunctionalIdentity R I J E F → IsStandardSolution R I J E F) ∧
      (max I.card J.card ≤ d - 1 →
        ∀ E F, IsCentralFunctionalIdentity R I J E F → IsStandardSolution R I J E F)

/-- A ring `A` is `d`-free if `A` is a `d`-free subset of itself. -/
def IsDFreeRing (A : Type*) [Ring A] (d : ℕ) : Prop :=
  IsDFreeSubset (Set.univ : Set A) d

/-- The lambda sums over `I` and `J` cancel when `λ_k` is central and zero off `I ∩ J`. -/
theorem sum_central_mul_eq_sum_mul_central {m : ℕ} (I J : Finset (Fin m))
    (x : Fin m → A) (lam : Fin m → A)
    (hcentral : ∀ k, lam k ∈ Set.center A)
    (hzero : ∀ k, k ∈ I ∪ J → k ∉ I ∩ J → lam k = 0) :
    (∑ i ∈ I, lam i * x i) = ∑ j ∈ J, x j * lam j := by
  calc
    (∑ i ∈ I, lam i * x i) = ∑ i ∈ I ∩ J, lam i * x i := by
      symm
      apply Finset.sum_subset Finset.inter_subset_left
      intro i hiI hi
      have hnot : i ∉ I ∩ J := hi
      rw [hzero i (Finset.mem_union_left J hiI) hnot, zero_mul]
    _ = ∑ i ∈ I ∩ J, x i * lam i := by
      apply Finset.sum_congr rfl
      intro i hi
      have hc := hcentral i
      exact ((Set.mem_center_iff.mp hc).comm (x i)).eq
    _ = ∑ j ∈ J, x j * lam j := by
      apply Finset.sum_subset Finset.inter_subset_right
      intro j hjJ hj
      have hnot : j ∉ I ∩ J := hj
      rw [hzero j (Finset.mem_union_right I hjJ) hnot, mul_zero]

/-- The double sums in a standard solution cancel. -/
theorem standard_terms_sum_eq_zero {m : ℕ} (I J : Finset (Fin m))
    (x : Fin m → A) (p : Fin m → Fin m → A) (lam : Fin m → A)
    (hcentral : ∀ k, lam k ∈ Set.center A)
    (hzero : ∀ k, k ∈ I ∪ J → k ∉ I ∩ J → lam k = 0) :
    (∑ i ∈ I, ((∑ j ∈ J, x j * p i j) + lam i) * x i) +
      (∑ j ∈ J, x j * (-(∑ i ∈ I, p i j * x i) - lam j)) = 0 := by
  simp only [add_mul, Finset.sum_add_distrib, Finset.sum_mul, mul_sub, mul_neg,
    Finset.mul_sum, Finset.sum_sub_distrib, Finset.sum_neg_distrib, mul_assoc]
  rw [Finset.sum_comm]
  rw [sum_central_mul_eq_sum_mul_central I J x lam hcentral hzero]
  abel

/-- Every standard solution indeed satisfies the functional identity (3.1)
(and hence also the central identity (3.2)). -/
theorem IsStandardSolution.isFunctionalIdentity {R : Set A} {m : ℕ}
    {I J : Finset (Fin m)} {E F : ∀ i : Fin m, TupleExcept R i → A}
    (h : IsStandardSolution R I J E F) : IsFunctionalIdentity R I J E F := by
  rcases h with ⟨p, lam, hp, hlamC, hlam0, hE, hF⟩
  intro x
  unfold fiSum
  calc
    (∑ i ∈ I, E i (coordErase x i) * (x i : A)) +
          ∑ j ∈ J, (x j : A) * F j (coordErase x j) =
        (∑ i ∈ I, ((∑ j ∈ J, (x j : A) * p i j (coordErase₂ x i j)) +
            lam i (coordErase x i)) * (x i : A)) +
          ∑ j ∈ J, (x j : A) *
            (-(∑ i ∈ I, p i j (coordErase₂ x i j) * (x i : A)) -
              lam j (coordErase x j)) := by
      congr 1
      · apply Finset.sum_congr rfl
        intro i hi
        rw [hE i hi x]
      · apply Finset.sum_congr rfl
        intro j hj
        rw [hF j hj x]
    _ = 0 := by
      apply standard_terms_sum_eq_zero I J (fun k => (x k : A))
        (fun i j => p i j (coordErase₂ x i j)) (fun k => lam k (coordErase x k))
      · intro k
        exact hlamC k (coordErase x k)
      · intro k hk hnot
        have hzero := hlam0 k hk hnot
        exact congrFun hzero (coordErase x k)

theorem IsStandardSolution.isCentralFunctionalIdentity {R : Set A} {m : ℕ}
    {I J : Finset (Fin m)} {E F : ∀ i : Fin m, TupleExcept R i → A}
    (h : IsStandardSolution R I J E F) : IsCentralFunctionalIdentity R I J E F := by
  intro x
  rw [h.isFunctionalIdentity x]
  exact Set.zero_mem_center

theorem IsDFreeSubset.mono {R : Set A} {d d' : ℕ} (hd' : 1 ≤ d') (hdd : d' ≤ d)
    (h : IsDFreeSubset R d) : IsDFreeSubset R d' := by
  refine ⟨h.1, hd', ?_⟩
  intro m hm I J
  have hboth := h.2.2 hm I J
  constructor
  · intro hle
    exact hboth.1 (le_trans hle hdd)
  · intro hle
    exact hboth.2 (le_trans hle (Nat.sub_le_sub_right hdd 1))

theorem IsDFreeRing.mono {A : Type*} [Ring A] {d d' : ℕ} (hd' : 1 ≤ d') (hdd : d' ≤ d)
    (h : IsDFreeRing A d) : IsDFreeRing A d' :=
  IsDFreeSubset.mono hd' hdd h

end FunctionalIdentities



/-! ## Axiom checks -/

#print axioms isJordanDerivation_of_isDerivation
#print axioms isLieDerivation_of_isDerivation
#print axioms isLocalDerivation_of_isDerivation
#print axioms isTwoLocalDerivation_of_isDerivation
#print axioms isLocalDerivation_of_isTwoLocalDerivation
#print axioms innerDerivation_isJordanDerivation
#print axioms innerDerivation_isLieDerivation
#print axioms innerDerivation_isLocalDerivation
#print axioms isDerivation_zero
#print axioms IsTwoLocalDerivation.map_zero
#print axioms sum_central_mul_eq_sum_mul_central
#print axioms standard_terms_sum_eq_zero
#print axioms isDerivation_of_isInnerDerivation
#print axioms innerDerivation_isDerivation
#print axioms associatorDefect_symm
#print axioms isDerivation_of_isLieDerivation_and_isJordanDerivation
#print axioms isDerivation_iff_isJordanDerivation_of_isLieDerivation
#print axioms isCentralizingMap_of_isCommutingMap
#print axioms isCentralizingMap_of_commuting_derivation
#print axioms commutator_f_eq_of_commuting
#print axioms IsBiderivation.isDerivation_left
#print axioms IsBiderivation.isDerivation_right
#print axioms biderivationOfCommutingMap_isBiderivation
#print axioms commutator_isLieBiderivation
#print axioms biderivationOfCentralDerivations_isBiderivation
#print axioms biderivationOfCentralDerivation_isBiderivation
#print axioms biderivationOfCommutingDerivation_isBiderivation
#print axioms biderivation_of_derivation_of_commRing
#print axioms isZeroProductDetermined_of_isZeroJordanProductDetermined
#print axioms isZeroJordanProductDetermined_of_isZeroProductDetermined
#print axioms IsStandardSolution.isFunctionalIdentity
#print axioms IsStandardSolution.isCentralFunctionalIdentity
#print axioms IsDFreeSubset.mono
#print axioms IsDFreeRing.mono

end BresarDerivations
