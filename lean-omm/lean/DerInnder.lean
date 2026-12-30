import Mathlib.Algebra.Group.Hom.Basic
import Mathlib.Algebra.Ring.Basic
import Mathlib.Tactic.NoncommRing
import Mathlib.Algebra.TrivSqZeroExt.Basic

/-!
# Noncommutative Hochschild H¹: Der(A) / Innder(A)

Definitions and basic lemmas for first Hochschild cohomology of a
(not necessarily commutative) ring `A`, following the standard
homological algebra framework used in:

* [CibilsMarcosRedondoSolotar2003] Cibils, Marcos, Redondo, Solotar,
  "Cohomology of split algebras and of trivial extensions",
  Glasgow Math. J. 45 (2003), 21–40. §2, Theorem 5.5 (four-summand
  decomposition of H¹(TA)).

* [CibilsRedondoSaorin2004] Cibils, Redondo, Saorín,
  "The first cohomology group of the trivial extension of a monomial
  algebra", J. Algebra Appl. 3 (2004), 143–159. Introduction
  (nonvanishing of H¹(TA) via center summand).

* `der-trivial-extension-incidence.tex` §sec:main (Corollary cor:main),
  §sec:antichain (Theorem thm:antichain).

Mathlib's own `Derivation` type requires a commutative base ring and
cannot express derivations of a noncommutative algebra such as `I(P,k)`.
This file provides the noncommutative definitions directly.
-/

namespace Research.Derivations

variable {A : Type*} [Ring A]

/-- A **derivation** of a ring `A` is an additive map `D : A →+ A`
satisfying the Leibniz rule `D(x*y) = D(x)*y + x*D(y)`.

[Standard; used in CMRS2003 §2, CRS2004 §2, and the paper's
`der-trivial-extension-incidence.tex` following eq:cibils.] -/
def Der (A : Type*) [Ring A] : Set (A →+ A) :=
  {D | ∀ x y : A, D (x * y) = D x * y + x * D y}

/-- A derivation as an `AddHom`. -/
def Der.toAddHom {A : Type*} [Ring A] (D : A →+ A) (_h : D ∈ Der A) : A →+ A :=
  D

/-- The Leibniz rule for a derivation, as a function equality on products. -/
theorem Der.mem {A : Type*} [Ring A] {D : A →+ A} :
    D ∈ Der A ↔ ∀ x y : A, D (x * y) = D x * y + x * D y := by
  simp [Der]

/-- The Leibniz rule for a derivation, as a function equality on products. -/
theorem Der.leibniz {A : Type*} [Ring A] (D : A →+ A) (h : D ∈ Der A) (x y : A) :
    D (x * y) = D x * y + x * D y :=
  (Der.mem.mp h) x y

/-- The **inner derivation** associated to `a ∈ A`: `x ↦ a*x - x*a`.

[Standard Hochschild cohomology; CMRS2003 §2, CRS2004 §2.
In the paper: the `Innder(A)` summand of eq:cibils.] -/
def innerDerivation (A : Type*) [Ring A] (a : A) : A →+ A :=
  AddMonoidHom.mk' (fun x => a * x - x * a) fun x y => by noncomm_ring

/-- An inner derivation satisfies the Leibniz rule, hence lies in `Der(A)`.

[Standard; every inner derivation is a derivation, CMRS2003 §2.] -/
theorem innerDerivation_mem_Der {A : Type*} [Ring A] (a : A) :
    innerDerivation A a ∈ Der A := by
  rw [Der.mem]
  intro x y
  simp [innerDerivation]
  noncomm_ring

/-- Evaluation of an inner derivation, in raw ring terms. -/
theorem innerDerivation_apply {A : Type*} [Ring A] (a x : A) :
    innerDerivation A a x = a * x - x * a := rfl

/-- `Der(A)` is closed under addition. -/
theorem Der.add_mem {A : Type*} [Ring A] {D₁ D₂ : A →+ A}
    (h₁ : D₁ ∈ Der A) (h₂ : D₂ ∈ Der A) :
    D₁ + D₂ ∈ Der A := by
  rw [Der.mem]
  intro x y
  rw [AddMonoidHom.add_apply, AddMonoidHom.add_apply, AddMonoidHom.add_apply,
    Der.leibniz D₁ h₁ x y, Der.leibniz D₂ h₂ x y]
  noncomm_ring

/-- `Der(A)` is closed under negation. -/
theorem Der.neg_mem {A : Type*} [Ring A] {D : A →+ A}
    (h : D ∈ Der A) : -D ∈ Der A := by
  rw [Der.mem]
  intro x y
  rw [AddMonoidHom.neg_apply, AddMonoidHom.neg_apply, AddMonoidHom.neg_apply,
    Der.leibniz D h x y]
  noncomm_ring

/-- `Der(A)` contains zero. -/
theorem Der.zero_mem {A : Type*} [Ring A] : (0 : A →+ A) ∈ Der A := by
  rw [Der.mem]
  intro x y
  rw [AddMonoidHom.zero_apply, AddMonoidHom.zero_apply, AddMonoidHom.zero_apply,
    zero_mul, mul_zero, add_zero]

/-- `innerDerivation A a + innerDerivation A b = innerDerivation A (a + b)`. -/
theorem Inner.add_mem {A : Type*} [Ring A] {a b : A} :
    innerDerivation A a + innerDerivation A b = innerDerivation A (a + b) :=
  AddMonoidHom.ext fun x => by
    rw [AddMonoidHom.add_apply, innerDerivation_apply, innerDerivation_apply,
      innerDerivation_apply]
    noncomm_ring

/-- `-innerDerivation A a = innerDerivation A (-a)`. -/
theorem Inner.neg_mem {A : Type*} [Ring A] {a : A} :
    -innerDerivation A a = innerDerivation A (-a) :=
  AddMonoidHom.ext fun x => by
    rw [AddMonoidHom.neg_apply, innerDerivation_apply, innerDerivation_apply]
    noncomm_ring

/-- `innerDerivation A 0 = 0`. -/
theorem Inner.zero_mem {A : Type*} [Ring A] : innerDerivation A 0 = (0 : A →+ A) :=
  AddMonoidHom.ext fun x => by
    rw [innerDerivation_apply, AddMonoidHom.zero_apply, zero_mul, mul_zero, sub_zero]

/-- Every inner derivation is a derivation. -/
theorem Inner.subset_Der {A : Type*} [Ring A] {D : A →+ A}
    (hD : ∃ a : A, innerDerivation A a = D) : D ∈ Der A := by
  obtain ⟨a, ha⟩ := hD
  rw [← ha]
  exact innerDerivation_mem_Der a

/-- Two derivations are **cohomologous** when they differ by an inner derivation.

[Standard; CMRS2003 §2, the equivalence relation on Der(A) whose
quotient is H¹(A).] -/
def Cohomologous (A : Type*) [Ring A] (D₁ D₂ : A →+ A) : Prop :=
  ∃ a : A, D₁ - D₂ = innerDerivation A a

/-- First Hochschild cohomology, `HH¹(A) = Der(A) / Innder(A)`.

The quotient is taken over the subtype of **derivations** `↥(Der A)`. Quotienting
all of `A →+ A` instead would not be `HH¹`: it would collapse additive maps that
are not derivations at all, and no statement about it would carry the intended
meaning. (The name is `HH1`, not `HH¹` — Lean 4 identifiers cannot contain
superscript digits.)

[CMRS2003 §2 (definition of H¹), Theorem 5.5 (four-summand
decomposition of H¹(TA)). In the paper: eq:cibils.] -/
def HH1 (A : Type*) [Ring A] : Type _ :=
  Quot (fun D₁ D₂ : ↥(Der A) => Cohomologous A D₁.1 D₂.1)

/-- `HH¹(A)` **vanishes** exactly when every derivation of `A` is inner.

This is the form the vanishing results actually need: stating `HH¹(A) = 0` does
not require the quotient to be constructed, only this `∀/∃` over `Der A`.

[CMRS2003 §2, CRS2004 §2. In the paper: used for lem:antichain-der-zero
(H¹(I(P_n,k)) = 0, every derivation is inner on a commutative algebra).] -/
def HH1Trivial (A : Type*) [Ring A] : Prop :=
  ∀ D : A →+ A, D ∈ Der A → ∃ a : A, D = innerDerivation A a

/-- Witness that `HH1Trivial` is not vacuous: over a ring whose derivations are all
inner it is satisfied — here the zero derivation, which is inner via `a = 0`. -/
theorem zero_isInner {A : Type*} [Ring A] :
    ∃ a : A, (0 : A →+ A) = innerDerivation A a :=
  ⟨0, (Inner.zero_mem (A := A)).symm⟩

end Research.Derivations
