import Mathlib.Algebra.Group.Hom.Basic
import Mathlib.Algebra.Ring.Basic
import Mathlib.Tactic.Abel

/-!
General (not `M_n(r)`-specific) lemma from the `lie-inflated-algebras` paper
(the Lie-derivation analogue of Jia–Han, *Jordan derivations of inflated
algebras*, Comm. Algebra 2026, `[[JiaHan2026]]`): the "associator" of a Lie
derivation is symmetric, and consequently, in a 2-torsion-free ring, a Lie
derivation is a derivation iff it is a Jordan derivation.

This file is deliberately algebra-agnostic (`A` is any, possibly
noncommutative, `Ring`): the argument is pure additive-group bookkeeping and
never uses commutativity of `*`, so it needs no scaffolding for the inflated
algebra `M_n(r)` itself (see `formalization-debt.md` for why the `M_n(r)`
-specific theorems of this project are not yet formalized).
-/

namespace Research.LieDerivations

variable {A : Type*} [Ring A]

/-- `D : A →+ A` is a **Lie derivation** if it satisfies the Leibniz rule
with respect to the commutator `[f, g] = f * g - g * f`. -/
def IsLieDerivation (D : A →+ A) : Prop :=
  ∀ f g : A, D (f * g - g * f) = (D f * g - g * D f) + (f * D g - D g * f)

/-- `D : A →+ A` is a **Jordan derivation** if it satisfies the Leibniz rule
with respect to the Jordan product `f ∘ g = f * g + g * f`. -/
def IsJordanDerivation (D : A →+ A) : Prop :=
  ∀ f g : A, D (f * g + g * f) = (D f * g + f * D g) + (D g * f + g * D f)

/-- `D : A →+ A` is a **derivation** (ordinary Leibniz rule on `f * g`). -/
def IsDerivation (D : A →+ A) : Prop :=
  ∀ f g : A, D (f * g) = D f * g + f * D g

/-- The **associator** of `D` at `(f, g)`: the defect of the ordinary
Leibniz rule at this one ordered pair. `D` is a derivation iff this
vanishes for every `f, g`. -/
def assoc (D : A →+ A) (f g : A) : A := D (f * g) - D f * g - f * D g

/-- **Lemma `lem:assoc-symm`.** The associator of a Lie derivation is
symmetric: `assoc D f g = assoc D g f`. Pure additive-group rearrangement
of the Lie-derivation identity; no commutativity of `*` is used. -/
theorem assoc_symm {D : A →+ A} (hD : IsLieDerivation D) (f g : A) :
    assoc D f g = assoc D g f := by
  have key := hD f g
  rw [map_sub] at key
  have step : D (f * g) - D f * g - f * D g - (D (g * f) - D g * f - g * D f) = 0 := by
    have goal_eq :
        D (f * g) - D f * g - f * D g - (D (g * f) - D g * f - g * D f)
          = (D (f * g) - D (g * f)) - ((D f * g - g * D f) + (f * D g - D g * f)) := by
      abel
    rw [goal_eq, key, sub_self]
  unfold assoc
  exact sub_eq_zero.mp step

/-- Half of `cor:der-iff-jordan`, true with no hypothesis on `D` beyond
additivity: a derivation is always a Jordan derivation. -/
theorem isJordanDerivation_of_isDerivation {D : A →+ A} (hD : IsDerivation D) :
    IsJordanDerivation D := by
  intro f g
  rw [map_add, hD f g, hD g f]

/-- **Corollary `cor:der-iff-jordan`.** In a 2-torsion-free ring
(`htf : ∀ a, a + a = 0 → a = 0`, the additive form of `char ≠ 2`), a Lie
derivation is a derivation iff it is a Jordan derivation. -/
theorem isDerivation_iff_isJordanDerivation {D : A →+ A} (hD : IsLieDerivation D)
    (htf : ∀ a : A, a + a = 0 → a = 0) :
    IsDerivation D ↔ IsJordanDerivation D := by
  constructor
  · exact isJordanDerivation_of_isDerivation
  · intro hJ
    intro f g
    have hJfg := hJ f g
    rw [map_add] at hJfg
    -- hJfg : D (f*g) + D (g*f) = (Df*g + f*Dg) + (Dg*f + g*Df)
    have hsymm : D (f * g) - D f * g - f * D g = D (g * f) - D g * f - g * D f := by
      have := assoc_symm hD f g
      unfold assoc at this
      exact this
    -- hsymm : D(f*g) - Df*g - f*Dg = D(g*f) - Dg*f - g*Df
    have hdouble : (D (f * g) - D f * g - f * D g) + (D (f * g) - D f * g - f * D g) = 0 := by
      have expand :
          (D (f * g) - D f * g - f * D g) + (D (f * g) - D f * g - f * D g)
            = (D (f * g) + D (g * f)) - ((D f * g + f * D g) + (D g * f + g * D f))
              + ((D (f * g) - D f * g - f * D g) - (D (g * f) - D g * f - g * D f)) := by
        abel
      rw [expand, hJfg, sub_self, hsymm, sub_self, add_zero]
    have hzero : D (f * g) - D f * g - f * D g = 0 := htf _ hdouble
    have hzero' : D (f * g) - (D f * g + f * D g) = 0 := by rw [← sub_sub]; exact hzero
    exact sub_eq_zero.mp hzero'

end Research.LieDerivations
