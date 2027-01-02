import Mathlib
import BresarDerivations.Basic
import LieDerivations
import DerInnder

/-!
# BD-29: the nonzero hypothesis in Proposition 4.1 cannot be removed

Formalization of the paper `papers/bd29-prop-41.tex` (v1, 2027-01-01):
* Definition 1.1 (`def:fzpd`): `IsFZPD`
* Definition 2.1 (`def:pi`): `polynomialIdentities` (the space `PI_m(A)`)
* Proposition `prop:source` (Proposition 4.1 of Bajuk--Brešar--Fagundes--Ioppolo 2024):
  `prop_source`
* Lemma `lem:traceless-products`: `lem_traceless_products`
* Lemma `lem:zero-sets`: `lem_zero_sets`
* Lemma `lem:tensor-criterion`: `lem_tensor_criterion`
* Theorem `thm:fzpd-certificate`: `thm_fzpd_certificate`
* Theorem `thm:prop41-counterexample`: `thm_prop41_counterexample`

The field `F₄` is the explicit computable field `F4` (`F₂[ω]/(ω²+ω+1)`),
`A = Matrix (Fin 2) (Fin 2) F4`, and the certificate of 252 zeros with sparse
triangular coordinate forms is kernel-checked by `rfl` in 16-row blocks.
-/

open scoped BigOperators TensorProduct

set_option maxHeartbeats 0
set_option maxRecDepth 1000000
set_option linter.unusedSimpArgs false
set_option linter.unusedTactic false
set_option linter.unreachableTactic false

namespace BresarDerivations.BD29


universe u v w

variable {F : Type u} {A : Type v} {X : Type w}

/-- A formal multilinear polynomial of degree `m`: one coefficient for each
ordering of the `m` distinct variables.  This is deliberately not a quotient by
polynomial identities. -/
abbrev FormalMLPoly (F : Type u) (m : ℕ) := Equiv.Perm (Fin m) → F

/-- The formal monomial with coefficient one at the permutation `σ`. -/
def formalMonomial {F : Type u} [Zero F] [One F] {m : ℕ} [DecidableEq (Equiv.Perm (Fin m))]
    (σ : Equiv.Perm (Fin m)) : FormalMLPoly F m :=
  Pi.single σ 1

section Evaluation

variable [Field F] [Ring A] [Algebra F A] {m : ℕ}

/-- Evaluation of a formal multilinear polynomial.  The sum is in the module of
multilinear maps, so multilinearity is automatic, including for noncommutative `A`. -/
noncomputable def evalML (p : FormalMLPoly F m) : (Fin m → A) →ₘₗ[F] A :=
  ∑ σ : Equiv.Perm (Fin m),
    (p σ) • (MultilinearMap.mkPiAlgebraFin F m A).domDomCongr σ

@[simp] theorem evalML_apply (p : FormalMLPoly F m) (x : Fin m → A) :
    evalML p x = ∑ σ : Equiv.Perm (Fin m),
      (p σ) • (List.ofFn fun i => x (σ i)).prod := by
  classical
  simp [evalML, MultilinearMap.domDomCongr_apply]

@[simp] theorem evalML_zero : evalML (A := A) (0 : FormalMLPoly F m) = 0 := by
  ext x
  simp only [evalML_apply, Pi.zero_apply, zero_smul, Finset.sum_const_zero, MultilinearMap.zero_apply]

@[simp] theorem evalML_add (p q : FormalMLPoly F m) :
    evalML (A := A) (p + q) = evalML p + evalML q := by
  ext x
  simp [add_smul, Finset.sum_add_distrib]

@[simp] theorem evalML_smul (c : F) (p : FormalMLPoly F m) :
    evalML (A := A) (c • p) = c • evalML p := by
  ext x
  simp only [evalML_apply, Pi.smul_apply, smul_eq_mul, smul_apply]
  rw [Finset.smul_sum]
  apply Finset.sum_congr rfl
  intro σ _
  rw [mul_smul]

/-- **Definition 1.1 (`def:fzpd`)**: `A` is `f`-zero product determined if every
`m`-linear functional vanishing on the zeros of `f` factors through `f`. -/
def IsFZPD (f : FormalMLPoly F m) : Prop :=
  ∀ φ : (Fin m → A) →ₘₗ[F] F,
    (∀ x : Fin m → A, evalML f x = 0 → φ x = 0) →
      ∃ τ : A →ₗ[F] F, ∀ x : Fin m → A, φ x = τ (evalML f x)

/-- **Definition 2.1 (`def:pi`)**: the space `PI_m(A)` of formal multilinear
polynomials of degree `m` that vanish on every tuple in `A^m`. -/
def polynomialIdentities : Submodule F (FormalMLPoly F m) where
  carrier := {p | ∀ x : Fin m → A, evalML p x = 0}
  zero_mem' := by
    intro x
    simp only [evalML_apply, Pi.zero_apply, zero_smul, Finset.sum_const_zero, MultilinearMap.zero_apply]
  add_mem' := by
    intro p q hp hq x
    change evalML (p + q) x = 0
    rw [evalML_add]
    simp [hp x, hq x]
  smul_mem' := by
    intro c p hp x
    change evalML (c • p) x = 0
    rw [evalML_smul]
    simp [hp x]

end Evaluation

/-- The tuple `(a, 1, ..., 1)` of length `n + 1`. -/
def singleTuple {A : Type v} [One A] {n : ℕ} (a : A) : Fin (n + 1) → A :=
  Function.update (fun _ => 1) 0 a

@[simp] theorem singleTuple_zero {A : Type v} [One A] {n : ℕ} (a : A) :
    singleTuple (n := n) a 0 = a := by
  classical
  simp [singleTuple]

@[simp] theorem singleTuple_of_ne {A : Type v} [One A] {n : ℕ} (a : A) {i : Fin (n + 1)}
    (hi : i ≠ 0) : singleTuple a i = 1 := by
  classical
  simp [singleTuple, Function.update, hi]

lemma list_prod_singleTuple {A : Type v} [Monoid A] {n : ℕ} (a : A)
    (σ : Equiv.Perm (Fin (n + 1))) :
    (List.ofFn fun i => singleTuple a (σ i)).prod = a := by
  classical
  rw [List.ofFn_eq_map]
  let j : Fin (n + 1) := σ.symm 0
  have hj : σ j = 0 := σ.apply_symm_apply 0
  have hcount : (List.finRange (n + 1)).count j = 1 :=
    List.count_eq_one_of_mem (List.nodup_finRange _) (List.mem_finRange j)
  rw [List.prod_map_eq_pow_single j (fun i => singleTuple a (σ i)) (by
    intro i hij _
    have hσ : σ i ≠ 0 := by
      intro h
      apply hij
      apply σ.injective
      rw [h, hj]
    exact singleTuple_of_ne a hσ), hcount, pow_one]
  simp [j, singleTuple]

@[simp] theorem evalML_ones [Field F] [Ring A] [Algebra F A] {m : ℕ}
    (p : FormalMLPoly F m) :
    evalML p (fun _ : Fin m => (1 : A)) = (∑ σ : Equiv.Perm (Fin m), p σ) • (1 : A) := by
  classical
  rw [evalML_apply, Finset.sum_smul]
  apply Finset.sum_congr rfl
  intro σ _
  simp only [List.ofFn_const, List.prod_replicate, one_pow]

@[simp] theorem evalML_singleTuple [Field F] [Ring A] [Algebra F A] {n : ℕ}
    (p : FormalMLPoly F (n + 1)) (a : A) :
    evalML p (singleTuple a) = evalML p (fun _ : Fin (n + 1) => (1 : A)) * a := by
  classical
  rw [evalML_apply, evalML_ones, smul_mul_assoc, one_mul, Finset.sum_smul]
  apply Finset.sum_congr rfl
  intro σ _
  rw [list_prod_singleTuple]

@[simp] theorem evalML_sub [Field F] [Ring A] [Algebra F A] {m : ℕ}
    (p q : FormalMLPoly F m) :
    evalML (A := A) (p - q) = evalML p - evalML q := by
  ext x
  simp [sub_smul, Finset.sum_sub_distrib]

section TensorEvaluation

variable [Field F] [Ring A] [Algebra F A] {m : ℕ}

/-- The `m`-fold tensor power, with its canonical pure tensors. -/
abbrev TensorML (F : Type u) [CommSemiring F] (A : Type v) [AddCommMonoid A] [Module F A]
    (m : ℕ) := ⨂[F] (_ : Fin m), A

/-- Linearisation of formal-polynomial evaluation on the tensor power. -/
noncomputable def evalLinear (f : FormalMLPoly F m) : TensorML F A m →ₗ[F] A :=
  PiTensorProduct.lift (evalML (A := A) f)

@[simp] theorem evalLinear_tprod (f : FormalMLPoly F m) (x : Fin m → A) :
    evalLinear f (PiTensorProduct.tprod F x) = evalML f x := by
  exact PiTensorProduct.lift.tprod x

end TensorEvaluation

section Factorisation

variable [Field F] [Ring A] [Algebra F A] [AddCommGroup X] [Module F X] {m : ℕ}

/-- The A-valued (more generally, vector-valued) factorisation lemma following
from scalar f-zpd by separating points with linear functionals. -/
theorem exists_linearMap_comp_evalML_of_isFZPD {f : FormalMLPoly F m}
    (hf : IsFZPD (A := A) f) (Φ : (Fin m → A) →ₘₗ[F] X)
    (hΦ : ∀ x : Fin m → A, evalML (A := A) f x = 0 → Φ x = 0) :
    ∃ T : A →ₗ[F] X, ∀ x : Fin m → A, Φ x = T (evalML (A := A) f x) := by
  classical
  let Flin : TensorML F A m →ₗ[F] A := evalLinear f
  let Φlin : TensorML F A m →ₗ[F] X := PiTensorProduct.lift Φ
  have key : ∀ ℓ : X →ₗ[F] F, ∃ τ : A →ₗ[F] F, ℓ.comp Φlin = τ.comp Flin := by
    intro ℓ
    obtain ⟨τ, hτ⟩ := hf (ℓ.compMultilinearMap Φ) (by
      intro x hx
      simpa using congrArg ℓ (hΦ x hx))
    refine ⟨τ, ?_⟩
    apply PiTensorProduct.ext
    ext x
    simpa only [LinearMap.compMultilinearMap_apply, LinearMap.coe_comp,
      Function.comp_apply, Φlin, Flin, evalLinear, PiTensorProduct.lift.tprod] using hτ x
  have kerle : LinearMap.ker Flin ≤ LinearMap.ker Φlin := by
    intro z hz
    rw [LinearMap.mem_ker] at hz ⊢
    rw [← Module.eval_apply_eq_zero_iff F (Φlin z)]
    ext ℓ
    obtain ⟨τ, hτ⟩ := key ℓ
    have h := LinearMap.congr_fun hτ z
    simpa [Flin, hz] using h
  let Fr : TensorML F A m →ₗ[F] Flin.range := Flin.rangeRestrict
  have hFr : Function.Surjective Fr := by
    rw [← LinearMap.range_eq_top]
    exact Flin.range_rangeRestrict
  have kerle' : LinearMap.ker Fr ≤ LinearMap.ker Φlin := by
    rw [show LinearMap.ker Fr = LinearMap.ker Flin from Flin.ker_rangeRestrict]
    exact kerle
  let T₀ : Flin.range →ₗ[F] X := (Fr.liftOfSurjective hFr) ⟨Φlin, kerle'⟩
  obtain ⟨T, hT⟩ := LinearMap.exists_extend T₀
  refine ⟨T, fun x => ?_⟩
  calc
    Φ x = Φlin (PiTensorProduct.tprod F x) := by simp [Φlin]
    _ = T₀ (Fr (PiTensorProduct.tprod F x)) := by
      symm
      exact LinearMap.equivOfSurjective_apply hFr kerle'
    _ = T (Fr (PiTensorProduct.tprod F x) : A) := by
      have h := LinearMap.congr_fun hT (Fr (PiTensorProduct.tprod F x))
      exact h.symm
    _ = T (evalML f x) := by
      have hvalue : (Fr (PiTensorProduct.tprod F x) : A) = evalML (A := A) f x := by
        change Flin (PiTensorProduct.tprod F x) = evalML (A := A) f x
        simpa only [Flin] using evalLinear_tprod (A := A) f x
      rw [hvalue]

end Factorisation

section SourceProposition

variable [Field F] [Ring A] [Algebra F A] {n : ℕ}

/-- Proposition 4.1 of Bajuk--Brešar--Fagundes--Ioppolo, with the essential
nonzero hypothesis `f(1, ..., 1) ≠ 0`.  The degree is written `n + 1` because
the proof evaluates at `(a, 1, ..., 1)`. -/
theorem prop_source {f g : FormalMLPoly F (n + 1)}
    (hzero : ∀ x : Fin (n + 1) → A, evalML f x = 0 → evalML g x = 0)
    (hf : IsFZPD (A := A) f)
    (hne : evalML f (fun _ : Fin (n + 1) => (1 : A)) ≠ 0) :
    ∃ lam : F, ∃ h : FormalMLPoly F (n + 1),
      h ∈ polynomialIdentities (A := A) (m := n + 1) ∧ g = lam • f + h := by
  classical
  obtain ⟨T, hT⟩ := exists_linearMap_comp_evalML_of_isFZPD (X := A) hf (evalML g)
    (fun x hx => hzero x hx)
  let c : F := ∑ σ : Equiv.Perm (Fin (n + 1)), f σ
  let d : F := ∑ σ : Equiv.Perm (Fin (n + 1)), g σ
  have hc : c ≠ 0 := by
    intro hc
    apply hne
    rw [evalML_ones]
    change c • (1 : A) = 0
    rw [hc, zero_smul]
  have hsingle (a : A) : d • a = c • T a := by
    have h := hT (singleTuple (n := n) a)
    rw [evalML_singleTuple, evalML_singleTuple, evalML_ones, evalML_ones] at h
    change (d • (1 : A)) * a = T ((c • (1 : A)) * a) at h
    simpa only [smul_mul_assoc, one_mul, map_smul] using h
  have hT_smul (a : A) : T a = (d * c⁻¹) • a := by
    have h := congrArg (fun z : A => c⁻¹ • z) (hsingle a)
    simpa [smul_smul, hc, mul_comm] using h.symm
  let hpoly : FormalMLPoly F (n + 1) := g - (d * c⁻¹) • f
  have hpoly_mem : hpoly ∈ polynomialIdentities (A := A) (m := n + 1) := by
    intro x
    change evalML hpoly x = 0
    dsimp only [hpoly]
    rw [evalML_sub, evalML_smul]
    change evalML g x - (d * c⁻¹) • evalML f x = 0
    rw [hT x, hT_smul]
    exact sub_self _
  refine ⟨d * c⁻¹, hpoly, hpoly_mem, ?_⟩
  dsimp only [hpoly]
  abel

end SourceProposition


/-! ## An explicit field of order four -/

/-- `z, o, w, q` represent `0, 1, ω, ω+1`, where `ω² = ω+1`. -/
inductive F4 where
  | z | o | w | q
  deriving DecidableEq, Fintype, Repr

namespace F4

def add : F4 → F4 → F4
  | .z, b => b
  | .o, .z => .o | .o, .o => .z | .o, .w => .q | .o, .q => .w
  | .w, .z => .w | .w, .o => .q | .w, .w => .z | .w, .q => .o
  | .q, .z => .q | .q, .o => .w | .q, .w => .o | .q, .q => .z

def mul : F4 → F4 → F4
  | .z, _ => .z
  | _, .z => .z
  | .o, b => b
  | .w, .o => .w | .w, .w => .q | .w, .q => .o
  | .q, .o => .q | .q, .w => .o | .q, .q => .w

def neg (a : F4) : F4 := a
def inv : F4 → F4
  | .z => .z | .o => .o | .w => .q | .q => .w

instance : Zero F4 := ⟨.z⟩
instance : One F4 := ⟨.o⟩
instance : Add F4 := ⟨add⟩
instance : Mul F4 := ⟨mul⟩
instance : Neg F4 := ⟨neg⟩
instance : Inv F4 := ⟨inv⟩

/-- The minimal field axioms are tiny finite checks (at most 64 cases). -/
instance : Field F4 := Field.ofMinimalAxioms F4
  (by decide) (by decide) (by decide) (by decide) (by decide) (by decide)
  (by decide) (by decide) (by decide) ⟨.z, .o, by decide⟩

theorem card : Fintype.card F4 = 4 := rfl
theorem char_two : (2 : F4) = 0 := by decide
theorem neg_eq_self (a : F4) : -a = a := by revert a; decide
theorem add_self (a : F4) : a + a = 0 := by revert a; decide
theorem w_sq : w * w = q := rfl
theorem w_add_one : w + 1 = q := rfl

end F4

abbrev A4 := Matrix (Fin 2) (Fin 2) F4

/-! ## The traceless-product identity and equal zero sets (items 4 and 5) -/

section MatrixLemmas

variable {F : Type*} [Field F]

abbrev M2 (F : Type*) [Field F] := Matrix (Fin 2) (Fin 2) F

/-- The commutator polynomial evaluation, reusing the shared foundation. -/
def comm {F : Type*} [Field F] (a b : M2 F) : M2 F :=
  BresarDerivations.commutator a b

/-- `f = [x₁,x₂][x₃,x₄]`. -/
def f {F : Type*} [Field F] (a b c d : M2 F) : M2 F := comm a b * comm c d

/-- `g = [x₃,x₄][x₁,x₂]`. -/
def g {F : Type*} [Field F] (a b c d : M2 F) : M2 F := comm c d * comm a b

@[simp] theorem comm_apply (a b : M2 F) : comm a b = a * b - b * a := rfl
@[simp] theorem f_apply (a b c d : M2 F) : f a b c d = comm a b * comm c d := rfl
@[simp] theorem g_apply (a b c d : M2 F) : g a b c d = comm c d * comm a b := rfl

theorem trace_comm (a b : M2 F) : Matrix.trace (comm a b) = 0 := by
  simp [comm, BresarDerivations.commutator, Matrix.trace, Matrix.mul_apply,
    Fin.sum_univ_two]
  ring

theorem trace_mul_swap (a b : M2 F) :
    Matrix.trace (a * b) = Matrix.trace (b * a) := by
  simp [Matrix.trace, Matrix.mul_apply, Fin.sum_univ_two]
  ring

/-- **Lemma `lem:traceless-products`**. -/
theorem lem_traceless_products (u v : M2 F)
    (hu : Matrix.trace u = 0) (hv : Matrix.trace v = 0) :
    u * v + v * u = (Matrix.trace (u * v)) • (1 : M2 F) := by
  have hu' : u 1 1 = -u 0 0 := by
    have h := hu
    simp [Matrix.trace, Fin.sum_univ_two] at h
    exact eq_neg_of_add_eq_zero_right h
  have hv' : v 1 1 = -v 0 0 := by
    have h := hv
    simp [Matrix.trace, Fin.sum_univ_two] at h
    exact eq_neg_of_add_eq_zero_right h
  funext i j
  fin_cases i <;> fin_cases j <;>
    simp [Matrix.mul_apply, Matrix.add_apply, Matrix.smul_apply, Matrix.one_apply,
      Matrix.trace, Fin.sum_univ_two, hu', hv'] <;> ring

/-- Function-level form of **Lemma `lem:zero-sets`**. -/
theorem lem_zero_sets_comm (a b c d : M2 F) : f a b c d = 0 ↔ g a b c d = 0 := by
  have h := lem_traceless_products (comm a b) (comm c d)
    (trace_comm a b) (trace_comm c d)
  have hswap : Matrix.trace (comm c d * comm a b) =
      Matrix.trace (comm a b * comm c d) :=
    trace_mul_swap _ _
  constructor
  · intro hf
    change comm a b * comm c d = 0 at hf
    rw [hf] at h
    change comm c d * comm a b = 0
    simpa using h
  · intro hg
    change comm c d * comm a b = 0 at hg
    have htr : Matrix.trace (comm a b * comm c d) = 0 := by
      rw [← hswap, hg]
      simp only [Matrix.trace_zero]
    rw [hg, htr] at h
    change comm a b * comm c d = 0
    simpa using h

end MatrixLemmas

/-! ## The tensor criterion (item 6), in the formal-polynomial API -/

section TensorCriterion

variable {F : Type*} {A : Type*} [Field F] [Ring A] [Algebra F A] {m : ℕ}

/-- Pure tensors coming from zeros of a formal multilinear polynomial. -/
def zeroPureTensors (f : FormalMLPoly F m) : Set (TensorML F A m) :=
  {z | ∃ x : Fin m → A, z = PiTensorProduct.tprod F x ∧ evalML f x = 0}

/-- `S` in the paper: the span of the pure tensors of zeros of `f`. -/
def zeroSpan (f : FormalMLPoly F m) : Submodule F (TensorML F A m) :=
  Submodule.span F (zeroPureTensors (A := A) f)

theorem zeroSpan_le_ker_evalLinear (f : FormalMLPoly F m) :
    zeroSpan (A := A) f ≤ LinearMap.ker (evalLinear (A := A) f) := by
  rw [zeroSpan, Submodule.span_le]
  rintro z ⟨x, rfl, hx⟩
  change evalLinear (A := A) f (PiTensorProduct.tprod F x) = 0
  rw [evalLinear_tprod, hx]

/-- General form of the tensor criterion, for an arbitrary algebra and degree. -/
theorem lem_tensor_criterion_general (f : FormalMLPoly F m) :
    IsFZPD (A := A) f ↔ zeroSpan (A := A) f = LinearMap.ker (evalLinear (A := A) f) := by
  classical
  let Flin : TensorML F A m →ₗ[F] A := evalLinear f
  let S : Submodule F (TensorML F A m) := zeroSpan f
  have hS : S ≤ LinearMap.ker Flin := zeroSpan_le_ker_evalLinear f
  change IsFZPD (A := A) f ↔ S = LinearMap.ker Flin
  constructor
  · intro hf
    rw [← Subspace.dualAnnihilator_inj]
    apply le_antisymm
    · intro Φ hΦ
      rw [Submodule.mem_dualAnnihilator] at hΦ ⊢
      let φ : (Fin m → A) →ₘₗ[F] F := Φ.compMultilinearMap (PiTensorProduct.tprod F)
      have hφ : ∀ x : Fin m → A, evalML f x = 0 → φ x = 0 := by
        intro x hx
        apply hΦ
        change PiTensorProduct.tprod F x ∈ zeroSpan (A := A) f
        apply Submodule.subset_span
        exact ⟨x, rfl, hx⟩
      obtain ⟨τ, hτ⟩ := hf φ hφ
      have hPhi : Φ = Flin.dualMap τ := by
        apply PiTensorProduct.ext
        ext x
        simpa only [φ, Flin, MultilinearMap.compLinearMap_apply,
          LinearMap.compMultilinearMap_apply, LinearMap.dualMap_apply,
          LinearMap.coe_comp, Function.comp_apply, evalLinear,
          PiTensorProduct.lift.tprod] using hτ x
      intro z hz
      rw [hPhi]
      change Flin z = 0 at hz
      simp [LinearMap.dualMap_apply, hz]
    · exact Subspace.dualAnnihilator_le_dualAnnihilator_iff.mpr hS
  · intro hEq φ hφ
    let Φ : TensorML F A m →ₗ[F] F := PiTensorProduct.lift φ
    have hle : S ≤ LinearMap.ker Φ := by
      change zeroSpan (A := A) f ≤ LinearMap.ker Φ
      rw [zeroSpan, Submodule.span_le]
      rintro z ⟨x, rfl, hx⟩
      change Φ (PiTensorProduct.tprod F x) = 0
      simp [Φ, hφ x hx]
    have hΦ : Φ ∈ (LinearMap.ker Flin).dualAnnihilator := by
      rw [← hEq]
      rw [Submodule.mem_dualAnnihilator]
      intro z hz
      exact hle hz
    rw [← LinearMap.range_dualMap_eq_dualAnnihilator_ker Flin] at hΦ
    obtain ⟨τ, hτ⟩ := hΦ
    refine ⟨τ, fun x => ?_⟩
    have h := LinearMap.congr_fun hτ (PiTensorProduct.tprod F x)
    simpa only [Flin, Φ, LinearMap.dualMap_apply, LinearMap.coe_comp,
      Function.comp_apply, evalLinear, PiTensorProduct.lift.tprod] using h.symm

end TensorCriterion




/-- The formal multilinear polynomial `f = [x₁,x₂][x₃,x₄]` of degree 4. -/
def polyF (F : Type*) [Field F] : FormalMLPoly F 4 :=
  formalMonomial 1 - formalMonomial (Equiv.swap 0 1) - formalMonomial (Equiv.swap 2 3)
    + formalMonomial (Equiv.swap 0 1 * Equiv.swap 2 3)

/-- The formal multilinear polynomial `g = [x₃,x₄][x₁,x₂]` of degree 4. -/
def polyG (F : Type*) [Field F] : FormalMLPoly F 4 :=
  formalMonomial (Equiv.swap 0 2 * Equiv.swap 1 3)
    - formalMonomial (Equiv.swap 2 3 * (Equiv.swap 0 2 * Equiv.swap 1 3))
    - formalMonomial (Equiv.swap 0 1 * (Equiv.swap 0 2 * Equiv.swap 1 3))
    + formalMonomial (Equiv.swap 0 1 * Equiv.swap 2 3 * (Equiv.swap 0 2 * Equiv.swap 1 3))

lemma evalML_formalMonomial {F : Type*} [Field F] {A : Type*} [Ring A] [Algebra F A] {m : ℕ}
    (σ : Equiv.Perm (Fin m)) (x : Fin m → A) :
    evalML (A := A) (formalMonomial (F := F) σ) x = (List.ofFn fun i => x (σ i)).prod := by
  classical
  simp [formalMonomial, evalML_apply, Pi.single_apply]

lemma evalML_formalMonomial_four {F : Type*} [Field F] {A : Type*} [Ring A] [Algebra F A]
    (σ : Equiv.Perm (Fin 4)) (x : Fin 4 → A) :
    evalML (A := A) (formalMonomial (F := F) σ) x = x (σ 0) * x (σ 1) * x (σ 2) * x (σ 3) := by
  rw [evalML_formalMonomial]
  simp [mul_assoc]

lemma evalML_sub_apply {F : Type*} [Field F] {A : Type*} [Ring A] [Algebra F A] {m : ℕ}
    (p q : FormalMLPoly F m) (x : Fin m → A) :
    evalML (A := A) (p - q) x = evalML p x - evalML q x := by
  rw [evalML_sub]; rfl

lemma evalML_add_apply {F : Type*} [Field F] {A : Type*} [Ring A] [Algebra F A] {m : ℕ}
    (p q : FormalMLPoly F m) (x : Fin m → A) :
    evalML (A := A) (p + q) x = evalML p x + evalML q x := by
  rw [evalML_add]; rfl


@[simp] lemma pf1_0 : ((1 : Equiv.Perm (Fin 4)) 0) = 0 := by decide
@[simp] lemma pf1_1 : ((1 : Equiv.Perm (Fin 4)) 1) = 1 := by decide
@[simp] lemma pf1_2 : ((1 : Equiv.Perm (Fin 4)) 2) = 2 := by decide
@[simp] lemma pf1_3 : ((1 : Equiv.Perm (Fin 4)) 3) = 3 := by decide
@[simp] lemma pf01_0 : (Equiv.swap (0 : Fin 4) 1) 0 = 1 := by decide
@[simp] lemma pf01_1 : (Equiv.swap (0 : Fin 4) 1) 1 = 0 := by decide
@[simp] lemma pf01_2 : (Equiv.swap (0 : Fin 4) 1) 2 = 2 := by decide
@[simp] lemma pf01_3 : (Equiv.swap (0 : Fin 4) 1) 3 = 3 := by decide
@[simp] lemma pf23_0 : (Equiv.swap (2 : Fin 4) 3) 0 = 0 := by decide
@[simp] lemma pf23_1 : (Equiv.swap (2 : Fin 4) 3) 1 = 1 := by decide
@[simp] lemma pf23_2 : (Equiv.swap (2 : Fin 4) 3) 2 = 3 := by decide
@[simp] lemma pf23_3 : (Equiv.swap (2 : Fin 4) 3) 3 = 2 := by decide
@[simp] lemma pf0123_0 : ((Equiv.swap (0 : Fin 4) 1 * Equiv.swap 2 3 : Equiv.Perm (Fin 4))) 0 = 1 := by decide
@[simp] lemma pf0123_1 : ((Equiv.swap (0 : Fin 4) 1 * Equiv.swap 2 3 : Equiv.Perm (Fin 4))) 1 = 0 := by decide
@[simp] lemma pf0123_2 : ((Equiv.swap (0 : Fin 4) 1 * Equiv.swap 2 3 : Equiv.Perm (Fin 4))) 2 = 3 := by decide
@[simp] lemma pf0123_3 : ((Equiv.swap (0 : Fin 4) 1 * Equiv.swap 2 3 : Equiv.Perm (Fin 4))) 3 = 2 := by decide

@[simp] lemma pf23_0b : (Equiv.swap (2 : Fin 4) 3) 0 = 0 := by decide
@[simp] lemma pf13_0 : (Equiv.swap (1 : Fin 4) 3) 0 = 0 := by decide
@[simp] lemma pf13_1 : (Equiv.swap (1 : Fin 4) 3) 1 = 3 := by decide
@[simp] lemma pf13_2 : (Equiv.swap (1 : Fin 4) 3) 2 = 2 := by decide
@[simp] lemma pf13_3 : (Equiv.swap (1 : Fin 4) 3) 3 = 1 := by decide
@[simp] lemma pf02_0 : (Equiv.swap (0 : Fin 4) 2) 0 = 2 := by decide
@[simp] lemma pf02_1 : (Equiv.swap (0 : Fin 4) 2) 1 = 1 := by decide
@[simp] lemma pf02_2 : (Equiv.swap (0 : Fin 4) 2) 2 = 0 := by decide
@[simp] lemma pf02_3 : (Equiv.swap (0 : Fin 4) 2) 3 = 3 := by decide
@[simp] lemma pg0 : ((Equiv.swap (0 : Fin 4) 2 * Equiv.swap 1 3 : Equiv.Perm (Fin 4))) 0 = 2 := by decide
@[simp] lemma pg1 : ((Equiv.swap (0 : Fin 4) 2 * Equiv.swap 1 3 : Equiv.Perm (Fin 4))) 1 = 3 := by decide
@[simp] lemma pg2 : ((Equiv.swap (0 : Fin 4) 2 * Equiv.swap 1 3 : Equiv.Perm (Fin 4))) 2 = 0 := by decide
@[simp] lemma pg3 : ((Equiv.swap (0 : Fin 4) 2 * Equiv.swap 1 3 : Equiv.Perm (Fin 4))) 3 = 1 := by decide

lemma evalML_polyF_apply {F : Type*} [Field F] {A : Type*} [Ring A] [Algebra F A]
    (x : Fin 4 → A) :
    evalML (polyF F) x =
      BresarDerivations.commutator (x 0) (x 1) *
        BresarDerivations.commutator (x 2) (x 3) := by
  have h1 : evalML (A := A) (polyF F) x =
      (evalML (A:=A) (formalMonomial (F:=F) 1) x - evalML (A:=A) (formalMonomial (F:=F) (Equiv.swap 0 1)) x
        - evalML (A:=A) (formalMonomial (F:=F) (Equiv.swap 2 3)) x)
        + evalML (A:=A) (formalMonomial (F:=F) (Equiv.swap 0 1 * Equiv.swap 2 3)) x := by
    dsimp only [polyF]
    rw [evalML_add_apply, evalML_sub_apply, evalML_sub_apply]
  rw [h1, evalML_formalMonomial_four, evalML_formalMonomial_four,
    evalML_formalMonomial_four, evalML_formalMonomial_four]
  simp [Equiv.Perm.mul_apply]
  simp only [BresarDerivations.commutator, neg_one_smul, one_smul]
  noncomm_ring

lemma evalML_polyG_apply {F : Type*} [Field F] {A : Type*} [Ring A] [Algebra F A]
    (x : Fin 4 → A) :
    evalML (polyG F) x =
      BresarDerivations.commutator (x 2) (x 3) *
        BresarDerivations.commutator (x 0) (x 1) := by
  have h1 : evalML (A := A) (polyG F) x =
      (evalML (A:=A) (formalMonomial (F:=F) (Equiv.swap 0 2 * Equiv.swap 1 3)) x
        - evalML (A:=A) (formalMonomial (F:=F) (Equiv.swap 2 3 * (Equiv.swap 0 2 * Equiv.swap 1 3))) x
        - evalML (A:=A) (formalMonomial (F:=F) (Equiv.swap 0 1 * (Equiv.swap 0 2 * Equiv.swap 1 3))) x)
        + evalML (A:=A) (formalMonomial (F:=F) (Equiv.swap 0 1 * Equiv.swap 2 3 * (Equiv.swap 0 2 * Equiv.swap 1 3))) x := by
    dsimp only [polyG]
    rw [evalML_add_apply, evalML_sub_apply, evalML_sub_apply]
  rw [h1, evalML_formalMonomial_four, evalML_formalMonomial_four,
    evalML_formalMonomial_four, evalML_formalMonomial_four]
  simp [Equiv.Perm.mul_apply]
  simp only [BresarDerivations.commutator, neg_one_smul, one_smul]
  noncomm_ring


/-- **Lemma `lem:zero-sets`**: for every field `F`, the polynomials
`f = [x₁,x₂][x₃,x₄]` and `g = [x₃,x₄][x₁,x₂]` have equal zero sets on `M₂(F)`. -/
theorem lem_zero_sets {F : Type*} [Field F] (x : Fin 4 → M2 F) :
    evalML (A := M2 F) (polyF F) x = 0 ↔ evalML (A := M2 F) (polyG F) x = 0 := by
  rw [evalML_polyF_apply, evalML_polyG_apply]
  simpa [f, g, comm] using lem_zero_sets_comm (x 0) (x 1) (x 2) (x 3)

/-- **Lemma `lem:tensor-criterion`** (paper's setting `A = M₂(F)`, `f = [x₁,x₂][x₃,x₄]`):
with `F_f : A^{⊗4} → A` the linear evaluation map of `f` and `S` the span of the pure
tensors of the zeros of `f`, `A = M₂(F)` is `f`-zpd if and only if `S = ker F_f`. -/
theorem lem_tensor_criterion {F : Type*} [Field F] :
    IsFZPD (A := M2 F) (polyF F) ↔
      zeroSpan (A := M2 F) (polyF F) =
        LinearMap.ker (evalLinear (A := M2 F) (polyF F)) :=
  lem_tensor_criterion_general (polyF F)



abbrev C := Fin 4
abbrev CM := Fin 4 → C

def ca : C → C → C :=
  ![![0,1,2,3], ![1,0,3,2], ![2,3,0,1], ![3,2,1,0]]
def cm : C → C → C :=
  ![![0,0,0,0], ![0,1,2,3], ![0,2,3,1], ![0,3,1,2]]

def zM : CM := ![0,0,0,0]

def addM (x y : CM) : CM := fun i => ca (x i) (y i)
def smulM (s : C) (x : CM) : CM := fun i => cm s (x i)
def mulM (x y : CM) : CM :=
  ![ca (cm (x 0) (y 0)) (cm (x 1) (y 2)),
    ca (cm (x 0) (y 1)) (cm (x 1) (y 3)),
    ca (cm (x 2) (y 0)) (cm (x 3) (y 2)),
    ca (cm (x 2) (y 1)) (cm (x 3) (y 3))]
def commM (x y : CM) : CM := addM (mulM x y) (mulM y x)
def fM (z : Fin 4 → CM) : CM := mulM (commM (z 0) (z 1)) (commM (z 2) (z 3))

def matOfNat (n : Nat) : CM :=
  ![⟨n % 4, Nat.mod_lt _ (by norm_num)⟩, ⟨n / 4 % 4, Nat.mod_lt _ (by norm_num)⟩,
    ⟨n / 16 % 4, Nat.mod_lt _ (by norm_num)⟩, ⟨n / 64 % 4, Nat.mod_lt _ (by norm_num)⟩]

def digitBE (q : Fin 256) (s : Fin 4) : C :=
  ⟨(q.val / 4 ^ (3 - s.val)) % 4, Nat.mod_lt _ (by norm_num)⟩

def coordCode (q : Fin 256) (z : Fin 4 → CM) : C :=
  cm (cm (cm (z 0 (digitBE q 0)) (z 1 (digitBE q 1))) (z 2 (digitBE q 2)))
    (z 3 (digitBE q 3))

def formCode (supp : List (Fin 256 × C)) (z : Fin 4 → CM) : C :=
  supp.foldr (fun p acc => ca (cm p.2 (coordCode p.1 z)) acc) 0

def allFin : (n : Nat) → (Fin n → Bool) → Bool
  | 0, _ => true
  | n + 1, p => allFin n (fun i => p i.castSucc) && p (Fin.last n)

lemma allFin_spec : ∀ {n : Nat} {p : Fin n → Bool},
    allFin n p = true → ∀ i : Fin n, p i = true := by
  intro n
  induction n with
  | zero => intro p h i; exact Fin.elim0 i
  | succ n ih =>
      intro p h i
      rw [allFin] at h
      have hand : allFin n (fun j => p j.castSucc) = true ∧ p (Fin.last n) = true := by
        cases h1 : allFin n (fun j => p j.castSucc) <;>
          cases h2 : p (Fin.last n) <;> simp_all
      refine Fin.lastCases ?_ ?_ i
      · exact hand.2
      · intro j; exact ih hand.1 j

/-- The 252 zero quadruples of `research/bd29/zero_tuples_F4_M2.txt`
(encoded as four base-4 matrices each). -/
def certZeros : Fin 252 → Fin 4 → Nat :=
  ![![1,1,1,1],
    ![1,1,1,4],
    ![1,1,1,16],
    ![1,1,1,64],
    ![1,1,4,1],
    ![1,1,4,4],
    ![1,1,4,16],
    ![1,1,4,64],
    ![1,1,16,1],
    ![1,1,16,4],
    ![1,1,16,16],
    ![1,1,16,64],
    ![1,1,64,1],
    ![1,1,64,4],
    ![1,1,64,16],
    ![1,1,64,64],
    ![1,4,1,1],
    ![1,4,1,4],
    ![1,4,1,64],
    ![1,4,4,1],
    ![1,4,4,4],
    ![1,4,4,64],
    ![1,4,16,16],
    ![1,4,16,65],
    ![1,4,17,17],
    ![1,4,20,20],
    ![1,4,64,1],
    ![1,4,64,4],
    ![1,4,64,64],
    ![1,4,65,16],
    ![1,16,1,1],
    ![1,16,1,16],
    ![1,16,1,64],
    ![1,16,4,4],
    ![1,16,4,65],
    ![1,16,5,5],
    ![1,16,16,1],
    ![1,16,16,16],
    ![1,16,16,64],
    ![1,16,20,20],
    ![1,16,64,1],
    ![1,16,64,16],
    ![1,16,64,64],
    ![1,16,65,4],
    ![1,64,1,1],
    ![1,64,1,4],
    ![1,64,1,16],
    ![1,64,1,64],
    ![1,64,4,1],
    ![1,64,4,4],
    ![1,64,4,16],
    ![1,64,4,64],
    ![1,64,16,1],
    ![1,64,16,4],
    ![1,64,16,16],
    ![1,64,16,64],
    ![1,64,64,1],
    ![1,64,64,4],
    ![1,64,64,16],
    ![1,64,64,64],
    ![4,1,1,1],
    ![4,1,1,4],
    ![4,1,1,64],
    ![4,1,4,1],
    ![4,1,4,4],
    ![4,1,4,64],
    ![4,1,16,16],
    ![4,1,16,65],
    ![4,1,17,17],
    ![4,1,20,20],
    ![4,1,64,1],
    ![4,1,64,4],
    ![4,1,64,64],
    ![4,1,65,16],
    ![4,4,1,1],
    ![4,4,1,4],
    ![4,4,1,16],
    ![4,4,1,64],
    ![4,4,4,1],
    ![4,4,4,4],
    ![4,4,4,16],
    ![4,4,4,64],
    ![4,4,16,1],
    ![4,4,16,4],
    ![4,4,16,16],
    ![4,4,16,64],
    ![4,4,64,1],
    ![4,4,64,4],
    ![4,4,64,16],
    ![4,4,64,64],
    ![4,16,1,1],
    ![4,16,1,64],
    ![4,16,4,4],
    ![4,16,4,65],
    ![4,16,5,5],
    ![4,16,16,16],
    ![4,16,16,65],
    ![4,16,17,17],
    ![4,16,20,20],
    ![4,16,64,1],
    ![4,16,64,64],
    ![4,16,65,4],
    ![4,16,65,16],
    ![4,64,1,1],
    ![4,64,1,4],
    ![4,64,1,64],
    ![4,64,4,1],
    ![4,64,4,4],
    ![4,64,4,64],
    ![4,64,16,16],
    ![4,64,16,65],
    ![4,64,17,17],
    ![4,64,20,20],
    ![4,64,64,1],
    ![4,64,64,4],
    ![4,64,64,64],
    ![4,64,65,16],
    ![4,65,1,16],
    ![4,65,4,16],
    ![5,5,1,16],
    ![5,5,4,16],
    ![5,17,5,17],
    ![9,21,9,18],
    ![13,21,13,19],
    ![16,1,1,1],
    ![16,1,1,16],
    ![16,1,1,64],
    ![16,1,4,4],
    ![16,1,4,65],
    ![16,1,5,5],
    ![16,1,16,1],
    ![16,1,16,16],
    ![16,1,16,64],
    ![16,1,20,20],
    ![16,1,64,1],
    ![16,1,64,16],
    ![16,1,64,64],
    ![16,1,65,4],
    ![16,4,1,1],
    ![16,4,1,64],
    ![16,4,4,4],
    ![16,4,4,65],
    ![16,4,5,5],
    ![16,4,16,16],
    ![16,4,16,65],
    ![16,4,17,17],
    ![16,4,20,20],
    ![16,4,64,1],
    ![16,4,64,64],
    ![16,4,65,4],
    ![16,4,65,16],
    ![16,16,1,1],
    ![16,16,1,4],
    ![16,16,1,16],
    ![16,16,1,64],
    ![16,16,4,1],
    ![16,16,4,4],
    ![16,16,4,16],
    ![16,16,4,64],
    ![16,16,16,1],
    ![16,16,16,4],
    ![16,16,16,16],
    ![16,16,16,64],
    ![16,16,64,1],
    ![16,16,64,4],
    ![16,16,64,16],
    ![16,16,64,64],
    ![16,64,1,1],
    ![16,64,1,16],
    ![16,64,1,64],
    ![16,64,4,4],
    ![16,64,4,65],
    ![16,64,5,5],
    ![16,64,16,1],
    ![16,64,16,16],
    ![16,64,16,64],
    ![16,64,20,20],
    ![16,64,64,1],
    ![16,64,64,16],
    ![16,64,64,64],
    ![16,64,65,4],
    ![16,65,1,4],
    ![16,65,4,16],
    ![17,5,5,17],
    ![17,17,1,4],
    ![17,17,4,16],
    ![20,20,1,4],
    ![20,20,1,16],
    ![64,1,1,1],
    ![64,1,1,4],
    ![64,1,1,16],
    ![64,1,1,64],
    ![64,1,4,1],
    ![64,1,4,4],
    ![64,1,4,16],
    ![64,1,4,64],
    ![64,1,16,1],
    ![64,1,16,4],
    ![64,1,16,16],
    ![64,1,16,64],
    ![64,1,64,1],
    ![64,1,64,4],
    ![64,1,64,16],
    ![64,1,64,64],
    ![64,4,1,1],
    ![64,4,1,4],
    ![64,4,1,64],
    ![64,4,4,1],
    ![64,4,4,4],
    ![64,4,4,64],
    ![64,4,16,16],
    ![64,4,16,65],
    ![64,4,17,17],
    ![64,4,20,20],
    ![64,4,64,1],
    ![64,4,64,4],
    ![64,4,64,64],
    ![64,4,65,16],
    ![64,16,1,1],
    ![64,16,1,16],
    ![64,16,1,64],
    ![64,16,4,4],
    ![64,16,4,65],
    ![64,16,5,5],
    ![64,16,16,1],
    ![64,16,16,16],
    ![64,16,16,64],
    ![64,16,20,20],
    ![64,16,64,1],
    ![64,16,64,16],
    ![64,16,64,64],
    ![64,16,65,4],
    ![64,64,1,1],
    ![64,64,1,4],
    ![64,64,1,16],
    ![64,64,1,64],
    ![64,64,4,1],
    ![64,64,4,4],
    ![64,64,4,16],
    ![64,64,4,64],
    ![64,64,16,1],
    ![64,64,16,4],
    ![64,64,16,16],
    ![64,64,16,64],
    ![64,64,64,1],
    ![64,64,64,4],
    ![64,64,64,16],
    ![64,64,64,64],
    ![65,4,1,16],
    ![65,4,4,16],
    ![65,16,1,4],
    ![65,16,4,16]]

def certForms : Fin 252 → List (Fin 256 × C) :=
  ![[(0,1), (98,1), (104,1), (107,1), (110,1), (146,1), (152,1), (155,1), (158,1)],
    [(1,1), (129,1), (132,1), (135,1), (141,1), (150,1), (153,1), (177,1), (180,1), (183,1), (189,1)],
    [(2,1), (66,1), (72,1), (75,1), (78,1), (97,1), (98,1), (100,1), (103,1), (104,1), (107,1), (109,1), (110,1), (114,1), (120,1), (123,1), (126,1), (145,1), (146,1), (148,1), (150,1), (151,1), (152,1), (153,1), (155,1), (157,1), (158,1)],
    [(3,1)],
    [(4,1), (102,1), (105,1), (150,1), (153,1)],
    [(5,1)],
    [(6,1), (70,1), (73,1), (98,1), (102,1), (104,1), (105,1), (107,1), (110,1), (118,1), (121,1), (134,1), (137,1), (146,1), (150,1), (152,1), (153,1), (155,1), (158,1), (182,1), (185,1)],
    [(7,1)],
    [(8,1)],
    [(9,1)],
    [(10,1)],
    [(11,1)],
    [(12,1)],
    [(13,1)],
    [(14,1)],
    [(15,1)],
    [(16,1), (24,1), (27,1), (97,1), (100,1), (102,1), (103,1), (105,1), (109,1), (145,1), (148,1), (151,1), (157,1)],
    [(17,1)],
    [(19,1)],
    [(20,1), (97,1), (98,1), (100,1), (103,1), (104,1), (107,1), (109,1), (110,1), (145,1), (146,1), (148,1), (150,1), (151,1), (152,1), (153,1), (155,1), (157,1), (158,1)],
    [(21,1), (25,1)],
    [(23,1)],
    [(24,1), (25,1), (26,1), (27,1)],
    [(27,1)],
    [(24,1), (27,1)],
    [(25,1)],
    [(28,1)],
    [(29,1)],
    [(31,1)],
    [(30,1)],
    [(32,1), (36,1), (39,1), (98,1), (102,1), (104,1), (105,1), (107,1), (110,1), (146,1), (150,1), (152,1), (153,1), (155,1), (158,1)],
    [(34,1), (97,1), (100,1), (103,1), (109,1), (145,1), (148,1), (150,1), (151,1), (153,1), (157,1)],
    [(35,1)],
    [(36,1), (37,1), (39,1), (41,1), (102,1), (105,1)],
    [(39,1)],
    [(36,1), (39,1), (102,1), (105,1)],
    [(40,1)],
    [(41,1), (42,1)],
    [(43,1)],
    [(41,1)],
    [(44,1)],
    [(46,1)],
    [(47,1)],
    [(45,1)],
    [(48,1)],
    [(49,1)],
    [(50,1)],
    [(51,1)],
    [(52,1)],
    [(53,1)],
    [(54,1)],
    [(55,1)],
    [(56,1)],
    [(57,1)],
    [(58,1)],
    [(59,1)],
    [(60,1)],
    [(61,1)],
    [(62,1)],
    [(63,1)],
    [(64,1), (72,1), (75,1), (102,1), (105,1)],
    [(65,1)],
    [(67,1)],
    [(68,1), (97,1), (100,1), (103,1), (109,1), (145,1), (148,1), (150,1), (151,1), (153,1), (157,1)],
    [(69,1), (73,1)],
    [(71,1)],
    [(72,1), (73,1), (74,1), (75,1)],
    [(75,1)],
    [(72,1), (75,1)],
    [(73,1)],
    [(76,1)],
    [(77,1)],
    [(79,1)],
    [(78,1)],
    [(80,1), (97,1), (98,1), (100,1), (103,1), (104,1), (107,1), (109,1), (110,1), (145,1), (146,1), (148,1), (151,1), (152,1), (155,1), (157,1), (158,1)],
    [(81,1), (145,1), (148,1), (150,1), (151,1), (153,1), (157,1)],
    [(66,1), (72,1), (75,1), (78,1), (82,1), (97,1), (98,1), (100,1), (102,1), (103,1), (104,1), (105,1), (107,1), (109,1), (110,1), (114,1), (120,1), (123,1), (126,1), (145,1), (148,1), (150,1), (151,1), (153,1), (157,1)],
    [(83,1)],
    [(84,1), (98,1), (102,1), (104,1), (105,1), (107,1), (110,1), (146,1), (150,1), (152,1), (153,1), (155,1), (158,1)],
    [(85,1)],
    [(70,1), (73,1), (86,1), (97,1), (98,1), (100,1), (102,1), (103,1), (104,1), (105,1), (107,1), (109,1), (110,1), (118,1), (121,1), (145,1), (146,1), (148,1), (151,1), (152,1), (155,1), (157,1), (158,1)],
    [(87,1)],
    [(88,1)],
    [(89,1)],
    [(90,1)],
    [(91,1)],
    [(92,1)],
    [(93,1)],
    [(94,1)],
    [(95,1)],
    [(96,1), (97,1), (102,1), (104,1), (105,1), (107,1), (109,1), (145,1), (148,1), (150,1), (151,1), (153,1), (157,1)],
    [(99,1)],
    [(97,1), (101,1), (105,1), (109,1), (145,1), (148,1), (150,1), (151,1), (153,1), (157,1)],
    [(103,1)],
    [(97,1), (109,1), (145,1), (148,1), (150,1), (151,1), (153,1), (157,1)],
    [(104,1), (105,1), (106,1), (107,1)],
    [(107,1)],
    [(104,1), (107,1)],
    [(105,1)],
    [(108,1)],
    [(111,1)],
    [(109,1)],
    [(110,1)],
    [(112,1), (120,1), (123,1)],
    [(113,1)],
    [(115,1)],
    [(116,1)],
    [(117,1), (121,1)],
    [(119,1)],
    [(120,1), (121,1), (122,1), (123,1)],
    [(123,1)],
    [(120,1), (123,1)],
    [(121,1)],
    [(124,1)],
    [(125,1)],
    [(127,1)],
    [(126,1)],
    [(114,1), (120,1), (123,1), (126,1)],
    [(118,1), (121,1)],
    [(66,1), (72,1), (75,1), (78,1), (98,1), (104,1), (107,1), (110,1), (114,1), (120,1), (123,1), (126,1), (146,1), (150,1), (152,1), (153,1), (155,1), (158,1)],
    [(70,1), (73,1), (102,1), (105,1), (118,1), (121,1)],
    [(97,1), (98,1), (100,1), (102,1), (103,1), (104,1), (105,1), (107,1), (109,1), (110,1), (145,1), (146,1), (148,1), (151,1), (152,1), (155,1), (157,1), (158,1)],
    [(97,1), (98,3), (100,1), (102,2), (103,1), (104,3), (105,2), (107,3), (109,1), (110,3), (145,1), (146,3), (148,1), (150,2), (151,1), (152,3), (153,2), (155,3), (157,1), (158,3)],
    [(97,1), (98,2), (100,1), (102,3), (103,1), (104,2), (105,3), (107,2), (109,1), (110,2), (145,1), (146,2), (148,1), (150,3), (151,1), (152,2), (153,3), (155,2), (157,1), (158,2)],
    [(128,1), (132,1), (135,1)],
    [(130,1), (150,1), (153,1)],
    [(131,1)],
    [(132,1), (133,1), (135,1), (137,1), (150,1), (153,1)],
    [(135,1)],
    [(132,1), (135,1), (150,1), (153,1)],
    [(136,1)],
    [(137,1), (138,1)],
    [(139,1)],
    [(137,1)],
    [(140,1)],
    [(142,1)],
    [(143,1)],
    [(141,1)],
    [(144,1), (148,1), (151,1), (152,1), (155,1)],
    [(147,1)],
    [(148,1), (149,1), (150,1), (151,1)],
    [(151,1)],
    [(148,1), (150,1), (151,1), (153,1)],
    [(152,1), (153,1), (154,1), (155,1)],
    [(155,1)],
    [(152,1), (155,1)],
    [(153,1)],
    [(156,1)],
    [(159,1)],
    [(157,1)],
    [(158,1)],
    [(160,1)],
    [(129,1), (132,1), (135,1), (141,1), (145,1), (148,1), (151,1), (157,1), (161,1), (177,1), (180,1), (183,1), (189,1)],
    [(146,1), (150,1), (152,1), (153,1), (155,1), (158,1), (162,1)],
    [(163,1)],
    [(164,1)],
    [(165,1)],
    [(134,1), (137,1), (150,1), (153,1), (166,1), (182,1), (185,1)],
    [(167,1)],
    [(168,1)],
    [(169,1)],
    [(170,1)],
    [(171,1)],
    [(172,1)],
    [(173,1)],
    [(174,1)],
    [(175,1)],
    [(176,1), (180,1), (183,1)],
    [(178,1)],
    [(179,1)],
    [(180,1), (181,1), (183,1), (185,1)],
    [(183,1)],
    [(180,1), (183,1)],
    [(184,1)],
    [(185,1), (186,1)],
    [(187,1)],
    [(185,1)],
    [(188,1)],
    [(190,1)],
    [(191,1)],
    [(189,1)],
    [(177,1), (180,1), (183,1), (189,1)],
    [(182,1), (185,1)],
    [(150,1), (153,1)],
    [(129,1), (132,1), (135,1), (141,1), (150,1), (153,1), (177,1), (180,1), (183,1), (189,1)],
    [(134,1), (137,1), (150,1), (153,1), (182,1), (185,1)],
    [(145,1), (148,1), (150,1), (151,1), (153,1), (157,1)],
    [(146,1), (150,1), (152,1), (153,1), (155,1), (158,1)],
    [(192,1)],
    [(193,1)],
    [(194,1)],
    [(195,1)],
    [(196,1)],
    [(197,1)],
    [(198,1)],
    [(199,1)],
    [(200,1)],
    [(201,1)],
    [(202,1)],
    [(203,1)],
    [(204,1)],
    [(205,1)],
    [(206,1)],
    [(207,1)],
    [(208,1), (216,1), (219,1)],
    [(209,1)],
    [(211,1)],
    [(212,1)],
    [(22,1), (25,1), (70,1), (73,1), (97,1), (100,1), (103,1), (109,1), (118,1), (121,1), (145,1), (148,1), (151,1), (157,1), (213,1), (214,1)],
    [(215,1)],
    [(22,1), (25,1), (70,1), (73,1), (97,1), (100,1), (103,1), (109,1), (118,1), (121,1), (145,1), (148,1), (151,1), (157,1), (214,1), (216,1), (218,1), (219,1)],
    [(219,1)],
    [(216,1), (219,1)],
    [(22,1), (25,1), (70,1), (73,1), (97,1), (100,1), (103,1), (109,1), (118,1), (121,1), (145,1), (148,1), (151,1), (157,1), (214,1)],
    [(220,1)],
    [(221,1)],
    [(223,1)],
    [(18,1), (24,1), (27,1), (30,1), (66,1), (72,1), (75,1), (78,1), (102,1), (105,1), (114,1), (120,1), (123,1), (126,1), (150,1), (153,1), (210,1), (216,1), (219,1)],
    [(224,1), (228,1), (231,1)],
    [(226,1)],
    [(227,1)],
    [(38,1), (41,1), (98,1), (104,1), (107,1), (110,1), (134,1), (137,1), (146,1), (152,1), (155,1), (158,1), (182,1), (185,1), (228,1), (229,1), (230,1), (231,1)],
    [(231,1)],
    [(228,1), (231,1)],
    [(232,1)],
    [(38,1), (41,1), (98,1), (104,1), (107,1), (110,1), (134,1), (137,1), (146,1), (152,1), (155,1), (158,1), (182,1), (185,1), (230,1), (234,1)],
    [(235,1)],
    [(38,1), (41,1), (98,1), (104,1), (107,1), (110,1), (134,1), (137,1), (146,1), (152,1), (155,1), (158,1), (182,1), (185,1), (230,1)],
    [(236,1)],
    [(238,1)],
    [(239,1)],
    [(33,1), (36,1), (39,1), (45,1), (102,1), (105,1), (129,1), (132,1), (135,1), (141,1), (150,1), (153,1), (177,1), (180,1), (183,1), (189,1), (225,1), (228,1), (231,1)],
    [(240,1)],
    [(241,1)],
    [(242,1)],
    [(243,1)],
    [(244,1)],
    [(245,1)],
    [(246,1)],
    [(247,1)],
    [(248,1)],
    [(249,1)],
    [(250,1)],
    [(251,1)],
    [(252,1)],
    [(253,1)],
    [(254,1)],
    [(255,1)],
    [(18,1), (24,1), (27,1), (30,1), (66,1), (72,1), (75,1), (78,1), (102,1), (105,1), (114,1), (120,1), (123,1), (126,1), (150,1), (153,1)],
    [(22,1), (25,1), (70,1), (73,1), (97,1), (100,1), (103,1), (109,1), (118,1), (121,1), (145,1), (148,1), (151,1), (157,1)],
    [(33,1), (36,1), (39,1), (45,1), (102,1), (105,1), (129,1), (132,1), (135,1), (141,1), (150,1), (153,1), (177,1), (180,1), (183,1), (189,1)],
    [(38,1), (41,1), (98,1), (104,1), (107,1), (110,1), (134,1), (137,1), (146,1), (152,1), (155,1), (158,1), (182,1), (185,1)]]

def ZeroRow (i : Fin 252) : Bool :=
  fM (fun s => matOfNat (certZeros i s)) == zM
def ZeroBlock (b : Fin 16) : Bool :=
  allFin 16 (fun k => if h : b.val * 16 + k.val < 252 then
    ZeroRow ⟨b.val * 16 + k.val, h⟩ else true)
def TriRow (Z : Fin 252 → Fin 4 → CM) (forms : Fin 252 → List (Fin 256 × C))
    (i : Fin 252) : Bool :=
  allFin 252 (fun j =>
    if j.val < i.val then formCode (forms j) (Z i) == 0
    else if j = i then formCode (forms j) (Z i) == 1
    else true)
def TriBlock (Z : Fin 252 → Fin 4 → CM) (forms : Fin 252 → List (Fin 256 × C))
    (b : Fin 16) : Bool :=
  allFin 16 (fun k => if h : b.val * 16 + k.val < 252 then
    TriRow Z forms ⟨b.val * 16 + k.val, h⟩ else true)
def certZ (i : Fin 252) : Fin 4 → CM := fun s => matOfNat (certZeros i s)

lemma zeroBlocks_true (b : Fin 16) : ZeroBlock b = true := by
  fin_cases b <;> rfl
lemma triBlock_zero : TriBlock certZ certForms 0 = true := by rfl
lemma triBlock_one : TriBlock certZ certForms 1 = true := by rfl
lemma triBlock_two : TriBlock certZ certForms 2 = true := by rfl
lemma triBlock_three : TriBlock certZ certForms 3 = true := by rfl
lemma triBlock_four : TriBlock certZ certForms 4 = true := by rfl
lemma triBlock_five : TriBlock certZ certForms 5 = true := by rfl
lemma triBlock_six : TriBlock certZ certForms 6 = true := by rfl
lemma triBlock_seven : TriBlock certZ certForms 7 = true := by rfl
lemma triBlock_eight : TriBlock certZ certForms 8 = true := by rfl
lemma triBlock_nine : TriBlock certZ certForms 9 = true := by rfl
lemma triBlock_ten : TriBlock certZ certForms 10 = true := by rfl
lemma triBlock_eleven : TriBlock certZ certForms 11 = true := by rfl
lemma triBlock_twelve : TriBlock certZ certForms 12 = true := by rfl
lemma triBlock_thirteen : TriBlock certZ certForms 13 = true := by rfl
lemma triBlock_fourteen : TriBlock certZ certForms 14 = true := by rfl
lemma triBlock_fifteen : TriBlock certZ certForms 15 = true := by rfl
lemma triBlocks_true (b : Fin 16) : TriBlock certZ certForms b = true := by
  fin_cases b
  · exact triBlock_zero
  · exact triBlock_one
  · exact triBlock_two
  · exact triBlock_three
  · exact triBlock_four
  · exact triBlock_five
  · exact triBlock_six
  · exact triBlock_seven
  · exact triBlock_eight
  · exact triBlock_nine
  · exact triBlock_ten
  · exact triBlock_eleven
  · exact triBlock_twelve
  · exact triBlock_thirteen
  · exact triBlock_fourteen
  · exact triBlock_fifteen




def dec (c : C) : F4 :=
  match c.val with
  | 0 => .z
  | 1 => .o
  | 2 => .w
  | _ => .q

lemma dec_ca (a b : C) : dec (ca a b) = dec a + dec b := by
  fin_cases a <;> fin_cases b <;> rfl

lemma dec_cm (a b : C) : dec (cm a b) = dec a * dec b := by
  fin_cases a <;> fin_cases b <;> rfl

lemma dec_zero : dec (0 : C) = 0 := rfl
lemma dec_one : dec (1 : C) = 1 := rfl

def idx : Fin 2 → Fin 2 → C := ![![0,1],![2,3]]

def decodeM (x : CM) : A4 := fun i j => dec (x (idx i j))

lemma decodeM_zM : decodeM zM = 0 := by
  ext i j
  fin_cases i <;> fin_cases j <;> rfl

lemma decodeM_addM (x y : CM) : decodeM (addM x y) = decodeM x + decodeM y := by
  ext i j
  fin_cases i <;> fin_cases j <;> simp [decodeM, addM, idx, dec_ca]

lemma decodeM_mulM (x y : CM) : decodeM (mulM x y) = decodeM x * decodeM y := by
  ext i j
  fin_cases i <;> fin_cases j <;>
    simp [decodeM, mulM, idx, Matrix.mul_apply, Fin.sum_univ_two, dec_ca, dec_cm]

lemma decodeM_commM (x y : CM) :
    decodeM (commM x y) = BresarDerivations.commutator (decodeM x) (decodeM y) := by
  rw [commM, decodeM_addM, decodeM_mulM, decodeM_mulM]
  simp only [BresarDerivations.commutator, sub_eq_add_neg]
  rfl

lemma decodeM_fM (z : Fin 4 → CM) :
    decodeM (fM z) = f (decodeM (z 0)) (decodeM (z 1)) (decodeM (z 2)) (decodeM (z 3)) := by
  rw [fM, decodeM_mulM, decodeM_commM, decodeM_commM]
  rfl

lemma evalML_polyF_decode (z : Fin 4 → CM) :
    evalML (A := A4) (polyF F4) (fun s => decodeM (z s)) = decodeM (fM z) := by
  rw [evalML_polyF_apply, decodeM_fM]
  rfl

def rowOf (r : Fin 4) : Fin 2 := ⟨r.val / 2, by have := r.isLt; omega⟩
def colOf (r : Fin 4) : Fin 2 := ⟨r.val % 2, by have := r.isLt; omega⟩

noncomputable def eLM (r : Fin 4) : A4 →ₗ[F4] F4 where
  toFun M := M (rowOf r) (colOf r)
  map_add' := by intro x y; rfl
  map_smul' := by intro c x; rfl

noncomputable def stdForm (q : Fin 256) : TensorML F4 A4 4 →ₗ[F4] F4 :=
  PiTensorProduct.lift ((MultilinearMap.mkPiAlgebraFin F4 4 F4).compLinearMap
    (fun s : Fin 4 => eLM (digitBE q s)))

lemma stdForm_tprod (q : Fin 256) (x : Fin 4 → A4) :
    stdForm q (PiTensorProduct.tprod F4 x) = ∏ s : Fin 4, eLM (digitBE q s) (x s) := by
  simp [stdForm, MultilinearMap.compLinearMap_apply, MultilinearMap.mkPiAlgebraFin_apply,
    Fin.prod_univ_four, mul_assoc]

lemma eLM_decodeM (r : Fin 4) (x : CM) : eLM r (decodeM x) = dec (x r) := by
  fin_cases r <;> rfl

lemma stdForm_decodeM (q : Fin 256) (z : Fin 4 → CM) :
    stdForm q (PiTensorProduct.tprod F4 (fun s => decodeM (z s))) =
      dec (coordCode q z) := by
  rw [stdForm_tprod]
  simp only [eLM_decodeM]
  simp only [coordCode, Fin.prod_univ_four]
  rw [dec_cm, dec_cm, dec_cm]

noncomputable def formLin (supp : List (Fin 256 × C)) : TensorML F4 A4 4 →ₗ[F4] F4 :=
  supp.foldr (fun p acc => dec p.2 • stdForm p.1 + acc) 0

lemma formLin_tprod (supp : List (Fin 256 × C)) (z : Fin 4 → CM) :
    formLin supp (PiTensorProduct.tprod F4 (fun s => decodeM (z s))) =
      dec (formCode supp z) := by
  induction supp with
  | nil => simp [formLin, formCode, dec_zero]
  | cons p ps ih =>
      change (dec p.2 • stdForm p.1 + formLin ps)
          (PiTensorProduct.tprod F4 (fun s => decodeM (z s))) = _
      rw [LinearMap.add_apply, LinearMap.smul_apply, stdForm_decodeM, ih]
      change dec p.2 • dec (coordCode p.1 z) + dec (formCode ps z) =
        dec (ca (cm p.2 (coordCode p.1 z)) (formCode ps z))
      rw [dec_ca, dec_cm]
      simp [smul_eq_mul]




noncomputable def matrixBasis : Module.Basis (Fin 2 × Fin 2) F4 A4 :=
  Matrix.stdBasis F4 (Fin 2) (Fin 2)

noncomputable def tensorBasis :
    Module.Basis (Fin 4 → Fin 2 × Fin 2) F4 (TensorML F4 A4 4) :=
  Basis.piTensorProduct (fun _ : Fin 4 => matrixBasis)

lemma finrank_TensorML : Module.finrank F4 (TensorML F4 A4 4) = 256 := by
  rw [Module.finrank_eq_card_basis tensorBasis]
  simp only [Fintype.card_fun, Fintype.card_fin, Fintype.card_prod]
  rfl

lemma finrank_A4 : Module.finrank F4 A4 = 4 := by
  rw [Module.finrank_matrix F4 F4 (Fin 2) (Fin 2)]
  simp only [Fintype.card_fin, Module.finrank_self]

def E11 : A4 := !![1,0;0,0]
def E12 : A4 := !![0,1;0,0]
def E21 : A4 := !![0,0;1,0]
def E22 : A4 := !![0,0;0,1]

def matUnit (r : Fin 4) : A4 := ![E11,E12,E21,E22] r

def imageTuples : Fin 4 → (Fin 4 → A4) :=
  ![![E11,E12,E11,E21], ![E11,E12,E12,E21], ![E11,E21,E12,E21], ![E11,E21,E11,E12]]

lemma eval_imageTuples (k : Fin 4) :
    evalML (A := A4) (polyF F4) (imageTuples k) = matUnit k := by
  fin_cases k <;>
  (rw [evalML_polyF_apply];
   apply Matrix.ext; intro i j; fin_cases i <;> fin_cases j <;>
     simp [imageTuples, matUnit, E11, E12, E21, E22,
       BresarDerivations.commutator, Matrix.mul_apply, Matrix.sub_apply,
       Matrix.add_apply, Matrix.neg_apply, Fin.sum_univ_two, F4.neg_eq_self])

lemma range_eval_polyF_top :
    LinearMap.range (evalLinear (A := A4) (polyF F4)) = ⊤ := by
  rw [LinearMap.range_eq_top]
  intro M
  have hmem : ∀ k : Fin 4, matUnit k ∈ LinearMap.range (evalLinear (A := A4) (polyF F4)) := by
    intro k
    exact ⟨PiTensorProduct.tprod F4 (imageTuples k), by rw [evalLinear_tprod]; exact eval_imageTuples k⟩
  have h0 : E11 ∈ LinearMap.range (evalLinear (A := A4) (polyF F4)) := by simpa [matUnit] using hmem 0
  have h1 : E12 ∈ LinearMap.range (evalLinear (A := A4) (polyF F4)) := by simpa [matUnit] using hmem 1
  have h2 : E21 ∈ LinearMap.range (evalLinear (A := A4) (polyF F4)) := by simpa [matUnit] using hmem 2
  have h3 : E22 ∈ LinearMap.range (evalLinear (A := A4) (polyF F4)) := by simpa [matUnit] using hmem 3
  have hM : M = (M 0 0) • E11 + (M 0 1) • E12 + (M 1 0) • E21 + (M 1 1) • E22 := by
    ext i j; fin_cases i <;> fin_cases j <;> simp [E11, E12, E21, E22]
  rw [hM]
  exact Submodule.add_mem _ (Submodule.add_mem _ (Submodule.add_mem _
    (Submodule.smul_mem _ _ h0) (Submodule.smul_mem _ _ h1))
    (Submodule.smul_mem _ _ h2)) (Submodule.smul_mem _ _ h3)

lemma finrank_ker_eval_polyF :
    Module.finrank F4 (LinearMap.ker (evalLinear (A := A4) (polyF F4))) = 252 := by
  have h := LinearMap.finrank_range_add_finrank_ker (evalLinear (A := A4) (polyF F4))
  rw [range_eval_polyF_top, finrank_top, finrank_A4, finrank_TensorML] at h
  exact Nat.eq_sub_of_add_eq' h

/-! ## Extracting rows from the kernel-checked blocks -/

lemma zeroRow_of_blocks (hb : ∀ b : Fin 16, ZeroBlock b = true) (i : Fin 252) :
    ZeroRow i = true := by
  let b : Fin 16 := ⟨i.val / 16, by have := i.isLt; omega⟩
  let k : Fin 16 := ⟨i.val % 16, by omega⟩
  have hidx : b.val * 16 + k.val = i.val := by
    dsimp [b, k]
    rw [Nat.mul_comm]
    exact Nat.div_add_mod i.val 16
  have hbound : b.val * 16 + k.val < 252 := hidx.symm ▸ i.isLt
  have h := allFin_spec (hb b) k
  rw [dif_pos hbound] at h
  have hi : (⟨b.val * 16 + k.val, hbound⟩ : Fin 252) = i := Fin.ext hidx
  rw [hi] at h
  exact h

lemma triRow_of_blocks (hb : ∀ b : Fin 16, TriBlock certZ certForms b = true) (i : Fin 252) :
    TriRow certZ certForms i = true := by
  let b : Fin 16 := ⟨i.val / 16, by have := i.isLt; omega⟩
  let k : Fin 16 := ⟨i.val % 16, by omega⟩
  have hidx : b.val * 16 + k.val = i.val := by
    dsimp [b, k]
    rw [Nat.mul_comm]
    exact Nat.div_add_mod i.val 16
  have hbound : b.val * 16 + k.val < 252 := hidx.symm ▸ i.isLt
  have h := allFin_spec (hb b) k
  rw [dif_pos hbound] at h
  have hi : (⟨b.val * 16 + k.val, hbound⟩ : Fin 252) = i := Fin.ext hidx
  rw [hi] at h
  exact h

/-! ## The 252 zero pure tensors and their triangular independence -/

def certTuple (i : Fin 252) : Fin 4 → A4 := fun s => decodeM (certZ i s)
def certTensor (i : Fin 252) : TensorML F4 A4 4 := PiTensorProduct.tprod F4 (certTuple i)

lemma eval_certTuple_zero (i : Fin 252) :
    evalML (A := A4) (polyF F4) (certTuple i) = 0 := by
  change evalML (A := A4) (polyF F4) (fun s => decodeM (certZ i s)) = 0
  rw [evalML_polyF_decode]
  have hrow := zeroRow_of_blocks zeroBlocks_true i
  have heq : fM (certZ i) = zM := by
    have h : (fM (fun s => matOfNat (certZeros i s)) == zM) = true := by
      simpa [ZeroRow] using hrow
    have h2 := beq_iff_eq.mp h
    exact h2
  rw [heq, decodeM_zM]

lemma diag_form (j : Fin 252) :
    formLin (certForms j) (certTensor j) = 1 := by
  change formLin (certForms j) (PiTensorProduct.tprod F4 (fun s => decodeM (certZ j s))) = 1
  rw [formLin_tprod]
  have hrow := triRow_of_blocks triBlocks_true j
  have h := allFin_spec hrow j
  simp only [lt_irrefl, if_false, if_true] at h
  have heq : formCode (certForms j) (certZ j) = 1 := beq_iff_eq.mp h
  rw [heq, dec_one]

lemma off_form (j i : Fin 252) (hji : j < i) :
    formLin (certForms j) (certTensor i) = 0 := by
  change formLin (certForms j) (PiTensorProduct.tprod F4 (fun s => decodeM (certZ i s))) = 0
  rw [formLin_tprod]
  have hrow := triRow_of_blocks triBlocks_true i
  have h := allFin_spec hrow j
  rw [if_pos (show j.val < i.val from hji)] at h
  have heq : formCode (certForms j) (certZ i) = 0 := beq_iff_eq.mp h
  rw [heq, dec_zero]

lemma linearIndependent_of_triangular {V : Type*} [AddCommGroup V] [Module F4 V]
    {N : ℕ} (v : Fin N → V) (ψ : Fin N → V →ₗ[F4] F4)
    (hdiag : ∀ i, ψ i (v i) = 1)
    (htri : ∀ i j, j < i → ψ j (v i) = 0) : LinearIndependent F4 v := by
  rw [linearIndependent_iff']
  intro s g hg j hj
  have heval : ∀ l : Fin N, ∑ i ∈ s, g i * ψ l (v i) = 0 := by
    intro l
    have h := congrArg (fun x => ψ l x) hg
    simp only [map_sum, map_smul, map_zero, smul_eq_mul] at h
    exact h
  have H : ∀ n : ℕ, ∀ l : Fin N, l.val < n → l ∈ s → g l = 0 := by
    intro n
    induction n with
    | zero => intro l hlt; exact absurd hlt (Nat.not_lt_zero _)
    | succ n ih =>
        intro l hlt hl
        have hcollapse : ∑ i ∈ s, g i * ψ l (v i) = g l := by
          rw [Finset.sum_eq_single l]
          · rw [hdiag l]; simp
          · intro b hb hbl
            by_cases hltb : b.val < l.val
            · have hbn : b.val < n := Nat.lt_of_lt_of_le hltb (Nat.le_of_lt_succ hlt)
              rw [ih b hbn hb]; simp
            · have hle : l.val ≤ b.val := Nat.le_of_not_lt hltb
              have hne : l.val ≠ b.val := by
                intro hEq; apply hbl; exact Fin.ext hEq.symm
              have hltl : l < b := Nat.lt_of_le_of_ne hle hne
              rw [htri b l hltl]; simp
          · intro hnot; exact absurd hl hnot
        have hl' := heval l
        rw [hcollapse] at hl'
        exact hl'
  exact H (j.val + 1) j (Nat.lt_succ_self _) hj

lemma certTensor_linearIndependent : LinearIndependent F4 certTensor :=
  linearIndependent_of_triangular certTensor (fun j => formLin (certForms j))
    (fun i => diag_form i) (fun i j h => off_form j i h)

lemma finrank_zeroSpan_ge_252 :
    252 ≤ Module.finrank F4 (zeroSpan (A := A4) (polyF F4)) := by
  have hrange_le : Submodule.span F4 (Set.range certTensor) ≤ zeroSpan (A := A4) (polyF F4) := by
    rw [Submodule.span_le]
    rintro x ⟨i, rfl⟩
    apply Submodule.subset_span
    exact ⟨certTuple i, rfl, eval_certTuple_zero i⟩
  have hdim_span : Module.finrank F4 (Submodule.span F4 (Set.range certTensor)) = 252 := by
    rw [finrank_span_eq_card certTensor_linearIndependent]
    simp only [Fintype.card_fin]
  calc 252 = Module.finrank F4 (Submodule.span F4 (Set.range certTensor)) := hdim_span.symm
    _ ≤ Module.finrank F4 (zeroSpan (A := A4) (polyF F4)) := Submodule.finrank_mono hrange_le

lemma zeroSpan_eq_ker_eval_polyF :
    zeroSpan (A := A4) (polyF F4) = LinearMap.ker (evalLinear (A := A4) (polyF F4)) := by
  apply Submodule.eq_of_le_of_finrank_le (zeroSpan_le_ker_evalLinear (polyF F4))
  rw [finrank_ker_eval_polyF]
  exact finrank_zeroSpan_ge_252

lemma isFZPD_polyF_F4 : IsFZPD (A := A4) (polyF F4) :=
  (lem_tensor_criterion (F := F4)).mpr zeroSpan_eq_ker_eval_polyF

/-- **Theorem `thm:fzpd-certificate`**. -/
theorem thm_fzpd_certificate :
    IsFZPD (A := A4) (polyF F4) ∧
    (∀ i : Fin 252, evalML (A := A4) (polyF F4) (certTuple i) = 0) ∧
    LinearIndependent F4 certTensor ∧
    Module.finrank F4 (LinearMap.ker (evalLinear (A := A4) (polyF F4))) = 252 :=
  ⟨isFZPD_polyF_F4, eval_certTuple_zero, certTensor_linearIndependent,
    finrank_ker_eval_polyF⟩

/-! ## Theorem `thm:prop41-counterexample` -/

def witnessTuple : Fin 4 → A4 := ![E11, E12, E22, E21]

lemma eval_polyF_witness : evalML (A := A4) (polyF F4) witnessTuple = E11 := by
  rw [evalML_polyF_apply]
  apply Matrix.ext; intro i j; fin_cases i <;> fin_cases j <;>
    simp [witnessTuple, E11, E12, E21, E22, BresarDerivations.commutator,
      Matrix.mul_apply, Matrix.sub_apply, Matrix.add_apply, Fin.sum_univ_two, F4.neg_eq_self]

lemma eval_polyG_witness : evalML (A := A4) (polyG F4) witnessTuple = E22 := by
  rw [evalML_polyG_apply]
  apply Matrix.ext; intro i j; fin_cases i <;> fin_cases j <;>
    simp [witnessTuple, E11, E12, E21, E22, BresarDerivations.commutator,
      Matrix.mul_apply, Matrix.sub_apply, Matrix.add_apply, Fin.sum_univ_two, F4.neg_eq_self]

lemma eval_polyF_ones : evalML (A := A4) (polyF F4) (fun _ : Fin 4 => (1 : A4)) = 0 := by
  rw [evalML_polyF_apply]
  simp [BresarDerivations.commutator]

lemma zero_preserving_polyF_polyG :
    ∀ x : Fin 4 → A4, evalML (A := A4) (polyF F4) x = 0 → evalML (A := A4) (polyG F4) x = 0 := by
  intro x hx
  exact (lem_zero_sets (F := F4) x).mp hx

lemma not_poly_decomposition :
    ¬ ∃ (lam : F4) (h : FormalMLPoly F4 4),
      h ∈ polynomialIdentities (A := A4) (m := 4) ∧
      (polyG F4 : FormalMLPoly F4 4) = lam • polyF F4 + h := by
  rintro ⟨lam, h, hh, heq⟩
  have hw : evalML (A := A4) (polyG F4) witnessTuple =
      lam • evalML (A := A4) (polyF F4) witnessTuple + evalML (A := A4) h witnessTuple := by
    have h1 := congrArg (fun p : FormalMLPoly F4 4 => evalML (A := A4) p witnessTuple) heq
    -- evalML is additive and F4-linear
    have hadd : evalML (A := A4) (lam • polyF F4 + h) witnessTuple =
        evalML (A := A4) (lam • polyF F4) witnessTuple + evalML (A := A4) h witnessTuple := by
      rw [evalML_add]; rfl
    have hsmul : evalML (A := A4) (lam • polyF F4) witnessTuple =
        lam • evalML (A := A4) (polyF F4) witnessTuple := by
      rw [evalML_smul]; rfl
    simpa [hadd, hsmul] using h1
  have hh0 : evalML (A := A4) h witnessTuple = 0 := hh witnessTuple
  rw [eval_polyG_witness, eval_polyF_witness, hh0, add_zero] at hw
  have hentry := congrArg (fun M : A4 => M 1 1) hw
  simp [E11, E22] at hentry

/-- **Theorem `thm:prop41-counterexample`**: the hypothesis `f(1,...,1) ≠ 0` cannot be removed. -/
theorem thm_prop41_counterexample :
    (∀ x : Fin 4 → A4, evalML (A := A4) (polyF F4) x = 0 →
      evalML (A := A4) (polyG F4) x = 0) ∧
    IsFZPD (A := A4) (polyF F4) ∧
    evalML (A := A4) (polyF F4) (fun _ : Fin 4 => (1 : A4)) = 0 ∧
    evalML (A := A4) (polyF F4) witnessTuple = E11 ∧
    evalML (A := A4) (polyG F4) witnessTuple = E22 ∧
    ¬ ∃ (lam : F4) (h : FormalMLPoly F4 4),
        h ∈ polynomialIdentities (A := A4) (m := 4) ∧
        (polyG F4 : FormalMLPoly F4 4) = lam • polyF F4 + h :=
  ⟨zero_preserving_polyF_polyG, isFZPD_polyF_F4, eval_polyF_ones,
    eval_polyF_witness, eval_polyG_witness, not_poly_decomposition⟩


#print axioms lem_traceless_products
#print axioms lem_zero_sets
#print axioms lem_tensor_criterion
#print axioms prop_source
#print axioms thm_fzpd_certificate
#print axioms thm_prop41_counterexample

end BresarDerivations.BD29
