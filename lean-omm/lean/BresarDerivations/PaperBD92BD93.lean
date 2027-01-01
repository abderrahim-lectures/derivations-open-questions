import Mathlib
import BresarDerivations.Basic
import LieDerivations
import DerInnder

open scoped BigOperators

namespace BresarDerivations.PaperBD92BD93

set_option maxHeartbeats 1000000
set_option linter.unusedSimpArgs false
set_option linter.unusedTactic false
set_option linter.unreachableTactic false
set_option linter.unnecessarySeqFocus false
set_option linter.unusedVariables false

abbrev F3 := ZMod 3

/-! ## The coordinate model of A_10 -/

structure A10 where
  toFun : Fin 10 → F3
  deriving DecidableEq, Repr

instance : CoeFun A10 (fun _ => Fin 10 → F3) := ⟨A10.toFun⟩

@[ext] theorem A10.ext {x y : A10} (h : ∀ i, x i = y i) : x = y := by
  cases x; cases y
  congr
  funext i
  exact h i

def equivA : A10 ≃ (Fin 10 → F3) where
  toFun := A10.toFun
  invFun := A10.mk
  left_inv := by intro x; cases x; rfl
  right_inv := by intro x; rfl

instance : AddCommGroup A10 := equivA.addCommGroup

@[simp] theorem add_apply (x y : A10) (i : Fin 10) : (x + y) i = x i + y i := rfl
@[simp] theorem zero_apply (i : Fin 10) : (0 : A10) i = 0 := rfl
@[simp] theorem neg_apply (x : A10) (i : Fin 10) : (-x) i = - x i := rfl
@[simp] theorem sub_apply (x y : A10) (i : Fin 10) : (x - y) i = x i - y i := rfl
@[simp] theorem nsmul_apply (n : ℕ) (x : A10) (i : Fin 10) : (n • x) i = n • x i := rfl
@[simp] theorem zsmul_apply (n : ℤ) (x : A10) (i : Fin 10) : (n • x) i = n • x i := rfl

@[simp] theorem toFun_add (x y : A10) : (x + y).toFun = x.toFun + y.toFun := rfl
@[simp] theorem toFun_zero : (0 : A10).toFun = 0 := rfl

@[simp] theorem toFun_sum {ι : Type*} [DecidableEq ι] (S : Finset ι) (f : ι → A10) :
    (∑ i ∈ S, f i).toFun = ∑ i ∈ S, (f i).toFun := by
  classical
  induction S using Finset.induction_on with
  | empty => simp
  | insert a s ha ih => simp [Finset.sum_insert ha, ih, toFun_add]

def mulA (x y : A10) : A10 :=
  ⟨![ x 0 * y 0,
      x 0 * y 1 + x 1 * y 0 - x 4 * y 6,
      x 0 * y 2 + x 2 * y 0 + x 3 * y 6,
      x 0 * y 3 + x 3 * y 7,
      x 0 * y 4 + x 4 * y 7,
      x 0 * y 5 + x 5 * y 7 + x 1 * y 3 + x 2 * y 4 + x 3 * y 8 + x 4 * y 9,
      x 7 * y 6 + x 6 * y 0,
      x 7 * y 7,
      x 7 * y 8 + x 8 * y 7 + x 6 * y 4,
      x 7 * y 9 + x 9 * y 7 - x 6 * y 3 ]⟩

instance : Mul A10 := ⟨mulA⟩

def oneA : A10 := ⟨![1,0,0,0,0,0,0,1,0,0]⟩
instance : One A10 := ⟨oneA⟩

@[simp] theorem mul_apply (x y : A10) (i : Fin 10) : (x * y) i = mulA x y i := rfl
@[simp] theorem one_apply (i : Fin 10) : (1 : A10) i = oneA i := rfl

instance : Ring A10 where
  mul_assoc := by intro x y z; ext i; fin_cases i <;> simp [mulA] <;> ring
  one_mul := by intro x; ext i; fin_cases i <;> simp [mulA, oneA]
  mul_one := by intro x; ext i; fin_cases i <;> simp [mulA, oneA]
  zero_mul := by intro x; ext i; fin_cases i <;> simp [mulA]
  mul_zero := by intro x; ext i; fin_cases i <;> simp [mulA]
  left_distrib := by intro x y z; ext i; fin_cases i <;> simp [mulA, add_apply] <;> ring
  right_distrib := by intro x y z; ext i; fin_cases i <;> simp [mulA] <;> ring

def algMap : F3 →+* A10 where
  toFun r := ⟨fun i => if i = 0 ∨ i = 7 then r else 0⟩
  map_one' := by ext i; fin_cases i <;> simp [oneA]
  map_mul' r s := by ext i; fin_cases i <;> simp [mulA]
  map_zero' := by ext i; fin_cases i <;> simp
  map_add' r s := by ext i; fin_cases i <;> simp

instance : Algebra F3 A10 := algMap.toAlgebra' (by
  intro r x
  ext i
  fin_cases i <;> simp [algMap, mulA] <;> ring)

@[simp] theorem smul_apply (r : F3) (x : A10) (i : Fin 10) : (r • x) i = r * x i := by
  change (algMap r * x) i = _
  fin_cases i <;> simp [algMap, mulA]

@[simp] theorem toFun_smul (r : F3) (x : A10) : (r • x).toFun = r • x.toFun := by
  funext i
  simp [Pi.smul_apply]

@[simp] theorem toFun_neg (x : A10) : (-x).toFun = -x.toFun := rfl
@[simp] theorem toFun_sub (x y : A10) : (x - y).toFun = x.toFun - y.toFun := rfl

/-! ## Basis elements -/

def basis (i : Fin 10) : A10 := ⟨Pi.single i 1⟩

@[simp] theorem basis_apply (i j : Fin 10) : basis i j = if i = j then (1 : F3) else 0 := by
  simp [basis, Pi.single_apply, eq_comm]

def E0 : A10 := basis 0
def E1 : A10 := basis 1
def E2 : A10 := basis 2
def M0 : A10 := basis 3
def M1 : A10 := basis 4
def M2 : A10 := basis 5
def N  : A10 := basis 6
def B0 : A10 := basis 7
def B1 : A10 := basis 8
def B2 : A10 := basis 9

def e : A10 := E0
def f : A10 := B0

/-! ## Span of a subset of the basis -/

def coordKer (S : Finset (Fin 10)) : Submodule F3 A10 where
  carrier := {x | ∀ i, i ∉ S → x i = 0}
  zero_mem' := by intro i hi; simp
  add_mem' := by intro x y hx hy i hi; simp [hx i hi, hy i hi]
  smul_mem' := by intro r x hx i hi; simp [hx i hi]

lemma mem_span_basis_subset_iff (S : Finset (Fin 10)) (x : A10) :
    x ∈ Submodule.span F3 (basis '' (S : Set (Fin 10))) ↔ ∀ i, i ∉ S → x i = 0 := by
  constructor
  · intro hx
    change x ∈ coordKer S at *
    refine Submodule.span_le.mpr ?_ hx
    rintro y ⟨i, hiS, rfl⟩ j hj
    have hji : j ≠ i := by intro h; exact hj (h ▸ hiS)
    simp [basis, Pi.single_apply, hji, eq_comm]
  · intro hx
    have hxsum : x = ∑ i ∈ S, x i • basis i := by
      ext j
      simp [Finset.sum_apply, basis_apply]
      by_cases hj : j ∈ S
      · intro h; exact absurd hj h
      · intro _; exact hx j hj
    rw [hxsum]
    apply Submodule.sum_mem
    intro i hi
    apply Submodule.smul_mem
    exact Submodule.subset_span ⟨i, hi, rfl⟩



/-! ## Peirce pieces -/

def cornerE : Submodule F3 A10 :=
  LinearMap.ker (LinearMap.mulLeftRight F3 (e, e) - LinearMap.id)

def cornerF : Submodule F3 A10 :=
  LinearMap.ker (LinearMap.mulLeftRight F3 (f, f) - LinearMap.id)

def pieceEF : Submodule F3 A10 :=
  LinearMap.ker (LinearMap.mulLeftRight F3 (e, f) - LinearMap.id)

def pieceFE : Submodule F3 A10 :=
  LinearMap.ker (LinearMap.mulLeftRight F3 (f, e) - LinearMap.id)

lemma mem_cornerE (x : A10) : x ∈ cornerE ↔ e * x * e = x := by
  simp [cornerE, sub_eq_zero]

lemma mem_cornerF (x : A10) : x ∈ cornerF ↔ f * x * f = x := by
  simp [cornerF, sub_eq_zero]

lemma mem_pieceEF (x : A10) : x ∈ pieceEF ↔ e * x * f = x := by
  simp [pieceEF, sub_eq_zero]

lemma mem_pieceFE (x : A10) : x ∈ pieceFE ↔ f * x * e = x := by
  simp [pieceFE, sub_eq_zero]

lemma peirceEE_proj (x : A10) : e * x * e = x 0 • E0 + x 1 • E1 + x 2 • E2 := by
  ext i
  fin_cases i <;> simp [e, E0, E1, E2, basis, mulA]

lemma peirceFF_proj (x : A10) : f * x * f = x 7 • B0 + x 8 • B1 + x 9 • B2 := by
  ext i
  fin_cases i <;> simp [f, B0, B1, B2, basis, mulA]

lemma peirceEF_proj (x : A10) : e * x * f = x 3 • M0 + x 4 • M1 + x 5 • M2 := by
  ext i
  fin_cases i <;> simp [e, f, E0, B0, M0, M1, M2, basis, mulA]

lemma peirceFE_proj (x : A10) : f * x * e = x 6 • N := by
  ext i
  fin_cases i <;> simp [e, f, E0, B0, N, basis, mulA]

def peirceEE : Submodule F3 A10 := Submodule.span F3 ({E0, E1, E2} : Set A10)
def peirceFF : Submodule F3 A10 := Submodule.span F3 ({B0, B1, B2} : Set A10)
def peirceEF : Submodule F3 A10 := Submodule.span F3 ({M0, M1, M2} : Set A10)
def peirceFE : Submodule F3 A10 := Submodule.span F3 ({N} : Set A10)

lemma cornerE_eq_peirceEE : cornerE = peirceEE := by
  apply le_antisymm
  · intro x hx
    rw [mem_cornerE] at hx
    have hxeq : x = x 0 • E0 + x 1 • E1 + x 2 • E2 := hx.symm.trans (peirceEE_proj x)
    rw [hxeq]
    unfold peirceEE
    exact Submodule.add_mem _ (Submodule.add_mem _
      (Submodule.smul_mem _ _ (Submodule.subset_span (by simp)))
      (Submodule.smul_mem _ _ (Submodule.subset_span (by simp))))
      (Submodule.smul_mem _ _ (Submodule.subset_span (by simp)))
  · unfold peirceEE
    apply Submodule.span_le.mpr
    intro y hy
    change y ∈ cornerE
    rw [mem_cornerE]
    simp only [Set.mem_insert_iff, Set.mem_singleton_iff] at hy
    rcases hy with rfl | rfl | rfl <;> (ext i; fin_cases i <;> simp [e, f, E0, E1, E2, B0, B1, B2, M0, M1, M2, N, basis, mulA])

lemma cornerF_eq_peirceFF : cornerF = peirceFF := by
  apply le_antisymm
  · intro x hx
    rw [mem_cornerF] at hx
    have hxeq : x = x 7 • B0 + x 8 • B1 + x 9 • B2 := hx.symm.trans (peirceFF_proj x)
    rw [hxeq]
    unfold peirceFF
    exact Submodule.add_mem _ (Submodule.add_mem _
      (Submodule.smul_mem _ _ (Submodule.subset_span (by simp)))
      (Submodule.smul_mem _ _ (Submodule.subset_span (by simp))))
      (Submodule.smul_mem _ _ (Submodule.subset_span (by simp)))
  · unfold peirceFF
    apply Submodule.span_le.mpr
    intro y hy
    change y ∈ cornerF
    rw [mem_cornerF]
    simp only [Set.mem_insert_iff, Set.mem_singleton_iff] at hy
    rcases hy with rfl | rfl | rfl <;> (ext i; fin_cases i <;> simp [e, f, E0, E1, E2, B0, B1, B2, M0, M1, M2, N, basis, mulA])

lemma pieceEF_eq_peirceEF : pieceEF = peirceEF := by
  apply le_antisymm
  · intro x hx
    rw [mem_pieceEF] at hx
    have hxeq : x = x 3 • M0 + x 4 • M1 + x 5 • M2 := hx.symm.trans (peirceEF_proj x)
    rw [hxeq]
    unfold peirceEF
    exact Submodule.add_mem _ (Submodule.add_mem _
      (Submodule.smul_mem _ _ (Submodule.subset_span (by simp)))
      (Submodule.smul_mem _ _ (Submodule.subset_span (by simp))))
      (Submodule.smul_mem _ _ (Submodule.subset_span (by simp)))
  · unfold peirceEF
    apply Submodule.span_le.mpr
    intro y hy
    change y ∈ pieceEF
    rw [mem_pieceEF]
    simp only [Set.mem_insert_iff, Set.mem_singleton_iff] at hy
    rcases hy with rfl | rfl | rfl <;> (ext i; fin_cases i <;> simp [e, f, E0, E1, E2, B0, B1, B2, M0, M1, M2, N, basis, mulA])

lemma pieceFE_eq_peirceFE : pieceFE = peirceFE := by
  apply le_antisymm
  · intro x hx
    rw [mem_pieceFE] at hx
    have hxeq : x = x 6 • N := hx.symm.trans (peirceFE_proj x)
    rw [hxeq]
    unfold peirceFE
    exact Submodule.smul_mem _ _ (Submodule.subset_span (by simp))
  · unfold peirceFE
    apply Submodule.span_le.mpr
    intro y hy
    change y ∈ pieceFE
    rw [mem_pieceFE]
    simp only [Set.mem_singleton_iff] at hy
    rcases hy with rfl
    ext i; fin_cases i <;> simp [e, f, E0, E1, E2, B0, B1, B2, M0, M1, M2, N, basis, mulA]


/-! ## The centre -/

lemma smul_mul (r : F3) (x y : A10) : (r • x) * y = r • (x * y) := by
  ext i
  fin_cases i <;> simp [mulA] <;> ring

lemma mul_smul (r : F3) (x y : A10) : x * (r • y) = r • (x * y) := by
  ext i
  fin_cases i <;> simp [mulA] <;> ring

def centreSubmodule : Submodule F3 A10 where
  carrier := {x | ∀ y, x * y = y * x}
  zero_mem' := by intro y; simp
  add_mem' := by
    intro x z hx hz y
    rw [add_mul, mul_add, hx y, hz y]
  smul_mem' := by
    intro r x hx y
    rw [smul_mul, mul_smul, hx y]

lemma mem_centre_iff (x : A10) : x ∈ centreSubmodule ↔ x ∈ Set.center A10 := by
  constructor
  · intro h
    rw [Set.mem_center_iff]
    exact ⟨h, fun _ _ => (mul_assoc _ _ _).symm, fun _ _ => mul_assoc _ _ _⟩
  · intro h
    exact (Set.mem_center_iff.mp h).comm

def z0 : A10 := E0 + B0
def z1 : A10 := E1 + B1
def z2 : A10 := E2 + B2

def centreSpan : Submodule F3 A10 := Submodule.span F3 ({z0, z1, z2} : Set A10)

lemma z0_eq_one : z0 = 1 := by
  ext i
  fin_cases i <;> simp [z0, E0, B0, basis, oneA]

lemma z1_central : z1 ∈ centreSubmodule := by
  intro y
  ext i
  fin_cases i <;> simp [z1, E1, B1, basis, mulA]

lemma z2_central : z2 ∈ centreSubmodule := by
  intro y
  ext i
  fin_cases i <;> simp [z2, E2, B2, basis, mulA]

lemma z0_central : z0 ∈ centreSubmodule := by
  intro y
  rw [z0_eq_one]
  simp only [one_mul, mul_one]

lemma centre_coords (x : A10) (hx : ∀ y, x * y = y * x) :
    x 3 = 0 ∧ x 4 = 0 ∧ x 5 = 0 ∧ x 6 = 0 ∧ x 0 = x 7 ∧ x 1 = x 8 ∧ x 2 = x 9 := by
  have hE0 := hx E0
  have h3 := congrArg (fun z : A10 => z 3) hE0
  have h4 := congrArg (fun z : A10 => z 4) hE0
  have h5 := congrArg (fun z : A10 => z 5) hE0
  have h6 := congrArg (fun z : A10 => z 6) hE0
  have hM0 := hx M0
  have h03 := congrArg (fun z : A10 => z 3) hM0
  have h15 := congrArg (fun z : A10 => z 5) hM0
  have hM1 := hx M1
  have h04 := congrArg (fun z : A10 => z 4) hM1
  have h25 := congrArg (fun z : A10 => z 5) hM1
  simp [e, E0, M0, M1, basis, mulA] at h3 h4 h5 h6 h03 h15 h04 h25
  refine ⟨?_, ?_, ?_, ?_, ?_, ?_, ?_⟩
  · first | exact h3 | exact h3.symm
  · first | exact h4 | exact h4.symm
  · first | exact h5 | exact h5.symm
  · first | exact h6 | exact h6.symm
  · exact h03
  · exact h15
  · exact h25

lemma centre_eq_span : centreSubmodule = centreSpan := by
  apply le_antisymm
  · intro x hx
    have hcoord := centre_coords x hx
    obtain ⟨h3, h4, h5, h6, h07, h18, h29⟩ := hcoord
    have hxdecomp : x = x 0 • z0 + x 1 • z1 + x 2 • z2 := by
      ext i
      fin_cases i <;>
        simp [z0, z1, z2, E0, E1, E2, B0, B1, B2, basis, h3, h4, h5, h6, h07, h18, h29]
    rw [hxdecomp]
    unfold centreSpan
    exact Submodule.add_mem _ (Submodule.add_mem _
      (Submodule.smul_mem _ _ (Submodule.subset_span (by simp)))
      (Submodule.smul_mem _ _ (Submodule.subset_span (by simp))))
      (Submodule.smul_mem _ _ (Submodule.subset_span (by simp)))
  · unfold centreSpan
    apply Submodule.span_le.mpr
    intro y hy
    simp only [Set.mem_insert_iff, Set.mem_singleton_iff] at hy
    rcases hy with rfl | rfl | rfl
    · exact z0_central
    · exact z1_central
    · exact z2_central

def centreBasis : Fin 3 → A10
  | 0 => z0
  | 1 => z1
  | 2 => z2

lemma centreSpan_eq_range : centreSpan = Submodule.span F3 (Set.range centreBasis) := by
  unfold centreSpan
  congr 1
  ext y
  constructor
  · intro hy
    simp only [Set.mem_insert_iff, Set.mem_singleton_iff] at hy
    rcases hy with rfl | rfl | rfl
    · exact ⟨0, rfl⟩
    · exact ⟨1, rfl⟩
    · exact ⟨2, rfl⟩
  · rintro ⟨i, rfl⟩
    fin_cases i <;> simp [centreBasis]

lemma centreBasis_linearIndependent : LinearIndependent F3 centreBasis := by
  rw [Fintype.linearIndependent_iff]
  intro g hg i
  have h0 := congrArg (fun z : A10 => z 0) hg
  have h1 := congrArg (fun z : A10 => z 1) hg
  have h2 := congrArg (fun z : A10 => z 2) hg
  simp [Fin.sum_univ_three, centreBasis, z0, z1, z2, E0, E1, E2, B0, B1, B2, basis] at h0 h1 h2
  fin_cases i
  · exact h0
  · exact h1
  · exact h2

lemma centre_finrank : Module.finrank F3 centreSubmodule = 3 := by
  rw [centre_eq_span, centreSpan_eq_range]
  rw [finrank_span_eq_card centreBasis_linearIndependent]
  exact Fintype.card_fin 3


/-! ## Basic properties and Lemma `lem:a10-basic` -/

def linEquivA : A10 ≃ₗ[F3] (Fin 10 → F3) where
  toFun := A10.toFun
  invFun := A10.mk
  map_add' := by intro x y; funext i; rfl
  map_smul' := by intro r x; funext i; exact congrFun (toFun_smul r x) i
  left_inv := by intro x; cases x; rfl
  right_inv := by intro x; rfl

lemma finrank_A10 : Module.finrank F3 A10 = 10 := by
  rw [LinearEquiv.finrank_eq linEquivA]
  exact Module.finrank_fin_fun F3

lemma F3_add_self_eq_zero : ∀ r : F3, r + r = 0 → r = 0 := by decide

lemma two_torsion_free : ∀ a : A10, a + a = 0 → a = 0 := by
  intro a h
  ext i
  exact F3_add_self_eq_zero (a i) (by simpa using congrArg (fun z : A10 => z i) h)

lemma e_mul_e : e * e = e := by
  ext i; fin_cases i <;> simp [e, E0, basis, mulA]

lemma f_mul_f : f * f = f := by
  ext i; fin_cases i <;> simp [f, B0, basis, mulA]

lemma e_ne_zero : e ≠ 0 := by
  intro h
  have h0 := congrArg (fun z : A10 => z 0) h
  simp [e, E0, basis] at h0

lemma e_ne_one : e ≠ 1 := by
  intro h
  have h0 := congrArg (fun z : A10 => z 0) h
  have h7 := congrArg (fun z : A10 => z 7) h
  simp [e, E0, basis, oneA] at h0 h7

lemma f_ne_zero : f ≠ 0 := by
  intro h
  have h7 := congrArg (fun z : A10 => z 7) h
  simp [f, B0, basis] at h7

lemma f_ne_one : f ≠ 1 := by
  intro h
  have h0 := congrArg (fun z : A10 => z 0) h
  have h7 := congrArg (fun z : A10 => z 7) h
  simp [f, B0, basis, oneA] at h0 h7

lemma one_eq_E0_add_B0 : (1 : A10) = E0 + B0 := (z0_eq_one).symm

lemma e_add_f : e + f = 1 := z0_eq_one

theorem lem_a10_basic :
    (∀ x y z : A10, (x * y) * z = x * (y * z)) ∧
    (∀ x : A10, 1 * x = x ∧ x * 1 = x) ∧
    Module.finrank F3 A10 = 10 ∧
    (∀ a : A10, a + a = 0 → a = 0) ∧
    (e = E0 ∧ f = B0 ∧ e * e = e ∧ f * f = f ∧
      e ≠ 0 ∧ e ≠ 1 ∧ f ≠ 0 ∧ f ≠ 1) ∧
    (1 : A10) = E0 + B0 ∧
    (cornerE = Submodule.span F3 ({E0, E1, E2} : Set A10) ∧
     cornerF = Submodule.span F3 ({B0, B1, B2} : Set A10) ∧
     pieceEF = Submodule.span F3 ({M0, M1, M2} : Set A10) ∧
     pieceFE = Submodule.span F3 ({N} : Set A10)) ∧
    centreSubmodule = Submodule.span F3 ({E0 + B0, E1 + B1, E2 + B2} : Set A10) ∧
    Module.finrank F3 centreSubmodule = 3 := by
  refine ⟨fun x y z => mul_assoc x y z, fun x => ⟨one_mul x, mul_one x⟩,
    finrank_A10, two_torsion_free,
    ⟨rfl, rfl, e_mul_e, f_mul_f, e_ne_zero, e_ne_one, f_ne_zero, f_ne_one⟩,
    one_eq_E0_add_B0, ?_, ?_, centre_finrank⟩
  · exact ⟨cornerE_eq_peirceEE, cornerF_eq_peirceFF, pieceEF_eq_peirceEF, pieceFE_eq_peirceFE⟩
  · simpa [centreSpan, z0, z1, z2] using centre_eq_span


/-! ## The map delta and Theorems `thm:lie`, `thm:ltd` -/

def deltaFun (x : A10) : A10 :=
  ⟨![ x 0, x 1, x 2, 0, 0, 0, x 6, x 0, x 1, x 2 ]⟩

def delta : A10 →ₗ[F3] A10 where
  toFun := deltaFun
  map_add' := by intro x y; ext i; fin_cases i <;> simp [deltaFun]
  map_smul' := by intro r x; ext i; fin_cases i <;> simp [deltaFun]

@[simp] theorem delta_apply (x : A10) : delta x = deltaFun x := rfl

lemma delta_E0 : delta E0 = E0 + B0 := by
  ext i; fin_cases i <;> simp [delta, deltaFun, E0, B0, basis]
lemma delta_E1 : delta E1 = E1 + B1 := by
  ext i; fin_cases i <;> simp [delta, deltaFun, E1, B1, basis]
lemma delta_E2 : delta E2 = E2 + B2 := by
  ext i; fin_cases i <;> simp [delta, deltaFun, E2, B2, basis]
lemma delta_M0 : delta M0 = 0 := by
  ext i; fin_cases i <;> simp [delta, deltaFun, M0, basis]
lemma delta_M1 : delta M1 = 0 := by
  ext i; fin_cases i <;> simp [delta, deltaFun, M1, basis]
lemma delta_M2 : delta M2 = 0 := by
  ext i; fin_cases i <;> simp [delta, deltaFun, M2, basis]
lemma delta_N : delta N = N := by
  ext i; fin_cases i <;> simp [delta, deltaFun, N, basis]
lemma delta_B0 : delta B0 = 0 := by
  ext i; fin_cases i <;> simp [delta, deltaFun, B0, basis]
lemma delta_B1 : delta B1 = 0 := by
  ext i; fin_cases i <;> simp [delta, deltaFun, B1, basis]
lemma delta_B2 : delta B2 = 0 := by
  ext i; fin_cases i <;> simp [delta, deltaFun, B2, basis]

/-- A linear map satisfying the Lie-derivation rule is a Lie triple derivation. -/
def IsLieTripleDerivation (D : A10 →ₗ[F3] A10) : Prop :=
  ∀ u v w : A10,
    D (commutator (commutator u v) w) =
      commutator (commutator (D u) v) w +
        commutator (commutator u (D v)) w +
        commutator (commutator u v) (D w)

lemma isLieTripleDerivation_of_isLieDerivation {D : A10 →ₗ[F3] A10}
    (hD : IsLieDerivation D.toAddMonoidHom) : IsLieTripleDerivation D := by
  intro u v w
  have h1 := hD (commutator u v) w
  have h2 := hD u v
  change D (commutator (commutator u v) w) =
    commutator (D (commutator u v)) w + commutator (commutator u v) (D w) at h1
  change D (commutator u v) = commutator (D u) v + commutator u (D v) at h2
  rw [h1, h2]
  simp only [commutator, map_add, map_sub]
  noncomm_ring

theorem thm_lie : IsLieDerivation delta.toAddMonoidHom := by
  intro x y
  ext i
  fin_cases i <;> simp [delta, deltaFun, commutator, mulA] <;> ring

theorem thm_ltd : IsLieTripleDerivation delta :=
  isLieTripleDerivation_of_isLieDerivation thm_lie


/-! ## Standard forms and Theorem `thm:nonstandard` -/

def commutatorSubmodule : Submodule F3 A10 :=
  Submodule.span F3 {C : A10 | ∃ u v : A10, C = commutator u v}

def doubleCommutatorSubmodule : Submodule F3 A10 :=
  Submodule.span F3 {C : A10 | ∃ u v w : A10, C = commutator (commutator u v) w}

/-- Singular Jordan derivations in the sense of Benkovic (2015), Section 2 (4):
`δ(eAe + fAf) = 0`, `δ(eAf) ⊆ fAe`, `δ(fAe) ⊆ eAf`. -/
def IsSingularJordanDerivation (D : A10 →ₗ[F3] A10) : Prop :=
  IsJordanDerivation D.toAddMonoidHom ∧
    (∀ x ∈ cornerE, D x = 0) ∧
    (∀ x ∈ cornerF, D x = 0) ∧
    (∀ x ∈ pieceEF, D x ∈ pieceFE) ∧
    (∀ x ∈ pieceFE, D x ∈ pieceEF)

/-- The standard form `d + γ` for Lie derivations: `d` a derivation,
`γ : A → Z(A)` linear and vanishing on `[A,A]`. -/
def IsLieStandardForm (D : A10 →ₗ[F3] A10) : Prop :=
  ∃ (d γ : A10 →ₗ[F3] A10),
    IsDerivation d.toAddMonoidHom ∧
      (∀ x : A10, γ x ∈ Set.center A10) ∧
      (∀ c ∈ commutatorSubmodule, γ c = 0) ∧
      D = d + γ

/-- The standard form `d + δ_s + γ` for Lie triple derivations: `d` a
derivation, `δ_s` a singular Jordan derivation, `γ : A → Z(A)` linear and
vanishing on `[[A,A],A]`. -/
def IsLieTripleStandardForm (D : A10 →ₗ[F3] A10) : Prop :=
  ∃ (d δs γ : A10 →ₗ[F3] A10),
    IsDerivation d.toAddMonoidHom ∧
      IsSingularJordanDerivation δs ∧
      (∀ x : A10, γ x ∈ Set.center A10) ∧
      (∀ c ∈ doubleCommutatorSubmodule, γ c = 0) ∧
      D = d + δs + γ

/-- Condition (c) of Theorem 3.4 / Corollary 3.6 of Benkovic. -/
def ConditionC (D : A10 →ₗ[F3] A10) : Prop :=
  ∀ m ∈ pieceEF, ∀ n ∈ pieceFE,
    e * D (n * m) * e + f * D (m * n) * f ∈ Set.center A10

lemma e_mul_f_zero : e * f = 0 := by
  ext i; fin_cases i <;> simp [e, f, E0, B0, basis, mulA]

lemma f_mul_e_zero : f * e = 0 := by
  ext i; fin_cases i <;> simp [e, f, E0, B0, basis, mulA]

lemma N_mul_M0 : N * M0 = -B2 := by
  ext i; fin_cases i <;> simp [N, M0, B2, basis, mulA]

lemma M0_mul_N : M0 * N = E2 := by
  ext i; fin_cases i <;> simp [N, M0, E2, basis, mulA]

lemma peirceEF_identities {m : A10} (hm : m ∈ pieceEF) :
    e * m = m ∧ m * f = m ∧ m * e = 0 ∧ f * m = 0 := by
  have hemf : e * m * f = m := (mem_pieceEF m).mp hm
  refine ⟨?_, ?_, ?_, ?_⟩
  · calc e * m = e * (e * m * f) := by rw [hemf]
      _ = (e * e) * m * f := by noncomm_ring
      _ = m := by rw [e_mul_e, hemf]
  · calc m * f = (e * m * f) * f := by rw [hemf]
      _ = e * m * (f * f) := by noncomm_ring
      _ = m := by rw [f_mul_f, hemf]
  · calc m * e = (e * m * f) * e := congrArg (fun x : A10 => x * e) hemf.symm
      _ = e * m * (f * e) := by noncomm_ring
      _ = 0 := by rw [f_mul_e_zero, mul_zero]
  · calc f * m = f * (e * m * f) := congrArg (fun x : A10 => f * x) hemf.symm
      _ = (f * e) * m * f := by noncomm_ring
      _ = 0 := by rw [f_mul_e_zero, zero_mul, zero_mul]

lemma peirceFE_identities {n : A10} (hn : n ∈ pieceFE) :
    f * n = n ∧ n * e = n ∧ n * f = 0 ∧ e * n = 0 := by
  have hfne : f * n * e = n := (mem_pieceFE n).mp hn
  refine ⟨?_, ?_, ?_, ?_⟩
  · calc f * n = f * (f * n * e) := by rw [hfne]
      _ = (f * f) * n * e := by noncomm_ring
      _ = n := by rw [f_mul_f, hfne]
  · calc n * e = (f * n * e) * e := by rw [hfne]
      _ = f * n * (e * e) := by noncomm_ring
      _ = n := by rw [e_mul_e, hfne]
  · calc n * f = (f * n * e) * f := congrArg (fun x : A10 => x * f) hfne.symm
      _ = f * n * (e * f) := by noncomm_ring
      _ = 0 := by rw [e_mul_f_zero, mul_zero]
  · calc e * n = e * (f * n * e) := congrArg (fun x : A10 => e * x) hfne.symm
      _ = (e * f) * n * e := by noncomm_ring
      _ = 0 := by rw [e_mul_f_zero, zero_mul, zero_mul]

lemma derivation_peirce_zero {d : A10 →ₗ[F3] A10}
    (hd : IsDerivation d.toAddMonoidHom) {m n : A10}
    (hm : m ∈ pieceEF) (hn : n ∈ pieceFE) :
    e * d (n * m) * e = 0 ∧ f * d (m * n) * f = 0 := by
  obtain ⟨hem, hmf, hme, hfm⟩ := peirceEF_identities hm
  obtain ⟨hfn, hne, hnf, hen⟩ := peirceFE_identities hn
  have hd1 : d (n * m) = d n * m + n * d m := hd n m
  have hd2 : d (m * n) = d m * n + m * d n := hd m n
  constructor
  · rw [hd1]
    calc e * (d n * m + n * d m) * e
        = (e * d n) * (m * e) + (e * n) * d m * e := by noncomm_ring
      _ = 0 := by simp [hme, hen]
  · rw [hd2]
    calc f * (d m * n + m * d n) * f
        = (f * d m) * (n * f) + (f * m) * d n * f := by noncomm_ring
      _ = 0 := by simp [hnf, hfm]

lemma singularJordan_peirce_zero {ds : A10 →ₗ[F3] A10}
    (hs : IsSingularJordanDerivation ds) {m n : A10}
    (hm : m ∈ pieceEF) (hn : n ∈ pieceFE) :
    e * ds (n * m) * e = 0 ∧ f * ds (m * n) * f = 0 := by
  obtain ⟨hJ, hkillE, hkillF, hmaps1, hmaps2⟩ := hs
  obtain ⟨hem, hmf, hme, hfm⟩ := peirceEF_identities hm
  obtain ⟨hfn, hne, hnf, hen⟩ := peirceFE_identities hn
  have hnmF : n * m ∈ cornerF := by
    rw [mem_cornerF]
    calc f * (n * m) * f = (f * n) * (m * f) := by noncomm_ring
      _ = n * m := by rw [hfn, hmf]
  have hmnE : m * n ∈ cornerE := by
    rw [mem_cornerE]
    calc e * (m * n) * e = (e * m) * (n * e) := by noncomm_ring
      _ = m * n := by rw [hem, hne]
  have hsF : ds (n * m) = 0 := hkillF (n * m) hnmF
  have hsE : ds (m * n) = 0 := hkillE (m * n) hmnE
  constructor <;> simp [hsF, hsE]

lemma central_sandwich (z : A10) (hz : ∀ y : A10, z * y = y * z) :
    e * z * e + f * z * f = z := by
  have heze : e * z * e = e * z := by
    calc e * z * e = e * (z * e) := by rw [mul_assoc]
      _ = e * (e * z) := by rw [hz e]
      _ = (e * e) * z := by rw [mul_assoc]
      _ = e * z := by rw [e_mul_e]
  have hfzf : f * z * f = f * z := by
    calc f * z * f = f * (z * f) := by rw [mul_assoc]
      _ = f * (f * z) := by rw [hz f]
      _ = (f * f) * z := by rw [mul_assoc]
      _ = f * z := by rw [f_mul_f]
  rw [heze, hfzf, ← add_mul, e_add_f, one_mul]

lemma commutator_e_m {m : A10} (hm : m ∈ pieceEF) : commutator e m = m := by
  obtain ⟨hem, hmf, hme, hfm⟩ := peirceEF_identities hm
  rw [commutator, hem, hme, sub_zero]

lemma gamma_peirce_eq {γ : A10 →ₗ[F3] A10} {m n : A10}
    (hm : m ∈ pieceEF) (hn : n ∈ pieceFE)
    (hzero : γ (commutator m n) = 0) :
    γ (m * n) = γ (n * m) := by
  have hsub : γ (m * n) - γ (n * m) = 0 := by
    rw [← map_sub]
    have hcomm : m * n - n * m = commutator m n := rfl
    rw [hcomm, hzero]
  exact sub_eq_zero.mp hsub

lemma conditionC_of_lieStandard {D : A10 →ₗ[F3] A10}
    (h : IsLieStandardForm D) : ConditionC D := by
  obtain ⟨d, γ, hd, hγcent, hγkill, rfl⟩ := h
  intro m hm n hn
  obtain ⟨hd1, hd2⟩ := derivation_peirce_zero hd hm hn
  have hγzero : γ (commutator m n) = 0 :=
    hγkill (commutator m n) (Submodule.subset_span ⟨m, n, rfl⟩)
  have hγeq : γ (m * n) = γ (n * m) := gamma_peirce_eq hm hn hγzero
  have hzmem : γ (n * m) ∈ Set.center A10 := hγcent (n * m)
  have hzcomm : ∀ y : A10, γ (n * m) * y = y * γ (n * m) :=
    fun y => (Set.mem_center_iff.mp hzmem).comm y
  have hsum : e * γ (n * m) * e + f * γ (m * n) * f = γ (n * m) := by
    rw [hγeq]
    exact central_sandwich (γ (n * m)) hzcomm
  simp only [LinearMap.add_apply]
  have hcalc : e * (d (n * m) + γ (n * m)) * e + f * (d (m * n) + γ (m * n)) * f
      = (e * d (n * m) * e + f * d (m * n) * f)
        + (e * γ (n * m) * e + f * γ (m * n) * f) := by noncomm_ring
  rw [hcalc, hd1, hd2, hsum]
  simpa using hzmem

lemma conditionC_of_tripleStandard {D : A10 →ₗ[F3] A10}
    (h : IsLieTripleStandardForm D) : ConditionC D := by
  obtain ⟨d, δs, γ, hd, hs, hγcent, hγkill, rfl⟩ := h
  intro m hm n hn
  obtain ⟨hd1, hd2⟩ := derivation_peirce_zero hd hm hn
  obtain ⟨hs1, hs2⟩ := singularJordan_peirce_zero hs hm hn
  have hce : commutator e m = m := commutator_e_m hm
  have hcomm_mem : commutator m n ∈ doubleCommutatorSubmodule := by
    apply Submodule.subset_span
    exact ⟨e, m, n, by rw [hce]⟩
  have hγzero : γ (commutator m n) = 0 := hγkill (commutator m n) hcomm_mem
  have hγeq : γ (m * n) = γ (n * m) := gamma_peirce_eq hm hn hγzero
  have hzmem : γ (n * m) ∈ Set.center A10 := hγcent (n * m)
  have hzcomm : ∀ y : A10, γ (n * m) * y = y * γ (n * m) :=
    fun y => (Set.mem_center_iff.mp hzmem).comm y
  have hsum : e * γ (n * m) * e + f * γ (m * n) * f = γ (n * m) := by
    rw [hγeq]
    exact central_sandwich (γ (n * m)) hzcomm
  simp only [LinearMap.add_apply]
  have hcalc : e * (d (n * m) + δs (n * m) + γ (n * m)) * e +
      f * (d (m * n) + δs (m * n) + γ (m * n)) * f =
      (e * d (n * m) * e + f * d (m * n) * f)
        + (e * δs (n * m) * e + f * δs (m * n) * f)
        + (e * γ (n * m) * e + f * γ (m * n) * f) := by noncomm_ring
  rw [hcalc, hd1, hd2, hsum]
  have hsd1 : e * δs (n * m) * e = 0 := hs1
  have hsd2 : f * δs (m * n) * f = 0 := hs2
  rw [hsd1, hsd2]
  simpa using hzmem

lemma B2_not_central : B2 ∉ Set.center A10 := by
  intro hB2
  have hcomm := (Set.mem_center_iff.mp hB2).comm M1
  have h5 := congrArg (fun z : A10 => z 5) hcomm
  simp [B2, M1, basis, mulA] at h5

theorem thm_nonstandard :
    ¬ IsLieStandardForm delta ∧ ¬ IsLieTripleStandardForm delta := by
  have hc : ¬ ConditionC delta := by
    intro h
    have hM0 : M0 ∈ pieceEF := by
      rw [pieceEF_eq_peirceEF]
      unfold peirceEF
      exact Submodule.subset_span (Set.mem_insert M0 _)
    have hN : N ∈ pieceFE := by
      rw [pieceFE_eq_peirceFE]
      unfold peirceFE
      exact Submodule.subset_span (Set.mem_singleton N)
    have hmem := h M0 hM0 N hN
    have hleft : e * delta (N * M0) * e = 0 := by
      rw [N_mul_M0, map_neg, delta_B2, neg_zero]
      rw [mul_zero, zero_mul]
    have hright : f * delta (M0 * N) * f = B2 := by
      rw [M0_mul_N, delta_E2]
      ext i; fin_cases i <;> simp [f, B0, E2, B2, basis, mulA]
    have hval : e * delta (N * M0) * e + f * delta (M0 * N) * f = B2 := by
      rw [hleft, hright, zero_add]
    rw [hval] at hmem
    exact B2_not_central hmem
  exact ⟨fun hL => hc (conditionC_of_lieStandard hL),
    fun hT => hc (conditionC_of_tripleStandard hT)⟩


/-! ## Benkovic hypotheses and assumptions in the paper's terms -/

/-- The generators of `R(B)`: all idempotents of `B` and all commutators of
elements of `B`. -/
def cornerGenerators (B : Submodule F3 A10) : Set A10 :=
  {x | x ∈ B ∧ x * x = x} ∪ {x | ∃ u ∈ B, ∃ v ∈ B, x = commutator u v}

/-- The condition `B = R_K(B)` for a `K`-algebra structure on `A_10`: every
element of `B` lies in the `K`-subalgebra generated by the idempotents and
commutators of `B`. -/
def IsCornerGenerated (K : Type*) [CommRing K] [Algebra K A10]
    (B : Submodule F3 A10) : Prop :=
  ∀ x ∈ B, x ∈ Algebra.adjoin K (cornerGenerators B)

/-- An element central in the corner `B` (`Z(B)`). -/
def IsCentralIn (B : Submodule F3 A10) (z : A10) : Prop :=
  z ∈ B ∧ ∀ w ∈ B, z * w = w * z

def centreCornerE : Set A10 := {z | IsCentralIn cornerE z}
def centreCornerF : Set A10 := {z | IsCentralIn cornerF z}

/-- `Z(A)e = {z e : z ∈ Z(A)}`. -/
def centreTimesE : Set A10 := {x | ∃ z ∈ centreSubmodule, x = z * e}
def centreTimesF : Set A10 := {x | ∃ z ∈ centreSubmodule, x = z * f}

/-- Condition (2) of Benkovic (2015). -/
def BenkovicCondition2 : Prop :=
  ∀ x : A10,
    ((∀ m ∈ pieceEF, (e * x * e) * m = 0) →
     (∀ n ∈ pieceFE, n * (e * x * e) = 0) →
     e * x * e = 0) ∧
    ((∀ m ∈ pieceEF, m * (f * x * f) = 0) →
     (∀ n ∈ pieceFE, (f * x * f) * n = 0) →
     f * x * f = 0)

/-- Condition (41) of Benkovic for a corner/subalgebra `B`:
`[x,B] ⊆ Z(B) ⇒ x ∈ Z(B)`. -/
def Condition41 (B : Submodule F3 A10) : Prop :=
  ∀ x ∈ B, (∀ y ∈ B, IsCentralIn B (commutator x y)) → IsCentralIn B x

/-- A central ideal of `B`: a nonzero ideal of `B` contained in `Z(B)`. -/
def HasCentralIdeal (B : Submodule F3 A10) : Prop :=
  ∃ I : Submodule F3 A10,
    I ≠ ⊥ ∧ I ≤ B ∧
      (∀ x ∈ I, ∀ b ∈ B, x * b ∈ I ∧ b * x ∈ I) ∧
      (∀ x ∈ I, IsCentralIn B x)

def AssumptionA (K : Type*) [CommRing K] [Algebra K A10] : Prop :=
  IsCornerGenerated K cornerE ∧ IsCornerGenerated K cornerF

def AssumptionB (K : Type*) [CommRing K] [Algebra K A10] : Prop :=
  IsCornerGenerated K cornerE ∧ centreCornerE = centreTimesE

def AssumptionC (K : Type*) [CommRing K] [Algebra K A10] : Prop :=
  IsCornerGenerated K cornerF ∧ centreCornerF = centreTimesF

def AssumptionD : Prop :=
  centreCornerE = centreTimesE ∧ centreCornerF = centreTimesF ∧
    (Condition41 cornerE ∨ Condition41 cornerF)

def AssumptionI (K : Type*) [CommRing K] [Algebra K A10] : Prop :=
  IsCornerGenerated K cornerE ∨ centreCornerF = centreTimesF

def AssumptionII (K : Type*) [CommRing K] [Algebra K A10] : Prop :=
  IsCornerGenerated K cornerF ∨ centreCornerE = centreTimesE

def Assumption1 : Prop := ¬ HasCentralIdeal cornerE
def Assumption2 : Prop := ¬ HasCentralIdeal cornerF

/-- The set in condition (3) of Theorem 5.1 for a given `m0 ∈ eAf`. -/
def Cond3Set (m0 : A10) : Set A10 :=
  {x | ∃ a b : A10,
    IsCentralIn cornerE a ∧ IsCentralIn cornerF b ∧
      a * m0 = m0 * b ∧ x = a + b}

/-- The set in condition (4) of Theorem 5.1 for a given `n0 ∈ fAe`. -/
def Cond4Set (n0 : A10) : Set A10 :=
  {x | ∃ a b : A10,
    IsCentralIn cornerE a ∧ IsCentralIn cornerF b ∧
      b * n0 = n0 * a ∧ x = a + b}

def Assumption3 : Prop :=
  ∃ m0 ∈ pieceEF, (centreSubmodule : Set A10) = Cond3Set m0

def Assumption4 : Prop :=
  ∃ n0 ∈ pieceFE, (centreSubmodule : Set A10) = Cond4Set n0

/-! ### Corner basic facts -/

lemma cornerE_left {x : A10} (hx : x ∈ cornerE) : e * x = x := by
  have h : e * x * e = x := (mem_cornerE x).mp hx
  calc e * x = e * (e * x * e) := by rw [h]
    _ = (e * e) * x * e := by noncomm_ring
    _ = x := by rw [e_mul_e, h]

lemma cornerE_right {x : A10} (hx : x ∈ cornerE) : x * e = x := by
  have h : e * x * e = x := (mem_cornerE x).mp hx
  calc x * e = (e * x * e) * e := by rw [h]
    _ = e * x * (e * e) := by noncomm_ring
    _ = x := by rw [e_mul_e, h]

lemma cornerF_left {x : A10} (hx : x ∈ cornerF) : f * x = x := by
  have h : f * x * f = x := (mem_cornerF x).mp hx
  calc f * x = f * (f * x * f) := by rw [h]
    _ = (f * f) * x * f := by noncomm_ring
    _ = x := by rw [f_mul_f, h]

lemma cornerF_right {x : A10} (hx : x ∈ cornerF) : x * f = x := by
  have h : f * x * f = x := (mem_cornerF x).mp hx
  calc x * f = (f * x * f) * f := by rw [h]
    _ = f * x * (f * f) := by noncomm_ring
    _ = x := by rw [f_mul_f, h]

lemma cornerE_mul_mem {x y : A10} (hx : x ∈ cornerE) (hy : y ∈ cornerE) :
    x * y ∈ cornerE := by
  rw [mem_cornerE]
  calc e * (x * y) * e = (e * x) * (y * e) := by noncomm_ring
    _ = x * y := by rw [cornerE_left hx, cornerE_right hy]

lemma cornerF_mul_mem {x y : A10} (hx : x ∈ cornerF) (hy : y ∈ cornerF) :
    x * y ∈ cornerF := by
  rw [mem_cornerF]
  calc f * (x * y) * f = (f * x) * (y * f) := by noncomm_ring
    _ = x * y := by rw [cornerF_left hx, cornerF_right hy]

lemma cornerE_comm {x y : A10} (hx : x ∈ cornerE) (hy : y ∈ cornerE) :
    x * y = y * x := by
  have hxeq : x = x 0 • E0 + x 1 • E1 + x 2 • E2 :=
    ((mem_cornerE x).mp hx).symm.trans (peirceEE_proj x)
  have hyeq : y = y 0 • E0 + y 1 • E1 + y 2 • E2 :=
    ((mem_cornerE y).mp hy).symm.trans (peirceEE_proj y)
  rw [hxeq, hyeq]
  ext i
  fin_cases i <;> simp [E0, E1, E2, basis, mulA] <;> ring

lemma cornerF_comm {x y : A10} (hx : x ∈ cornerF) (hy : y ∈ cornerF) :
    x * y = y * x := by
  have hxeq : x = x 7 • B0 + x 8 • B1 + x 9 • B2 :=
    ((mem_cornerF x).mp hx).symm.trans (peirceFF_proj x)
  have hyeq : y = y 7 • B0 + y 8 • B1 + y 9 • B2 :=
    ((mem_cornerF y).mp hy).symm.trans (peirceFF_proj y)
  rw [hxeq, hyeq]
  ext i
  fin_cases i <;> simp [B0, B1, B2, basis, mulA] <;> ring

lemma centreCornerE_eq_cornerE : centreCornerE = (cornerE : Set A10) := by
  ext z
  constructor
  · intro hz; exact hz.1
  · intro hz; exact ⟨hz, fun w hw => cornerE_comm hz hw⟩

lemma centreCornerF_eq_cornerF : centreCornerF = (cornerF : Set A10) := by
  ext z
  constructor
  · intro hz; exact hz.1
  · intro hz; exact ⟨hz, fun w hw => cornerF_comm hz hw⟩

lemma centreTimesE_eq_cornerE : centreTimesE = (cornerE : Set A10) := by
  ext x
  constructor
  · rintro ⟨z, hz, rfl⟩
    change z * e ∈ cornerE
    rw [mem_cornerE]
    have hez : e * z = z * e := (hz e).symm
    calc e * (z * e) * e = e * (e * z) * e := by rw [hz e]
      _ = (e * e) * z * e := by noncomm_ring
      _ = e * z * e := by rw [e_mul_e]
      _ = (z * e) * e := by rw [hez]
      _ = z * e := by rw [mul_assoc, e_mul_e]
  · intro hx
    have hxeq : x = x 0 • E0 + x 1 • E1 + x 2 • E2 :=
      ((mem_cornerE x).mp hx).symm.trans (peirceEE_proj x)
    let z : A10 := x 0 • z0 + x 1 • z1 + x 2 • z2
    have hzmem : z ∈ centreSubmodule := by
      apply Submodule.add_mem
      · apply Submodule.add_mem
        · exact Submodule.smul_mem _ _ z0_central
        · exact Submodule.smul_mem _ _ z1_central
      · exact Submodule.smul_mem _ _ z2_central
    refine ⟨z, hzmem, ?_⟩
    rw [hxeq]
    ext i
    fin_cases i <;> simp [z, z0, z1, z2, e, E0, E1, E2, B0, B1, B2, basis, mulA]

lemma centreTimesF_eq_cornerF : centreTimesF = (cornerF : Set A10) := by
  ext x
  constructor
  · rintro ⟨z, hz, rfl⟩
    change z * f ∈ cornerF
    rw [mem_cornerF]
    have hfz : f * z = z * f := (hz f).symm
    calc f * (z * f) * f = f * (f * z) * f := by rw [hz f]
      _ = (f * f) * z * f := by noncomm_ring
      _ = f * z * f := by rw [f_mul_f]
      _ = (z * f) * f := by rw [hfz]
      _ = z * f := by rw [mul_assoc, f_mul_f]
  · intro hx
    have hxeq : x = x 7 • B0 + x 8 • B1 + x 9 • B2 :=
      ((mem_cornerF x).mp hx).symm.trans (peirceFF_proj x)
    let z : A10 := x 7 • z0 + x 8 • z1 + x 9 • z2
    have hzmem : z ∈ centreSubmodule := by
      apply Submodule.add_mem
      · apply Submodule.add_mem
        · exact Submodule.smul_mem _ _ z0_central
        · exact Submodule.smul_mem _ _ z1_central
      · exact Submodule.smul_mem _ _ z2_central
    refine ⟨z, hzmem, ?_⟩
    rw [hxeq]
    ext i
    fin_cases i <;> simp [z, z0, z1, z2, f, E0, E1, E2, B0, B1, B2, basis, mulA]

lemma centreCornerE_eq_centreTimesE : centreCornerE = centreTimesE := by
  rw [centreCornerE_eq_cornerE, centreTimesE_eq_cornerE]

lemma centreCornerF_eq_centreTimesF : centreCornerF = centreTimesF := by
  rw [centreCornerF_eq_cornerF, centreTimesF_eq_cornerF]

lemma condition41_cornerE : Condition41 cornerE := by
  intro x hx _
  exact ⟨hx, fun y hy => cornerE_comm hx hy⟩

lemma condition41_cornerF : Condition41 cornerF := by
  intro x hx _
  exact ⟨hx, fun y hy => cornerF_comm hx hy⟩

lemma assumptionD_holds : AssumptionD :=
  ⟨centreCornerE_eq_centreTimesE, centreCornerF_eq_centreTimesF,
    Or.inl condition41_cornerE⟩


/-! ### Condition (2) -/

lemma M0_mem_pieceEF : M0 ∈ pieceEF := by
  rw [pieceEF_eq_peirceEF]; unfold peirceEF
  exact Submodule.subset_span (Set.mem_insert M0 _)

lemma M1_mem_pieceEF : M1 ∈ pieceEF := by
  rw [pieceEF_eq_peirceEF]; unfold peirceEF
  apply Submodule.subset_span
  rw [Set.mem_insert_iff]; exact Or.inr (by simp)

lemma N_mem_pieceFE : N ∈ pieceFE := by
  rw [pieceFE_eq_peirceFE]; unfold peirceFE
  exact Submodule.subset_span (Set.mem_singleton N)

lemma benkovic_condition2_holds : BenkovicCondition2 := by
  intro x
  constructor
  · intro hM _hN
    have hxproj := peirceEE_proj x
    have hM0 : (e * x * e) * M0 = 0 := hM M0 M0_mem_pieceEF
    have hM1 : (e * x * e) * M1 = 0 := hM M1 M1_mem_pieceEF
    have h3 := congrArg (fun z : A10 => z 3) hM0
    have h5 := congrArg (fun z : A10 => z 5) hM0
    have h4 := congrArg (fun z : A10 => z 4) hM1
    have h6 := congrArg (fun z : A10 => z 5) hM1
    rw [hxproj] at h3 h5 h4 h6
    simp [E0, E1, E2, M0, M1, basis, mulA] at h3 h5 h4 h6
    have h0 : x 0 = 0 := by first | exact h3 | exact h3.symm
    have h1 : x 1 = 0 := by first | exact h5 | exact h5.symm
    have h2 : x 2 = 0 := by first | exact h6 | exact h6.symm
    rw [hxproj]
    ext i
    fin_cases i <;> simp [E0, E1, E2, basis, h0, h1, h2]
  · intro hM _hN
    have hxproj := peirceFF_proj x
    have hM0 : M0 * (f * x * f) = 0 := hM M0 M0_mem_pieceEF
    have hM1 : M1 * (f * x * f) = 0 := hM M1 M1_mem_pieceEF
    have h3 := congrArg (fun z : A10 => z 3) hM0
    have h5 := congrArg (fun z : A10 => z 5) hM0
    have h4 := congrArg (fun z : A10 => z 4) hM1
    have h6 := congrArg (fun z : A10 => z 5) hM1
    rw [hxproj] at h3 h5 h4 h6
    simp [B0, B1, B2, M0, M1, basis, mulA] at h3 h5 h4 h6
    have h7 : x 7 = 0 := by first | exact h3 | exact h3.symm
    have h8 : x 8 = 0 := by first | exact h5 | exact h5.symm
    have h9 : x 9 = 0 := by first | exact h6 | exact h6.symm
    rw [hxproj]
    ext i
    fin_cases i <;> simp [B0, B1, B2, basis, h7, h8, h9]

/-! ### Idempotents in the corners and `R(eAe)` -/

lemma F3_idem_system : ∀ a b c : F3,
    a * a = a → a * b + b * a = b → a * c + c * a = c →
    (a = 0 ∧ b = 0 ∧ c = 0) ∨ (a = 1 ∧ b = 0 ∧ c = 0) := by decide

lemma cornerE_idempotent {x : A10} (hx : x ∈ cornerE) (hid : x * x = x) :
    x = 0 ∨ x = E0 := by
  have hxeq : x = x 0 • E0 + x 1 • E1 + x 2 • E2 :=
    ((mem_cornerE x).mp hx).symm.trans (peirceEE_proj x)
  have hid' : (x 0 • E0 + x 1 • E1 + x 2 • E2) * (x 0 • E0 + x 1 • E1 + x 2 • E2) =
      x 0 • E0 + x 1 • E1 + x 2 • E2 := by
    rw [← hxeq]
    exact hid
  have h0 := congrArg (fun z : A10 => z 0) hid'
  have h1 := congrArg (fun z : A10 => z 1) hid'
  have h2 := congrArg (fun z : A10 => z 2) hid'
  simp [E0, E1, E2, basis, mulA] at h0 h1 h2
  rcases F3_idem_system (x 0) (x 1) (x 2) h0 h1 h2 with ⟨h00, h10, h20⟩ | ⟨h00, h10, h20⟩
  · left
    rw [hxeq]
    simp [E0, E1, E2, basis, h00, h10, h20]
  · right
    rw [hxeq]
    simp [E0, E1, E2, basis, h00, h10, h20]

lemma cornerF_idempotent {x : A10} (hx : x ∈ cornerF) (hid : x * x = x) :
    x = 0 ∨ x = B0 := by
  have hxeq : x = x 7 • B0 + x 8 • B1 + x 9 • B2 :=
    ((mem_cornerF x).mp hx).symm.trans (peirceFF_proj x)
  have hid' : (x 7 • B0 + x 8 • B1 + x 9 • B2) * (x 7 • B0 + x 8 • B1 + x 9 • B2) =
      x 7 • B0 + x 8 • B1 + x 9 • B2 := by
    rw [← hxeq]
    exact hid
  have h0 := congrArg (fun z : A10 => z 7) hid'
  have h1 := congrArg (fun z : A10 => z 8) hid'
  have h2 := congrArg (fun z : A10 => z 9) hid'
  simp [B0, B1, B2, basis, mulA] at h0 h1 h2
  rcases F3_idem_system (x 7) (x 8) (x 9) h0 h1 h2 with ⟨h00, h10, h20⟩ | ⟨h00, h10, h20⟩
  · left
    rw [hxeq]
    simp [B0, B1, B2, basis, h00, h10, h20]
  · right
    rw [hxeq]
    simp [B0, B1, B2, basis, h00, h10, h20]

lemma cornerGenerators_cornerE_subset :
    cornerGenerators cornerE ⊆ ({0, E0} : Set A10) := by
  intro x hx
  rw [cornerGenerators] at hx
  rcases hx with hxid | ⟨u, hu, v, hv, rfl⟩
  · rcases cornerE_idempotent hxid.1 hxid.2 with rfl | rfl <;> simp
  · have hcomm : commutator u v = 0 := by
      rw [commutator, cornerE_comm hu hv, sub_self]
    rw [hcomm]; simp

lemma cornerGenerators_cornerF_subset :
    cornerGenerators cornerF ⊆ ({0, B0} : Set A10) := by
  intro x hx
  rw [cornerGenerators] at hx
  rcases hx with hxid | ⟨u, hu, v, hv, rfl⟩
  · rcases cornerF_idempotent hxid.1 hxid.2 with rfl | rfl <;> simp
  · have hcomm : commutator u v = 0 := by
      rw [commutator, cornerF_comm hu hv, sub_self]
    rw [hcomm]; simp

lemma E1_mem_cornerE : E1 ∈ cornerE := by
  rw [mem_cornerE]
  ext i; fin_cases i <;> simp [e, E0, E1, basis, mulA]

lemma B1_mem_cornerF : B1 ∈ cornerF := by
  rw [mem_cornerF]
  ext i; fin_cases i <;> simp [f, B0, B1, basis, mulA]

lemma e_mem_cornerE : e ∈ cornerE := by
  rw [mem_cornerE]
  ext i; fin_cases i <;> simp [e, E0, basis, mulA, e_mul_e]

lemma f_mem_cornerF : f ∈ cornerF := by
  rw [mem_cornerF]
  ext i; fin_cases i <;> simp [f, B0, basis, mulA, f_mul_f]

/-- The subalgebra of `A_10` spanned by `1` and `E_0`. -/
def spanOneE0Submodule : Submodule F3 A10 := Submodule.span F3 ({1, E0} : Set A10)

lemma one_mem_spanOneE0 : (1 : A10) ∈ spanOneE0Submodule :=
  Submodule.subset_span (by rw [Set.mem_insert_iff]; exact Or.inl rfl)

lemma mul_mem_spanOneE0 {x y : A10}
    (hx : x ∈ spanOneE0Submodule) (hy : y ∈ spanOneE0Submodule) :
    x * y ∈ spanOneE0Submodule := by
  unfold spanOneE0Submodule at hx hy ⊢
  rw [Submodule.mem_span_pair] at hx hy ⊢
  obtain ⟨a, b, rfl⟩ := hx
  obtain ⟨c, d, rfl⟩ := hy
  refine ⟨a * c, a * d + b * c + b * d, ?_⟩
  ext i; fin_cases i <;> simp [E0, basis, oneA, mulA] <;> ring

def spanOneE0Subalgebra : Subalgebra F3 A10 :=
  spanOneE0Submodule.toSubalgebra one_mem_spanOneE0 (fun _ _ => mul_mem_spanOneE0)

lemma adjoin_E0_le_spanOneE0 :
    Algebra.adjoin F3 ({E0} : Set A10) ≤ spanOneE0Subalgebra := by
  rw [Algebra.adjoin_le_iff]
  intro y hy
  rw [Set.mem_singleton_iff] at hy
  subst y
  exact Submodule.subset_span (by
    rw [Set.mem_insert_iff]; exact Or.inr (Set.mem_singleton E0))

lemma E1_not_mem_adjoin_E0 : E1 ∉ Algebra.adjoin F3 ({E0} : Set A10) := by
  intro h
  have hspan : E1 ∈ spanOneE0Submodule := adjoin_E0_le_spanOneE0 h
  unfold spanOneE0Submodule at hspan
  rw [Submodule.mem_span_pair] at hspan
  obtain ⟨a, b, hEq⟩ := hspan
  have h1 := congrArg (fun z : A10 => z 1) hEq
  simp [E1, E0, basis, oneA, smul_apply] at h1

lemma not_isCornerGenerated_F3_cornerE : ¬ IsCornerGenerated F3 cornerE := by
  intro h
  have hE1 := h E1 E1_mem_cornerE
  have hle : Algebra.adjoin F3 (cornerGenerators cornerE) ≤
      Algebra.adjoin F3 ({E0} : Set A10) := by
    rw [Algebra.adjoin_le_iff]
    intro y hy
    have hys := cornerGenerators_cornerE_subset hy
    simp only [Set.mem_insert_iff, Set.mem_singleton_iff] at hys
    rcases hys with rfl | rfl
    · exact (Algebra.adjoin F3 ({E0} : Set A10)).zero_mem
    · exact Algebra.subset_adjoin (Set.mem_singleton E0)
  exact E1_not_mem_adjoin_E0 (hle hE1)

/-- The subalgebra of `A_10` spanned by `1` and `B_0`. -/
def spanOneB0Submodule : Submodule F3 A10 := Submodule.span F3 ({1, B0} : Set A10)

lemma one_mem_spanOneB0 : (1 : A10) ∈ spanOneB0Submodule :=
  Submodule.subset_span (by rw [Set.mem_insert_iff]; exact Or.inl rfl)

lemma mul_mem_spanOneB0 {x y : A10}
    (hx : x ∈ spanOneB0Submodule) (hy : y ∈ spanOneB0Submodule) :
    x * y ∈ spanOneB0Submodule := by
  unfold spanOneB0Submodule at hx hy ⊢
  rw [Submodule.mem_span_pair] at hx hy ⊢
  obtain ⟨a, b, rfl⟩ := hx
  obtain ⟨c, d, rfl⟩ := hy
  refine ⟨a * c, a * d + b * c + b * d, ?_⟩
  ext i; fin_cases i <;> simp [B0, basis, oneA, mulA] <;> ring

def spanOneB0Subalgebra : Subalgebra F3 A10 :=
  spanOneB0Submodule.toSubalgebra one_mem_spanOneB0 (fun _ _ => mul_mem_spanOneB0)

lemma adjoin_B0_le_spanOneB0 :
    Algebra.adjoin F3 ({B0} : Set A10) ≤ spanOneB0Subalgebra := by
  rw [Algebra.adjoin_le_iff]
  intro y hy
  rw [Set.mem_singleton_iff] at hy
  subst y
  exact Submodule.subset_span (by
    rw [Set.mem_insert_iff]; exact Or.inr (Set.mem_singleton B0))

lemma B1_not_mem_adjoin_B0 : B1 ∉ Algebra.adjoin F3 ({B0} : Set A10) := by
  intro h
  have hspan : B1 ∈ spanOneB0Submodule := adjoin_B0_le_spanOneB0 h
  unfold spanOneB0Submodule at hspan
  rw [Submodule.mem_span_pair] at hspan
  obtain ⟨a, b, hEq⟩ := hspan
  have h1 := congrArg (fun z : A10 => z 8) hEq
  simp [B0, B1, basis, oneA, smul_apply] at h1

lemma not_isCornerGenerated_F3_cornerF : ¬ IsCornerGenerated F3 cornerF := by
  intro h
  have hB1 := h B1 B1_mem_cornerF
  have hle : Algebra.adjoin F3 (cornerGenerators cornerF) ≤
      Algebra.adjoin F3 ({B0} : Set A10) := by
    rw [Algebra.adjoin_le_iff]
    intro y hy
    have hys := cornerGenerators_cornerF_subset hy
    simp only [Set.mem_insert_iff, Set.mem_singleton_iff] at hys
    rcases hys with rfl | rfl
    · exact (Algebra.adjoin F3 ({B0} : Set A10)).zero_mem
    · exact Algebra.subset_adjoin (Set.mem_singleton B0)
  exact B1_not_mem_adjoin_B0 (hle hB1)

lemma assumptionA_F3_fails : ¬ AssumptionA F3 := fun h => not_isCornerGenerated_F3_cornerE h.1
lemma assumptionB_F3_fails : ¬ AssumptionB F3 := fun h => not_isCornerGenerated_F3_cornerE h.1
lemma assumptionC_F3_fails : ¬ AssumptionC F3 := fun h => not_isCornerGenerated_F3_cornerF h.1

lemma assumptionI_F3_holds : AssumptionI F3 :=
  Or.inr centreCornerF_eq_centreTimesF

lemma assumptionII_F3_holds : AssumptionII F3 :=
  Or.inr centreCornerE_eq_centreTimesE

/-! ### Central ideals: failure of (1) and (2) -/

lemma cornerE_mul_mem' {x y : A10} (hx : x ∈ cornerE) (hy : y ∈ cornerE) :
    x * y ∈ cornerE := cornerE_mul_mem hx hy

lemma hasCentralIdeal_cornerE : HasCentralIdeal cornerE := by
  refine ⟨cornerE, ?_, le_rfl, ?_, ?_⟩
  · intro hbot
    have he : e ∈ cornerE := e_mem_cornerE
    rw [hbot] at he
    exact e_ne_zero (by simpa using he)
  · intro x hx b hb
    exact ⟨cornerE_mul_mem hx hb, cornerE_mul_mem hb hx⟩
  · intro x hx
    exact ⟨hx, fun w hw => cornerE_comm hx hw⟩

lemma hasCentralIdeal_cornerF : HasCentralIdeal cornerF := by
  refine ⟨cornerF, ?_, le_rfl, ?_, ?_⟩
  · intro hbot
    have hf : f ∈ cornerF := f_mem_cornerF
    rw [hbot] at hf
    exact f_ne_zero (by simpa using hf)
  · intro x hx b hb
    exact ⟨cornerF_mul_mem hx hb, cornerF_mul_mem hb hx⟩
  · intro x hx
    exact ⟨hx, fun w hw => cornerF_comm hx hw⟩

lemma assumption1_fails : ¬ Assumption1 := fun h => h hasCentralIdeal_cornerE
lemma assumption2_fails : ¬ Assumption2 := fun h => h hasCentralIdeal_cornerF


/-! ### Failure of (3) and (4) -/

lemma E1_not_mem_centreSubmodule : E1 ∉ centreSubmodule := by
  intro h
  have hM0 := h M0
  have h5 := congrArg (fun z : A10 => z 5) hM0
  simp [E1, M0, basis, mulA] at h5

lemma E2_mem_cornerE : E2 ∈ cornerE := by
  rw [mem_cornerE]
  ext i; fin_cases i <;> simp [e, E0, E2, basis, mulA]

lemma not_central_combo (lam mu : F3) (hlam : lam ≠ 0) :
    (mu • E1 + (-lam) • E2) ∉ centreSubmodule := by
  intro h
  have hM1 := h M1
  have h5 := congrArg (fun z : A10 => z 5) hM1
  simp [E1, E2, M1, basis, mulA, smul_apply] at h5
  exact hlam h5

lemma combo_mul_pieceEF_zero (lam mu nu : F3) :
    (mu • E1 + (-lam) • E2) * (lam • M0 + mu • M1 + nu • M2) = 0 := by
  ext i; fin_cases i <;> simp [E1, E2, M0, M1, M2, basis, mulA] <;> ring

lemma assumption3_fails : ¬ Assumption3 := by
  rintro ⟨m0, hm0, heq⟩
  have hmdecomp : m0 = m0 3 • M0 + m0 4 • M1 + m0 5 • M2 :=
    ((mem_pieceEF m0).mp hm0).symm.trans (peirceEF_proj m0)
  have hb0 : IsCentralIn cornerF 0 :=
    ⟨zero_mem _, fun w hw => by simp⟩
  by_cases hlam : m0 3 = 0
  · have ha0 : IsCentralIn cornerE E1 :=
      ⟨E1_mem_cornerE, fun w hw => cornerE_comm E1_mem_cornerE hw⟩
    have hcond : E1 * m0 = m0 * 0 := by
      rw [mul_zero, hmdecomp]
      ext i; fin_cases i <;> simp [E1, M0, M1, M2, basis, mulA, hlam] <;> ring
    have hmemS : E1 ∈ Cond3Set m0 :=
      ⟨E1, 0, ha0, hb0, hcond, by rw [add_zero]⟩
    have hmemZ : E1 ∈ (centreSubmodule : Set A10) := by
      rw [heq]; exact hmemS
    exact E1_not_mem_centreSubmodule hmemZ
  · let a : A10 := m0 4 • E1 + (-(m0 3)) • E2
    have hac : a ∈ cornerE := by
      exact Submodule.add_mem _ (Submodule.smul_mem _ _ E1_mem_cornerE)
        (Submodule.smul_mem _ _ E2_mem_cornerE)
    have ha0 : IsCentralIn cornerE a :=
      ⟨hac, fun w hw => cornerE_comm hac hw⟩
    have hcond : a * m0 = m0 * 0 := by
      rw [mul_zero, hmdecomp]
      simpa [a] using combo_mul_pieceEF_zero (m0 3) (m0 4) (m0 5)
    have hmemS : a ∈ Cond3Set m0 :=
      ⟨a, 0, ha0, hb0, hcond, by rw [add_zero]⟩
    have hmemZ : a ∈ (centreSubmodule : Set A10) := by
      rw [heq]; exact hmemS
    exact not_central_combo (m0 3) (m0 4) hlam hmemZ

lemma assumption4_fails : ¬ Assumption4 := by
  rintro ⟨n0, hn0, heq⟩
  have hndecomp : n0 = n0 6 • N :=
    ((mem_pieceFE n0).mp hn0).symm.trans (peirceFE_proj n0)
  have ha0 : IsCentralIn cornerE E1 :=
    ⟨E1_mem_cornerE, fun w hw => cornerE_comm E1_mem_cornerE hw⟩
  have hb0 : IsCentralIn cornerF 0 :=
    ⟨zero_mem _, fun w hw => by simp⟩
  have hcond : 0 * n0 = n0 * E1 := by
    rw [zero_mul, hndecomp]
    ext i; fin_cases i <;> simp [N, E1, basis, mulA] <;> ring
  have hmemS : E1 ∈ Cond4Set n0 :=
    ⟨E1, 0, ha0, hb0, hcond, by rw [add_zero]⟩
  have hmemZ : E1 ∈ (centreSubmodule : Set A10) := by
    rw [heq]; exact hmemS
  exact E1_not_mem_centreSubmodule hmemZ


/-! ## The ring `R = F_3[x,y]/(x,y)^2` and the `R`-algebra structure on `A_10` -/

structure R where
  a0 : F3
  a1 : F3
  a2 : F3
  deriving DecidableEq, Repr

@[ext] theorem Rext {r s : R} (h0 : r.a0 = s.a0) (h1 : r.a1 = s.a1)
    (h2 : r.a2 = s.a2) : r = s := by
  cases r; cases s; simp_all

def equivR : R ≃ (Fin 3 → F3) where
  toFun r := ![r.a0, r.a1, r.a2]
  invFun v := ⟨v 0, v 1, v 2⟩
  left_inv := by intro r; cases r; rfl
  right_inv := by intro v; funext i; fin_cases i <;> rfl

instance : AddCommGroup R := equivR.addCommGroup

@[simp] theorem R.add_a0 (r s : R) : (r + s).a0 = r.a0 + s.a0 := rfl
@[simp] theorem R.add_a1 (r s : R) : (r + s).a1 = r.a1 + s.a1 := rfl
@[simp] theorem R.add_a2 (r s : R) : (r + s).a2 = r.a2 + s.a2 := rfl
@[simp] theorem R.zero_a0 : (0 : R).a0 = 0 := rfl
@[simp] theorem R.zero_a1 : (0 : R).a1 = 0 := rfl
@[simp] theorem R.zero_a2 : (0 : R).a2 = 0 := rfl
@[simp] theorem R.neg_a0 (r : R) : (-r).a0 = -r.a0 := rfl
@[simp] theorem R.neg_a1 (r : R) : (-r).a1 = -r.a1 := rfl
@[simp] theorem R.neg_a2 (r : R) : (-r).a2 = -r.a2 := rfl

def mulR (r s : R) : R :=
  ⟨r.a0 * s.a0, r.a0 * s.a1 + r.a1 * s.a0, r.a0 * s.a2 + r.a2 * s.a0⟩
instance : Mul R := ⟨mulR⟩

@[simp] theorem R.mul_a0 (r s : R) : (r * s).a0 = r.a0 * s.a0 := rfl
@[simp] theorem R.mul_a1 (r s : R) : (r * s).a1 = r.a0 * s.a1 + r.a1 * s.a0 := rfl
@[simp] theorem R.mul_a2 (r s : R) : (r * s).a2 = r.a0 * s.a2 + r.a2 * s.a0 := rfl

def oneR : R := ⟨1,0,0⟩
instance : One R := ⟨oneR⟩

@[simp] theorem R.one_a0 : (1 : R).a0 = 1 := rfl
@[simp] theorem R.one_a1 : (1 : R).a1 = 0 := rfl
@[simp] theorem R.one_a2 : (1 : R).a2 = 0 := rfl

set_option maxHeartbeats 1000000 in
instance : CommRing R where
  mul_assoc := by intro a b c; ext <;> simp [mulR] <;> ring
  one_mul := by intro a; ext <;> simp [mulR]
  mul_one := by intro a; ext <;> simp [mulR]
  zero_mul := by intro a; ext <;> simp [mulR]
  mul_zero := by intro a; ext <;> simp [mulR]
  left_distrib := by intro a b c; ext <;> simp [mulR] <;> ring
  right_distrib := by intro a b c; ext <;> simp [mulR] <;> ring
  mul_comm := by intro a b; ext <;> simp [mulR] <;> ring

def algMapF3R : F3 →+* R where
  toFun r := ⟨r, 0, 0⟩
  map_one' := rfl
  map_mul' r s := by ext <;> simp [mulR]
  map_zero' := rfl
  map_add' r s := by ext <;> simp

@[simp] theorem algMapF3R_apply (r : F3) : algMapF3R r = ⟨r, 0, 0⟩ := rfl

instance : Algebra F3 R := algMapF3R.toAlgebra' (by
  intro r x; ext <;> simp [mulR] <;> ring)

def algMapR : R →+* A10 where
  toFun r := r.a0 • z0 + r.a1 • z1 + r.a2 • z2
  map_one' := by
    ext i; fin_cases i <;> simp [z0, z1, z2, E0, E1, E2, B0, B1, B2, basis, oneA]
  map_mul' r s := by
    ext i; fin_cases i <;> simp [z0, z1, z2, E0, E1, E2, B0, B1, B2, basis, mulA, mulR] <;> ring
  map_zero' := by ext i; fin_cases i <;> simp [z0, z1, z2, basis]
  map_add' r s := by
    ext i; fin_cases i <;> simp [z0, z1, z2, basis] <;> ring

lemma algMapR_mem_centreSubmodule (r : R) : algMapR r ∈ centreSubmodule := by
  change r.a0 • z0 + r.a1 • z1 + r.a2 • z2 ∈ centreSubmodule
  exact Submodule.add_mem _ (Submodule.add_mem _
    (Submodule.smul_mem _ _ z0_central)
    (Submodule.smul_mem _ _ z1_central))
    (Submodule.smul_mem _ _ z2_central)

lemma algMapR_mem_center (r : R) : algMapR r ∈ Set.center A10 :=
  (mem_centre_iff (algMapR r)).mp (algMapR_mem_centreSubmodule r)

instance : Algebra R A10 := algMapR.toAlgebra' (by
  intro r x
  exact (Set.mem_center_iff.mp (algMapR_mem_center r)).comm x)

lemma algMapR_injective : Function.Injective algMapR := by
  intro r s h
  have h0 := congrArg (fun z : A10 => z 0) h
  have h1 := congrArg (fun z : A10 => z 1) h
  have h2 := congrArg (fun z : A10 => z 2) h
  simp [algMapR, z0, z1, z2, E0, E1, E2, B0, B1, B2, basis, smul_apply] at h0 h1 h2
  exact Rext h0 h1 h2

lemma range_algMapR : Set.range algMapR = Set.center A10 := by
  ext x
  constructor
  · rintro ⟨r, rfl⟩
    exact algMapR_mem_center r
  · intro hx
    have hxz : x ∈ centreSubmodule := (mem_centre_iff x).mpr hx
    rw [centre_eq_span] at hxz
    unfold centreSpan at hxz
    rw [Submodule.mem_span_triple] at hxz
    obtain ⟨a, b, c, hEq⟩ := hxz
    refine ⟨⟨a, b, c⟩, ?_⟩
    rw [← hEq]
    rfl

lemma isCornerGenerated_R_cornerE : IsCornerGenerated R cornerE := by
  intro x hx
  have hxeq : x = x 0 • E0 + x 1 • E1 + x 2 • E2 :=
    ((mem_cornerE x).mp hx).symm.trans (peirceEE_proj x)
  let r : R := ⟨x 0, x 1, x 2⟩
  have hgen : E0 ∈ cornerGenerators cornerE := by
    unfold cornerGenerators
    left
    exact ⟨e_mem_cornerE, e_mul_e⟩
  have hmem : E0 ∈ Algebra.adjoin R (cornerGenerators cornerE) :=
    Algebra.subset_adjoin hgen
  have hsmul : r • E0 ∈ Algebra.adjoin R (cornerGenerators cornerE) :=
    (Algebra.adjoin R (cornerGenerators cornerE)).smul_mem hmem r
  have hEq : r • E0 = x := by
    rw [Algebra.smul_def]
    change algMapR r * E0 = x
    rw [hxeq]
    ext i
    fin_cases i <;> simp [algMapR, r, z0, z1, z2, E0, E1, E2, B0, B1, B2, basis, mulA]
  rwa [hEq] at hsmul

lemma isCornerGenerated_R_cornerF : IsCornerGenerated R cornerF := by
  intro x hx
  have hxeq : x = x 7 • B0 + x 8 • B1 + x 9 • B2 :=
    ((mem_cornerF x).mp hx).symm.trans (peirceFF_proj x)
  let r : R := ⟨x 7, x 8, x 9⟩
  have hgen : B0 ∈ cornerGenerators cornerF := by
    unfold cornerGenerators
    left
    exact ⟨f_mem_cornerF, f_mul_f⟩
  have hmem : B0 ∈ Algebra.adjoin R (cornerGenerators cornerF) :=
    Algebra.subset_adjoin hgen
  have hsmul : r • B0 ∈ Algebra.adjoin R (cornerGenerators cornerF) :=
    (Algebra.adjoin R (cornerGenerators cornerF)).smul_mem hmem r
  have hEq : r • B0 = x := by
    rw [Algebra.smul_def]
    change algMapR r * B0 = x
    rw [hxeq]
    ext i
    fin_cases i <;> simp [algMapR, r, z0, z1, z2, E0, E1, E2, B0, B1, B2, basis, mulA]
  rwa [hEq] at hsmul

noncomputable def centreRingHom : R →+* Subring.center A10 where
  toFun r := ⟨algMapR r, algMapR_mem_center r⟩
  map_one' := Subtype.ext (by simp [algMapR]; exact z0_eq_one)
  map_mul' r s := Subtype.ext (by simp [algMapR, map_mul])
  map_zero' := Subtype.ext (by simp [algMapR])
  map_add' r s := Subtype.ext (by simp [algMapR, map_add])

lemma centreRingHom_bijective : Function.Bijective centreRingHom := by
  constructor
  · intro r s h
    exact algMapR_injective (congrArg Subtype.val h)
  · intro x
    have hx : (x : A10) ∈ Set.range algMapR := by
      rw [range_algMapR]
      exact x.2
    obtain ⟨r, hr⟩ := hx
    exact ⟨r, Subtype.ext hr⟩

noncomputable def centreRingEquiv : R ≃+* Subring.center A10 :=
  RingEquiv.ofBijective centreRingHom centreRingHom_bijective

lemma assumptionA_R_holds : AssumptionA R :=
  ⟨isCornerGenerated_R_cornerE, isCornerGenerated_R_cornerF⟩

lemma assumptionB_R_holds : AssumptionB R :=
  ⟨isCornerGenerated_R_cornerE, centreCornerE_eq_centreTimesE⟩

lemma assumptionC_R_holds : AssumptionC R :=
  ⟨isCornerGenerated_R_cornerF, centreCornerF_eq_centreTimesF⟩

lemma assumptionI_R_holds : AssumptionI R := Or.inl isCornerGenerated_R_cornerE
lemma assumptionII_R_holds : AssumptionII R := Or.inl isCornerGenerated_R_cornerF


/-! ### The recalled conditions (a), (b), (c) of Theorem 3.4 / Corollary 3.6 -/

/-- Condition (a) of Benkovic Theorem 3.4: `f δ(eAe) f ⊆ Z(A) f`. -/
def Condition34a (D : A10 →ₗ[F3] A10) : Prop :=
  ∀ a ∈ cornerE, f * D a * f ∈ centreTimesF

/-- Condition (b) of Benkovic Theorem 3.4: `e δ(fAf) e ⊆ Z(A) e`. -/
def Condition34b (D : A10 →ₗ[F3] A10) : Prop :=
  ∀ b ∈ cornerF, e * D b * e ∈ centreTimesE

/-- Condition (c) of Benkovic Theorem 3.4 / Corollary 3.6:
`e δ(nm) e + f δ(mn) f ∈ Z(A)` for all `m ∈ eAf`, `n ∈ fAe`. -/
def Condition34c (D : A10 →ₗ[F3] A10) : Prop := ConditionC D

lemma f_sandwich_mem_cornerF (x : A10) : f * x * f ∈ cornerF := by
  rw [mem_cornerF]
  calc f * (f * x * f) * f = (f * f) * x * (f * f) := by noncomm_ring
    _ = f * x * f := by rw [f_mul_f, mul_assoc]

lemma e_sandwich_mem_cornerE (x : A10) : e * x * e ∈ cornerE := by
  rw [mem_cornerE]
  calc e * (e * x * e) * e = (e * e) * x * (e * e) := by noncomm_ring
    _ = e * x * e := by rw [e_mul_e, mul_assoc]

lemma delta_condition34a : Condition34a delta := by
  intro a _ha
  rw [centreTimesF_eq_cornerF]
  exact f_sandwich_mem_cornerF (delta a)

lemma delta_condition34b : Condition34b delta := by
  intro b _hb
  rw [centreTimesE_eq_cornerE]
  exact e_sandwich_mem_cornerE (delta b)

lemma delta_not_condition34c : ¬ Condition34c delta := by
  intro h
  have hM0 : M0 ∈ pieceEF := by
    rw [pieceEF_eq_peirceEF]
    unfold peirceEF
    exact Submodule.subset_span (Set.mem_insert M0 _)
  have hN : N ∈ pieceFE := by
    rw [pieceFE_eq_peirceFE]
    unfold peirceFE
    exact Submodule.subset_span (Set.mem_singleton N)
  have hmem := h M0 hM0 N hN
  have hleft : e * delta (N * M0) * e = 0 := by
    rw [N_mul_M0, map_neg, delta_B2, neg_zero]
    rw [mul_zero, zero_mul]
  have hright : f * delta (M0 * N) * f = B2 := by
    rw [M0_mul_N, delta_E2]
    ext i; fin_cases i <;> simp [f, B0, E2, B2, basis, mulA]
  have hval : e * delta (N * M0) * e + f * delta (M0 * N) * f = B2 := by
    rw [hleft, hright, zero_add]
  rw [hval] at hmem
  exact B2_not_central hmem

/-! ## Proposition `prop:hypotheses` and Corollary `cor:answer` -/

theorem prop_hypotheses :
    BenkovicCondition2 ∧
    AssumptionI F3 ∧ AssumptionII F3 ∧ AssumptionD ∧
    (¬ Assumption1 ∧ ¬ Assumption2 ∧ ¬ Assumption3 ∧ ¬ Assumption4) ∧
    (¬ AssumptionA F3 ∧ ¬ AssumptionB F3 ∧ ¬ AssumptionC F3) ∧
    (Function.Injective algMapR ∧ Set.range algMapR = Set.center A10) ∧
    Nonempty (R ≃+* Subring.center A10) ∧
    (AssumptionA R ∧ AssumptionB R ∧ AssumptionC R ∧ AssumptionD) := by
  refine ⟨benkovic_condition2_holds, assumptionI_F3_holds, assumptionII_F3_holds,
    assumptionD_holds, ⟨assumption1_fails, assumption2_fails, assumption3_fails,
      assumption4_fails⟩, ⟨assumptionA_F3_fails, assumptionB_F3_fails,
      assumptionC_F3_fails⟩, ⟨algMapR_injective, range_algMapR⟩,
      ⟨centreRingEquiv⟩, assumptionA_R_holds, assumptionB_R_holds,
      assumptionC_R_holds, assumptionD_holds⟩

theorem cor_answer :
    (Module.finrank F3 A10 = 10 ∧
      (∀ a : A10, a + a = 0 → a = 0) ∧
      (e * e = e ∧ f * f = f ∧ e ≠ 0 ∧ e ≠ 1 ∧ f ≠ 0 ∧ f ≠ 1) ∧
      (1 : A10) = e + f) ∧
    BenkovicCondition2 ∧
    (AssumptionI F3 ∧ AssumptionII F3 ∧ AssumptionD) ∧
    (∃ δ : A10 →ₗ[F3] A10,
      IsLieDerivation δ.toAddMonoidHom ∧ IsLieTripleDerivation δ ∧
      ¬ IsLieStandardForm δ ∧ ¬ IsLieTripleStandardForm δ) ∧
    (AssumptionA R ∧ AssumptionB R ∧ AssumptionC R ∧ AssumptionD) := by
  refine ⟨⟨finrank_A10, two_torsion_free,
      ⟨e_mul_e, f_mul_f, e_ne_zero, e_ne_one, f_ne_zero, f_ne_one⟩,
      by rw [e_add_f]⟩, benkovic_condition2_holds,
    ⟨assumptionI_F3_holds, assumptionII_F3_holds, assumptionD_holds⟩,
    ⟨delta, thm_lie, thm_ltd, thm_nonstandard.1, thm_nonstandard.2⟩,
    ⟨assumptionA_R_holds, assumptionB_R_holds, assumptionC_R_holds,
      assumptionD_holds⟩⟩

#print axioms lem_a10_basic
#print axioms thm_lie
#print axioms thm_ltd
#print axioms thm_nonstandard
#print axioms prop_hypotheses
#print axioms cor_answer

end BresarDerivations.PaperBD92BD93
