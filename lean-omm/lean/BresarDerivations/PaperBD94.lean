import Mathlib
import BresarDerivations.Basic
import LieDerivations
import DerInnder

/-!
# BD-94: a nonstandard Lie triple derivation of M₂(B)

This file formalizes the paper
`paper/bd94-m2-exterior-lie-triple-derivation.tex`.

`B` is the exterior algebra on two generators over `F₃ = ZMod 3`, modelled
with coordinates `(1, x, y, xy)` as `B = Fin 4 → ZMod 3` with the exterior
multiplication table.  `A = M₂(B)` is `Matrix (Fin 2) (Fin 2) B`, and `delta`
is the explicit F₃-linear map of formula (4.1) of the paper.
-/

open scoped BigOperators

namespace BresarDerivations.PaperBD94

abbrev F3 := ZMod 3

/-! ## The coordinate model of the exterior algebra B -/

structure B where
  a0 : F3
  a1 : F3
  a2 : F3
  a3 : F3
  deriving DecidableEq, Repr

deriving instance Fintype for B

@[ext] theorem Bext {u v : B} (h0 : u.a0 = v.a0) (h1 : u.a1 = v.a1)
    (h2 : u.a2 = v.a2) (h3 : u.a3 = v.a3) : u = v := by
  cases u; cases v; simp_all

def toFunB (u : B) : Fin 4 → F3 := ![u.a0, u.a1, u.a2, u.a3]
def toBFun (v : Fin 4 → F3) : B := ⟨v 0, v 1, v 2, v 3⟩

def equivB : B ≃ (Fin 4 → F3) where
  toFun := toFunB
  invFun := toBFun
  left_inv := by intro u; cases u; rfl
  right_inv := by intro v; ext i; fin_cases i <;> rfl

instance : AddCommGroup B := equivB.addCommGroup

@[simp] theorem B.add_a0 (u v : B) : (u + v).a0 = u.a0 + v.a0 := rfl
@[simp] theorem B.add_a1 (u v : B) : (u + v).a1 = u.a1 + v.a1 := rfl
@[simp] theorem B.add_a2 (u v : B) : (u + v).a2 = u.a2 + v.a2 := rfl
@[simp] theorem B.add_a3 (u v : B) : (u + v).a3 = u.a3 + v.a3 := rfl
@[simp] theorem B.zero_a0 : (0 : B).a0 = 0 := rfl
@[simp] theorem B.zero_a1 : (0 : B).a1 = 0 := rfl
@[simp] theorem B.zero_a2 : (0 : B).a2 = 0 := rfl
@[simp] theorem B.zero_a3 : (0 : B).a3 = 0 := rfl
@[simp] theorem B.neg_a0 (u : B) : (-u).a0 = -u.a0 := rfl
@[simp] theorem B.neg_a1 (u : B) : (-u).a1 = -u.a1 := rfl
@[simp] theorem B.neg_a2 (u : B) : (-u).a2 = -u.a2 := rfl
@[simp] theorem B.neg_a3 (u : B) : (-u).a3 = -u.a3 := rfl
@[simp] theorem B.sub_a0 (u v : B) : (u - v).a0 = u.a0 - v.a0 := rfl
@[simp] theorem B.sub_a1 (u v : B) : (u - v).a1 = u.a1 - v.a1 := rfl
@[simp] theorem B.sub_a2 (u v : B) : (u - v).a2 = u.a2 - v.a2 := rfl
@[simp] theorem B.sub_a3 (u v : B) : (u - v).a3 = u.a3 - v.a3 := rfl

def mulB (u v : B) : B :=
  ⟨ u.a0 * v.a0,
    u.a0 * v.a1 + u.a1 * v.a0,
    u.a0 * v.a2 + u.a2 * v.a0,
    u.a0 * v.a3 + u.a1 * v.a2 - u.a2 * v.a1 + u.a3 * v.a0 ⟩
def oneB : B := ⟨1,0,0,0⟩

instance : Mul B := ⟨mulB⟩
instance : One B := ⟨oneB⟩

@[simp] theorem B.mul_a0 (u v : B) : (u * v).a0 = u.a0 * v.a0 := rfl
@[simp] theorem B.mul_a1 (u v : B) : (u * v).a1 = u.a0 * v.a1 + u.a1 * v.a0 := rfl
@[simp] theorem B.mul_a2 (u v : B) : (u * v).a2 = u.a0 * v.a2 + u.a2 * v.a0 := rfl
@[simp] theorem B.mul_a3 (u v : B) : (u * v).a3 = u.a0 * v.a3 + u.a1 * v.a2 - u.a2 * v.a1 + u.a3 * v.a0 := rfl
@[simp] theorem B.one_a0 : (1 : B).a0 = 1 := rfl
@[simp] theorem B.one_a1 : (1 : B).a1 = 0 := rfl
@[simp] theorem B.one_a2 : (1 : B).a2 = 0 := rfl
@[simp] theorem B.one_a3 : (1 : B).a3 = 0 := rfl

instance : Ring B where
  mul_assoc := by intro a b c; ext <;> simp <;> ring
  one_mul := by intro a; ext <;> simp
  mul_one := by intro a; ext <;> simp
  zero_mul := by intro a; ext <;> simp
  mul_zero := by intro a; ext <;> simp
  left_distrib := by intro a b c; ext <;> simp <;> ring
  right_distrib := by intro a b c; ext <;> simp <;> ring

def algMapB : F3 →+* B where
  toFun r := ⟨r,0,0,0⟩
  map_one' := rfl
  map_mul' r s := by ext <;> simp
  map_zero' := rfl
  map_add' r s := by ext <;> simp

@[simp] theorem algMapB_a0 (r : F3) : (algMapB r).a0 = r := rfl
@[simp] theorem algMapB_a1 (r : F3) : (algMapB r).a1 = 0 := rfl
@[simp] theorem algMapB_a2 (r : F3) : (algMapB r).a2 = 0 := rfl
@[simp] theorem algMapB_a3 (r : F3) : (algMapB r).a3 = 0 := rfl

instance : Algebra F3 B := algMapB.toAlgebra' (by
  intro r x
  ext <;> simp <;> ring)

@[simp] theorem B.smul_a0 (r : F3) (u : B) : (r • u).a0 = r * u.a0 := by
  change (algMapB r * u).a0 = _; simp
@[simp] theorem B.smul_a1 (r : F3) (u : B) : (r • u).a1 = r * u.a1 := by
  change (algMapB r * u).a1 = _; simp
@[simp] theorem B.smul_a2 (r : F3) (u : B) : (r • u).a2 = r * u.a2 := by
  change (algMapB r * u).a2 = _; simp
@[simp] theorem B.smul_a3 (r : F3) (u : B) : (r • u).a3 = r * u.a3 := by
  change (algMapB r * u).a3 = _; simp

noncomputable def linEquivB : B ≃ₗ[F3] (Fin 4 → F3) where
  toFun := equivB
  invFun := equivB.symm
  map_add' := by intro u v; apply funext; intro i; fin_cases i <;> rfl
  map_smul' := by intro r u; apply funext; intro i; fin_cases i <;> simp [equivB, toFunB]
  left_inv := equivB.left_inv
  right_inv := equivB.right_inv

theorem finrank_B : Module.finrank F3 B = 4 := by
  rw [LinearEquiv.finrank_eq linEquivB]
  simp

theorem two_torsion_free (a : B) (h : a + a = 0) : a = 0 := by
  revert a h
  decide

theorem idempotent_iff (a : B) : a * a = a ↔ a = 0 ∨ a = 1 := by
  revert a
  decide

set_option maxRecDepth 100000 in
theorem center_iff (a : B) : a ∈ Set.center B ↔ a.a1 = 0 ∧ a.a2 = 0 := by
  revert a
  decide

/-! ## The generators x, y, xy and exterior relations -/

def Bx : B := ⟨0,1,0,0⟩
def By : B := ⟨0,0,1,0⟩
def Bxy : B := ⟨0,0,0,1⟩

@[simp] theorem Bx_a0 : Bx.a0 = 0 := rfl
@[simp] theorem Bx_a1 : Bx.a1 = 1 := rfl
@[simp] theorem Bx_a2 : Bx.a2 = 0 := rfl
@[simp] theorem Bx_a3 : Bx.a3 = 0 := rfl
@[simp] theorem By_a0 : By.a0 = 0 := rfl
@[simp] theorem By_a1 : By.a1 = 0 := rfl
@[simp] theorem By_a2 : By.a2 = 1 := rfl
@[simp] theorem By_a3 : By.a3 = 0 := rfl
@[simp] theorem Bxy_a0 : Bxy.a0 = 0 := rfl
@[simp] theorem Bxy_a1 : Bxy.a1 = 0 := rfl
@[simp] theorem Bxy_a2 : Bxy.a2 = 0 := rfl
@[simp] theorem Bxy_a3 : Bxy.a3 = 1 := rfl

@[simp] theorem x_sq : Bx * Bx = 0 := by decide
@[simp] theorem y_sq : By * By = 0 := by decide
@[simp] theorem x_mul_y : Bx * By = Bxy := by decide
@[simp] theorem y_mul_x : By * Bx = -Bxy := by decide
@[simp] theorem xy_sq : Bxy * Bxy = 0 := by decide

/-- The defining exterior relation `xy + yx = 0`. -/
@[simp] theorem x_mul_y_add_y_mul_x : Bx * By + By * Bx = 0 := by
  rw [x_mul_y, y_mul_x, add_neg_cancel]

/-! ## Centre of B and A -/

def centralSpan : Submodule F3 B := Submodule.span F3 ({1, Bxy} : Set B)

lemma mem_centralSpan_of_coords (a : B) (h1 : a.a1 = 0) (h2 : a.a2 = 0) :
    a ∈ centralSpan := by
  rw [centralSpan, Submodule.mem_span_pair]
  refine ⟨a.a0, a.a3, ?_⟩
  ext <;> simp [h1, h2]

lemma coords_of_mem_centralSpan {a : B} (ha : a ∈ centralSpan) : a.a1 = 0 ∧ a.a2 = 0 := by
  rw [centralSpan, Submodule.mem_span_pair] at ha
  obtain ⟨p, q, rfl⟩ := ha
  constructor <;> simp [B.smul_a1, B.smul_a2, B.add_a1, B.add_a2]

lemma mem_centralSpan_iff (a : B) : a ∈ centralSpan ↔ a.a1 = 0 ∧ a.a2 = 0 := by
  constructor
  · exact coords_of_mem_centralSpan
  · rintro ⟨h1, h2⟩
    exact mem_centralSpan_of_coords a h1 h2

lemma centre_eq_span : Set.center B = (centralSpan : Set B) := by
  ext a
  change (a ∈ Set.center B ↔ a ∈ centralSpan)
  rw [mem_centralSpan_iff]
  exact center_iff a

lemma x_not_central : Bx ∉ Set.center B := by
  intro h
  have hx := (center_iff Bx).mp h
  simp [Bx] at hx

lemma eq_central_combination (a : B) (h1 : a.a1 = 0) (h2 : a.a2 = 0) :
    a.a0 • (1 : B) + a.a3 • Bxy = a := by
  ext <;> simp [h1, h2]

lemma commutator_mem_centralSpan (a b : B) :
    commutator a b ∈ centralSpan := by
  apply mem_centralSpan_of_coords
  · simp only [commutator, B.sub_a1, B.mul_a1]; ring
  · simp only [commutator, B.sub_a2, B.mul_a2]; ring

lemma yx_commutator : commutator By Bx = Bxy := by
  decide

def centralSubalgebra : Subalgebra F3 B :=
  centralSpan.toSubalgebra
    (by apply mem_centralSpan_of_coords <;> simp)
    (by
      intro a b ha hb
      rw [mem_centralSpan_iff] at ha hb ⊢
      constructor <;> simp [B.mul_a1, B.mul_a2, ha.1, ha.2, hb.1, hb.2])

def generators : Set B :=
  {a : B | a * a = a} ∪ {a : B | ∃ u v : B, a = commutator u v}

lemma xy_mem_adjoin : Bxy ∈ Algebra.adjoin F3 generators := by
  apply Algebra.subset_adjoin
  right
  exact ⟨By, Bx, yx_commutator⟩

lemma adjoin_generators_le : Algebra.adjoin F3 generators ≤ centralSubalgebra := by
  apply Algebra.adjoin_le
  intro a ha
  rcases ha with ha | ⟨u, v, rfl⟩
  · rcases (idempotent_iff a).mp ha with rfl | rfl
    · exact (centralSubalgebra).zero_mem
    · exact (centralSubalgebra).one_mem
  · exact commutator_mem_centralSpan u v

lemma adjoin_generators_eq : Algebra.adjoin F3 generators = centralSubalgebra := by
  apply le_antisymm adjoin_generators_le
  intro a ha
  have ha' : a ∈ centralSpan := ha
  rw [mem_centralSpan_iff] at ha'
  rw [← eq_central_combination a ha'.1 ha'.2]
  exact (Algebra.adjoin F3 generators).add_mem
    ((Algebra.adjoin F3 generators).smul_mem ((Algebra.adjoin F3 generators).one_mem) _)
    ((Algebra.adjoin F3 generators).smul_mem xy_mem_adjoin _)

abbrev A := Matrix (Fin 2) (Fin 2) B

def scalarMatrix (z : B) : A := Matrix.scalar (Fin 2) z
def centralScalarMatrices : Set A := Matrix.scalar (Fin 2) '' Set.center B

lemma matrix_centre_eq : Set.center A = centralScalarMatrices :=
  Matrix.center_eq_scalar_image

theorem lem_centre :
    Set.center B = (centralSpan : Set B) ∧
      Bx ∉ Set.center B ∧
      Set.center A = centralScalarMatrices :=
  ⟨centre_eq_span, x_not_central, matrix_centre_eq⟩

theorem prop_b_properties :
    Module.finrank F3 B = 4 ∧ (1 : B) ≠ 0 ∧
      (∀ a : B, a + a = 0 → a = 0) ∧
      (∀ a : B, a * a = a ↔ a = 0 ∨ a = 1) ∧
      (Algebra.adjoin F3 generators).toSubmodule = centralSpan := by
  refine ⟨finrank_B, by decide, two_torsion_free, idempotent_iff, ?_⟩
  rw [adjoin_generators_eq]
  rfl

/-! ## The map delta of formula (4.1) -/

def deltaFun (M : A) : A :=
  fun i j =>
    if i = 0 ∧ j = 0 then
      (-((M 0 0).a1 + (M 1 1).a1)) • Bx - (M 1 1).a2 • By + (M 1 1).a3 • Bxy
    else if i = 0 ∧ j = 1 then
      (-(M 0 1).a0) • (1 : B) - (M 0 1).a1 • Bx - ((2 : F3) * (M 0 1).a3) • Bxy
    else if i = 1 ∧ j = 0 then
      (M 1 0).a0 • (1 : B) + (M 1 0).a1 • Bx + ((2 : F3) * (M 1 0).a2) • By
    else
      (-((M 0 0).a1 + (M 1 1).a1)) • Bx - (M 0 0).a2 • By + (M 0 0).a3 • Bxy

def deltaAdd : A →+ A where
  toFun := deltaFun
  map_zero' := by
    funext i j
    fin_cases i <;> fin_cases j <;> ext <;> simp [deltaFun]
  map_add' := by
    intro M N
    funext i j
    fin_cases i <;> fin_cases j <;> ext <;> simp [deltaFun, Matrix.add_apply] <;> ring

def delta : A →ₗ[F3] A := deltaAdd.toZModLinearMap 3

@[simp] theorem delta_apply (M : A) : delta M = deltaFun M := rfl

/-! ## Lie triple derivations -/

/-- A linear map satisfying the Lie triple Leibniz rule
`D([[u,v],w]) = [[D u,v],w] + [[u,D v],w] + [[u,v],D w]`. -/
def IsLieTripleDerivation {F R : Type*} [CommSemiring F] [Ring R] [Module F R]
    (D : R →ₗ[F] R) : Prop :=
  ∀ u v w : R,
    D (commutator (commutator u v) w) =
      commutator (commutator (D u) v) w +
        commutator (commutator u (D v)) w +
        commutator (commutator u v) (D w)

/-- Every linear derivation (in the sense of `BresarDerivations.IsDerivation` on
the underlying additive map) is a Lie triple derivation. -/
theorem isLieTripleDerivation_of_isDerivation {F R : Type*} [CommSemiring F]
    [Ring R] [Module F R] {D : R →ₗ[F] R}
    (hD : BresarDerivations.IsDerivation D.toAddMonoidHom) :
    IsLieTripleDerivation D := by
  have hD' (x y : R) : D (x * y) = D x * y + x * D y := hD x y
  intro u v w
  simp only [commutator, map_sub, hD']
  noncomm_ring

/-- Compatibility of Basic's `IsDerivation` with the shared
`Research.LieDerivations.IsDerivation`. -/
theorem isDerivation_iff_LieDerivations {D : A →+ A} :
    BresarDerivations.IsDerivation D ↔ Research.LieDerivations.IsDerivation D := by
  constructor <;> intro h x y <;> exact h x y

/-- Compatibility of Basic's `IsDerivation` with the shared
`Research.Derivations.Der`. -/
theorem isDerivation_iff_Der {D : A →+ A} :
    BresarDerivations.IsDerivation D ↔ D ∈ Research.Derivations.Der A := by
  rw [Research.Derivations.Der.mem]
  rfl

@[simp] theorem matMul_apply (X Y : A) (i j : Fin 2) :
    (X * Y) i j = X i 0 * Y 0 j + X i 1 * Y 1 j := by
  simp [Matrix.mul_apply, Fin.sum_univ_two]

set_option maxHeartbeats 8000000 in
theorem thm_ltd : IsLieTripleDerivation delta := by
  intro u v w
  funext i j
  fin_cases i <;> fin_cases j <;> ext <;>
    simp [delta_apply, commutator, deltaFun, Matrix.sub_apply, Matrix.add_apply,
      matMul_apply, Bx, By, Bxy] <;>
    ring

/-! ## Standard form and nonstandardness -/

/-- The subspace `[[A,A],A]` spanned by the iterated commutators `[[u,v],w]`. -/
def doubleCommutatorSubmodule : Submodule F3 A :=
  Submodule.span F3 {C : A | ∃ u v w : A, C = commutator (commutator u v) w}

/-- A Lie triple derivation has standard form when it is `d + γ` with `d` a
derivation (Basic's `IsDerivation` on the underlying additive map) and `γ` a
linear map into the centre `Z(A)` vanishing on `[[A,A],A]`. -/
def IsStandardForm (δ : A →ₗ[F3] A) : Prop :=
  ∃ (d γ : A →ₗ[F3] A),
    BresarDerivations.IsDerivation d.toAddMonoidHom ∧
      (∀ M : A, γ M ∈ Set.center A) ∧
      (∀ C ∈ doubleCommutatorSubmodule, γ C = 0) ∧
      δ = d + γ

/-- The matrix `e₁₁(x)`. -/
def e11x : A := Matrix.single 0 0 Bx

/-- The matrix unit `f = e₂₂`. -/
def f22 : A := Matrix.single 1 1 (1 : B)

lemma delta_e11x : delta e11x = Matrix.scalar (Fin 2) (-Bx) := by
  funext i j
  fin_cases i <;> fin_cases j <;> simp [e11x, delta_apply, deltaFun, Matrix.single, Matrix.scalar]

lemma f22_mul_scalar_mul_f22 (z : B) :
    f22 * Matrix.scalar (Fin 2) z * f22 = Matrix.single 1 1 z := by
  simp [f22, Matrix.scalar_apply]

lemma e11x_mul_f22 : e11x * f22 = 0 := by
  funext i j
  fin_cases i <;> fin_cases j <;>
    simp [e11x, f22, Matrix.mul_apply, Matrix.single_apply]

lemma f22_mul_e11x : f22 * e11x = 0 := by
  funext i j
  fin_cases i <;> fin_cases j <;>
    simp [e11x, f22, Matrix.mul_apply, Matrix.single_apply]

/-- If `e * f = f * e = 0`, every derivation `d` satisfies
`f * d(e) * f = 0`. -/
lemma derivation_sandwich_zero {R : Type*} [Ring R] {D : R →+ R}
    (hD : BresarDerivations.IsDerivation D) {e f : R}
    (hef : e * f = 0) (hfe : f * e = 0) :
    f * D e * f = 0 := by
  have h := hD e f
  rw [hef, map_zero] at h
  have h2 := congrArg (fun x => f * x) h
  rw [mul_zero, mul_add] at h2
  have h3 : f * (e * D f) = 0 := by rw [← mul_assoc, hfe, zero_mul]
  rw [h3, add_zero] at h2
  simpa [mul_assoc] using h2.symm

theorem thm_nonstandard : ¬ IsStandardForm delta := by
  rintro ⟨d, γ, hd, hγcent, _hγkill, hδ⟩
  have hδe : delta e11x = d e11x + γ e11x := by
    rw [hδ]
    rfl
  have hleft : f22 * delta e11x * f22 = Matrix.single 1 1 (-Bx) := by
    rw [delta_e11x, f22_mul_scalar_mul_f22]
  have hdzero : f22 * d e11x * f22 = 0 :=
    derivation_sandwich_zero hd e11x_mul_f22 f22_mul_e11x
  have hγmem : γ e11x ∈ centralScalarMatrices := by
    rw [← matrix_centre_eq]
    exact hγcent e11x
  rcases hγmem with ⟨z, hz, hz_eq⟩
  have hγsand : f22 * γ e11x * f22 = Matrix.single 1 1 z := by
    rw [← hz_eq]
    exact f22_mul_scalar_mul_f22 z
  have hright : f22 * delta e11x * f22 = Matrix.single 1 1 z := by
    calc
      f22 * delta e11x * f22 = f22 * (d e11x + γ e11x) * f22 := by rw [hδe]
      _ = f22 * d e11x * f22 + f22 * γ e11x * f22 := by noncomm_ring
      _ = Matrix.single 1 1 z := by rw [hdzero, hγsand, zero_add]
  have hsingle : Matrix.single (1 : Fin 2) (1 : Fin 2) (-Bx) =
      Matrix.single (1 : Fin 2) (1 : Fin 2) z := by
    rw [← hleft, hright]
  have hzval : -Bx = z := by
    have h := congrFun (congrFun hsingle 1) 1
    simpa [Matrix.single_apply] using h
  have hnegBx : (-Bx) ∈ Set.center B := by
    simpa [hzval] using hz
  have hBx : Bx ∈ Set.center B := by
    have h := Set.neg_mem_center hnegBx
    simpa using h
  exact x_not_central hBx

theorem cor_answer :
    (∀ a : B, a + a = 0 → a = 0) ∧ (1 : B) ≠ 0 ∧
      ∃ δ : A →ₗ[F3] A, IsLieTripleDerivation δ ∧ ¬ IsStandardForm δ :=
  ⟨prop_b_properties.2.2.1, prop_b_properties.2.1,
    ⟨delta, thm_ltd, thm_nonstandard⟩⟩

#print axioms lem_centre
#print axioms prop_b_properties
#print axioms thm_ltd
#print axioms thm_nonstandard
#print axioms cor_answer

end BresarDerivations.PaperBD94
