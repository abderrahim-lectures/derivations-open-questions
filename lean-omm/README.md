# Lean formalization

Lean 4 sources for the two formalized papers of the programme: BD-94, *A
Nonstandard Lie Triple Derivation of the Matrix Algebra $M_2(B)$ over the
Exterior Algebra in Characteristic Three*, and BD-92/BD-93, *Nonstandard Lie
and Lie Triple Derivations of a Ten-Dimensional Algebra over $\mathbb F_3$*,
and for the BD-71 result (Herstein's Problem 3 fails in characteristic 2 on
$M_2(\mathbb F_2)$). The files mirror the Open Math OS project (`lean/`,
`research/bd94/reproduce.sh`, `research/bd92/reproduce_lean.sh` and
`research/bd71/reproduce.sh`).

## Layout

- `lean/BresarDerivations/PaperBD94.lean` — the BD-94 formalization,
  namespace `BresarDerivations.PaperBD94`.
- `lean/BresarDerivations/PaperBD92BD93.lean` — the BD-92 and BD-93
  formalization, namespace `BresarDerivations.PaperBD92BD93`.
- `lean/BresarDerivations/BD71.lean` — the BD-71 formalization,
  namespace `BresarDerivations.BD71`.
- `lean/BresarDerivations/Basic.lean` — the programme foundation
  definitions (`BresarDerivations`: derivations, Jordan and Lie derivations,
  biderivations, functional identities, zpd/zJpd and their tying lemmas).
- `lean/LieDerivations.lean`, `lean/DerInnder.lean` — supporting derivations
  layer, flattened from the shared `lean/Research/Derivations/` layer.
- `research/bd94/reproduce.sh` — the BD-94 build script.
- `research/bd92/reproduce_lean.sh` — the BD-92/BD-93 build script.
- `research/bd71/reproduce.sh` — the BD-71 build script.

## Declarations

| paper result | Lean declaration |
|---|---|
| `lem:centre` | `BresarDerivations.PaperBD94.lem_centre` |
| `prop:b-properties` | `BresarDerivations.PaperBD94.prop_b_properties` |
| `thm:ltd` | `BresarDerivations.PaperBD94.thm_ltd` |
| `thm:nonstandard` | `BresarDerivations.PaperBD94.thm_nonstandard` |
| `cor:answer` | `BresarDerivations.PaperBD94.cor_answer` |

`B` is the coordinate model of the exterior algebra $\Lambda(x,y)$ over
$\mathbb F_3$ (basis $1,x,y,xy$), `A = Matrix (Fin 2) (Fin 2) B`, and
`delta` is the map of formula (4.1) of the paper. `thm_ltd` is proved by
coordinate expansion and `ring` (no $16^3$ finite check); `IsStandardForm`
matches the paper's $\delta = d + \gamma$ with $\gamma$ into the centre
vanishing on $[[A,A],A]$. The centre of $A$ uses Mathlib's
`Matrix.center_eq_scalar_image`.

## Pins and build

- Lean `v4.37.0` (`leanprover/lean4:v4.37.0`), Mathlib `v4.37.0`.
- Needs `lean` 4.37.0 on `PATH` and Mathlib 4.37.0 on `LEAN_PATH` (for
  example the `LEAN_PATH` printed by `lake env printenv LEAN_PATH` in a
  project pinned to Mathlib v4.37.0).

```bash
cd lean-omm
bash research/bd94/reproduce.sh
```

The script compiles `Basic.lean`, `LieDerivations.lean` and `DerInnder.lean`
into `.scratch/bd94-build` and then builds `PaperBD94.lean`. Verified
2026-12-30: exit code 0 in about 2.5 minutes; the five `#print axioms`
lines report

```text
'BresarDerivations.PaperBD94.lem_centre' depends on axioms: [propext, Classical.choice, Quot.sound]
'BresarDerivations.PaperBD94.prop_b_properties' depends on axioms: [propext, Classical.choice, Quot.sound]
'BresarDerivations.PaperBD94.thm_ltd' depends on axioms: [propext, Classical.choice, Quot.sound]
'BresarDerivations.PaperBD94.thm_nonstandard' depends on axioms: [propext, Classical.choice, Quot.sound]
'BresarDerivations.PaperBD94.cor_answer' depends on axioms: [propext, Classical.choice, Quot.sound]
```

There is no `sorry`, `admit`, `native_decide` or new `axiom` in
`PaperBD94.lean`.

## BD-92 and BD-93

The second formalized paper is BD-92/BD-93. `A10` is the coordinate model of
the 10-dimensional $\mathbb F_3$-algebra with basis
`E0,E1,E2,M0,M1,M2,N,B0,B1,B2`, and `delta` is the map of formula (4.1) of
the paper. The module also builds the ring $R\cong\mathbb F_3[x,y]/(x,y)^2$
and the algebra structures over $\mathbb F_3$ and $R$.

| paper result | Lean declaration |
|---|---|
| `lem:a10-basic` | `BresarDerivations.PaperBD92BD93.lem_a10_basic` |
| `thm:lie` | `BresarDerivations.PaperBD92BD93.thm_lie` |
| `thm:ltd` | `BresarDerivations.PaperBD92BD93.thm_ltd` |
| `thm:nonstandard` | `BresarDerivations.PaperBD92BD93.thm_nonstandard` |
| `prop:hypotheses` | `BresarDerivations.PaperBD92BD93.prop_hypotheses` |
| `cor:answer` | `BresarDerivations.PaperBD92BD93.cor_answer` |

```bash
cd lean-omm
bash research/bd92/reproduce_lean.sh
```

The script compiles `Basic.lean`, `LieDerivations.lean` and `DerInnder.lean`
into `.scratch/bd92-build` and then builds `PaperBD92BD93.lean`. Verified
2027-01-01 with Lean 4.37.0 and Mathlib 4.37.0: exit code 0; the six
`#print axioms` lines report

```text
'BresarDerivations.PaperBD92BD93.lem_a10_basic' depends on axioms: [propext, Classical.choice, Quot.sound]
'BresarDerivations.PaperBD92BD93.thm_lie' depends on axioms: [propext, Classical.choice, Quot.sound]
'BresarDerivations.PaperBD92BD93.thm_ltd' depends on axioms: [propext, Classical.choice, Quot.sound]
'BresarDerivations.PaperBD92BD93.thm_nonstandard' depends on axioms: [propext, Classical.choice, Quot.sound]
'BresarDerivations.PaperBD92BD93.prop_hypotheses' depends on axioms: [propext, Classical.choice, Quot.sound]
'BresarDerivations.PaperBD92BD93.cor_answer' depends on axioms: [propext, Classical.choice, Quot.sound]
```

There is no `sorry`, `admit`, `native_decide` or new `axiom` in
`PaperBD92BD93.lean`. The mirror copy replaces five bare closing `simp`
tactics in the delivered module by explicit steps (`simp only`, `exact`,
`rw`) to satisfy the repository's `lean/scripts/check-explicit-proofs.sh`;
the statements and proof terms are unchanged. The mirror module SHA-256 is
`1af8de659300bca27215a584ca7a1f82c3da4e8a1f521ae9bf11d7148944a103`.


## BD-71

The BD-71 result is formalized in `lean/BresarDerivations/BD71.lean`
(namespace `BresarDerivations.BD71`): over `F₂ = ZMod 2`, the simple ring
`A = M₂(F₂) = Matrix (Fin 2) (Fin 2) F₂`, the linear map `D` with
`D(E21) = E12` and `D(E11) = D(E12) = D(E22) = 0`, and the count of Lie
derivations against derivations plus central maps.

| result | Lean declaration |
|---|---|
| `thm:lie` | `BresarDerivations.BD71.thm_lie` |
| `thm:nonstandard` | `BresarDerivations.BD71.thm_nonstandard` |
| `thm:derivations-inner` | `BresarDerivations.BD71.thm_derivations_inner` |
| `thm:derivations-dim` | `BresarDerivations.BD71.thm_derivations_dim` |
| `thm:central-maps-dim` | `BresarDerivations.BD71.thm_central_maps_dim` |
| `thm:lie-dim` | `BresarDerivations.BD71.thm_lie_dim` |
| `thm:standard-dim` | `BresarDerivations.BD71.thm_standard_dim` |
| `cor:answer` | `BresarDerivations.BD71.cor_answer` |

```bash
cd lean-omm
bash research/bd71/reproduce.sh
```

The script compiles `Basic.lean`, `LieDerivations.lean` and `DerInnder.lean`
into `.scratch/bd71-build` and then builds `BD71.lean`. Verified locally
2027-01-01 with Lean 4.37.0 and Mathlib 4.37.0: exit code 0; the eleven
`#print axioms` lines of the main declarations report only
`[propext, Classical.choice, Quot.sound]`. There is no `sorry`, `admit`,
`native_decide` or new `axiom`. The mirror copy replaces eighteen bare closing
`simp` tactics by `simp only [...]` steps so that
`lean/scripts/check-explicit-proofs.sh` reports 0 violations; the statements
and proof terms are unchanged. The mirror module SHA-256 is
`1dda5ca6e943ad6ab4728bc0c68c8a8b85441f506ce2ca79378739bb8734d7de`.
