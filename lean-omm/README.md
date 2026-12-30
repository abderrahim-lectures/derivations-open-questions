# Lean formalization

Lean 4 sources for the formalized paper of the programme (BD-94, *A
Nonstandard Lie Triple Derivation of the Matrix Algebra $M_2(B)$ over the
Exterior Algebra in Characteristic Three*). The files mirror the Open Math
OS project (`lean/` and `research/bd94/reproduce.sh`).

## Layout

- `lean/BresarDerivations/PaperBD94.lean` — the formalization, namespace
  `BresarDerivations.PaperBD94`.
- `lean/BresarDerivations/Basic.lean` — the programme foundation
  definitions (`BresarDerivations`: derivations, Jordan and Lie derivations,
  biderivations, functional identities, zpd/zJpd and their tying lemmas).
- `lean/LieDerivations.lean`, `lean/DerInnder.lean` — supporting derivations
  layer, flattened from the shared `lean/Research/Derivations/` layer.
- `research/bd94/reproduce.sh` — the build script.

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
