# Lean coverage: derivations-open-questions

This table relates the nodes of `axiom-path.json` to existing Lean declarations and to the gaps. The first pass is a literature pass. No theorem of the register is formalized yet.

## Existing declarations in the repository

These are in the shared layer `lean/Research/`. This turn reused them without a new Lean check.

- `lean/Research/Derivations/LieDerivations.lean`: `IsLieDerivation`, `IsJordanDerivation`, `IsDerivation`, `assoc`, `assoc_symm`, `isJordanDerivation_of_isDerivation`, `isDerivation_iff_isJordanDerivation`.
- `lean/Research/Derivations/DerInnder.lean`: `Der`, `Der.mem`, `Der.leibniz`, `innerDerivation`, `innerDerivation_mem_Der`, `Der.add_mem`, `Der.neg_mem`, `Der.zero_mem`, `Inner.subset_Der`, `Cohomologous`, `HH1`, `HH1Trivial`, `zero_isInner`.
- `lean/Research/Derivations/DerivableAtZero.lean`: `IsDerivableAtZero`, `IsDerivation`, `id_isDerivableAtZero`, `id_not_isDerivation`.
- `lean/Research/Derivations/TrivialExtDerivation.lean`: `centralDeriv_leibniz_snd`, `centralDerivation_mem_Der`, `HH1_ne_zero`.
- `lean/Research/Incidence/JordanDerivation.lean`: an incidence-algebra Jordan derivation file.

## Coverage of the register

| Node | Statement | Lean declaration | Status |
|---|---|---|---|
| `def_derivation` | $D(xy)=D(x)y+xD(y)$ | `IsDerivation` (LieDerivations.lean); `Der` (DerInnder.lean) | exists |
| `def_jordan_derivation` | Jordan product rule | `IsJordanDerivation` (LieDerivations.lean) | exists |
| `def_lie_derivation` | Lie product rule | `IsLieDerivation` (LieDerivations.lean) | exists |
| `def_local_derivation` | local witness at each point | none | missing |
| `def_2local_derivation` | local witness at each pair | none | missing |
| `def_biderivation` | biderivation | none | missing |
| `def_functional_identity` | functional identity | none | missing |
| `def_dfree` | d-free set | none | missing |
| `def_commuting_map` | $[f(x),x]=0$ | none | missing |
| `def_zpd` | zpd algebra | existing in `lean/Research/Zpd/` (cross-programme layer) | exists outside this project |
| `def_zjpd` | zJpd algebra | existing in `lean/Research/Zpd/` (cross-programme layer) | exists outside this project |

## Counts

From `python3 tools/scripts/axiom-path.py status ledger/projects/derivations-open-questions`:

- 146 nodes: 1 axiom, 11 definitions, 87 conjectures, 47 references.
- Status: proved 7, cited 58, open 81.
- Results and conjectures with a Lean check: 0 of 87.

## Next step

When the programme picks its first open node, the definitions it needs go into a project Lean file that imports `lean/Research/Derivations/`. The target statement goes in as a `theorem` node with a Lean check and the status `checked`.
