# Lean coverage: derivations-open-questions

This table relates the nodes of `axiom-path.json` to existing Lean declarations and to the gaps. The first pass is a literature pass. No theorem of the register is formalized yet.

A foundation file `lean/BresarDerivations/Basic.lean` was built in the Open Math OS project (namespace `BresarDerivations`, imports Mathlib only, 34 theorems, no `sorry`, clean axiom check). It defines the 11 definitions of the register and the basic tying lemmas. It is not yet mirrored into this repository. The shared layer `lean/Research/` holds related declarations.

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
| `def_derivation` | $D(xy)=D(x)y+xD(y)$ | `IsDerivation` (LieDerivations.lean); `Der` (DerInnder.lean); `BresarDerivations.IsDerivation` (foundation file) | exists |
| `def_jordan_derivation` | Jordan product rule | `IsJordanDerivation` (LieDerivations.lean); `BresarDerivations.IsJordanDerivation` | exists |
| `def_lie_derivation` | Lie product rule | `IsLieDerivation` (LieDerivations.lean); `BresarDerivations.IsLieDerivation` | exists |
| `def_local_derivation` | local witness at each point | `BresarDerivations.IsLocalDerivation` (foundation file) | exists in the foundation file |
| `def_2local_derivation` | local witness at each pair | `BresarDerivations.IsTwoLocalDerivation` (foundation file) | exists in the foundation file |
| `def_biderivation` | biderivation | `BresarDerivations.IsBiderivation`, `IsLieBiderivation`, `IsSymmetricBiderivation`, `IsSymmetricLieBiderivation` | exists in the foundation file |
| `def_functional_identity` | functional identity | `BresarDerivations.fiSum`, `IsFunctionalIdentity`, `IsCentralFunctionalIdentity`, `IsStandardSolution` | exists in the foundation file |
| `def_dfree` | d-free set | `BresarDerivations.IsDFreeSubset`, `IsDFreeRing` | exists in the foundation file |
| `def_commuting_map` | $[f(x),x]=0$ | `BresarDerivations.IsCommutingMap`, `IsCentralizingMap` | exists in the foundation file |
| `def_zpd` | zpd algebra | existing in `lean/Research/Zpd/` (cross-programme layer); `BresarDerivations.IsZeroProductDetermined`, `IsZeroProductDeterminedRing` | exists outside this project |
| `def_zjpd` | zJpd algebra | existing in `lean/Research/Zpd/` (cross-programme layer); `BresarDerivations.IsZeroJordanProductDetermined`, `IsZeroJordanProductDeterminedRing` | exists outside this project |

## Counts

From `python3 tools/scripts/axiom-path.py status ledger/projects/derivations-open-questions`:

- 146 nodes: 1 axiom, 11 definitions, 87 conjectures, 47 references.
- Status: proved 10, cited 58, open 77, refuted 1.
- Results and conjectures with a Lean check: 0 of 87.

## Next step

The foundation file stays in the Open Math OS project until the first open node is picked. At that point its definitions are adapted to `lean/Research/Derivations/` and the target statement goes in as a `theorem` node with a Lean check and the status `checked`.

## New results not yet formalized in Lean

These results are settled in the register but have no Lean declaration yet; see `formalization-debt.md`.

- **BD-94 (settled, own result; formerly R-26).** The exterior algebra $B$ on two generators over $\mathbb F_3$ and $A=M_2(B)$ carry a nonstandard Lie triple derivation; $\dim L=25$ against $\dim S=24$. The finite certificate is `checks/r26-m2-lie-triple-derivations/`. A Lean formalization would define $B$ and $M_2(B)$ over $\mathbb F_3$, state the formula for $\delta$, prove $\delta(\delta$-identity) on all basis triples and prove $\delta$ is not of the form $d+\gamma$ (the direct argument in the check README).
- **BD-92 and BD-93 (settled, own result).** The 10-dimensional algebra $A_{10}$ over $\mathbb F_3$ and the map $\delta$ give a Lie derivation outside $\operatorname{Der}+\Gamma_1$ and a Lie triple derivation outside $\operatorname{Der}+\operatorname{SingJordanDer}+\Gamma_2$ (dimensions 24 against 23 and 25 against 24); over $R=\mathbb F_3[x,y]/(x,y)^2$ all of (A)--(D) hold. The finite certificate is `checks/bd92-bd93-nonstandard-lie-derivations/`. A Lean formalization would define $A_{10}$, its table, the hypotheses and the spaces, and check $\delta$ on all basis pairs and triples and its non-membership in the standard subspaces.
- **BD-71 (refuted, own finite certificate).** The simple ring $M_2(\mathbb F_2)$ has the Lie derivation $D(E_{21})=E_{12}$ that is not a derivation plus a central map (dimensions $7$ against $4$); the characteristic not $2$ case is the literature result of Beidar--Brešar--Chebotar--Martindale I--III. The finite certificate is `checks/bd04-bd08-bd10-finite-checks/` (Python and native Lean checks: `bd10_D2_additive`, `bd10_D2_lie`, `bd10_D2_not_inner_plus_central`). A Lean formalization would define $M_2(\mathbb F_2)$, the Lie derivation identity, the derivation and central-map spaces, and prove $D$ lies outside their sum by the dimension count or the direct coefficient argument.
- **BD-72 (partly settled, own proof and finite checks).** Universal standard form fails on $T_2(R)$ for $f=x_3[x_1,x_2]$ (the witness $D$ is outside $\operatorname{Der}+\operatorname{Hom}(A,Z(A))$); the exact $\delta+\gamma$ criterion and the degree-4 collapse are proved; exact degree-3 scans cover $T_2(\mathbb F_p)$ and nine small triangular algebras. The general case is open. The exact checkers, the native Lean certificate `research/bd72/Lean/bd72_checks.lean` and the data are in `checks/bd72-f-derivations-triangular/`. A Lean formalization would define $T_2(R)$, the $f$-derivation identity, the witness $D$ and the spaces $\operatorname{Der}$ and $\operatorname{Hom}(A,Z(A))$, and prove the counterexample and the degree-4 collapse.
- **BD-96 (partly settled, own proof and finite checks).** The conjecture holds for every finite connected height-one poset, every finite chain and the two height-two four-point posets $T4a$ and $T4b$, over every field; a height-two normalization criterion holds under (H1) and (H2); all connected four-point posets are settled over $\mathbb F_2$ and $\mathbb F_3$. The general height-two case is open. The proof, exact checkers and finite data are in `checks/bd96-incidence-strong-commutativity/`. A Lean formalization would define the incidence algebra $I(X,K)$, strong commutativity preservers, shifts $S_\alpha$ and inner automorphisms, and prove the height-one theorem, the chain consequence from the triangular-matrix classification, the $T4a,T4b$ rank-stratum lemmas and the height-two normalization criterion.
- **BD-91 and BD-95** are literature results (Wang--Wang 2013; Ashraf et al. 2023; Yang--Wei 2021) and have no own Lean result.

## Claude sessions

- 2026-12-29 `bb946285-2882-4e1e-8b60-860a82316234` (resume: `claude --resume bb946285-2882-4e1e-8b60-860a82316234`)
- 2026-12-30 `d6bc2c2d-b01d-4dbd-ae33-93b2a4182a53` (resume: `claude --resume d6bc2c2d-b01d-4dbd-ae33-93b2a4182a53`)
- 2026-12-30 `a212bb02-21a4-4b45-90f9-a41478066e74` (resume: `claude --resume a212bb02-21a4-4b45-90f9-a41478066e74`)
