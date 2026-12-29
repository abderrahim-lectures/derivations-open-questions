# Finite checks for BD-04, BD-08 and BD-10

Exact certificates and standalone checkers for the special-algebra tests of
three items of the derivations register:

- BD-04: the degree hypothesis in commuting traces (Brešar 2004, p. 377).
- BD-08: nilpotent-product derivations (Brešar--Šemrl 1999, p. 1274).
- BD-10: the $S_4$ hypothesis in Lie derivations (Brešar 1993, p. 528).

## Dependencies

Python 3 (standard library only), g++ (C++17), Lean 4.37.0 with `lean` and
`leanc` on PATH, and `sha256sum` from coreutils. No Mathlib is needed.

## Reproduction

Run from this directory:

```bash
bash run_checks.sh
```

The command checks `SHA256SUMS`, runs each checker, compares every output with
the captured file under `outputs/`, compiles and runs the C++ search, and runs
the native Lean checks. It prints `ALL BD04-BD08-BD10 FINITE CHECKS PASSED`
with exit code 0. The run takes about two minutes.

## What is checked

- `research/p2/run_bd10.py` computes the dimensions of the spaces of Lie
  derivations, derivations and additive central maps of $M_n(\mathbb F_p)$ and
  enumerates all subrings of $M_2(\mathbb F_2)$, $M_2(\mathbb F_3)$ and
  $M_2(\mathbb F_5)$. It also prints the explicit characteristic-two Lie
  derivation $D(E_{21})=E_{12}$ of $M_2(\mathbb F_2)$.
- `research/p2/run_bd04.py` computes the dimension of the space of commuting
  traces and of the decomposition subspace for $M_2(\mathbb F_p)$ and
  $M_3(\mathbb F_p)$ and prints explicit failures for
  $\operatorname{char}\le n$.
- `research/p2/search_m3f2.cpp` and `research/p2/run_bd08.py` enumerate the
  noncommuting pairs with nilpotent product range in $M_2(\mathbb F_2)$,
  $M_2(\mathbb F_3)$ and $M_3(\mathbb F_2)$, test the base example, and print
  the new non-base example in $T_2(F)$. The file
  `research/p2/m3f2_solutions.txt` lists the 1344 pairs in $M_3(\mathbb F_2)$.
- `research/p2/Lean/p2_finite_checks.lean` checks the same finite statements
  natively in Lean 4 (no Mathlib). It has 16 Boolean checks, all `true`.

## Data

`outputs/bd10.txt`, `outputs/bd04.txt`, `outputs/bd08.txt` and
`outputs/lean-eval.txt` are the exact outputs captured on 2026-12-29. Every
file in this directory is listed in `SHA256SUMS`.
