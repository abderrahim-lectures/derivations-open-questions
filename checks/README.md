# Checks

This folder holds the exact certificates and standalone checkers for the
derivations programme. Each checker lives in `checks/<slug>/` with a `README.md`
that lists its dependencies and one reproduction command.

- `bd04-bd08-bd10-finite-checks/` — finite matrix and subring checks for BD-04
  (commuting traces), BD-08 (nilpotent-product derivations) and BD-10 (the
  $S_4$ hypothesis), with a native Lean 4 certificate. Dependencies: Python 3,
  g++, Lean 4.37.0 (`lean`, `leanc`) and `sha256sum`. Reproduction from the
  directory: `bash run_checks.sh`.
- `r26-m2-lie-triple-derivations/` — exact certificate for the positive answer
  to R-26 (Benkovič 2015): the exterior algebra on two generators over
  $\mathbb F_3$ has a nonstandard Lie triple derivation on $M_2(A)$ (dimension
  25 against 24 standard forms). Dependencies: Python 3 (NumPy for one
  checker), g++ (C++17) and `sha256sum`. Reproduction from the directory:
  `bash run_checks.sh`.
