# Checks

This folder holds the exact certificates and standalone checkers for the
derivations programme. Each checker lives in `checks/<slug>/` with a `README.md`
that lists its dependencies and one reproduction command.

- `bd04-bd08-bd10-finite-checks/` — finite matrix and subring checks for BD-04
  (commuting traces), BD-08 (nilpotent-product derivations) and BD-10 (the
  $S_4$ hypothesis), and the characteristic-two counterexample to BD-71
  (Herstein's Problem 3: $M_2(\mathbb F_2)$ has a Lie derivation that is not a
  derivation plus a central map), with a native Lean 4 certificate.
  Dependencies: Python 3, g++, Lean 4.37.0 (`lean`, `leanc`) and `sha256sum`.
  Reproduction from the directory: `bash run_checks.sh`.
- `r26-m2-lie-triple-derivations/` — exact certificate for the positive answer
  to R-26 (Benkovič 2015): the exterior algebra on two generators over
  $\mathbb F_3$ has a nonstandard Lie triple derivation on $M_2(A)$ (dimension
  25 against 24 standard forms). Dependencies: Python 3 (NumPy for one
  checker), g++ (C++17) and `sha256sum`. Reproduction from the directory:
  `bash run_checks.sh`.
- `bd92-bd93-nonstandard-lie-derivations/` — exact certificate for the positive
  answer to BD-92 and BD-93 (Benkovič 2015, p. 164): the 10-dimensional
  algebra $A_{10}$ over $\mathbb F_3$ satisfies (2), (D), (i), (ii) and fails
  all of (1)--(4), and the map $\delta$ is a Lie derivation outside
  $\operatorname{Der}+\Gamma_1$ and a Lie triple derivation outside
  $\operatorname{Der}+\operatorname{SingJordanDer}+\Gamma_2$ (dimensions 24
  against 23 and 25 against 24); over $R=\mathbb F_3[x,y]/(x,y)^2$ all of
  (A)--(D) hold. Dependencies: Python 3 (standard library only) and
  `sha256sum`. Reproduction from the directory: `bash run_checks.sh`.
- `bd96-incidence-strong-commutativity/` — proof and exact finite checks for
  the partial answer to BD-96 (Fornaroli--Khrypchenko--Santulo 2022, p. 19):
  the conjecture holds for every finite connected height-one poset, every
  finite chain, and the height-two four-point posets $T4a$ and $T4b$ over every
  field; a height-two normalization criterion holds under (H1) and (H2); all
  connected four-point posets are settled over $\mathbb F_2$ and
  $\mathbb F_3$ by exact censuses. Dependencies: Python 3 (standard library
  only) and `sha256sum`. Reproduction from the directory: `bash run_checks.sh`
  (core, about 3.5 minutes), `bash run_height_two.sh` (part 2, about 20
  minutes) or `bash run_full.sh` (all scans, about 35--60 minutes).
- `bd72-f-derivations-triangular/` — exact checkers and finite data for the
  partial answer to BD-72 (Benkovic 2014, Problem 1.2): universal standard
  form fails on $T_2(R)$ for the degree-3 polynomial $x_3[x_1,x_2]$; the
  exact criterion for $\delta+\gamma$ and the degree-4 collapse are proved;
  degree-3 scans cover $T_2(\mathbb F_p)$ for $p=2,3,5,7$ and nine small
  triangular algebras over $\mathbb F_2,\mathbb F_3$. Dependencies: Python 3,
  SymPy, Lean 4.37.0 (`lean`, `leanc`) and `sha256sum`. Reproduction from the
  directory: `bash run_checks.sh` (about 20 minutes).
