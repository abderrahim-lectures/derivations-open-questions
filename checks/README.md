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
- `bd41-square-zero-sums/` — exact values of $N(A)$ on 64 small algebras over
  $\mathbb F_2$ and $\mathbb F_3$, the 10-dimensional monomial algebra with
  $N(A)=\infty$ over every field, the rank-bit bounds and the $T_n$ and poset
  scans for BD-41 (Brešar 2021, p. 160). Dependencies: Python 3 (NumPy), g++
  and `sha256sum`. Reproduction from the directory: `bash run_checks.sh`.
- `bd41-part2-minimal-dimension/` — exact minimum dimension 6 over
  $\mathbb F_2$ and $\mathbb F_3$ (unital and arbitrary algebras), the
  skew-polynomial certificates, the monomial scan and the dimension-6
  character lemma for BD-41 part 2. Dependencies: Python 3 with NumPy and
  `python-sat` (`kissat404`), SymPy for the optional characteristic audit,
  and `sha256sum`. Reproduction from the directory: `bash run_checks.sh`
  (`FULL_SAT=1` adds the optional dimension-5 SAT checks).
- `bd41-part3-strict-nonunital/` — strictly nonunital minimum 7 over
  $\mathbb F_2$ and $\mathbb F_3$, the dimension-7 character lemma, exact
  filtered and Peirce CNF certificates, and the strict minimum 5 over
  quaternion-division fields for BD-41 part 3. Dependencies: Python 3 with
  `python-sat` (`kissat404`, `cadical195`) and `sha256sum`. Reproduction from
  the directory: `bash run_checks.sh`.
- `bd14-multilinear-nullstellensatz/` — exact proofs and certificates for
  BD-14 (Bajuk--Brešar--Fagundes--Ioppolo 2024, p. 618): $N_F(2)=4$ over every
  field, $N_F(d)\ge4$ for all $d\ge2$, $N_F(3)\ge5$ over every field,
  $5\le N_F(3)\le9$ for $\lvert F\rvert>3$ via an explicit degree-8 central
  polynomial, and degree-5 $M_3$ results for supports of size at most 4.
  Dependencies: Python 3 with SymPy and NumPy, `g++` (C++17) and `sha256sum`.
  Reproduction from the directory: `bash run_checks.sh`.
- `bd14-part2-m3-degree5/` — exact census and proof for BD-14 part 2: degree-5
  $M_3(F)$ holds over every field for supports of size at most 5 (all
  190,578,024 five-supports checked, 241,800 component-wise contraction
  certificates), with the size-6 wall recorded. Dependencies: Python 3
  (standard library), `g++` (C++17) and `sha256sum`. Reproduction from the
  directory: `bash run_checks.sh`.
- `bd14-part3-m3-degree5/` — all-field rigidity through size 8 and at least
  79, the explicit 2,785,950-support class of sizes 9--16, and exact kernel
  dimension 44. Dependencies: Python 3 with SymPy, `g++` with C++17 and
  OpenMP, and `sha256sum`. Reproduction from the directory: `bash run_checks.sh`.
- `bd29-prop-41/` — the counterexample on $M_2(\mathbb F_4)$ to Proposition
  4.1 without its nonzero hypothesis, with 252 independent zero pure tensors.
  Dependencies: Python 3 (standard library only) and `sha256sum`.
  Reproduction from the directory: `bash run_checks.sh`.
- `bd36-zpd-zjpd/` — exact zpd/zJpd separations and labeled small-algebra
  tables, including $B_4$, $\mathbb F_4$ and $M_2(R_5)$. Dependencies: Bash,
  Python 3 (standard library only), `gcc`, `diff` and `sha256sum`.
  Reproduction from the directory: `bash run_checks.sh`.
- `bd84-lvov-kaplansky/` — the degree-two classification, degree-three trace
  criteria and exact finite-field distributions for the L'vov--Kaplansky
  problem. Dependencies: Python 3 (standard library only), `gcc`, `g++`,
  `diff` and `sha256sum`. Reproduction from the directory: `bash run_checks.sh`.
