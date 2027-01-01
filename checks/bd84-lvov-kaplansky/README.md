# BD-84: L'vov--Kaplansky computational verification suite

This package holds the exact checkers, certificates and recorded outputs for
the BD-84 work on the L'vov--Kaplansky conjecture for multilinear polynomial
images on matrix algebras.

## Accepted scope

- Degree 2 is classified over every field and every $d\ge 2$: the image of
  $\alpha x_1x_2+\beta x_2x_1$ on $M_d(F)$ is $\{0\}$, $M_d(F)$ or the
  trace-zero space $\mathfrak{sl}_d(F)$.
- Degree 3 has a proved trace criterion: the image lies in
  $\mathfrak{sl}_d(F)$ exactly when the even and odd coefficient sums $E$ and
  $O$ both vanish. The elementary full-image case is $E+O\ne 0$, where
  $f(x,I,I)=(E+O)x$ gives the full algebra.
- Exact finite-field scans cover:
  - $M_2(\mathbb F_2)$, degrees 2--4 (all $2^{24}$ degree-4 coefficient masks);
  - $M_2(\mathbb F_3)$, degrees 2--3;
  - $M_2(\mathbb F_4)$, $M_2(\mathbb F_5)$ and $M_2(\mathbb F_7)$, degree 3;
  - $M_3(\mathbb F_2)$ and $M_3(\mathbb F_3)$, degrees 2--3.
  The $M_3(\mathbb F_3)$ degree-3 classification rests on an explicit
  certificate of 51 orbit representatives and 1781 pairs, checked by a
  pure-Python verifier and an independent C++ verifier. The $M_2(\mathbb F_7)$
  degree-3 scan is a supplementary member scan.

Finite fields lie outside the infinite-field hypothesis of the original
conjecture. These scans test the literal finite-field form. The general
conjecture over infinite fields stays open, and no infinite-field case beyond
the proved statements above is claimed.

## Dependencies

Python 3 (standard library only), `g++` (C++17), `sha256sum` from coreutils,
and the standard `bash` tools `tee` and `grep`. No Lean or third-party Python
packages are needed.

## Reproduction

Run from this directory:

```bash
bash run_checks.sh
```

The command first checks `SHA256SUMS`, then runs the main reproduction
`bash research/bd84/reproduce.sh`. The reproduction compiles the C++ exact
checkers, reruns the Python and C++ scans, verifies the $M_3(\mathbb F_3)$
certificate with both verifiers, checks every output with
`research/bd84/verify_outputs.py`, and prints the final marker
`BD84 REPRODUCTION PASSED`. The script requires that marker and exits 0 on
success. It takes under a minute.

## Contents

- `research/bd84/reproduce.sh` — the main reproduction command.
- `research/bd84/check_deg2.py`, `scan_m2_f2.py`, `gen_orbit_reps.py` — exact
  Python scans and orbit representative generation.
- `research/bd84/scan_m2_f3_deg3.cpp`, `scan_deg3_f2_pairs.cpp`,
  `scan_deg3_generic.cpp`, `scan_m2_f2_deg4.cpp` — exact C++ scans.
- `research/bd84/m5_verify_m3f3.py`, `flatten_m5_certificate.py`,
  `verify_m5_m3f3_certificate.cpp` — certificate tools for $M_3(\mathbb F_3)$
  degree 3.
- `research/bd84/verify_outputs.py` — checks all recorded output counts and
  distributions.
- `results/` — computational outputs. The main command regenerates the m2 and
  m5 scan outputs and verifies them, including the $M_3(\mathbb F_3)$
  certificate `results/bd84-m5-m3f3-certificate.json`. The independent m1, m6
  and m8 outputs and the supplementary $M_2(\mathbb F_7)$ scan are included as
  recorded outputs; `verify_outputs.py` checks the $M_2(\mathbb F_7)$
  structure but does not regenerate the m1, m6 or m8 files.

Every published file except `SHA256SUMS` is listed in `SHA256SUMS`.
