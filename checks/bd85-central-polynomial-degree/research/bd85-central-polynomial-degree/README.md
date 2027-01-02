# BD-85 checkers and data

This directory contains the exact checkers and data for
`results/bd85-central-polynomial-degree.md`.

One reproduction command from the project root:
```bash
bash research/bd85-central-polynomial-degree/reproduce.sh
```
It runs all seven blocks described in the report and prints
`=== ALL BD-85 REPRODUCTION CHECKS PASSED ===` (about 27 s CPU).

Layout:

- `m2_all_fields/verify_m2.py`, `proof.md` — exact all-field proof of
  $m_2=4$: 39-word/2849-row integer certificate, minors $-729$ and $-512$.
- `m3_degree8_upper/verify_m3_degree8.cpp`, `w_terms.tsv`, `c_terms.tsv`,
  `proof.md` — 360-term weak identity, Razmyslov reversal to the 1440-term
  degree-8 central polynomial $c$, and witnesses $\pm I_3$ over $\mathbb Z$.
- `m3_f2_exact/verify_f2_m3.cpp`, `data/`, `report.md`,
  `reproduce.sh` — full-support rank certificates for degree $\le6$ on
  $M_3(\mathbb F_2)$ and the degree-7 example, proving $m_3(\mathbb F_2)=7$.
- `m3_f2_degree7/verify_m3_f2_degree7.cpp`, `coefficients-from-m11.txt` —
  independent exhaustive evaluation of the 28-term degree-7 polynomial.
- `finite_fields_m3/verify_minimal_classes.py`, `proof.md` — one-variable
  $M_3(\mathbb F_2)$ threshold 10 and $M_3(\mathbb F_3)$ vanishing through 8.
- `supplement/verify_al_d2.py`, `audit_degree7.py`, data files — degree-4
  multilinear AL uniqueness check and the char-2 degree-7 rank audit.
- `external_schutzer/` — downloaded 2026 external tables (CC BY 4.0),
  documentation, `summarize_schutzer.py`, SHA-256 checked in the script.
  These are unreviewed external claims, not proofs produced here.
- `literature/search-log.md` — zbMATH/web queries and located sources.
- `SHA256SUMS` — hashes of the static files in this directory.
