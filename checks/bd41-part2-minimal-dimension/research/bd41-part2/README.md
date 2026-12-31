# BD-41 part 2 checkers

Reproduction: `bash research/bd41-part2/reproduce.sh` from project root
(fast checks ~20 s; `FULL_SAT=1` adds exact F2 SAT lower-bound runs).

Main files:
- `monomial_scan.py`: exhaustive unital monomial word-set scan dim<=9
  over F2/F3 (271 2-generator + 2627 3-generator sets).
- `skew_certificate.py`: exact 6-dim skew-polynomial examples
  `K[t;sigma]/(t^3)` over F2 (K=F4) and F3 (K=F9).
- `verify_f2_strict7.py` + `results/bd41-part2-f2-strict7.json`: strict
  nonunital F2 dim-7 augmentation-ideal certificate.
- `filtered_local_f2.py`, `filtered_local_f3.py`: exact filtered split-local
  dim-6 UNSAT CNF checks.
- `proof.md`: full structural proof for unital dim<=5 (and dim-6 character
  lemma), plus skew construction and monomial argument.
- `problem.md`, `ledger.md`, `checks/`: siege workflow records.
- Exploratory SAT scripts kept: `sat_unital_f2.py`, `sat_unital_f2_char.py`,
  `sat_unital_f3_cnf.py`, `sat_unital_f3_sym.py`, `sat_all_f2.py`,
  `graded_search_f2.py`, `graded_search_f3.py`, `nonunital_f2_pair.py`,
  `nonunital_f2_strict.py`, `analyze_f2_dim8.py`, `quotients10*.py`,
  `subalgebras10*.py`.  They are exact CNF/SAT or exact enumerations;
  unfinished strict-nonunital searches are walls, not relied-on proofs.
