# BD-41 part 4 checkers

Exact checkers and supporting proof files for `results/bd41-part4-algebraically-closed.md`.

- `verify_a9.py`: exact dimension-9 / dimension-8 example A9 over every field.
- `verify_peirce.py`: exact Peirce scalar-cycle and block-classification certificates.
- `verify_local_cases.py`: exact local nilpotent profile enumeration and proof identities.
- `verify_base_change.py`: exact F2/F4 base-change counterexample for the skew algebra D.
- `reproduce.sh`: runs all checkers; writes `results/bd41-part4-exact-output.txt`.
- `proofs/`: self-contained proof files used in the report (Peirce exclusions,
  local filtration lemmas, local dimension-6 proof, profile (2,2,1,2)
  impossibility, non-2-generated reduction).
