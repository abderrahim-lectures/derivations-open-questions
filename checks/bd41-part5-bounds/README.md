# BD-41 part 5: BD-41 part 5: N(T_n(F)) <= 4 proved for every field and n; branching-quiver theorem; incidence bound remains open

Register item **BD-41 part 5**, status after local verification: **partly settled** (2027-01-02).

## Main verified claims

- **triangular_bound_4.** Theorem 1: for every field F and every n >= 1, every element of the strictly upper triangular radical J_n(F) is a sum of at most four square-zero elements of J_n(F), hence N(T_n(F)) <= 4. Sharpness: 2 <= N(T_n(F)) <= 4 for n >= 3, N(T_1)=0, N(T_2)=1. Verification: Proof in report section 2 read: Lemma 1 gives an explicit upper-triangular X with RX = X N_n, parity split writes R = S+T, then A = S+T+U+V. Verified finitely by verify_tn_four.py (exit 0: F2 n<=6, F3 n<=5, 93,676 matrices, 12,995 regular two-summand checks) and symbolic_regular.py (SymPy n=4 normal form). The all-n theorem is not machine-checked or Lean-formalized.
- **finite_exact_scans.** Exact enumeration gives N(T_n(F2))=2 through n=8, N(T_n(F3))=2 through n=6, N(T_5(F5))=2 with |S|=65,625 and S+S=J_5 covering all 9,765,625 elements (missing 0). Verification: reproduce.sh ran (exit 0, 122.5 s); log confirms |S|=65625, |S+S|=9765625, missing=0 for p=5 n=5; earlier ranges re-run by verify_tn_four.py.
- **branching_quiver.** For the 5-vertex quiver with arrows a:0->1, b:1->2, c:2->3, d:3->4, z:1->3 (composability graph C5), N(FQ) = 3 over every field; for the complete acyclic quiver Q_n, N(FQ_n) = ceil(log2 n) when |F| >= n, hence unbounded over Q. Verification: Proof in report section 3 read. check_quiver_theorem.py and quiver_check.cpp ran as part of reproduce.sh: explicit 3-square-zero decomposition of x = -a+b+c-d+z-bc-zd, exact counts |S(F2)|=2112, |S(F3)|=123,201 with 0 two-summand representations of x; output matches OMM.
- **incidence_rank_wall.** For incidence algebras I(P,F), rank counting cannot produce a counterexample: max rank is the maximum matching size nu, square-zero elements reach rank at least ceil(nu/2), and any sum of two square-zero elements has rank at most 2 r_S >= nu. Target (b), N(I(P,F)) <= 2 for all finite posets, remains open. Verification: Argument in report section 4 read; no proof or counterexample is claimed. New finite evidence re-run: 57 height>=5 unlabelled rooted trees on 8 vertices with radical dimension <= 24 over F2, all with missing=0 in J=(S+S); 5 trees with dimension > 24 unscanned.
- **infinite_matrix_literature.** Hou-Li-Zheng 2018 full text was not obtained (abstract-only; triangularity of its four summands unverified). de Seguins Pazzis arXiv:2107.04273 Theorem 1.8 states that a strictly upper-triangular A in M_Cf(F) is a sum of two square-zero elements of M_Cf(F), potentially non-triangular. Verification: reproduce.sh ran pdftotext + cmp on the two archived PDFs and verify_literature.py (exit 0, all PASS lines); I confirmed the Theorem 1.8 sentence verbatim in the downloaded deseguins-pazzis-2107.04273.txt lines 267-268.

## Reproduction

```bash
bash run_checks.sh
```

Verified command: `cd /tmp/verify-g10-bd41-part5 && timeout 540 bash research/bd41/part5/reproduce.sh`. Local run: exit code 0, about 123 s, outputs match the Open Math OS run: True.

Notes: Ran via /usr/bin/time (wall 122.54 s). results/bd41-part5-exact-output.txt md5-identical to OMM bd41-part5-exact-output.txt (a4a4f560...). Regenerated tn_four_certificates.json, rooted_trees8.txt, rooted_trees8_meta.json are byte-identical to OMM; rooted_trees8_f2_results.txt differs only in the SUMMARY wall-clock sec value (21.6508 vs 22.0245).

## Files

This directory holds the checker scripts, data and captured outputs exactly as
verified locally. `SHA256SUMS` fixes their bytes; `bash run_checks.sh` checks the
hashes and reruns the checker.
