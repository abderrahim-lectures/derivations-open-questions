# BD-27: BD-27 (non-symmetric bilinear maps vanishing on two-sided zero products; report status partly settled): defect space Def(A)=K/J characterizes 2-zpd; new exact counterexamples (F_3[S_3], minimal dimension 6 over F_3; M_n(F[eps]/eps^2)) and positive class C_n; general classification open.

Register item **BD-27**, status after local verification: **partly settled** (2027-01-02).

## Main verified claims

- **Exact counterexamples and minimal dimension.** F_3[S_3] is zpd and not 2-zpd: dim Z=30=36-6, dim J=26, dim K=27, defect 1, with explicit non-standard form F. Every zpd unital algebra of dimension <=5 over F_2 or F_3 has defect 0, so the minimal dimension over F_3 is 6. M_n(F[eps]/eps^2) is zpd but not 2-zpd for every field and n>=2. Verification: Ran reproduce.sh: verify_bd27.py sections [A], [B] and dim5/run_all.py passed. Output reports zero violations among 531441 pairs for F_3[S_3], 8184 dim-4 F_2 tables with 1176 zpd all defect 0, 43 F_3 dim-4 tables with 12 zpd all defect 0, 336/813 dim-5 tables with 70/82 zpd all defect 0; exit 0.
- **Defect invariant, Theorem A0 and Corollary A1.** For finite-dimensional unital A, Def(A)=K/J with K=ker mu cap ker mu^op and J=span{u tensor v: uv=vu=0}; A is 2-zpd iff Def(A)=0. Theorem A0 gives Def_X(A) isomorphic to D_X(A)/Inn(A,Hom_F(A,X)) and the dimension formulas characteristic-free; in char != 2 the solutions split into symmetric and skew parts. Verification: Proof in report read: uses Bresar 2021 Theorem 3.23 identity, derivation conventions checked, dimension formulas derived. verify_bd27.py computes dim D_F, dim E_F and dim[A,A] for seven F_3 algebras and matches dim D - dim E = dim[A,A] + defect and n + (dim D - dim E) = n^2 - dim J.
- **Cyclic radical-square-zero family C_n and positive classes.** The 2n-dimensional cyclic radical-square-zero algebra C_n is zpd and 2-zpd over every field for every n>=2 (J=K, dim J=dim K=4n^2-3n). C_2 over F_3 is Frobenius but not symmetric with dim Der(A,A*)=3, dim Inn=2 and HH^1 != 0. Literature positive classes (commutative, direct products, separable simple not division, triangular, symmetric inner derivations, finite global dimension) are recalled. Verification: C_n proof read (block conditions and spanning identities g_i, h_i checked); cyclic/verify_cyclic.py ran in the full reproduction and printed ALL CYCLIC FAMILY CHECKS PASSED. Positive classes are located citations; several full texts were not read (reviews/abstracts only).

## Reproduction

```bash
bash run_checks.sh
```

Verified command: `cd /tmp/verify-g5-bd27 && PYTHONPATH=/tmp/verify-g5-bd27/research/bd27-nonsymmetric-bilinear bash research/bd27-nonsymmetric-bilinear/reproduce.sh`. Local run: exit code 0, about 313 s, outputs match the Open Math OS run: True.

Notes: First run without PYTHONPATH failed: cyclic/gf.py:8 hardcodes sys.path '/workspace/nucleus/work/projects/p-056943786827427e8709baf8c3143d70/repo/research/bd27-nonsymmetric-bilinear', raising ModuleNotFoundError: bd27lib after 83.7 s (exit 1). Rerun with PYTHONPATH set: exit 0 in 313.4 s, all four checkers passed. Generated results file is 194 lines and byte-identical (md5 46e4dca7...) to OMM exact-output; stdout adds one trailing line. Downloaded every research-dir file (~120 KB) including cyclic/ and dim5/; skipped only __pycache__; no large files.

## Files

This directory holds the checker scripts, data and captured outputs exactly as
verified locally. `SHA256SUMS` fixes their bytes; `bash run_checks.sh` checks the
hashes and reruns the checker.
