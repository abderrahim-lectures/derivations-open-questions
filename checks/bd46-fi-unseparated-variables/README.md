# BD-46: BD-46 partly settled: bilinear, central and SCP functional-identity families classified with exact censuses; the general unseparated FI direction remains open.

Register item **BD-46**, status after local verification: **partly settled** (2027-01-02).

## Main verified claims

- **Theorem 3.1/3.2 (orthogonal factorization).** For arbitrary maps f_i,g_i on a unital ring, sum f_i(x)g_i(y)=0 iff g(R) lies in a right submodule K<=R^n and f(R) lies in its orthogonal K^perp; over any associative F-algebra this gives the standard factorization with constant vectors alpha_s dot beta_t=0 and scalar functions. Verification: Proof read in report and is complete (direct submodule argument). No separate symbolic proof check; companion subspace/count identities exercised by bd46_core_checks.py.
- **Theorem 3.3/3.5 (prime rings and matrix algebras).** Prime-ring solutions in Q_ml(R) factor over extended-centroid bases; on M_k(F) solutions are exactly pairs with im S_{g(y)}<=L and T_{f(x)}|_L=0 for an F-subspace L<=V^n, with count formula (3.6). Verification: Proofs read in report and complete. Exact checker rerun confirms subspace lattices (5,67,6,16 subspaces), sum identities, and brute-force counts (e.g. M_2(F_2), n=1: 326146 pairs).
- **Theorem 4.1/4.2 (domain criterion; prime non-PI counterexample).** f(x)g(y)=0 has only trivial solutions iff R is a domain; on R=End_Q(V) the Q-linear maps f(x)=xp, g(y)=qy are nonzero solutions and noncentral, refuting a naive PI-versus-standard dichotomy. Verification: Proof read in report and complete; noncentrality witnesses and domain F_2 map pairs (7 solutions) checked by bd46_core_checks.py.
- **Theorem 5.1-5.3 (central bilinear FIs on M_k(F)).** Central identities sum f_i(x)g_i(y) in F*I admit a hyperbolic block decomposition for all n,k and all fields; for n=1 either all products vanish or f=alpha A, g=beta A^{-1}. Verification: Proof read in report and complete. verify_central_subspaces_m2f2.py reproduces 67^2=4489 pairs, 187 central, 181 zero, 6 scalar-line, 0 mismatches; census gives 327496 central pairs and 1350 nonzero scalar pairs.
- **Theorem 6.1/6.2 (SCP pairs).** Every additive SCP pair on M_n(F_q), n>=2, is f=lambda^{-1}x+eta(x)I, g=lambda x+xi(x)I without surjectivity or characteristic hypotheses; prime rings need only f(R)+Z(R)=R. Verification: Proof read in report and complete (uses trace pairing and [BrM2] Theorem 2). Exhaustive M_2(F_2) census reproduces 16 single maps, 256 pairs, 8 onto; T_2(F_p) nonstandard family checked.
- **Section 7 (one-variable identities).** f(x)x=xg(x) reduces to a commuting additive map h plus a right/left multiplication by a=f(1); exact finite dimensions and T_2(F_2) characteristic-2 witness recorded. Verification: Proof read in report; verify_one_variable_finite.py rerun reproduces all tabulated dimensions and witnesses.
- **Open status.** The general BD-46 problem (arbitrary unseparated functional identities) is not answered; five walls are listed. Verification: Report Section 9 and literature.md both explicitly state the general direction remains open.

## Reproduction

```bash
bash run_checks.sh
```

Verified command: `cd /tmp/verify-g12-bd46 && bash research/bd46-fi-unseparated-variables/reproduce.sh`. Local run: exit code 0, about 368 s, outputs match the Open Math OS run: True.

Notes: Full script ran under timeout 540 (368 s wall). Stdout is byte-identical to bd46-fi-unseparated-variables-exact-output.txt (1390 lines); regenerated m6 certificates (4 JSON) and m7/census_output.txt are byte-identical to OMM copies. Report says runtime ~1 minute; measured 368 s here, still under the 9-minute cap. Skipped refs/ (7 PDFs, 2.31 MB).

## Files

This directory holds the checker scripts, data and captured outputs exactly as
verified locally. `SHA256SUMS` fixes their bytes; `bash run_checks.sh` checks the
hashes and reruns the checker.
