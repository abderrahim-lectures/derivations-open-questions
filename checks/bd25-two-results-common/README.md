# BD-25: BD-25 (register meta-conjecture 'a common theorem yields both as corollaries'; report status partly settled): scalar pencil and coupled identity formalize the common phenomenon; pencil classification proved on M_2(F) for every field of characteristic not 2, general prime-ring generic branch open.

Register item **BD-25**, status after local verification: **partly settled** (2027-01-02).

## Main verified claims

- **Theorem 1 (pencil on M_2(F)).** For every field F with char(F) != 2, A=M_2(F), nonzero inner derivation d=ad_a and additive f, if [f(x),d(x)]+t[d(f(x)),x]=0 for all x, then t=0 gives f=lambda*d+mu, t=1 gives f=lambda*id+mu (commuting), and t not in {0,1} gives f central-valued, with lambda in F and mu additive central-valued. Verification: Proof in report: Lemma 1 additive-to-linear reduction plus a 40x16 symbolic system and seven minor determinant identities over Z[kappa,t] and Z[t]. Ran check_m2_symbolic.py: all seven identities asserted and passed (exit 0).
- **Exact finite tables and coupled identity U_1.** Pencil nullspace dimensions are 5,5,4 on M_2(F_3), M_2(F_5), M_2(F_7), 10,10,9 on M_3(F_3), M_3(F_5), M_3(F_7) for five representatives, and 18,18,16 for all additive maps on M_2(F_9). The coupled identity U_1 has the shared-lambda 2N+3 family (dim 11 on M_2, dim 21 on M_3(F_3)). A characteristic-2 witness on M_2(F_2) refutes both endpoint conclusions; modulo-ker and generalized-derivation checks are included. Verification: Ran check_bd25.py: 33 grouped checks passed, output byte-identical (md5) to the OMM exact-output file. Coordinator checker covers representatives; the full 26/124/342 nonzero-inner-derivation enumerations and F_9/F_25/F_49 checks are in swarm m11/m12 artifacts under .ultramath, not in the research dir and not rerun here.
- **Register walls.** The generic pencil branch t not in {0,1} for general prime rings, M_n(F) for n>=3 over arbitrary fields, and the coupled U_1 classification for prime rings remain unproved; bounded tests found no counterexample. Verification: Stated explicitly as Walls 1-3 in report Section 5; no proof claimed; not independently tested here.

## Reproduction

```bash
bash run_checks.sh
```

Verified command: `cd /tmp/verify-g5-bd25 && bash research/bd25-two-results-common/reproduce.sh`. Local run: exit code 0, about 16 s, outputs match the Open Math OS run: True.

Notes: Ran reproduce.sh: 65-line stdout byte-identical (md5 8058cbba...) to /tmp/omm-loop-derivations-open-questions/bd25-two-results-common-exact-output.txt. Downloaded all 4 code files; skipped only __pycache__; no large files. Runtime 16.1 s vs report's '~9 s'. Minor label slip in check_bd25.py: message says '11 points' while the evaluation list has 10 points (4 basis + 6 sums), matching the report's 10 points/40 equations.

## Files

This directory holds the checker scripts, data and captured outputs exactly as
verified locally. `SHA256SUMS` fixes their bytes; `bash run_checks.sh` checks the
hashes and reruns the checker.
