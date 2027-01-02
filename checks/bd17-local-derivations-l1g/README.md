# BD-17: Unimodular proof and non-unimodular reductions/obstructions recorded; general BD-17 remains open

Register item **BD-17**, status after local verification: **partly settled** (2027-01-02).

## Main verified claims

- **Lemma 2.1 / Theorem 2.2 algebraic reduction.** For any locally compact group, local derivations of A=L^1(G) satisfy D(x), D(x)x, D(x)x^2 in [A,A]; if A satisfies (RC) (aA subseteq [A,A] implies a=0), every local derivation is a derivation without continuity; commutator-simple A satisfies (RC). Verification: Proof read; equations (2.2)-(2.5) checked in verify_bd17.py section 0 in the free algebra (4 PASS); uses Losert inner derivations and semiprime Jordan derivation theorem.
- **Theorem 3.3 unimodular case.** Every continuous local derivation D:L^1(G)->L^1(G) is a derivation for every unimodular locally compact group G (2023 Theorem 3.3), with I=L^1 cap L^2 a dense commutator-simple M(G)-ideal. Verification: Proof read; local arXiv2211.03460.tex confirms Theorem 3.1, Corollary 3.2, Theorem 3.3 and the argument; Losert 2008 full text not read.
- **Lemma 4.1 generalized-derivation reduction.** For every locally compact group, every continuous local derivation satisfies D(ab)=D(a)b+aD(b)-a xi b for some xi in A**; D(A) subseteq [A,A]; (x xi x)A subseteq [A,A]; D is a derivation iff x xi x=0 for all x. Verification: Proof read; 2009 local source confirms Theorem 4.5 and (D1); relies on Bresar zpd Theorem 5.21 for all L^1(G) (book not downloaded).
- **Proposition 4.2 trace annihilation.** For non-unimodular G and every bounded Borel psi on (0,infinity), the modular trace tau_psi(a xi b)=0 for all a,b. Verification: Proof read; symmetry identity (4.3) and tau_psi trace; exact checker confirms Delta symmetry and pushforward convolution kernel, but no direct numerical certificate for (4.4).
- **Exact Aff_+(R) obstructions.** On Aff_+(R) with dx=da db/a^2: mu(R)=1/2, mu(R^-1)=log 2 so e-evaluation trace asymmetric; L^1 cap L^2 not an M(G)-ideal (weighted L^2 diverges); closed [A,A]=ker P, so topological commutator-simplicity fails. Verification: verify_bd17.py ran exact Fraction/SymPy checks: (f*g)(e)=1/2, (g*f)(e)=log 2-1/2, L^2 term 4^n/2, partial sums 2,10,42,170, convolution kernel, Delta symmetry; 25 checks PASS; output matches OMM. Closed-[A,A]=ker P proof read, not fully machine-checked.
- **Local not 2-local example.** On Q[t]/(t^3), D(1)=0, D(t)=t, D(t^2)=0 is a local derivation, not a derivation, and not 2-local on (t,t^2). Verification: verify_bd17.py section 4 exact rational checks PASS; output matches OMM.

## Reproduction

```bash
bash run_checks.sh
```

Verified command: `cd /tmp/verify-g3-bd17 && timeout 540 bash research/bd17-local-derivations-l1g/reproduce.sh`. Local run: exit code 0, about 3 s, outputs match the Open Math OS run: True.

Notes: Ran exit 0 in 3 s; stdout diff against OMM bd17-local-derivations-l1g-exact-output.txt: byte-identical (no timing lines). Source files under source/ downloaded; research dir small (~180 KB).

## Files

This directory holds the checker scripts, data and captured outputs exactly as
verified locally. `SHA256SUMS` fixes their bytes; `bash run_checks.sh` checks the
hashes and reruns the checker.
