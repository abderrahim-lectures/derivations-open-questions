# BD-04: BD-04 degree exclusion removed for all prime rings (char 0 or >n); proof presented complete and exact checks match OMM.

Register item **BD-04**, status after local verification: **settled** (2027-01-02).

## Main verified claims

- **Register item/status.** BD-04: remove the deg(A)≤n exclusion from Bresar 2004 Theorem 4.2(ii) for commuting traces of n-additive maps. Current OMM register state: settled. Verification: Read OMM reports/conjectures.md row BD-04; report matches and states PROVED in full generality.
- **Main theorem.** For every prime ring A, n≥1, char(A)=0 or >n, and commuting trace t of an n-additive map, t(x)=λ₀xⁿ+λ₁(x)x^{n-1}+...+λ_n(x), with λ₀∈C_A constant and each λ_i the trace of an i-additive map into C_A; no deg(A) restriction. Verification: Proof read; presented as complete with no admitted gap. One standard-PI implication is asserted without explicit citation (see gaps).
- **Lemma 1.** Homogeneous P∈K[u₁,...,u_N] of degree d≤q vanishing on F_q^N is zero; bound is sharp via u₁^q u₂-u₁u₂^q of degree q+1. Verification: Proof read; rank/nullspace registry reproduced for q=2,3,4,5,7,8,9, including sharp nullity at d=q+1.
- **Lemmas 2-3.** Generic-matrix centralizer over L[T_ij,z] is R[T]; local homogeneous degree-r laws polarize to symmetric r-additive traces when char 0 or >r. Verification: Proof read; relies on cited determinantal normality (Bruns-Romer-Wiebe 2005) and standard polarization; no gap admitted.
- **Proof structure, Sections 3-5.** Reduction to F=Q or F_p; deg(A)>n by Lee-Lin-Wang-Wong; deg(A)≤n via Posner central closure B⊗_C L≅M_m(L), m≤n, compatible generic computation descending p_e∈C_A[τ], and Lemma 3. Verification: Proof read; generic element, descent, compatibility and relabeling checked; asserted deg≤n=>PI step is uncited (red flag).
- **Exact certificates.** Homogeneous rank registry; trace-space dimensions for M₂(F₅) n=3, M₃(F₅) n=3, M₂(F₁₁) n=10, M₂(F₂₅) n=3,4 all have gap 0; M₂(F₁₁) coefficient check on 506 commuting and 1001 standard vectors. Verification: Ran reproduce.sh: exit 0 in 62 s; output byte-identical to OMM exact-output.txt.

## Reproduction

```bash
bash run_checks.sh
```

Verified command: `bash research/bd04-commuting-trace/reproduce.sh`. Local run: exit code 0, about 62 s, outputs match the Open Math OS run: True.

Notes: Ran from mock root /tmp/verify-g0-bd04-commuting-trace/root; exit 0 in 62 s. Output matches OMM exact-output.txt byte-for-byte (SHA-256 193b063d...). Downloaded all 7 needed files (32.6 KB top level); nothing skipped. Also fetched OMM survey/register into ref-check/ for cross-check.

## Files

This directory holds the checker scripts, data and captured outputs exactly as
verified locally. `SHA256SUMS` fixes their bytes; `bash run_checks.sh` checks the
hashes and reruns the checker.
